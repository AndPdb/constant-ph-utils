"""
Readers for the CSV outputs of cph-analysis (--csv-output).

They accept 0.1's schema ('replica_<k>' columns, no chain), that of 0.2-0.3
(a 'chain' column, per-replica columns named after the replica labels,
prot_avg, prot_se, n) and that of 0.4 (proton_avg, proton_se, n_replicas), so
only this module needs to follow schema changes.

The readers never hide data: they raise OutputFormatError (deliberately not an
AssertionError, so a broken output cannot pass for the expected failure of a
known-bug test) on missing columns, ambiguous lookups or conflicting rows.
"""

import re
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

Key = Tuple[Optional[str], str, int]           # (chain or None, resname, resid)

#: Cells read as "undefined" (NaN) in value columns (never in the chain column).
_NA_VALUES = ["", "nan", "NaN", "NA", "N/A", "<NA>"]


class OutputFormatError(Exception):
    """A CSV written by the tool cannot be read unambiguously."""


@dataclass
class FractionRow:
    avg: float
    se: float
    replicas: List[float]
    n: Optional[int]


def _read(csv_path) -> Tuple[pd.DataFrame, bool]:
    columns = pd.read_csv(csv_path, nrows=0).columns
    # NA markers apply to the value columns only: a chain may be called 'NA'
    na = {c: (_NA_VALUES if c != "chain" else [""]) for c in columns}
    df = pd.read_csv(csv_path, dtype={"chain": str}, keep_default_na=False, na_values=na)
    has_chain = "chain" in df.columns
    if has_chain:
        df["chain"] = df["chain"].fillna("")        # blank chain ids stay ''
    return df, has_chain


def _key(row, has_chain: bool) -> Key:
    chain = str(row["chain"]) if has_chain else None
    return chain, str(row["resname"]), int(row["resid"])


def read_fractions(csv_path, labels: Sequence[str] = ()) -> Dict[Key, FractionRow]:
    """
    protonation_fractions.csv -> {(chain|None, resname, resid): FractionRow}.

    Per-replica columns are 'replica_1', 'replica_2', ... (0.1's schema)
    or named after the replica labels given in ``labels`` (current schema): a
    column '<label>' or, for per-(replica, chain) values, '<label>_<chain>'.
    Every label must then have at least one column.
    """
    df, has_chain = _read(csv_path)
    rep_cols = sorted((c for c in df.columns if re.fullmatch(r"replica_\d+", c)),
                      key=lambda c: int(c.split("_")[1]))
    if not rep_cols and labels:
        by_label = {lab: [c for c in df.columns if re.fullmatch(rf"{re.escape(lab)}(_.+)?", c)]
                    for lab in labels}
        missing = [lab for lab, cols in by_label.items() if not cols]
        if missing:
            raise OutputFormatError(f"{csv_path}: no column for replicas {missing}")
        rep_cols = [c for lab in labels for c in by_label[lab]]
    if not rep_cols:
        raise OutputFormatError(f"{csv_path}: no per-replica columns (pass labels=)")
    out = {}
    for _, row in df.iterrows():
        key = _key(row, has_chain)
        if key in out:
            raise OutputFormatError(f"{csv_path}: two rows for {key}")
        n_col = "n_replicas" if "n_replicas" in df.columns else "n"
        n = None if n_col not in df.columns or pd.isna(row[n_col]) else int(row[n_col])
        avg, se = (("proton_avg", "proton_se") if "proton_avg" in df.columns
                   else ("prot_avg", "prot_se"))
        out[key] = FractionRow(avg=_number(row, avg, csv_path),
                               se=_number(row, se, csv_path),
                               replicas=[_number(row, c, csv_path) for c in rep_cols], n=n)
    return out


def _number(row, col, csv_path) -> float:
    try:
        return float(row[col])
    except (TypeError, ValueError):
        raise OutputFormatError(f"{csv_path}: column {col!r} holds {row[col]!r}, not a number") from None


def columns(csv_path) -> List[str]:
    """The column names of a CSV (read without parsing any row)."""
    return list(pd.read_csv(csv_path, nrows=0).columns)


def count_rows(csv_path, resname: str, resid: int) -> int:
    """How many rows of a CSV describe residue (resname, resid), duplicates included."""
    df, _ = _read(csv_path)
    return int(((df["resname"] == resname) & (df["resid"] == resid)).sum())


def find(rows: Dict[Key, object], resname: str, resid: int, chain: Optional[str] = None):
    """Look a residue up whether or not the CSV carries a chain column."""
    hits = [v for (ch, rn, ri), v in rows.items()
            if rn == resname and ri == resid and (chain is None or ch is None or ch == chain)]
    if len(hits) != 1:
        raise OutputFormatError(f"{(chain, resname, resid)}: {len(hits)} matching rows")
    return hits[0]


def read_series(csv_path) -> Dict[Key, pd.DataFrame]:
    """
    *_protonation_running_avg.csv (*_protonation_timeseries.csv before 0.4)
    or protonation_convergence.csv -> per
    residue, its rows sorted by frame. Fully identical repeated rows (0.1
    wrote each histidine block three times) are collapsed;
    different values for the same residue and frame raise.
    """
    df, has_chain = _read(csv_path)
    keys = ["chain", "resname", "resid"] if has_chain else ["resname", "resid"]
    df = df[~df.duplicated()]
    if df.duplicated(subset=keys + ["frame"], keep=False).any():
        raise OutputFormatError(f"{csv_path}: different rows for the same residue and frame")
    out = {}
    for _, g in df.groupby(keys, sort=False, dropna=False):
        out[_key(g.iloc[0], has_chain)] = g.sort_values("frame").reset_index(drop=True)
    return out


def histogram_total(ax) -> float:
    """
    Total count of the histogram drawn in a panel, whether its bins are
    separate bars (ax.hist, ax.bar) or one step outline (ax.stairs).
    """
    total = 0.0
    for p in ax.patches:
        if hasattr(p, "get_data"):                  # StepPatch: one patch, all bins
            total += float(np.sum(p.get_data().values))
        else:                                       # one Rectangle per bin
            total += p.get_height()
    return total


_TICK = re.compile(r"\s*([\u2212-]?\d+(?:\.\d*)?)\s*(?:ns)?\s*")


def _numeric_ticks(ax):
    """(positions, values) of an axis' numeric x tick labels; draws once if needed."""
    labels = [t.get_text() for t in ax.get_xticklabels()]
    if not any(labels):
        ax.figure.canvas.draw()
        labels = [t.get_text() for t in ax.get_xticklabels()]
    pos, val = [], []
    for p, text in zip(ax.get_xticks(), labels):
        m = _TICK.fullmatch(text)
        if m:
            pos.append(p)
            val.append(float(m.group(1).replace("\u2212", "-")))
    return np.array(pos), np.array(val), labels


def tick_time_ns(ax, x: float) -> float:
    """
    Time (ns) that the x-axis tick labels assign to data coordinate ``x``,
    by a linear fit of the numeric tick labels against their positions.

    If the panel's own labels are hidden (e.g. a grid built with sharex=True,
    where only the bottom panel of a column shows them), a visible panel
    sharing the x axis is used. Labels such as "5 ns" are accepted. Labels
    relative to an offset ("+1e3") are refused rather than misread.
    """
    siblings = [a for a in ax.get_shared_x_axes().get_siblings(ax)
                if a is not ax and a.get_visible() and a in ax.figure.axes]
    tried = []
    for cand in [ax] + siblings:
        pos, val, labels = _numeric_ticks(cand)
        tried.append(labels)
        if len(np.unique(pos)) >= 2:
            offset = getattr(cand.xaxis.get_major_formatter(), "get_offset", lambda: "")()
            if offset:
                raise OutputFormatError(f"tick labels are relative to an offset {offset!r}")
            slope, intercept = np.polyfit(pos, val, 1)
            return float(slope * x + intercept)
    raise OutputFormatError(f"not enough numeric tick labels: {tried}")


def read_long(csv_path) -> pd.DataFrame:
    """
    protonation_fractions_long.csv, one row per residue, replica and chain,
    indexed by (chain, resname, resid, replica, site_chain); the flag column
    tau_reliable is read with read_flag.
    """
    df, has_chain = _read(csv_path)
    if not has_chain or "site_chain" not in df.columns:
        raise OutputFormatError(f"{csv_path}: no chain or site_chain column")
    df["site_chain"] = df["site_chain"].fillna("").astype(str)
    keys = ["chain", "resname", "resid", "replica", "site_chain"]
    if df.duplicated(subset=keys).any():
        raise OutputFormatError(f"{csv_path}: two rows for the same residue, replica and chain")
    if "tau_reliable" in df.columns:
        df["tau_reliable"] = read_flag(df["tau_reliable"])
    return df.set_index(keys)


def read_flag(column: pd.Series) -> pd.Series:
    """A flag column as True, False or None (empty cell); anything else raises."""
    def one(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return None
        if isinstance(v, (bool, np.bool_)):
            return bool(v)
        if str(v) in ("True", "False"):
            return str(v) == "True"
        raise OutputFormatError(f"flag column {column.name!r} holds {v!r}")
    return column.map(one).astype(object)


def read_npz(path) -> Dict[str, np.ndarray]:
    """Every array of an NPZ file, refusing pickled objects."""
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in data.files}



def bar_errors(fig) -> List[Tuple[str, float, float, float]]:
    """
    Every bar of a bar-chart page, axis by axis: (its residue's tick label,
    height, lower end, upper end of its error bar), the ends NaN where the bar
    has none. Per-chain bars share their residue's label, in chain order.
    """
    from matplotlib.container import BarContainer
    out = []
    for ax in fig.axes:
        ticks = np.asarray(ax.get_xticks(), dtype=float)
        labels = [t.get_text() for t in ax.get_xticklabels()]
        for cont in (c for c in ax.containers if isinstance(c, BarContainer)):
            ends = {}
            if cont.errorbar is not None:
                for seg in cont.errorbar.lines[2][0].get_segments():
                    if len(seg) == 2:          # a NaN error leaves an empty segment
                        (x0, y0), (_, y1) = seg
                        ends[round(float(x0), 9)] = (min(y0, y1), max(y0, y1))
            for patch in cont.patches:
                x = patch.get_x() + patch.get_width() / 2
                label = labels[int(np.argmin(np.abs(ticks - x)))]
                low, high = ends.get(round(float(x), 9), (np.nan, np.nan))
                out.append((label, patch.get_height(), float(low), float(high)))
    return out

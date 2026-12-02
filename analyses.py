"""
constant-ph-utils: analysis and plotting for GROMACS constant-pH MD simulations.

Copyright (C) 2026  Andrea Pasquadibisceglie
Contact: https://orcid.org/0000-0002-1630-6982

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.  See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
this program.  If not, see <https://www.gnu.org/licenses/>.
"""

__version__ = "0.2.0"

from dataclasses import dataclass, field
import functools
import math
import numpy as np
import pandas as pd
import operator
import os
from pathlib import Path
import warnings
from typing import Dict, Tuple, List, Optional, Sequence
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed


def load_xvg(filepath: str, max_rows: Optional[int] = None) -> Tuple[np.ndarray, bool]:
    """
    Read the time (ps) and lambda columns of a ``gmx cphmd`` XVG file.

    Lines starting with '#' or '@' and blank lines are skipped. Any malformed
    data line raises a ValueError that names the file.

    Args:
        filepath: Path to the XVG file.
        max_rows: Optional cap on the number of data rows read. None reads the
            whole file.

    Returns:
        (data, truncated): an (n, 2) float64 array of (time, lambda), and
        whether the file had more than ``max_rows`` data rows.
    """
    try:
        # Read one row beyond the cap so that truncation can be detected.
        data = np.loadtxt(filepath, comments=('#', '@'), usecols=(0, 1), ndmin=2,
                          max_rows=None if max_rows is None else max_rows + 1)
    except ValueError as err:
        raise ValueError(f"{filepath}: cannot parse XVG data ({err})") from err
    truncated = max_rows is not None and len(data) > max_rows
    if truncated:
        data = data[:max_rows]
    return data, truncated


def _load_for_pool(filepath: str, coord_id: int,
                   max_rows: Optional[int]) -> Tuple[int, np.ndarray, bool]:
    """ProcessPoolExecutor worker: load one coordinate file."""
    data, truncated = load_xvg(filepath, max_rows)
    return coord_id, data, truncated


@dataclass
class XVGData:
    """
    Lambda-coordinate data of one MD directory (one XVG file per coordinate,
    as written by ``gmx cphmd -numplot 1``), loaded in parallel and indexed by
    coordinate id.

    Args:
        analysis_dir: Directory containing the XVG files.
        coordids: Coordinate ids to load. Every file must exist.
        num_rows: Optional cap on the data rows read per file (truncates the
            trajectory; a warning is printed when it does). None reads all.
        num_threads: Number of worker processes used for loading.
        verbose: Print each file path as it is queued.
        filenames: Optional file name of each coordinate (the coordinateFile
            column of lambdareference.dat). The file of coordinate N is the
            first that exists of: this name, cphmd-coord-N.xvg (gmx cphmd's
            default) and lambda-coord-N.xvg (``gmx cphmd -o lambda.xvg``, as
            in phbuilder 1.5's instructions).
    """

    analysis_dir: str
    coordids: List[int] = field(default_factory=list)
    num_rows: Optional[int] = None
    num_threads: int = 2
    verbose: bool = False
    filenames: Optional[Dict[int, str]] = None
    data: Dict[int, np.ndarray] = field(
        default_factory=dict, init=False, repr=False)

    def __post_init__(self):
        # safe place to call the loader after the instance exists
        self.load_all_data()

    def _candidates(self, coord_id: int) -> List[str]:
        names = []
        if self.filenames and coord_id in self.filenames:
            names.append(os.path.basename(str(self.filenames[coord_id])))
        for default in (f"cphmd-coord-{coord_id}.xvg", f"lambda-coord-{coord_id}.xvg"):
            if default not in names:
                names.append(default)
        return [os.path.join(self.analysis_dir, n) for n in names]

    def _path(self, coord_id: int) -> str:
        """The coordinate's file: the first candidate that exists, else the first."""
        candidates = self._candidates(coord_id)
        return next((c for c in candidates if os.path.exists(c)), candidates[0])

    def load_all_data(self):
        """
        Load every requested coordinate file into memory.

        Raises:
            FileNotFoundError: if any requested file is missing.
            ValueError: if a file cannot be parsed, or if the coordinates of
                this directory do not share the same time column.
        """
        missing = [self._path(cid) for cid in self.coordids
                   if not os.path.exists(self._path(cid))]
        if missing:
            shown = "\n  ".join(missing[:10])
            more = f"\n  ... and {len(missing) - 10} more" if len(missing) > 10 else ""
            raise FileNotFoundError(
                f"{len(missing)} lambda-coordinate file(s) missing in "
                f"{self.analysis_dir}:\n  {shown}{more}\n"
                f"(gmx cphmd writes one file per coordinate only with -numplot 1; "
                f"the names are taken from the coordinateFile column of "
                f"lambdareference.dat, or else cphmd-coord-N.xvg / lambda-coord-N.xvg)")

        truncated = []
        with ProcessPoolExecutor(max_workers=self.num_threads) as executor:
            futures_dict = {}

            for coord_id in self.coordids:
                coord_xvg_path = self._path(coord_id)
                if self.verbose:
                    print(coord_xvg_path, flush=True)
                future = executor.submit(
                    _load_for_pool, coord_xvg_path, coord_id, self.num_rows)
                futures_dict[future] = coord_id

            # Process results as they complete
            for future in as_completed(futures_dict):
                coord_id, arr, was_truncated = future.result()
                self.data[coord_id] = arr
                if was_truncated:
                    truncated.append(coord_id)

        if truncated:
            t_last = self.data[truncated[0]][-1, 0]
            print(f"Warning: --xvg-rows {self.num_rows} truncated "
                  f"{len(truncated)} file(s) in {self.analysis_dir}; only "
                  f"t <= {t_last:g} ps is analysed.", flush=True)

        self._check_consistent()

    def _check_consistent(self):
        """All coordinates of one simulation must share the same time column."""
        if not self.data:
            return

        def span(t):
            return f"t = {t[0]:g}..{t[-1]:g} ps" if len(t) else "no data"

        ref_id = min(self.data)
        ref_time = self.data[ref_id][:, 0]
        for coord_id, arr in self.data.items():
            if len(arr) != len(ref_time) or not np.array_equal(arr[:, 0], ref_time):
                raise ValueError(
                    f"{self.analysis_dir}: {os.path.basename(self._path(coord_id))} has "
                    f"{len(arr)} frames ({span(arr[:, 0])}) but "
                    f"{os.path.basename(self._path(ref_id))} has {len(ref_time)} frames "
                    f"({span(ref_time)}). All coordinates of one simulation "
                    f"must share the same time column.")

    def __getitem__(self, coord_id: int) -> np.ndarray:
        """Return the (n, 2) array of (time, lambda) for a coordinate id."""
        return self.data[operator.index(coord_id)]

    def __len__(self) -> int:
        """Returns the number of loaded coordinate files."""
        return len(self.data)

    def __contains__(self, coord_id: int) -> bool:
        """Check if a coordinate ID exists in the loaded data."""
        return coord_id in self.data


#: Single-site groups: lambda below this is protonated (Aho et al. 2022, eq 18).
PROT_BELOW = 0.2
#: Single-site groups: lambda above this is deprotonated; for a multistate
#: group, a state is "on" when its lambda is above this (eq 19).
DEPROT_ABOVE = 0.8


def calculate_fractions(array_xvg: np.ndarray) -> Tuple[float, float]:
    """
    Protonated and deprotonated fractions of a single-site lambda coordinate
    (Aho et al., JCTC 2022, eq 18).

    A frame is protonated if lambda < 0.2 and deprotonated if lambda > 0.8;
    frames in between are not counted.

    Args:
        array_xvg: (n, 2) array of (time, lambda).

    Returns:
        (protonated, deprotonated) fractions of the assigned frames; both NaN
        when no frame is assigned (the fraction is then undefined).
    """
    prot = array_xvg[:, 1] < PROT_BELOW
    deprot = array_xvg[:, 1] > DEPROT_ABOVE
    total = prot.sum() + deprot.sum()
    if total == 0:
        return float("nan"), float("nan")
    return prot.sum() / total, deprot.sum() / total


def calculate_histidine_fractions(array_xvgs: List[np.ndarray]) -> float:
    """
    Protonated fraction of a multistate histidine, N1 / (N1 + N2 + ... + Nk),
    where Nk counts the frames with lambda_k > 0.8 (complement of Aho et al.,
    JCTC 2022, eq 19).

    Args:
        array_xvgs: (time, lambda) arrays of states 1..k, in state order.
            State 1 is the doubly protonated form (HSP/HIP); states 2..k are
            the neutral tautomers, whose identity (HSD or HSE) depends on the
            force field.

    Returns:
        The protonated fraction, or NaN when no state is ever "on".
    """
    npr = np.sum(array_xvgs[0][:, 1] > DEPROT_ABOVE)
    nde = sum(np.sum(a[:, 1] > DEPROT_ABOVE) for a in array_xvgs[1:])
    if npr + nde == 0:
        return float("nan")
    return npr / (nde + npr)


def _site_coords(site) -> Tuple[int, ...]:
    """Coordinate ids of states 1..k of a Site (or of a sequence of ids)."""
    return tuple(getattr(site, "coords", site))


def site_frame_counts(site, xvg_data) -> Tuple[np.ndarray, np.ndarray]:
    """
    Per-frame (protonated, deprotonated) counts of a site in one replica.

    Single-site groups: lambda < 0.2 / lambda > 0.8 (eq 18). Multistate
    groups: state 1 "on" / number of states 2..k "on" (eq 19). Fractions and
    time series both derive from these counts, so the last point of a time
    series always equals the fraction.

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData, or any mapping coord id -> (n, 2) array.
    """
    coords = _site_coords(site)
    if len(coords) == 1:
        lam = xvg_data[coords[0]][:, 1]
        return (lam < PROT_BELOW).astype(np.int64), (lam > DEPROT_ABOVE).astype(np.int64)
    prot = (xvg_data[coords[0]][:, 1] > DEPROT_ABOVE).astype(np.int64)
    deprot = sum((xvg_data[c][:, 1] > DEPROT_ABOVE).astype(np.int64) for c in coords[1:])
    return prot, deprot


def site_fraction(site, xvg_data) -> float:
    """Protonated fraction of a site in one replica (NaN if no frame is assigned)."""
    coords = _site_coords(site)
    if len(coords) == 1:
        return calculate_fractions(xvg_data[coords[0]])[0]
    return calculate_histidine_fractions([xvg_data[c] for c in coords])


def site_timeseries(site, xvg_data) -> Tuple[np.ndarray, np.ndarray]:
    """
    Running protonated fraction of a site in one replica.

    Returns:
        (time in ps, fraction of the assigned frames up to each frame); the
        fraction is NaN until the first assigned frame.
    """
    coords = _site_coords(site)
    prot, deprot = site_frame_counts(coords, xvg_data)
    p, d = np.cumsum(prot), np.cumsum(deprot)
    total = p + d
    frac = np.divide(p, total, out=np.full(total.shape, np.nan), where=total > 0)
    return xvg_data[coords[0]][:, 0], frac


def mean_se(values) -> Tuple[float, float, int]:
    """
    Mean and standard error over replicas, skipping undefined (NaN) values.

    Returns:
        (mean, std(ddof=1) / sqrt(n), n). The SE is NaN when n < 2, and the
        mean when n == 0.
    """
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    n = int(v.size)
    if n == 0:
        return float("nan"), float("nan"), 0
    se = np.std(v, ddof=1) / np.sqrt(n) if n >= 2 else float("nan")
    return np.mean(v), se, n


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction of the incomplete beta function (modified Lentz)."""
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        for aa in (m * (b - m) * x / ((qam + m2) * (a + m2)),
                   -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))):
            d = 1.0 + aa * d
            d = 1.0 / (d if abs(d) > tiny else tiny)
            c = 1.0 + aa / c
            c = c if abs(c) > tiny else tiny
            h *= d * c
        if abs(d * c - 1.0) < 1e-15:
            break
    return h


def _betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                     + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def t_cdf(t: float, df: float) -> float:
    """Cumulative distribution function of Student's t with df degrees of freedom."""
    tail = 0.5 * _betainc(df / 2.0, 0.5, df / (df + t * t))
    return 1.0 - tail if t > 0 else tail


def t_quantile(q: float, df: float) -> float:
    """
    Quantile of Student's t with df >= 1 degrees of freedom, e.g.
    t_quantile(0.975, 2) = 4.303 for a 95 % interval from three replicas.
    """
    if not 0.0 < q < 1.0 or not df >= 1:
        raise ValueError(f"t_quantile needs 0 < q < 1 and df >= 1 (q={q}, df={df}).")
    if q < 0.5:
        return -t_quantile(1.0 - q, df)
    lo, hi = 0.0, 2.0
    while t_cdf(hi, df) < q:
        lo, hi = hi, 2.0 * hi
    while hi - lo > 1e-12 * hi:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if t_cdf(mid, df) < q else (lo, mid)
    return 0.5 * (lo + hi)


#: Release that removes the deprecated functions of 0.1 below.
REMOVED_IN = "0.3"
_deprecated_depth = 0          # calls of deprecated functions in progress


def _deprecated(replacement: str):
    """
    Mark a function of constant-ph-utils 0.1 as deprecated: every call warns
    (FutureWarning, shown by default) and names its replacement. A deprecated
    function called by another one does not warn again.
    """
    def decorate(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            global _deprecated_depth
            if _deprecated_depth == 0:
                warnings.warn(f"{fn.__name__} is deprecated since constant-ph-utils 0.2 and "
                              f"will be removed in {REMOVED_IN}; use {replacement} instead.",
                              FutureWarning, stacklevel=2)
            _deprecated_depth += 1
            try:
                return fn(*args, **kwargs)
            finally:
                _deprecated_depth -= 1
        wrapper.__doc__ = (f"Deprecated since 0.2, removed in {REMOVED_IN}: use {replacement}.\n"
                           + (fn.__doc__ or ""))
        return wrapper
    return decorate


def _lookup(coord_id: int, xvg_data: XVGData, chain_mapping) -> Optional[np.ndarray]:
    """The coordinate's data in this XVGData, else its chain-mapped equivalent, else None."""
    try:
        return xvg_data[coord_id]
    except KeyError:
        try:
            return xvg_data[chain_mapping[coord_id]]
        except KeyError:
            return None


@_deprecated("site_fraction(site, replica) for each replica, or group_fractions(group, replicas)")
def get_replica_fractions(coord_id: int, xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[List[float], List[float]]:
    """
    Per-replica protonated/deprotonated fractions of a single-site coordinate:
    one value per XVGData holding it (or its chain-mapped equivalent); NaN
    for a replica without any assigned frame.
    """
    prot_fractions, deprot_fractions = [], []
    for xvg_data in xvg_data_list:
        array_xvg = _lookup(coord_id, xvg_data, chain_mapping)
        if array_xvg is None or array_xvg.size == 0:
            continue
        prot_frac, deprot_frac = calculate_fractions(array_xvg)
        prot_fractions.append(prot_frac)
        deprot_fractions.append(deprot_frac)
    return prot_fractions, deprot_fractions


@_deprecated("group_stats(group, replicas)")
def get_statistics(coord_id: int, xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float, float, float]:
    """
    Mean and standard error over replicas of a single-site coordinate's
    protonated and deprotonated fractions (undefined replicas are skipped).

    Returns:
        (prot_avg, deprot_avg, prot_se, deprot_se)
    """
    prot_fractions, deprot_fractions = get_replica_fractions(
        coord_id, xvg_data_list, chain_mapping)
    prot_avg, prot_se, _ = mean_se(prot_fractions)
    deprot_avg, deprot_se, _ = mean_se(deprot_fractions)
    return prot_avg, deprot_avg, prot_se, deprot_se


@_deprecated("site_timeseries(site, replica)")
def get_protonation_timeseries(coord_id: int, xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """
    Running protonated fraction of a single-site coordinate in one replica.
    Empty when neither the coordinate nor a chain-mapped equivalent is present
    (residue present in one chain only).
    """
    array_xvg = _lookup(coord_id, xvg_data, chain_mapping)
    if array_xvg is None:
        return np.array([])
    return site_timeseries((coord_id,), {coord_id: array_xvg})[1]


def _histidine_arrays(coord_ids: List[int], xvg_data: XVGData, chain_mapping) -> Dict[int, np.ndarray]:
    """
    The histidine's state arrays keyed by the requested coordinate ids, taken
    from this XVGData or, for another chain, through the chain mapping.
    """
    try:
        return {cid: xvg_data[cid] for cid in coord_ids}
    except KeyError:
        return {cid: xvg_data[chain_mapping[cid]] for cid in coord_ids}


@_deprecated("site_fraction(site, replica) for each replica, or group_fractions(group, replicas)")
def get_histidine_replica_fractions(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> List[float]:
    """Per-replica protonated fraction of a multistate histidine (NaN if undefined)."""
    return [site_fraction(coord_ids, _histidine_arrays(coord_ids, xvg_data, chain_mapping))
            for xvg_data in xvg_data_list]


@_deprecated("group_stats(group, replicas)")
def get_histidine_statistics(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float]:
    """Mean and standard error over replicas of a histidine's protonated fraction."""
    prot_avg, prot_se, _ = mean_se(
        get_histidine_replica_fractions(coord_ids, xvg_data_list, chain_mapping))
    return prot_avg, prot_se


@_deprecated("site_timeseries(site, replica)")
def get_histidine_protonation_timeseries(coord_ids: List[int], xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """Running protonated fraction of a multistate histidine in one replica."""
    return site_timeseries(coord_ids, _histidine_arrays(coord_ids, xvg_data, chain_mapping))[1]


#: Multistate (three-coordinate) histidine group names written by phbuilder:
#: CHARMM36 (HSPT) and Amber ff14SB (HIPT).
HISTIDINE_GROUPS = ("HSPT", "HIPT")
#: Charge-buffer group name (phbuilder >= 1.5 lists it as the last row).
BUFFER_GROUP = "BUF"


def read_lambda_reference(path: str) -> pd.DataFrame:
    """
    Read ``lambdareference.dat`` (written by phbuilder), once, into a table.

    One row per lambda coordinate. Row i (1-based) is coordinate i, i.e. the
    file ``cphmd-coord-i.xvg``. Returned columns:

    - resname, resid (int), chain (str), coordinateFile;
    - state: the 2nd column (headed 'coord#' or 'state#' depending on the
      phbuilder version), i.e. the state number 1..k of a multistate residue;
    - coord: the coordinate id (row number, 1-based).

    Old phbuilder versions write nothing for an empty chain identifier, which
    shifts the coordinate file into the 'chain' column; such rows are repaired
    (chain = ''). phbuilder >= 1.5 writes '_' instead, read as '' too. Trailing charge-buffer rows (resname BUF, phbuilder >= 1.5)
    are not titratable sites and are dropped with a note.

    Raises:
        ValueError: on missing columns, non-integer state or resid values, or a
            coordinateFile whose number does not match its row.
    """
    ref = pd.read_csv(path, sep=r"\s+", dtype=str, keep_default_na=False)
    if (len(ref.columns) < 5 or
            not {"resname", "resid", "chain", "coordinateFile"} <= set(ref.columns)):
        raise ValueError(
            f"{path}: expected the columns 'resname coord#|state# resid chain "
            f"coordinateFile', found {list(ref.columns)}.")
    ref = ref.rename(columns={ref.columns[1]: "state"})

    # Rows written with an empty chain: the file name landed in 'chain'.
    shifted = ref["chain"].str.endswith(".xvg") & (ref["coordinateFile"] == "")
    ref.loc[shifted, "coordinateFile"] = ref.loc[shifted, "chain"]
    ref.loc[shifted, "chain"] = ""
    # phbuilder >= 1.5 writes '_' for an empty chain identifier
    ref.loc[ref["chain"] == "_", "chain"] = ""

    ref["coord"] = np.arange(1, len(ref) + 1)
    file_num = pd.to_numeric(
        ref["coordinateFile"].str.extract(r"-(\d+)\.xvg$")[0], errors="coerce")
    bad = file_num.ne(ref["coord"])
    if bad.any():
        rows = ", ".join(f"row {c}: {f!r}" for c, f in
                         zip(ref.loc[bad, "coord"][:5], ref.loc[bad, "coordinateFile"][:5]))
        raise ValueError(
            f"{path}: the coordinate file of row i must be '...-i.xvg' ({rows}).")

    # Charge-buffer coordinates (phbuilder >= 1.5) are not titratable sites.
    is_buf = ref["resname"] == BUFFER_GROUP
    if is_buf.any():
        n_sites = len(ref) - int(is_buf.sum())
        if is_buf.iloc[:n_sites].any():
            raise ValueError(
                f"{path}: charge-buffer (BUF) rows must come after every "
                f"titratable residue.")
        print(f"Note: ignoring charge-buffer coordinate(s) "
              f"{', '.join(map(str, ref.loc[is_buf, 'coord']))} (BUF) "
              f"listed in {path}.", flush=True)
        ref = ref.loc[~is_buf].reset_index(drop=True)

    for col in ("state", "resid"):
        not_int = ~ref[col].str.fullmatch(r"-?\d+")
        if not_int.any():
            examples = ", ".join(f"row {c}: {v!r}" for c, v in
                                 zip(ref.loc[not_int, "coord"][:5], ref.loc[not_int, col][:5]))
            raise ValueError(
                f"{path}: column '{col}' must hold integers ({examples}). "
                f"Residue numbers with insertion codes are not supported.")
        ref[col] = ref[col].astype(np.int64)
    return ref


@dataclass(frozen=True)
class Site:
    """
    One titratable site: a residue and its lambda coordinate(s).

    Attributes:
        index: 0-based position of the site in the table.
        chain, resid, resname: identity of the residue.
        coords: coordinate ids of states 1..k, in state order. Single-site
            groups have one coordinate (lambda = 0 protonated, 1 deprotonated);
            a multistate histidine has three, one per state, and state 1 is
            the doubly protonated form.
    """
    index: int
    chain: str
    resid: int
    resname: str
    coords: Tuple[int, ...]

    @property
    def multistate(self) -> bool:
        return len(self.coords) > 1


def build_sites(ref: pd.DataFrame) -> List[Site]:
    """
    Group the rows of a lambda-reference table into titratable sites.

    A site starts at every row with state 1; the following rows with states
    2..k of the same residue (same chain, resid and resname) are its other
    multistate coordinates.

    Raises:
        ValueError: if states are not consecutive 1..k rows of one residue, if a
            multistate group is not a histidine (HSPT/HIPT), or if the same
            residue appears twice (e.g. several chains written with an empty
            chain identifier).
    """
    groups = []          # [(chain, resid, resname), [coords]]
    for row in ref.itertuples(index=False):
        key = (row.chain, int(row.resid), row.resname)
        if row.state == 1:
            groups.append((key, [int(row.coord)]))
        elif groups and groups[-1][0] == key and row.state == len(groups[-1][1]) + 1:
            groups[-1][1].append(int(row.coord))
        else:
            raise ValueError(
                f"lambdareference.dat row {row.coord}: {row.resname} {row.resid} "
                f"(chain {row.chain!r}) has state {row.state}, which does not "
                f"continue the preceding residue. The states of a multistate "
                f"residue must be consecutive rows numbered 1..k.")

    sites, seen = [], {}
    for index, ((chain, resid, resname), coords) in enumerate(groups):
        if len(coords) > 1 and resname not in HISTIDINE_GROUPS:
            raise ValueError(
                f"{resname} {resid} (chain {chain!r}) has {len(coords)} states; "
                f"only histidine ({'/'.join(HISTIDINE_GROUPS)}) multistate groups "
                f"are supported.")
        if (chain, resid, resname) in seen:
            raise ValueError(
                f"{resname} {resid} (chain {chain!r}) appears twice in the "
                f"lambda-reference table (coordinates {seen[(chain, resid, resname)]} "
                f"and {coords[0]}). If the system has several chains, the table "
                f"needs distinct chain identifiers.")
        seen[(chain, resid, resname)] = coords[0]
        sites.append(Site(index, chain, resid, resname, tuple(coords)))
    return sites


def lambda_ids(sites: List[Site]) -> Dict[int, int]:
    """Map each coordinate id to its 1-based site ('lambda') number."""
    return {coord: site.index + 1 for site in sites for coord in site.coords}


@dataclass(frozen=True)
class ResidueGroup:
    """
    One residue as reported in the results: the equivalent sites of the chains
    pooled together (with --chains), or a single site.

    Attributes:
        resname: group name (e.g. 'GLUT', 'HSPT').
        resid: residue number in the numbering of the reference chain (the
            first chain listed in --chains), or the site's own number.
        sites: the equivalent sites, one per chain that holds the residue, in
            the order of --chains.
    """
    resname: str
    resid: int
    sites: Tuple[Site, ...]

    @property
    def chains(self) -> Tuple[str, ...]:
        return tuple(site.chain for site in self.sites)

    @property
    def multistate(self) -> bool:
        return self.sites[0].multistate


def chain_offsets(sites: List[Site], chains: Sequence[str]) -> Dict[str, int]:
    """
    Residue-number offset of each chain relative to the first one.

    The offset of a chain is the shift d that pairs the most of its residues
    (resname, resid) with residues (resname, resid - d) of the first chain:
    0 for chains numbered alike, 1000 for a copy numbered 1010, 1020, ...

    Raises:
        ValueError: if fewer than half of the residues of the smaller chain
            pair up (the chains are not copies of one protein), or if several
            offsets pair equally many residues and 0 is not one of them.
    """
    by_chain = {ch: [s for s in sites if s.chain == ch] for ch in chains}
    ref = chains[0]
    ref_resids = {}
    for site in by_chain[ref]:
        ref_resids.setdefault(site.resname, []).append(site.resid)

    offsets = {ref: 0}
    for ch in chains[1:]:
        pairs = Counter(site.resid - r for site in by_chain[ch]
                        for r in ref_resids.get(site.resname, ()))
        best = max(pairs.values(), default=0)
        tied = sorted(d for d, n in pairs.items() if n == best)
        smaller = min(len(by_chain[ref]), len(by_chain[ch]))
        if best == 0 or best < 0.5 * smaller:
            raise ValueError(
                f"--chains: chains {ref} and {ch} do not look like copies of one "
                f"protein: at best {best} of the {smaller} titratable residues of "
                f"the smaller chain pair up (same name, residue numbers shifted "
                f"by a constant).")
        if len(tied) > 1 and 0 not in tied:
            raise ValueError(
                f"--chains: cannot tell which residues of chain {ch} pair with "
                f"those of chain {ref}: shifting the residue numbers by any of "
                f"{tied} pairs {best} residues.")
        offsets[ch] = 0 if 0 in tied else tied[0]
    return offsets


def build_groups(sites: List[Site], chains: Optional[Sequence[str]] = None) -> List[ResidueGroup]:
    """
    The residues reported in the results, in the order of the table.

    Without ``chains``, every site is its own group. With ``chains`` (at least
    two chains of the table), the sites of those chains are paired by residue
    identity: the same group name and the same residue number once each
    chain's numbering offset (chain_offsets) is removed. A residue missing from
    some of the chains is grouped over the chains that have it, with a warning.
    Sites of chains not listed stay groups of their own.

    Raises:
        ValueError: for fewer than two chains, a chain listed twice or not in
            the table, or chains that cannot be paired (see chain_offsets).
    """
    if chains is None:
        return [ResidueGroup(s.resname, s.resid, (s,)) for s in sites]

    chains = [str(c) for c in chains]
    present = list(dict.fromkeys(s.chain for s in sites))
    if len(chains) < 2:
        raise ValueError(
            f"--chains needs at least two chains to pool (got: "
            f"{' '.join(chains) or 'none'}). To analyse every chain on its own, "
            f"leave --chains out.")
    repeated = sorted({c for c in chains if chains.count(c) > 1})
    if repeated:
        raise ValueError(f"--chains lists chain {', '.join(repeated)} more than once.")
    unknown = [c for c in chains if c not in present]
    if unknown:
        raise ValueError(
            f"--chains: chain {', '.join(unknown)} is not in lambdareference.dat "
            f"(its chains are {', '.join(repr(c) for c in present)}).")

    offsets = chain_offsets(sites, chains)
    rank = {c: i for i, c in enumerate(chains)}
    members, order = {}, []          # pooled groups by key; keys and lone sites in table order
    for site in sites:
        if site.chain in rank:
            key = (site.resname, site.resid - offsets[site.chain])
            if key not in members:
                members[key] = []
                order.append(key)
            members[key].append(site)
        else:
            order.append(site)

    groups = []
    for item in order:
        if isinstance(item, Site):
            groups.append(ResidueGroup(item.resname, item.resid, (item,)))
        else:
            group_sites = tuple(sorted(members[item], key=lambda s: rank[s.chain]))
            groups.append(ResidueGroup(item[0], item[1], group_sites))

    partial = [g for g in groups if set(g.chains) < set(chains)]
    if partial:
        shown = ", ".join(f"{g.resname} {g.resid} (chain {'+'.join(g.chains)})"
                          for g in partial[:10])
        more = f" and {len(partial) - 10} more" if len(partial) > 10 else ""
        print(f"Warning: {len(partial)} residue(s) are not in every chain of "
              f"--chains {' '.join(chains)}: {shown}{more}. Each is averaged over "
              f"the chains that have it, on fewer samples than the other residues.",
              flush=True)
    unlisted = [c for c in present if c not in rank]
    if unlisted:
        print(f"Note: chain {', '.join(unlisted)} is not in --chains; its residues "
              f"are analysed on their own.", flush=True)
    return groups


def group_fractions(group: ResidueGroup, replicas: Sequence[XVGData]) -> np.ndarray:
    """
    Protonated fraction of a group in each replica and chain: a (replicas,
    chains) array, chains in group order, NaN where undefined.
    """
    return np.array([[site_fraction(site, rep) for site in group.sites] for rep in replicas],
                    dtype=float).reshape(len(replicas), len(group.sites))


#: Smallest difference between chains (in protonated fraction) that is
#: reported as a chain asymmetry, on top of the paired t test.
CHAIN_DIFF_MIN = 0.1


@dataclass(frozen=True, eq=False)
class GroupStats:
    """
    Protonated fraction of a residue group over replicas.

    Replicas are the independent samples: the chains of a replica are averaged
    first (they share one trajectory, so they are not independent), and the
    replicas are weighted equally. With one chain this is the plain mean and
    standard error over replicas.

    Attributes:
        values: (replicas, chains) fractions, NaN where undefined.
        replica_values: each replica's fraction, the mean of its defined chains.
        mean, se, n: mean and standard error over the n replicas with a defined
            value; se is NaN when n < 2. The degrees of freedom are n - 1.
        chain_mean, chain_se, chain_n: the same for each chain on its own.
        chain_diff: for each chain, the mean over replicas of its fraction minus
            the mean of the other chains (NaN with a single chain).
        chain_flag: for each chain, whether chain_diff is both significant (paired
            t test over replicas, 95 %) and larger than the practical threshold.
    """
    values: np.ndarray
    replica_values: np.ndarray
    mean: float
    se: float
    n: int
    chain_mean: Tuple[float, ...]
    chain_se: Tuple[float, ...]
    chain_n: Tuple[int, ...]
    chain_diff: Tuple[float, ...]
    chain_flag: Tuple[bool, ...]

    @property
    def df(self) -> int:
        """Degrees of freedom of the standard error (n - 1)."""
        return max(self.n - 1, 0)

    @property
    def ci95(self) -> Tuple[float, float]:
        """95 % confidence interval of the mean, mean +- t(0.975, n - 1) * se."""
        if self.n < 2 or not np.isfinite(self.se):
            return float("nan"), float("nan")
        half = t_quantile(0.975, self.n - 1) * self.se
        return self.mean - half, self.mean + half

    @property
    def asymmetric(self) -> bool:
        return any(self.chain_flag)


def fraction_stats(values, min_difference: float = CHAIN_DIFF_MIN) -> GroupStats:
    """
    Statistics of one residue from its fractions per replica and chain.

    Args:
        values: (replicas, chains) array of protonated fractions (NaN where
            undefined); a 1-D array is one chain.
        min_difference: practical threshold of the chain-difference flag.

    Returns:
        GroupStats. The chain-difference test pairs the chains within each
        replica: d_r = x_rc - (mean of the other chains in replica r), and a
        chain is flagged when |mean d| > t(0.975, m - 1) * SE(d) over the m
        replicas where d is defined, and |mean d| > min_difference.
    """
    v = np.asarray(values, dtype=float)
    v = v.reshape(len(v), -1)
    n_chains = v.shape[1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # replicas with no defined chain
        replica_values = np.nanmean(v, axis=1)
    mean, se, n = mean_se(replica_values)

    per_chain = [mean_se(v[:, c]) for c in range(n_chains)]
    diffs, flags = [], []
    for c in range(n_chains):
        if n_chains < 2:
            diffs.append(float("nan"))
            flags.append(False)
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            others = np.nanmean(np.delete(v, c, axis=1), axis=1)
        d = v[:, c] - others
        d = d[np.isfinite(d)]
        if d.size == 0:
            diffs.append(float("nan"))
            flags.append(False)
            continue
        mean_d = float(np.mean(d))
        flag = False
        if d.size >= 2:
            se_d = float(np.std(d, ddof=1) / np.sqrt(d.size))
            flag = (abs(mean_d) > min_difference
                    and abs(mean_d) > t_quantile(0.975, d.size - 1) * se_d)
        diffs.append(mean_d)
        flags.append(bool(flag))

    return GroupStats(values=v, replica_values=replica_values, mean=mean, se=se, n=n,
                      chain_mean=tuple(m for m, _, _ in per_chain),
                      chain_se=tuple(s for _, s, _ in per_chain),
                      chain_n=tuple(k for _, _, k in per_chain),
                      chain_diff=tuple(diffs), chain_flag=tuple(flags))


def group_stats(group: ResidueGroup, replicas: Sequence[XVGData],
                min_difference: float = CHAIN_DIFF_MIN) -> GroupStats:
    """Statistics of a residue group over replicas (see fraction_stats)."""
    return fraction_stats(group_fractions(group, replicas), min_difference)


def group_convergence(group: ResidueGroup, replicas: Sequence[XVGData]):
    """
    Running protonated fraction of a group over replicas, against the time
    elapsed since the start of each replica, up to the end of the shortest.

    Each replica's running fraction is averaged over its chains; the replicas
    are then sampled at the elapsed times of the shortest replica (the last
    frame at or before each time) and combined as in fraction_stats: mean and
    standard error over the replicas defined at each time, weighted equally.

    Returns:
        (elapsed time in ps, mean, se, n), with n the number of replicas defined
        at each time (se is NaN where n < 2).
    """
    per_replica = []
    for rep in replicas:
        series = [site_timeseries(site, rep) for site in group.sites]
        time = series[0][0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # before any assigned frame
            frac = np.nanmean(np.vstack([f for _, f in series]), axis=0)
        per_replica.append((time - time[0], frac))

    grid = min((t for t, _ in per_replica), key=lambda t: t[-1] if len(t) else 0.0)
    stack = np.vstack([frac[np.searchsorted(t, grid + 1e-6, side="right") - 1]
                       for t, frac in per_replica])
    n = np.sum(np.isfinite(stack), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # times with < 2 replicas
        mean = np.nanmean(stack, axis=0)
        sd = np.nanstd(stack, axis=0, ddof=1)
    se = np.where(n >= 2, sd / np.sqrt(np.maximum(n, 1)), np.nan)
    return grid, mean, se, n


def replica_labels(paths: Sequence[str]) -> List[str]:
    """
    Short, distinct names of replica folders, used in output file names and
    CSV columns.

    A trailing 'analysis' folder (the layout <replica>/analysis/) and trailing
    folders shared by every replica name nothing and are skipped; then the
    shortest tail of the path that tells the replicas apart is used, joined by
    '-': MD1/analysis -> MD1; pH7/MD1, pH7/MD2 -> MD1, MD2; pH7/MD1/analysis,
    pH8/MD1/analysis -> pH7, pH8; pH7/MD1, pH8/MD1, pH8/MD2 -> pH7-MD1, ...

    Raises:
        ValueError: if the same folder is given twice.
    """
    resolved = [Path(p).resolve() for p in paths]
    seen = {}
    for path, given in zip(resolved, paths):
        if path in seen:
            raise ValueError(f"--paths-md lists the same replica twice: "
                             f"{seen[path]} and {given}.")
        seen[path] = given
    parts = [list(p.parts[1:]) or [p.anchor] for p in resolved]     # without the root
    for comp in parts:
        if len(comp) > 1 and comp[-1] == "analysis":
            comp.pop()
    while (len(parts) > 1 and all(len(c) > 1 for c in parts)
           and len({c[-1] for c in parts}) == 1):
        for comp in parts:
            comp.pop()
    k = 1
    while (k < max(len(c) for c in parts)
           and len({tuple(c[-k:]) for c in parts}) < len(parts)):
        k += 1
    return _unique_labels(["-".join(c[-k:]) for c in parts])


def _unique_labels(labels: Sequence[str]) -> List[str]:
    """Replica labels made unique ('pH7', 'pH7#2', ...)."""
    seen, out = {}, []
    for label in labels:
        seen[label] = seen.get(label, 0) + 1
        out.append(label if seen[label] == 1 else f"{label}#{seen[label]}")
    return out


def fraction_tables(groups: Sequence[ResidueGroup], stats: Dict[ResidueGroup, GroupStats],
                    labels: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    The protonation fractions as tables.

    Returns:
        wide: one row per residue group: chain (the chains of the group, e.g.
            'A+B'), resname, resid, prot_avg, prot_se, n, df, ci95_low,
            ci95_high, one column per replica label (that replica's fraction,
            averaged over its chains) and, when chains are pooled, for every
            pooled chain X: X_avg, X_se (over replicas) and X_diff (X minus the
            other chains), plus chains_differ (the flagged chains).
        long: one row per residue group, replica and chain: chain, resname,
            resid, replica, sample_chain, prot_fraction.
    """
    labels = _unique_labels(labels)
    pooled_chains = list(dict.fromkeys(ch for g in groups if len(g.sites) > 1 for ch in g.chains))
    wide, long = [], []
    for g in groups:
        s = stats[g]
        low, high = s.ci95
        row = {"chain": "+".join(g.chains), "resname": g.resname, "resid": g.resid,
               "prot_avg": s.mean, "prot_se": s.se, "n": s.n,
               "df": s.df if s.n > 0 else pd.NA, "ci95_low": low, "ci95_high": high}
        row.update(zip(labels, s.replica_values))
        if pooled_chains:
            by_chain = {ch: k for k, ch in enumerate(g.chains)}
            for ch in pooled_chains:
                k = by_chain.get(ch)
                row[f"{ch}_avg"] = s.chain_mean[k] if k is not None else np.nan
                row[f"{ch}_se"] = s.chain_se[k] if k is not None else np.nan
                row[f"{ch}_diff"] = s.chain_diff[k] if k is not None else np.nan
            row["chains_differ"] = "+".join(ch for ch, f in zip(g.chains, s.chain_flag) if f)
        wide.append(row)
        for r, label in enumerate(labels):
            for k, ch in enumerate(g.chains):
                long.append({"chain": "+".join(g.chains), "resname": g.resname,
                             "resid": g.resid, "replica": label, "sample_chain": ch,
                             "prot_fraction": s.values[r, k]})
    wide = pd.DataFrame(wide)
    if len(wide):
        wide["df"] = wide["df"].astype("Int64")
    return wide, pd.DataFrame(long)


@_deprecated("the coords of the site from build_sites(table)")
def resid2coordid(resid: int, lambda_ref: pd.DataFrame) -> int:
    """
    Converts a residue ID to a coordinate ID using the lambda reference DataFrame.
    """

    # Extract the row where 'resid' is 75
    row = lambda_ref[lambda_ref['resid'] == resid]

    # Get the 'coordinateFile' value from the row
    coordinate_file = row['coordinateFile'].values[0]

    # Split the filename to extract the desired part
    file_parts = coordinate_file.split('-')
    coordinate_id = file_parts[-1].split('.xvg')[0]

    return int(coordinate_id)

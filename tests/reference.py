"""
Independent reference implementation ("oracle") of the protonation analysis.

Deliberately simple and sharing no code with constant-ph-utils, so that the
tool can be audited against it. Where each rule comes from:

Published (Aho et al., JCTC 2022, 18, 6148, eqs 18-19; Buslaev et al., JCTC
2022, 18, 6134, eqs 2-3):
  * single site: a frame is protonated if lambda < 0.2 and deprotonated if
    lambda > 0.8 (strict); other frames are not counted;
  * multistate histidine: a frame counts for state k if lambda_k > 0.8; state 1
    is the doubly protonated form, so the protonated fraction is
    N_1 / (N_1 + N_2 + N_3), the complement of eq 19.
  The tool reports the protonated fraction, i.e. 1 - S_deprot.

From the official tutorial script analyze_titration.py (getAverageDict):
  * the fraction is computed per replica, then averaged without weights
    (rather than pooling the frames of all replicas).

Project conventions (not from a published source):
  * standard error over replicas = std(ddof=1) / sqrt(n);
  * a replica (or chain) with no assigned frame has no defined fraction and is
    skipped, with the number of values used reported as n (the tutorial
    script would propagate NaN instead);
  * multi-chain homomers (--chains), decided on 2026-12-02: the replica is the
    independent sample. Each replica's value is the mean of its chains, and
    mean and SE are taken over the replica values (n = replicas, n - 1
    degrees of freedom; ``replica_level``). 95 % intervals use Student's t;
  * a chain differs from the others when the paired differences over
    replicas (chain minus the mean of the other chains) have a mean beyond
    t(0.975, m - 1) * SE and beyond 0.1 in fraction (``chain_difference``);
  * convergence: cumulative series cut to the shortest replica;
  * --begin T: a replica's frames with t - t0 < T are dropped, t0 being the
    time of its first frame (``analyse(begin_ps=...)``).
"""

import math
import warnings
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np

PROT_BELOW = 0.2       # lambda < 0.2  -> protonated (single site)
DEPROT_ABOVE = 0.8     # lambda > 0.8  -> deprotonated (single site); state "on" (multistate)


# ---------------------------------------------------------------- reading ---

def read_xvg(path) -> np.ndarray:
    """(time, lambda) columns of a gmx cphmd XVG file, parsed in plain Python."""
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in "#@":
                continue
            t, lam = s.split()[:2]
            rows.append((float(t), float(lam)))
    return np.array(rows, dtype=float).reshape(-1, 2)


def read_table(path) -> List[dict]:
    """
    Rows of lambdareference.dat; row i (1-based) is coordinate i.

    Handles both headers ('coord#' / 'state#') and rows written with an empty
    chain identifier by old phbuilder. The charge-buffer rows of phbuilder
    >= 1.5 (resname BUF) are not titratable and are skipped; residue numbers
    with insertion codes are not supported. Each row keeps its file name.
    """
    out = []
    lines = [l for l in Path(path).read_text().splitlines() if l.strip()]
    for coord, line in enumerate(lines[1:], start=1):
        tok = line.split()
        if len(tok) == 4:                    # old phbuilder: empty chain identifier
            tok = tok[:3] + [""] + tok[3:]
        resname, state, resid, chain, file = tok[:5]
        if resname == "BUF":
            continue
        out.append(dict(resname=resname, state=int(state), resid=int(resid),
                        chain=chain, coord=coord, file=file))
    return out


def sites(table: List[dict]) -> List[dict]:
    """Group table rows into sites: a site starts at every state-1 row."""
    out = []
    for row in table:
        if row["state"] == 1:
            out.append(dict(resname=row["resname"], resid=row["resid"],
                            chain=row["chain"], coords=[row["coord"]]))
        else:
            out[-1]["coords"].append(row["coord"])
    return out


# ------------------------------------------------------------- per frame ---

def frame_counts(site: dict, lam: Dict[int, np.ndarray]):
    """
    Per-frame (protonated, deprotonated) counts for one site (eqs 18-19).
    For a histidine the deprotonated count is the number of states 2..k above
    0.8 (N_2 + N_3), so per-frame and whole-run definitions are the same.
    """
    coords = site["coords"]
    if len(coords) == 1:
        x = lam[coords[0]]
        return (x < PROT_BELOW).astype(int), (x > DEPROT_ABOVE).astype(int)
    prot = (lam[coords[0]] > DEPROT_ABOVE).astype(int)
    deprot = sum((lam[c] > DEPROT_ABOVE).astype(int) for c in coords[1:])
    return prot, deprot


def counts(site: dict, lam: Dict[int, np.ndarray]):
    """(N_protonated, N_deprotonated) over the whole run."""
    prot, deprot = frame_counts(site, lam)
    return int(prot.sum()), int(deprot.sum())


def fraction(n_prot: int, n_deprot: int) -> float:
    """Protonated fraction of the assigned frames (NaN if none is assigned)."""
    total = n_prot + n_deprot
    return n_prot / total if total else float("nan")


def cumulative(site: dict, lam: Dict[int, np.ndarray]) -> np.ndarray:
    """Running protonated fraction after each frame (NaN until one is assigned)."""
    prot, deprot = frame_counts(site, lam)
    p, d = np.cumsum(prot), np.cumsum(deprot)
    with np.errstate(invalid="ignore", divide="ignore"):
        return p / (p + d)


# ------------------------------------------------------------- statistics ---

def mean_se(values: Sequence[float]):
    """Mean and standard error over replicas: std(ddof=1) / sqrt(n)."""
    v = np.asarray(values, dtype=float)
    n = v.size
    if n == 0:
        return float("nan"), float("nan")
    mean = float(np.sum(v) / n)
    if n < 2:
        return mean, float("nan")
    var = float(np.sum((v - mean) ** 2) / (n - 1))
    return mean, math.sqrt(var) / math.sqrt(n)


def t975(dof: int) -> float:
    """
    Two-sided 95 % quantile of Student's t: exact closed forms for 1 and 2
    degrees of freedom, standard table values (4 decimals) otherwise.
    """
    if dof == 1:
        return math.tan(0.475 * math.pi)
    if dof == 2:
        return math.sqrt(2.0) * 0.95 / math.sqrt(1.0 - 0.95 ** 2)
    return {3: 3.1824, 4: 2.7764, 5: 2.5706, 10: 2.2281, 30: 2.0423}[dof]


def replica_level(values: Dict[str, Dict[str, float]]):
    """
    Multi-chain estimate: each replica's value is the mean of its defined
    chains; mean and SE over the replicas with a defined value.
    ``values[replica][chain]``. Returns (mean, se, n, replica_values).
    """
    rep_values = []
    for by_chain in values.values():
        v = [x for x in by_chain.values() if not math.isnan(x)]
        rep_values.append(sum(v) / len(v) if v else float("nan"))
    defined = [x for x in rep_values if not math.isnan(x)]
    mean, se = mean_se(defined)
    return mean, se, len(defined), rep_values


def chain_difference(values: Dict[str, Dict[str, float]], chain: str, threshold: float = 0.1):
    """
    Paired difference of one chain against the mean of the other chains, over
    the replicas where both are defined. Returns (mean difference, flagged).
    """
    d = []
    for by_chain in values.values():
        own = by_chain[chain]
        others = [x for ch, x in by_chain.items() if ch != chain and not math.isnan(x)]
        if not math.isnan(own) and others:
            d.append(own - sum(others) / len(others))
    if not d:
        return float("nan"), False
    mean_d, se_d = mean_se(d)
    flagged = len(d) >= 2 and abs(mean_d) > threshold and abs(mean_d) > t975(len(d) - 1) * se_d
    return mean_d, flagged


def convergence(series: Sequence[np.ndarray]):
    """
    Mean and SE over replicas of cumulative series cut to the shortest one,
    frame by frame, skipping replicas still undefined (NaN) at that frame.
    Returns (mean, se, n) where n is the number of replicas used per frame.
    """
    m = min(len(s) for s in series)
    arr = np.vstack([np.asarray(s, dtype=float)[:m] for s in series])
    n = (~np.isnan(arr)).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)     # all-NaN columns
        mean = np.nanmean(arr, axis=0)
        sd = np.nanstd(arr, axis=0, ddof=1)
    se = np.where(n >= 2, sd / np.sqrt(np.maximum(n, 1)), np.nan)
    return np.where(n >= 1, mean, np.nan), se, n


# --------------------------------------------------------------- analysis ---

def analyse_arrays(table: List[dict], lam_by_rep: Dict[str, Dict[int, np.ndarray]]) -> Dict[tuple, dict]:
    """
    Reference analysis of one system from in-memory lambda arrays.

    Returns {(chain, resname, resid): {"replicas": {label: fraction},
    "cumulative": {label: array}, "mean", "se", "n", "coords"}}.
    """
    out = {}
    for site in sites(table):
        key = (site["chain"], site["resname"], site["resid"])
        reps = {label: fraction(*counts(site, lam)) for label, lam in lam_by_rep.items()}
        cum = {label: cumulative(site, lam) for label, lam in lam_by_rep.items()}
        defined = [v for v in reps.values() if not math.isnan(v)]
        mean, se = mean_se(defined)
        out[key] = dict(replicas=reps, cumulative=cum, mean=mean, se=se,
                        n=len(defined), coords=list(site["coords"]))
    return out


def analyse(table_path, replica_dirs: Dict[str, Path], begin_ps: float = 0.0) -> Dict[tuple, dict]:
    """
    Reference analysis of a system on disk (see ``analyse_arrays``). With
    ``begin_ps``, each replica keeps only its frames at least ``begin_ps``
    after its first frame.
    """
    table = read_table(table_path)
    lam_by_rep = {}
    for label, d in replica_dirs.items():
        arrays = {row["coord"]: read_xvg(Path(d) / row["file"]) for row in table}
        time = arrays[table[0]["coord"]][:, 0]
        keep = time - time[0] >= begin_ps - 1e-6
        lam_by_rep[label] = {coord: a[keep, 1] for coord, a in arrays.items()}
    return analyse_arrays(table, lam_by_rep)

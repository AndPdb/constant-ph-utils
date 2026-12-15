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

From the official tutorial script analyze_titration.py (getAverageDict) and
get_s.py in the Supporting Information of Buslaev et al. (JCTC 2022):
  * the fraction is computed per replica, then averaged without weights
    (rather than pooling the frames of all replicas).

Published uncertainty:
  * standard error over replicas = std(ddof=1) / sqrt(n), "the standard error
    of the mean for the different replicas" (Aho et al., JCTC 2022, Fig. 3;
    Aho, JCTC 2026, Fig. 2);
  * 95 % intervals with Student's t coverage factor t(0.975, n - 1)
    (Grossfield et al., LiveCoMS 2019, 1, 5067, sections 7.2 and 7.5).

Project conventions (not from a published source):
  * a replica (or chain) with no assigned frame has no defined fraction and is
    skipped, with the number of values used reported as n (the tutorial
    script would propagate NaN instead);
  * multi-chain homomers (--chains), decided on 2026-12-02: the replica is the
    independent sample. Each replica's value is the mean of its chains, and
    mean and SE are taken over the replica values (n = replicas, n - 1
    degrees of freedom; ``replica_level``), with the t intervals above;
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

def frame_counts(site: dict, lam: Dict[int, np.ndarray], below: float = PROT_BELOW,
                 above: float = DEPROT_ABOVE):
    """
    Per-frame (protonated, deprotonated) counts for one site (eqs 18-19).
    For a histidine the deprotonated count is the number of states 2..k above
    0.8 (N_2 + N_3), so per-frame and whole-run definitions are the same.
    ``below`` and ``above`` replace 0.2 and 0.8 (a histidine uses ``above``).
    """
    coords = site["coords"]
    if len(coords) == 1:
        x = lam[coords[0]]
        return (x < below).astype(int), (x > above).astype(int)
    prot = (lam[coords[0]] > above).astype(int)
    deprot = sum((lam[c] > above).astype(int) for c in coords[1:])
    return prot, deprot


def counts(site: dict, lam: Dict[int, np.ndarray], below: float = PROT_BELOW,
           above: float = DEPROT_ABOVE):
    """(N_protonated, N_deprotonated) over the whole run."""
    prot, deprot = frame_counts(site, lam, below, above)
    return int(prot.sum()), int(deprot.sum())


def log_odds_shift(mean: float, mean_strict: float) -> float:
    """log10 odds with the strict cutoffs minus with 0.2/0.8; NaN at 0, 1 or NaN."""
    if not (0 < mean < 1 and 0 < mean_strict < 1):
        return float("nan")
    return math.log10(mean_strict / (1 - mean_strict)) - math.log10(mean / (1 - mean))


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
    "cumulative": {label: array}, "mean", "se", "n", "coords",
    "replicas_01_09", "mean_01_09"}}, the last two with the cutoffs 0.1/0.9.
    """
    out = {}
    for site in sites(table):
        key = (site["chain"], site["resname"], site["resid"])
        reps = {label: fraction(*counts(site, lam)) for label, lam in lam_by_rep.items()}
        strict = {label: fraction(*counts(site, lam, 0.1, 0.9)) for label, lam in lam_by_rep.items()}
        cum = {label: cumulative(site, lam) for label, lam in lam_by_rep.items()}
        defined = [v for v in reps.values() if not math.isnan(v)]
        mean, se = mean_se(defined)
        strict_mean, _ = mean_se([v for v in strict.values() if not math.isnan(v)])
        out[key] = dict(replicas=reps, cumulative=cum, mean=mean, se=se,
                        n=len(defined), coords=list(site["coords"]),
                        replicas_01_09=strict, mean_01_09=strict_mean)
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


# --------------------------------------------------- sampling in one replica ---
# Written from the definitions, sharing nothing with constant_ph_utils.sampling:
# the autocovariance by direct sums (np.correlate, not FFT), the estimators and
# every count by plain loops.

def states(site: dict, lam: Dict[int, np.ndarray]) -> List[int]:
    """Per frame: 1 protonated, 0 deprotonated, -1 unassigned (eqs 18-19)."""
    prot, deprot = frame_counts(site, lam)
    return [1 if p == 1 and d == 0 else 0 if p == 0 and d == 1 else -1
            for p, d in zip(prot, deprot)]


def tautomers(site: dict, lam: Dict[int, np.ndarray]) -> List[int]:
    """Per frame: the neutral histidine state on (2..k), 0 otherwise."""
    st = states(site, lam)
    out = []
    for i, s in enumerate(st):
        on = [k for k, c in enumerate(site["coords"][1:], start=2) if lam[c][i] > DEPROT_ABOVE]
        out.append(on[0] if s == 0 else 0)
    return out


def autocovariance(x: Sequence[float]) -> np.ndarray:
    """γ(t) = (1/n) Σ_{i<n-t} (x_i - x̄)(x_{i+t} - x̄), by direct sums."""
    d = np.asarray(x, dtype=float) - float(np.mean(x))
    return np.correlate(d, d, mode="full")[len(d) - 1:] / len(d)


def tau_geyer(x: Sequence[float]) -> float:
    """
    Geyer (1992): Γ_m = ρ(2m) + ρ(2m+1) summed while positive, made
    non-increasing; τ = -1/2 + Σ Γ_m (NaN if constant or not positive).
    """
    if len(x) < 2 or len(set(x)) == 1:
        return float("nan")
    gamma = autocovariance(x)
    rho = gamma / gamma[0]
    total, last = 0.0, float("inf")
    for m in range(len(x) // 2):
        g = rho[2 * m] + rho[2 * m + 1]
        if g <= 0:
            break
        last = min(last, g)
        total += last
    tau = -0.5 + total
    return tau if tau > 0 else float("nan")


def tau_sokal(x: Sequence[float], c: float = 5.0) -> float:
    """Sokal (1997): τ(M) = 1/2 + Σ_{t<=M} ρ(t) at the first M >= c τ(M)."""
    if len(x) < 2 or len(set(x)) == 1:
        return float("nan")
    gamma = autocovariance(x)
    tau = 0.5
    for m in range(1, len(x)):
        tau += gamma[m] / gamma[0]
        if m >= c * tau:
            return tau
    return tau


def sampling(site: dict, lam: Dict[int, np.ndarray], time: Sequence[float]) -> dict:
    """The fields of constant_ph_utils.ReplicaSampling, from their definitions."""
    st = states(site, lam)
    n = len(st)
    assigned = [s for s in st if s >= 0]
    dt = (time[-1] - time[0]) / (n - 1) if n >= 2 else float("nan")

    def changes(seq):
        a = [s for s in seq if s >= 0]
        return sum(1 for i in range(1, len(a)) if a[i] != a[i - 1])

    thinned = None
    if n < 2:
        thinned = 0
    elif dt <= 100.0 + 1e-6:
        rows, mark = [], 0.0
        for i, t in enumerate(time):
            if t - time[0] >= mark - 1e-6:
                rows.append(i)
                while mark <= t - time[0] + 1e-6:
                    mark += 100.0
        thinned = changes([st[i] for i in rows])

    taut = None
    if len(site["coords"]) > 1:
        tt = [t for t, s in zip(tautomers(site, lam), st) if s >= 0]
        taut = sum(1 for i in range(1, len(tt)) if tt[i] and tt[i - 1] and tt[i] != tt[i - 1])

    carried, last = [], -1
    for s in st:
        last = s if s >= 0 else last
        carried.append(last)
    kept = [c for c in carried if c >= 0]
    longest = run = 0
    for i, c in enumerate(kept):
        run = run + 1 if i and c == kept[i - 1] else 1
        longest = max(longest, run)

    def frac(seq):
        a = [s for s in seq if s >= 0]
        return sum(a) / len(a) if a else float("nan")

    tau = tau_geyer([float(s) for s in assigned])
    sokal = tau_sokal([float(s) for s in assigned])
    return dict(
        n_frames=n, n_assigned=len(assigned),
        unassigned_share=(n - len(assigned)) / n, dt_ps=dt, window_ns=n * dt / 1000,
        start_state=assigned[0] if assigned else None,
        transitions=changes(st), transitions_100ps=thinned, tautomer_transitions=taut,
        time_protonated_ns=kept.count(1) * dt / 1000, time_deprotonated_ns=kept.count(0) * dt / 1000,
        longest_dwell_share=longest / n if kept else float("nan"),
        proton_first_half=frac(st[:n // 2]), proton_second_half=frac(st[n // 2:]),
        tau_ns=tau * (n * dt / len(assigned)) / 1000 if assigned else float("nan"),
        n_eff_tau=len(assigned) / (2 * tau) if assigned else float("nan"),
        tau_reliable=(None if math.isnan(tau) else bool(len(assigned) >= 50 * tau and tau <= 2 * sokal)))


# ----------------------------------------- sampling checks of a residue ---

#: χ²_0.95(n - 1) / (n - 1) by hand: exact for 2 degrees of freedom
#: (-2 ln 0.05), table values otherwise.
SLOW_MODES_LIMIT = {3: -math.log(0.05), 4: 7.8147 / 3, 5: 9.4877 / 4}


def residue_checks(values: Dict[str, Dict[str, float]], samp: Dict[str, Dict[str, dict]],
                   max_unassigned: float = 0.3) -> dict:
    """
    The sampling checks of one residue (the ResidueStats properties of the same
    names), from ``values[replica][chain]`` and ``samp[replica][chain]`` (the
    dicts of ``sampling``): per chain, the residue taking the worst chain.
    """
    nan = float("nan")
    reps = list(values)
    chains = list(values[reps[0]])

    def defined(x):
        return x is not None and not (isinstance(x, float) and math.isnan(x))

    n_eff, tau_total, ratio, slow = [], [], [], []
    for ch in chains:
        rows = [r for r in reps if not math.isnan(values[r][ch])]
        f = [values[r][ch] for r in rows]
        mean, se = mean_se(f)
        n_eff.append(mean * (1 - mean) / se ** 2 if len(f) >= 2 and max(f) > min(f) else nan)
        ne = [samp[r][ch]["n_eff_tau"] for r in rows]
        tau_total.append(sum(ne) if ne and all(defined(x) for x in ne) else nan)
        rho = nan
        if len(f) >= 2 and all(defined(x) for x in ne):
            predicted = sum(x * (1 - x) / e for x, e in zip(f, ne)) / len(f)
            var = sum((x - mean) ** 2 for x in f) / (len(f) - 1)
            rho = var / predicted if predicted > 0 else nan
        ratio.append(rho)
        slow.append(None if math.isnan(rho) else bool(rho > SLOW_MODES_LIMIT[len(f)]))

    def worst(xs, pick):
        xs = [x for x in xs if not math.isnan(x)]
        return pick(xs) if xs else nan

    def any_flag(flags):
        flags = [f for f in flags if f is not None]
        return any(flags) if flags else None

    observed = [(r, ch) for r in reps for ch in chains if samp[r][ch]["n_assigned"] > 0]
    trans = {(r, ch): samp[r][ch]["transitions"] for r in reps for ch in chains}
    never = all(trans[k] == 0 for k in observed) if observed else None
    some = (not never and any(trans[k] == 0 for k in observed)) if observed else None
    once, apart = [], []
    for ch in chains:
        obs = [r for r in reps if samp[r][ch]["n_assigned"] > 0]
        once.append(all(trans[(r, ch)] == 1 for r in obs) if obs else None)
        apart.append(None if len(obs) < 2 else
                     all(trans[(r, ch)] == 0 for r in obs)
                     and len({samp[r][ch]["start_state"] for r in obs}) > 1)
    every = [samp[r][ch] for r in reps for ch in chains]
    halves = [abs(s["proton_first_half"] - s["proton_second_half"]) for s in every]
    unassigned = worst([s["unassigned_share"] for s in every], max)
    n = worst(n_eff, min)
    return dict(
        n_eff_replicas=n, few_samples=None if math.isnan(n) else bool(n <= 20),
        n_eff_tau_total=worst(tau_total, min), variance_ratio=worst(ratio, max),
        slow_modes=any_flag(slow), never_left=never, some_never_left=some,
        once_only=any_flag(once), disagree_without_exchange=any_flag(apart),
        exit_rate_max_per_ns=(3 / sum(samp[r][ch]["window_ns"] for r, ch in observed)
                              if never else nan),
        unassigned_share_max=unassigned,
        high_unassigned=None if math.isnan(unassigned) else bool(unassigned > max_unassigned),
        half_diff_max=worst(halves, max),
        longest_dwell_share_max=worst([s["longest_dwell_share"] for s in every], max))


def analyse_sampling(table_path, replica_dirs: Dict[str, Path], begin_ps: float = 0.0) -> Dict[tuple, dict]:
    """
    ``sampling`` of every site in every replica, from the files:
    {(chain, resname, resid): {label: sampling dict}}.
    """
    table = read_table(table_path)
    out = {}
    for label, d in replica_dirs.items():
        arrays = {row["coord"]: read_xvg(Path(d) / row["file"]) for row in table}
        time = arrays[table[0]["coord"]][:, 0]
        keep = time - time[0] >= begin_ps - 1e-6
        lam = {c: a[keep, 1] for c, a in arrays.items()}
        for site in sites(table):
            key = (site["chain"], site["resname"], site["resid"])
            out.setdefault(key, {})[label] = sampling(site, lam, list(time[keep]))
    return out


def convergence_elapsed(series: Dict[str, tuple]) -> tuple:
    """
    Running fractions of replicas aligned on elapsed time: ``series[label] =
    (time since the replica's start, running fraction)``. The grid is the
    elapsed time of the replica that ends first; each replica contributes its
    value at its last frame at or before each time (NaN before its first
    frame). Returns (grid, {label: values on the grid}), by plain loops.
    """
    ends = {label: t[-1] for label, (t, _) in series.items()}
    first = min(ends, key=ends.get)
    grid = series[first][0]
    values = {}
    for label, (t, f) in series.items():
        out, j = [], -1
        for g in grid:
            while j + 1 < len(t) and t[j + 1] <= g + 1e-6:
                j += 1
            out.append(f[j] if j >= 0 else float("nan"))
        values[label] = np.array(out)
    return grid, values


# ------------------------------------------------------- barrier estimate ---
#
# The barrier estimate of cph-barrier check (docs/reference-manual/
# barrier-estimation.md), written again from its definitions. The two λ
# potentials of GROMACS, the double well and the pH term, are taken from
# constant_ph_utils.potentials: they are audited on their own against the
# GROMACS C++ code (tests/test_audit_potentials.py). Everything else is
# separate: the mdp file is read by hand, the reference site is integrated
# with the midpoint rule (the tool uses the trapezoid rule), a histidine by a
# direct sum over its plane (the tool convolves), its tilts are found by
# SciPy's root (the tool: least squares), and K, the verdict and the
# predictions are plain loops.

R_KJ = 0.0083144626181532    # molar gas constant, kJ/(mol K) (CODATA 2018)


def read_mdp_sites(path) -> dict:
    """
    pH, temperature and, per atom set in order, (barrier, reference pKa of each
    state, is buffer): keys compared lower case with '-' and '_' removed.
    """
    kv = {}
    for line in Path(path).read_text().splitlines():
        line = line.split(";")[0]
        if "=" in line:
            k, v = line.split("=", 1)
            kv[k.strip().lower().replace("-", "").replace("_", "")] = v.strip()
    types = {}
    for n in range(1, int(kv["lambdadynamicsnumberlambdagrouptypes"]) + 1):
        p = f"lambdadynamicsgrouptype{n}"
        k = int(kv.get(p + "nstates", "1"))
        types[kv[p + "name"]] = tuple(float(kv.get(f"{p}state{s}referencepka", "nan")) for s in range(1, k + 1))
    sets = []
    for n in range(1, int(kv["lambdadynamicsnumberatomcollections"]) + 1):
        p = f"lambdadynamicsatomset{n}"
        buffer = kv.get(p + "bufferresidue", "no").lower() in ("yes", "true", "on")
        barrier = 0.0 if buffer else float(kv.get(p + "barrier", "7.5").split()[0])
        sets.append(dict(barrier=barrier, pka=types[kv[p + "name"]], buffer=buffer))
    return dict(ph=float(kv["lambdadynamicssimulationph"].split()[0]),
                temperature=float(kv["reft"].split()[0]), sets=sets)


def _energy(lam, barrier, pka, ph, temperature):
    from constant_ph_utils.potentials import double_well, ph_term
    return double_well(lam, barrier) + ph_term(lam, barrier, pka, ph, temperature)


class OracleReference:
    """
    The reference site by the midpoint rule on [-0.3, 1.3]: a single λ on
    16000 cells, a histidine on a 800 × 800 grid of (λ1, λ2) with λ3 = 1 − λ1 − λ2.
    State k on: λ_k > 0.8; single λ: protonated λ < 0.2, deprotonated λ > 0.8.
    """

    def __init__(self, pka, ph, temperature, barrier=7.5):
        self.kT = R_KJ * temperature
        self.n = len(pka)
        if self.n == 1:
            h = 1.6 / 16000
            self.lam = -0.3 + h * (np.arange(16000) + 0.5)
            self.energy = _energy(self.lam, barrier, pka[0], ph, temperature)
        else:
            h = 1.6 / 800
            axis = -0.3 + h * (np.arange(800) + 0.5)
            l1, l2 = np.meshgrid(axis, axis, indexing="ij")
            l3 = 1.0 - l1 - l2
            inside = (l3 >= -0.3) & (l3 <= 1.3)
            self.lams = [l1[inside], l2[inside], l3[inside]]
            self.energy = sum(_energy(x, barrier, p, ph, temperature) for x, p in zip(self.lams, pka))
        self.memo = {}

    def shares(self, tilts):
        """(probability of each clean state, unassigned share)."""
        if self.n == 1:
            e = self.energy + tilts[0] * self.lam
            w = np.exp(-(e - e.min()) / self.kT)
            p = np.array([w[self.lam < 0.2].sum(), w[self.lam > 0.8].sum()]) / w.sum()
        else:
            e = self.energy + sum(t * x for t, x in zip(tilts, self.lams))
            w = np.exp(-(e - e.min()) / self.kT)
            p = np.array([w[x > 0.8].sum() for x in self.lams]) / w.sum()
        return p, 1.0 - p.sum()

    def share_at(self, populations):
        """The unassigned share of the reference site with these populations."""
        from scipy.optimize import brentq, root
        p = np.asarray(populations, dtype=float)
        if not np.all(np.isfinite(p)):
            p = np.full(p.size, 1.0 / p.size)
        p = np.clip(p / p.sum(), 1e-4, 1 - 1e-4)
        p = p / p.sum()
        key = tuple(np.round(p, 12))
        if key not in self.memo:
            goal = np.log(p[1:] / p[0])

            def gap(free):
                q, _ = self.shares(np.concatenate([[0.0] * (self.n > 1), np.atleast_1d(free)]))
                q = np.maximum(q, 1e-300)
                return np.log(q[1:] / q[0]) - goal

            if self.n == 1:
                tilt = [brentq(lambda t: gap(t)[0], -200.0, 200.0, xtol=1e-12)]
            else:
                q0, _ = self.shares(np.zeros(3))
                start = -self.kT * (goal - np.log(q0[1:] / q0[0]))
                sol = root(gap, start, tol=1e-12)
                assert np.max(np.abs(gap(sol.x))) < 1e-8, sol
                tilt = [0.0, *sol.x]
            self.memo[key] = self.shares(np.array(tilt, dtype=float))[1]
        return self.memo[key]


def _clean_states(lam: List[np.ndarray]) -> np.ndarray:
    """0/1 protonated/deprotonated (single λ) or k − 1 (state k alone on), −1 unassigned."""
    if len(lam) == 1:
        x = lam[0]
        return np.where(x < 0.2, 0, np.where(x > 0.8, 1, -1))
    on = np.array([x > 0.8 for x in lam])
    out = np.full(lam[0].size, -1)
    for i in range(lam[0].size):
        if on[:, i].sum() == 1:
            out[i] = int(np.flatnonzero(on[:, i])[0])
    return out


def _reweighted(lam, states, b0, barriers, pka, ph, temperature):
    """Per barrier: (unassigned share, populations, kish_neff), frame weights exp(−ΔU/kT)."""
    kT = R_KJ * temperature
    n_states = 2 if len(lam) == 1 else len(lam)
    start = sum(_energy(x, b0, p, ph, temperature) for x, p in zip(lam, pka))
    out = []
    for b in barriers:
        du = sum(_energy(x, b, p, ph, temperature) for x, p in zip(lam, pka)) - start
        w = np.exp(-(du - du.min()) / kT)
        by_state = np.array([w[states == k].sum() for k in range(n_states)])
        assigned = by_state.sum()
        out.append((w[states == -1].sum() / w.sum(),
                    by_state / assigned if assigned > 0 else np.full(n_states, np.nan),
                    w.sum() ** 2 / (w.size * (w ** 2).sum())))
    return out


def _excess(shares, allowances):
    """Mean over replicas of share − allowance, and s/√n."""
    d = [s - a for s, a in zip(shares, allowances)]
    m, se = mean_se(d)
    return m, se, d


def _first_passing_up(barriers, values, i0):
    for i in range(i0, len(barriers)):
        if values[i] <= 0:
            return barriers[i]
    return float("nan")


def _first_passing_down(barriers, values, i0):
    if not values[i0] <= 0:
        return float("nan")
    i = i0
    while i > 0 and values[i - 1] <= 0:
        i -= 1
    return barriers[i]


def barrier_check(table_path, replica_dirs: Dict[str, Path], mdp_path, k: float, begin_ps: float = 5000.0,
                  grid=(7.5, 30.0, 0.5), floor: float = 0.05, level: float = 0.95, kish_min: float = 0.10,
                  only=None) -> Dict[tuple, dict]:
    """
    cph-barrier check with a given K. Every site gets its verdict at the
    simulated barrier; the sites named in ``only`` ((resname, resid) pairs;
    all if None) also get their curves and predictions.
    """
    from scipy.stats import t as student_t
    table = read_table(table_path)
    mdp = read_mdp_sites(mdp_path)
    titratable = [s for s in mdp["sets"] if not s["buffer"]]
    ph, temperature = mdp["ph"], mdp["temperature"]
    data = {}
    for label, d in replica_dirs.items():
        arrays = {row["coord"]: read_xvg(Path(d) / row["file"]) for row in table}
        time = arrays[table[0]["coord"]][:, 0]
        keep = time - time[0] >= begin_ps - 1e-6
        data[label] = ({c: a[keep, 1] for c, a in arrays.items()}, list(time[keep]))
    start, stop, step = grid
    references, out = {}, {}
    t = float(student_t.ppf(level, len(replica_dirs) - 1))
    for site, atom_set in zip(sites(table), titratable):
        b0, pka = atom_set["barrier"], atom_set["pka"]
        reference = references.setdefault(pka, OracleReference(pka, ph, temperature))
        full = only is None or (site["resname"], site["resid"]) in only
        barriers = sorted({round(start + step * i, 9) for i in range(int((stop - start) / step + 1e-9) + 1)} | {b0}) \
            if full else [b0]
        i0 = barriers.index(b0)
        curves, trans = {}, {}
        for label, (lam, time) in data.items():
            x = [lam[c] for c in site["coords"]]
            curves[label] = _reweighted(x, _clean_states(x), b0, barriers, pka, ph, temperature)
            samp = sampling(site, lam, time)
            trans[label] = samp["transitions"] + (samp["tautomer_transitions"] or 0)
        labels = list(curves)
        allowances = {label: [max(floor, k * reference.share_at(c[j][1])) for j in range(len(barriers))]
                      for label, c in curves.items()}
        shares = {label: [c[j][0] for j in range(len(barriers))] for label, c in curves.items()}
        excess, se = [], []
        for j in range(len(barriers)):
            m, s, _ = _excess([shares[r][j] for r in labels], [allowances[r][j] for r in labels])
            excess.append(m)
            se.append(s)
        verdict = "PASS" if excess[i0] <= 0 else "FAIL"
        row = dict(verdict=verdict, clear=abs(excess[i0]) > t * se[i0], excess=excess[i0], excess_se=se[i0],
                   shares={r: shares[r][i0] for r in labels},
                   reference={r: reference.share_at(curves[r][i0][1]) for r in labels},
                   allowance={r: allowances[r][i0] for r in labels}, transitions=trans)
        if full:
            search = _first_passing_up if verdict == "FAIL" else _first_passing_down
            row["predicted"] = search(barriers, excess, i0)
            row["interval"] = (search(barriers, [e - t * s for e, s in zip(excess, se)], i0),
                               search(barriers, [e + t * s for e, s in zip(excess, se)], i0))
            row["by_replica"] = {r: search(barriers, [shares[r][j] - allowances[r][j] for j in range(len(barriers))], i0)
                                 for r in labels}
            reach = {}
            for r in labels:
                if not np.all(np.isfinite(curves[r][i0][1])):
                    reach[r] = b0
                    continue
                i = i0
                while i + 1 < len(barriers) and curves[r][i + 1][2] >= kish_min:
                    i += 1
                reach[r] = barriers[i]
            row["reach"], row["reach_by_replica"] = min(reach.values()), reach
            row["curves"] = dict(barriers=barriers, shares=shares, allowances=allowances,
                                 kish={r: [c[j][2] for j in range(len(barriers))] for r, c in curves.items()})
        out[(site["chain"], site["resname"], site["resid"])] = row
    return out

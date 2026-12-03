"""
Statistics over replicas, the independent samples: mean, standard error and
Student's t interval, the chain-difference test, and the convergence curves.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import warnings
from dataclasses import dataclass
from typing import Optional, Sequence, Tuple

import numpy as np

from .inputs import XVGData
from .protonation import group_fractions, site_running_avg
from .residues import ResidueGroup

__all__ = ["avg_se", "t_cdf", "t_quantile", "CHAIN_DIFF_MIN", "GroupStats", "fraction_stats", "group_stats", "group_convergence", "convergence_curves"]


def avg_se(values) -> Tuple[float, float, int]:
    """
    Average (mean) and standard error over replicas, skipping undefined (NaN)
    values.

    Returns:
        (average, std(ddof=1) / sqrt(n), n). The SE is NaN when n < 2, and the
        average when n == 0.
    """
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    n = int(v.size)
    if n == 0:
        return float("nan"), float("nan"), 0
    se = np.std(v, ddof=1) / np.sqrt(n) if n >= 2 else float("nan")
    return np.mean(v), se, n


def t_cdf(t: float, df: float) -> float:
    """
    Cumulative distribution function of Student's t with df degrees of
    freedom, computed by SciPy (``scipy.stats.t``; Virtanen et al., Nat.
    Methods 17, 261-272, 2020).

    Deprecated in 0.4 and removed in 0.5: the package no longer uses it, since
    SciPy gives the quantile directly. Use ``scipy.stats.t.cdf(t, df)``. Every
    call warns (FutureWarning, shown by default, at the caller's line).
    """
    warnings.warn("constant_ph_utils.t_cdf is deprecated and will be removed in 0.5; "
                  "use scipy.stats.t.cdf(t, df).", FutureWarning, stacklevel=2)
    from scipy.stats import t as student_t      # imported here: the package imports fast
    return float(student_t.cdf(t, df))


def t_quantile(q: float, dof: float) -> float:
    """
    Quantile of Student's t with dof >= 1 degrees of freedom, e.g.
    t_quantile(0.975, 2) = 4.303 for a 95 % interval from three replicas.
    Computed by SciPy (``scipy.stats.t.ppf``; Virtanen et al., Nat. Methods
    17, 261-272, 2020).
    """
    if not 0.0 < q < 1.0 or not dof >= 1:
        raise ValueError(f"t_quantile needs 0 < q < 1 and dof >= 1 (q={q}, dof={dof}).")
    from scipy.stats import t as student_t
    return float(student_t.ppf(q, dof))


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
        replica_values: each replica's fraction, the average of its defined chains.
        avg, se, n_replicas: average and standard error over the n_replicas
            replicas with a defined value; se is NaN when n_replicas < 2. The
            degrees of freedom are n_replicas - 1. Properties: dof, ci95
            (avg +- t(0.975, n_replicas - 1) se), ci95_bounded (clipped to
            [0, 1]) and ci95_clipped.
        chain_avg, chain_se, chain_n_replicas: the same for each chain on its own.
        chain_diff: for each chain, the average over replicas of its fraction
            minus the average of the other chains (NaN with a single chain).
        The names before 0.4 (mean, n, chain_mean, chain_n, df) still work but
        warn; they are removed in 0.5.
        chain_flag: for each chain, whether chain_diff is both significant (paired
            t test over replicas, 95 %) and larger than the practical threshold.
    """
    values: np.ndarray
    replica_values: np.ndarray
    avg: float
    se: float
    n_replicas: int
    chain_avg: Tuple[float, ...]
    chain_se: Tuple[float, ...]
    chain_n_replicas: Tuple[int, ...]
    chain_diff: Tuple[float, ...]
    chain_flag: Tuple[bool, ...]

    @property
    def dof(self) -> int:
        """Degrees of freedom of the standard error (n - 1)."""
        return max(self.n_replicas - 1, 0)

    # Names before 0.4, removed in 0.5: each use warns (FutureWarning) at the caller's line.
    def _renamed(self, old: str, new: str):
        warnings.warn(f"GroupStats.{old} is deprecated and will be removed in 0.5; "
                      f"use GroupStats.{new}.", FutureWarning, stacklevel=3)
        return getattr(self, new)

    df = property(lambda self: self._renamed("df", "dof"),
                  doc="Deprecated: dof ('df' reads like a pandas DataFrame).")
    mean = property(lambda self: self._renamed("mean", "avg"), doc="Deprecated: avg.")
    n = property(lambda self: self._renamed("n", "n_replicas"), doc="Deprecated: n_replicas.")
    chain_mean = property(lambda self: self._renamed("chain_mean", "chain_avg"),
                          doc="Deprecated: chain_avg.")
    chain_n = property(lambda self: self._renamed("chain_n", "chain_n_replicas"),
                       doc="Deprecated: chain_n_replicas.")

    @property
    def ci95(self) -> Tuple[float, float]:
        """95 % confidence interval of the mean, mean +- t(0.975, n - 1) * se."""
        if self.n_replicas < 2 or not np.isfinite(self.se):
            return float("nan"), float("nan")
        half = t_quantile(0.975, self.n_replicas - 1) * self.se
        return self.avg - half, self.avg + half

    @property
    def ci95_bounded(self) -> Tuple[float, float]:
        """
        The 95 % interval clipped to [0, 1], the range of a fraction. The true
        fraction lies in [0, 1], so clipping can never exclude it: the coverage
        stays 95 % and only impossible values are removed. NaN where ci95 is
        undefined.
        """
        low, high = self.ci95
        return float(np.clip(low, 0.0, 1.0)), float(np.clip(high, 0.0, 1.0))

    @property
    def ci95_clipped(self) -> Optional[bool]:
        """Whether ci95 reaches below 0 or above 1 (ci95_bounded then differs); None if undefined."""
        low, high = self.ci95
        if not (np.isfinite(low) and np.isfinite(high)):
            return None
        return bool(low < 0.0 or high > 1.0)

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
    mean, se, n = avg_se(replica_values)

    per_chain = [avg_se(v[:, c]) for c in range(n_chains)]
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

    return GroupStats(values=v, replica_values=replica_values, avg=mean, se=se, n_replicas=n,
                      chain_avg=tuple(m for m, _, _ in per_chain),
                      chain_se=tuple(s for _, s, _ in per_chain),
                      chain_n_replicas=tuple(k for _, _, k in per_chain),
                      chain_diff=tuple(diffs), chain_flag=tuple(flags))


def group_stats(group: ResidueGroup, replicas: Sequence[XVGData],
                min_difference: float = CHAIN_DIFF_MIN) -> GroupStats:
    """Statistics of a residue group over replicas (see fraction_stats)."""
    return fraction_stats(group_fractions(group, replicas), min_difference)


def _elapsed(rep, time: np.ndarray) -> np.ndarray:
    """
    Time (ps) since the start of a replica: since its first frame read, before
    XVGData(begin_ps=...) discarded any (XVGData.t0), or since its first frame
    for a replica without t0 (a plain mapping).
    """
    t0 = getattr(rep, "t0", float("nan"))
    return time - (time[0] if np.isnan(t0) else t0)


def _shortest(elapsed: Sequence[np.ndarray]) -> int:
    """Index of the replica whose elapsed time ends first (the convergence grid)."""
    return min(range(len(elapsed)), key=lambda r: elapsed[r][-1] if len(elapsed[r]) else 0.0)


def group_convergence(group: ResidueGroup, replicas: Sequence[XVGData]):
    """
    Running protonated fraction of a group over replicas, against the time
    elapsed since the start of each replica, up to the end of the shortest.

    Each replica's running fraction is averaged over its chains; the replicas
    are then sampled at the elapsed times of the shortest replica (the last
    frame at or before each time; undefined before a replica's first frame)
    and combined as in fraction_stats: average and standard error over the
    replicas defined at each time, weighted equally. With
    XVGData(begin_ps=...), elapsed time still counts from the start of each
    replica, so the curves start at begin_ps, and the running fractions start
    at the first frame kept.

    Returns:
        (elapsed time in ps, average, se, n_replicas), with n_replicas the
        number of replicas defined at each time (se is NaN where it is < 2).
    """
    per_replica = []
    for rep in replicas:
        series = [site_running_avg(site, rep) for site in group.sites]
        time = series[0][0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # before any assigned frame
            frac = np.nanmean(np.vstack([f for _, f in series]), axis=0)
        per_replica.append((_elapsed(rep, time), frac))

    grid = per_replica[_shortest([t for t, _ in per_replica])][0]
    rows = []
    for t, frac in per_replica:
        at = np.searchsorted(t, grid + 1e-6, side="right") - 1     # last frame at or before
        rows.append(np.where(at >= 0, frac[np.maximum(at, 0)], np.nan))
    stack = np.vstack(rows)
    n = np.sum(np.isfinite(stack), axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # times with < 2 replicas
        mean = np.nanmean(stack, axis=0)
        sd = np.nanstd(stack, axis=0, ddof=1)
    se = np.where(n >= 2, sd / np.sqrt(np.maximum(n, 1)), np.nan)
    return grid, mean, se, n


def convergence_curves(group: ResidueGroup, replicas: Sequence[XVGData], per_chain: bool = False):
    """
    The group's running fraction over replicas, [(None, time, mean, se, n)], or
    each chain's on its own, [(chain, time, mean, se, n), ...] (group_convergence).
    """
    if not per_chain:
        return [(None, *group_convergence(group, replicas))]
    return [(site.chain, *group_convergence(ResidueGroup(group.resname, group.resid, (site,)),
                                            replicas))
            for site in group.sites]


# Names before 0.4: still importable until 0.5, with a FutureWarning on use.
_RENAMED = {"mean_se": "avg_se"}


def __getattr__(name):
    if name in _RENAMED:
        warnings.warn(f"{__name__}.{name} is deprecated and will be removed in 0.5; "
                      f"use {_RENAMED[name]}.", FutureWarning, stacklevel=2)
        return globals()[_RENAMED[name]]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

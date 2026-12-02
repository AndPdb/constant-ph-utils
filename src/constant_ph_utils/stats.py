"""
Statistics over replicas, the independent samples: mean, standard error and
Student's t interval, the chain-difference test, and the convergence curves.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import math
import warnings
from dataclasses import dataclass
from typing import Sequence, Tuple

import numpy as np

from .inputs import XVGData
from .protonation import group_fractions, site_timeseries
from .residues import ResidueGroup

__all__ = ["mean_se", "t_cdf", "t_quantile", "CHAIN_DIFF_MIN", "GroupStats", "fraction_stats", "group_stats", "group_convergence", "convergence_curves"]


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

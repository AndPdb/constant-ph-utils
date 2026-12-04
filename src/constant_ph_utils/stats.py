"""
Statistics over replicas, the independent samples: mean, standard error and
Student's t interval, the chain-difference test, the sampling checks of each
residue, and the convergence curves.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import math
import warnings
from collections import namedtuple
from dataclasses import dataclass, replace
from typing import Optional, Sequence, Tuple

import numpy as np

from ._deprecation import renamed_parameters
from .inputs import XVGData
from .protonation import STRICT_CUTOFFS, residue_fractions, site_running_avg
from .residues import Residue
from .sampling import ResidueSampling, residue_sampling

__all__ = ["avg_se", "t_cdf", "t_quantile", "CHAIN_DIFF_MIN", "FEW_SAMPLES", "UNASSIGNED_MAX",
           "SLOW_MODES_LEVEL", "ResidueStats", "fraction_stats", "residue_stats",
           "residue_convergence", "ConvergenceCurve", "convergence_curves", "sampled_frames"]


def avg_se(values) -> Tuple[float, float, int]:
    """
    Average (mean) and standard error over replicas, skipping undefined (NaN)
    values: the uncertainty of Aho et al. (JCTC 2022, Fig. 3: "the standard
    error of the mean for the different replicas"), the replicas weighted
    equally.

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
#: reported as a chain asymmetry, on top of the paired t test. A project choice
#: (statistics.md, "Chain-difference test").
CHAIN_DIFF_MIN = 0.1

#: Effective sample size over replicas at or below which a fraction rests on
#: too few independent samples (Grossfield & Zuckerman 2009: with "∼20 or
#: less, both the overall sampling quality and the sample-size estimate itself
#: must be considered suspect").
FEW_SAMPLES = 20

#: Largest share of unassigned frames (λ between the cutoffs) of a residue in
#: any replica before it is flagged. Harris & Shen (2019) define these "mixed
#: states" with the same 0.2 and 0.8, found them below 10 % for most residues,
#: and none of their residues above 30 % "displayed converged
#: protonation-state sampling".
UNASSIGNED_MAX = 0.3

#: Level of the slow-modes test: the replicas scatter more than their own
#: sampling explains with this confidence.
SLOW_MODES_LEVEL = 0.95

#: Rule of three (Hanley & Lippman-Hand 1983): no event in an exposure T
#: bounds its rate below -ln(0.05) / T, about 3 / T, at 95 %.
_RULE_OF_THREE = 3.0


def _nan_max(values) -> float:
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    return float(v.max()) if v.size else float("nan")


def _nan_min(values) -> float:
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    return float(v.min()) if v.size else float("nan")


def _any_flag(flags) -> Optional[bool]:
    """True if any flag is True, False if all defined ones are False, None if none is defined."""
    defined = [f for f in flags if f is not None]
    return any(defined) if defined else None


@dataclass(frozen=True, eq=False)
class ResidueStats:
    """
    Protonated fraction of a residue over replicas.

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
        chain_avg, chain_se, chain_n_replicas: the same for each chain on its
            own; property chain_ci95_bounded, each chain's clipped interval.
        chain_diff: for each chain, the average over replicas of its fraction
            minus the average of the other chains (NaN with a single chain).
        The names before 0.4 (mean, n, chain_mean, chain_n, df) still work but
        warn; they are removed in 0.5.
        chain_flag: for each chain, whether chain_diff is both significant (paired
            t test over replicas, 95 %) and larger than the practical threshold.
        sampling: how each site of the residue is sampled in each replica
            (sampling.ResidueSampling), or None; residue_stats attaches it. The
            sampling checks below need it, and are None or NaN without it.
        max_unassigned: the unassigned share above which high_unassigned is set.
        avg_cutoffs_01_09: the average with the stricter cutoffs 0.1 and 0.9
            (protonation.STRICT_CUTOFFS), the same estimator otherwise;
            residue_stats computes it, NaN otherwise. Property cutoff_shift.

    Sampling checks (properties). Each is computed for each chain on its own,
    and the residue takes the worst chain. Checks that compare replicas are
    undefined (None or NaN) with fewer than two replicas. None of them
    changes avg or se: they say when the standard error should not be trusted,
    and an unflagged residue is not shown to be well sampled.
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
    sampling: Optional[ResidueSampling] = None
    max_unassigned: float = UNASSIGNED_MAX
    avg_cutoffs_01_09: float = float("nan")

    @property
    def dof(self) -> int:
        """Degrees of freedom of the standard error (n - 1)."""
        return max(self.n_replicas - 1, 0)

    # Names before 0.4, removed in 0.5: each use warns (FutureWarning) at the caller's line.
    def _renamed(self, old: str, new: str):
        warnings.warn(f"ResidueStats.{old} is deprecated and will be removed in 0.5; "
                      f"use ResidueStats.{new}.", FutureWarning, stacklevel=3)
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
        """
        95 % confidence interval of the mean, mean +- t(0.975, n - 1) * se:
        the coverage factor from Student's t of Grossfield et al. (LiveCoMS
        2019, 1, 5067, sections 7.2 and 7.5). NaN when undefined (n < 2) or
        not estimable (never_left).
        """
        if self.n_replicas < 2 or not np.isfinite(self.se) or self.never_left:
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
    def ci95_estimable(self) -> Optional[bool]:
        """
        False when no replica of the residue ever changed state (never_left):
        the replicas then carry no information on the populations, and a
        standard error of 0 means "no change seen", not precision. None with
        fewer than two replicas, True otherwise.
        """
        if self.n_replicas < 2:
            return None
        return not self.never_left

    @property
    def chain_ci95_bounded(self) -> Tuple[Tuple[float, float], ...]:
        """
        Each chain's 95 % interval over replicas, chain_avg +- t(0.975,
        chain_n_replicas - 1) chain_se (the coverage factor of ci95), clipped
        to [0, 1] as ci95_bounded. NaN
        where it is undefined (fewer than two replicas) or not estimable (that
        chain never changed state in any replica).
        """
        transitions, observed = self._field("transitions"), self._observed()
        out = []
        for c in self._chains():
            m, se, n = self.chain_avg[c], self.chain_se[c], self.chain_n_replicas[c]
            stuck = (transitions is not None and observed[:, c].any()
                     and bool((transitions[observed[:, c], c] == 0).all()))
            if n < 2 or not np.isfinite(se) or stuck:
                out.append((float("nan"), float("nan")))
                continue
            half = t_quantile(0.975, n - 1) * se
            out.append((float(np.clip(m - half, 0.0, 1.0)), float(np.clip(m + half, 0.0, 1.0))))
        return tuple(out)

    @property
    def asymmetric(self) -> bool:
        return any(self.chain_flag)

    @property
    def cutoff_shift(self) -> float:
        """
        How much the stricter cutoffs 0.1/0.9 move the average, as a change of
        log10 odds, log10(f / (1 - f)): the shift of the apparent pKa at the
        simulation pH, in pK units (the Henderson-Hasselbalch equation, Aho et
        al., JCTC 2022, eq 21). A sensitivity, not
        a correction: neither pair of cutoffs counts exactly the end states
        (Speranza et al. 2026: the cutoff "introduces a small bias into the
        histogram FE estimate"). NaN when either average is 0, 1 or undefined.
        """
        a, b = self.avg, self.avg_cutoffs_01_09
        if not (0.0 < a < 1.0 and 0.0 < b < 1.0):
            return float("nan")
        return math.log10(b / (1.0 - b)) - math.log10(a / (1.0 - a))

    # ------------------------------------------------------- sampling checks ---

    def _field(self, name: str) -> Optional[np.ndarray]:
        """A sampling field as a (replicas, chains) array, or None without sampling."""
        return None if self.sampling is None else self.sampling.array(name)

    def _observed(self) -> Optional[np.ndarray]:
        """(replicas, chains): the site has assigned frames in that replica."""
        n_assigned = self._field("n_assigned")
        return None if n_assigned is None else n_assigned > 0

    def _chains(self):
        return range(self.values.shape[1])

    @property
    def n_eff_replicas(self) -> float:
        """
        Effective number of independent samples behind the average,
        x̄(1 - x̄) / se²: the binomial effective sample size of Zhang, Bhatt &
        Zuckerman (2010, eq 3) for one run, x̄(1 - x̄) / s², times the
        n_replicas runs, and the "separate (albeit crude) estimate of the
        number of independent samples" of Grossfield & Zuckerman (Annu. Rep.
        Comput. Chem. 2009, section 2.4). With three replicas it is
        itself very uncertain: 80 % of the time between 0.4 and 9.5 times the
        true value. Smallest over the chains; NaN when the replicas agree
        exactly (se 0, whatever its rounding) or fewer than two are defined.
        """
        values = []
        for c in self._chains():
            col = self.values[np.isfinite(self.values[:, c]), c]
            m, se = self.chain_avg[c], self.chain_se[c]
            spread = col.size >= 2 and col.max() > col.min()
            values.append(m * (1.0 - m) / se ** 2 if spread else float("nan"))
        return _nan_min(values)

    @property
    def few_samples(self) -> Optional[bool]:
        """n_eff_replicas <= FEW_SAMPLES (20); None when it is undefined."""
        n_eff = self.n_eff_replicas
        return None if np.isnan(n_eff) else bool(n_eff <= FEW_SAMPLES)

    @property
    def n_eff_tau_total(self) -> float:
        """
        The independent samples the replicas' own autocorrelation times imply,
        summed over the replicas (sampling.ReplicaSampling.n_eff_tau): an upper
        bound, since τ is a lower bound. NaN unless every replica with a value
        has a τ; smallest over the chains.
        """
        n_eff, observed = self._field("n_eff_tau"), self._observed()
        if n_eff is None:
            return float("nan")
        totals = []
        for c in self._chains():
            col = n_eff[observed[:, c], c]
            totals.append(float(col.sum()) if col.size and np.isfinite(col).all() else float("nan"))
        return _nan_min(totals)

    def _variance_ratios(self):
        """Per chain: (s² / predicted variance, n replicas), or (NaN, n)."""
        n_eff = self._field("n_eff_tau")
        out = []
        for c in self._chains():
            defined = np.isfinite(self.values[:, c])
            f = self.values[defined, c]
            ratio = float("nan")
            if n_eff is not None and f.size >= 2:
                ne = n_eff[defined, c]
                if np.isfinite(ne).all():
                    predicted = float(np.mean(f * (1.0 - f) / ne))
                    if predicted > 0:
                        ratio = float(np.var(f, ddof=1)) / predicted
            out.append((ratio, int(f.size)))
        return out

    @property
    def variance_ratio(self) -> float:
        """
        How much more the replicas scatter than their own sampling predicts:
        s² of the replica fractions divided by the mean over replicas of
        f_r (1 - f_r) / N_eff,r, the binomial variance of a fraction from
        N_eff,r = n_eff_tau independent samples (as in Zhang, Bhatt & Zuckerman,
        JCTC 2010, before eq 3). The ratio is this project's construction (see
        statistics.md, "Slow modes"). About 1 when the replicas
        agree as well as their τ says. NaN unless every replica has a τ;
        largest over the chains.
        """
        return _nan_max([r for r, _ in self._variance_ratios()])

    @property
    def slow_modes(self) -> Optional[bool]:
        """
        variance_ratio above χ²_0.95(n - 1) / (n - 1), 3.00 for three replicas:
        the χ² test for a variance (NIST/SEMATECH e-Handbook of Statistical
        Methods, §1.3.5.8), so that replicas that agree with their τ are
        flagged 5 % of the time. The replicas then differ more than their own
        sampling explains: a slower process is at work. With three replicas
        the test is weak (it fires with probability exp(-3/ρ) when the true
        ratio is ρ), so an unflagged residue is not shown to be consistent.
        The χ² quantile is SciPy's (scipy.stats.chi2.ppf; Virtanen et al.,
        Nat. Methods 2020). Any chain; None when no ratio is defined.
        """
        from scipy.stats import chi2
        flags = [None if np.isnan(r) else bool(r > chi2.ppf(SLOW_MODES_LEVEL, n - 1) / (n - 1))
                 for r, n in self._variance_ratios()]
        return _any_flag(flags)

    @property
    def never_left(self) -> Optional[bool]:
        """
        No replica (and no chain) ever changed state. As Zuckerman (2011) puts
        it, "without transitions, most algorithms have no information about
        relative populations": the standard error is kept (0 when the
        replicas agree), but the interval is not estimable. None without
        sampling or without any assigned frame.
        """
        transitions, observed = self._field("transitions"), self._observed()
        if transitions is None or not observed.any():
            return None
        return bool((transitions[observed] == 0).all())

    @property
    def some_never_left(self) -> Optional[bool]:
        """Some replicas (or chains), but not all, never changed state."""
        transitions, observed = self._field("transitions"), self._observed()
        if transitions is None or not observed.any():
            return None
        return bool(not self.never_left and ((transitions == 0) & observed).any())

    @property
    def once_only(self) -> Optional[bool]:
        """
        Exactly one change of state in every replica: typically the start
        drifted from its initial state and never returned (discard it with
        --begin). Any chain.
        """
        transitions, observed = self._field("transitions"), self._observed()
        if transitions is None:
            return None
        flags = [bool((transitions[observed[:, c], c] == 1).all()) if observed[:, c].any() else None
                 for c in self._chains()]
        return _any_flag(flags)

    @property
    def disagree_without_exchange(self) -> Optional[bool]:
        """
        No replica changed state, but the replicas do not all start in the
        same state: the fraction is set by where each replica started. Any
        chain; None with fewer than two replicas with assigned frames.
        """
        transitions, observed = self._field("transitions"), self._observed()
        if transitions is None:
            return None
        start = self._field("start_state")
        flags = []
        for c in self._chains():
            rows = observed[:, c]
            if rows.sum() < 2:
                flags.append(None)
            else:
                flags.append(bool((transitions[rows, c] == 0).all()
                                  and len(set(start[rows, c])) > 1))
        return _any_flag(flags)

    @property
    def exit_rate_max_per_ns(self) -> float:
        """
        When never_left: the rate of leaving the state that the data still
        allow, 3 / T per ns, with T the total time analysed over the replicas
        and chains with assigned frames (the rule of three, Hanley &
        Lippman-Hand 1983: no exit in T bounds the rate below about 3 / T at
        95 %). NaN otherwise.
        """
        if not self.never_left:
            return float("nan")
        window = self._field("window_ns")
        total = float(window[self._observed()].sum())
        return _RULE_OF_THREE / total if total > 0 else float("nan")

    @property
    def half_diff_max(self) -> float:
        """Largest |fraction of the first half - of the second half| over replicas and chains."""
        first, second = self._field("proton_first_half"), self._field("proton_second_half")
        return float("nan") if first is None else _nan_max(np.abs(first - second))

    @property
    def unassigned_share_max(self) -> float:
        """Largest share of unassigned frames over replicas and chains."""
        share = self._field("unassigned_share")
        return float("nan") if share is None else _nan_max(share)

    @property
    def high_unassigned(self) -> Optional[bool]:
        """unassigned_share_max above max_unassigned (UNASSIGNED_MAX, 0.3)."""
        share = self.unassigned_share_max
        return None if np.isnan(share) else bool(share > self.max_unassigned)

    @property
    def longest_dwell_share_max(self) -> float:
        """Largest longest-stay share over replicas and chains."""
        dwell = self._field("longest_dwell_share")
        return float("nan") if dwell is None else _nan_max(dwell)


def fraction_stats(values, min_difference: float = CHAIN_DIFF_MIN,
                   sampling: Optional[ResidueSampling] = None,
                   max_unassigned: float = UNASSIGNED_MAX) -> ResidueStats:
    """
    Statistics of one residue from its fractions per replica and chain.

    Args:
        values: (replicas, chains) array of protonated fractions (NaN where
            undefined); a 1-D array is one chain.
        min_difference: practical threshold of the chain-difference flag.
        sampling: the ResidueSampling of the same replicas and chains, for the
            sampling checks; None leaves them undefined.
        max_unassigned: threshold of high_unassigned.

    Returns:
        ResidueStats. The chain-difference test pairs the chains within each
        replica: d_r = x_rc - (mean of the other chains in replica r), and a
        chain is flagged when |mean d| > t(0.975, m - 1) * SE(d) over the m
        replicas where d is defined, and |mean d| > min_difference.
    """
    v = np.asarray(values, dtype=float)
    v = v.reshape(len(v), -1)
    n_chains = v.shape[1]
    if sampling is not None and (len(sampling.per_replica), len(sampling.chains)) != v.shape:
        raise ValueError(f"sampling covers {len(sampling.per_replica)} replicas x "
                         f"{len(sampling.chains)} chains, the values {v.shape[0]} x {v.shape[1]}.")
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

    return ResidueStats(values=v, replica_values=replica_values, avg=mean, se=se, n_replicas=n,
                        chain_avg=tuple(m for m, _, _ in per_chain),
                        chain_se=tuple(s for _, s, _ in per_chain),
                        chain_n_replicas=tuple(k for _, _, k in per_chain),
                        chain_diff=tuple(diffs), chain_flag=tuple(flags),
                        sampling=sampling, max_unassigned=max_unassigned)


@renamed_parameters(group="residue")
def residue_stats(residue: Residue, replicas: Sequence[XVGData],
                  min_difference: float = CHAIN_DIFF_MIN,
                  max_unassigned: float = UNASSIGNED_MAX) -> ResidueStats:
    """
    Statistics of a residue over replicas (see fraction_stats), with its
    sampling in each replica (sampling.residue_sampling) for the sampling checks,
    and its average with the stricter cutoffs (avg_cutoffs_01_09).
    """
    stats = fraction_stats(residue_fractions(residue, replicas), min_difference,
                           sampling=residue_sampling(residue, replicas),
                           max_unassigned=max_unassigned)
    strict = fraction_stats(residue_fractions(residue, replicas, *STRICT_CUTOFFS))
    return replace(stats, avg_cutoffs_01_09=float(strict.avg))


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


def sampled_frames(n: int, max_points: int) -> np.ndarray:
    """Frames drawn and exported: a regular stride of about max_points frames, plus the last."""
    if n == 0:
        return np.arange(0)
    idx = np.arange(0, n, max(1, n // max_points))
    return idx if idx[-1] == n - 1 else np.append(idx, n - 1)


@renamed_parameters(group="residue")
def residue_convergence(residue: Residue, replicas: Sequence[XVGData]):
    """
    Running protonated fraction of a residue over replicas, against the time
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
        ConvergenceCurve.replica_values (convergence_curves) gives each
        replica's values.
    """
    return _convergence(residue, replicas)[:4]


def _convergence(residue: Residue, replicas: Sequence[XVGData]):
    """residue_convergence, plus the (replicas, times) running fractions it averages."""
    per_replica = []
    for rep in replicas:
        series = [site_running_avg(site, rep) for site in residue.sites]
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
    return grid, mean, se, n, stack


_CurveFields = namedtuple("_CurveFields", "chain time avg se n_replicas")


class ConvergenceCurve(_CurveFields):
    """
    One convergence curve: (chain, time, avg, se, n_replicas) as before 0.4,
    so ``for chain, time, avg, se, n in curves`` still works, plus each
    replica's own running fraction at the points drawn and exported.

    Attributes:
        chain: the chain of a per-chain curve, None for the residue's.
        time, avg, se, n_replicas: residue_convergence, at every time.
        points: the indices into time drawn and exported
            (sampled_frames(len(time), max_points)).
        replica_values: (replicas, len(points)) running fraction of each
            replica at those points (its chains averaged, or the chain of a
            per-chain curve); NaN before its first frame or first assigned
            frame. avg is the average of its defined values.
    """

    def __new__(cls, chain, time, avg, se, n_replicas, points=None, replica_values=None):
        curve = super().__new__(cls, chain, time, avg, se, n_replicas)
        curve.points = points
        curve.replica_values = replica_values
        return curve


@renamed_parameters(group="residue")
def convergence_curves(residue: Residue, replicas: Sequence[XVGData], per_chain: bool = False,
                       max_points: int = 2000):
    """
    The residue's running fraction over replicas, [ConvergenceCurve(None, ...)],
    or each chain's on its own, [ConvergenceCurve(chain, ...), ...]
    (residue_convergence), with each replica's values at the max_points to
    2 max_points points drawn and exported.
    """
    parts = ([(None, residue)] if not per_chain else
             [(site.chain, Residue(residue.resname, residue.resid, (site,))) for site in residue.sites])
    curves = []
    for chain, part in parts:
        time, avg, se, n, rows = _convergence(part, replicas)
        points = sampled_frames(len(time), max_points)
        curves.append(ConvergenceCurve(chain, time, avg, se, n, points=points,
                                       replica_values=rows[:, points]))
    return curves


# Names before 0.4: still importable until 0.5, with a FutureWarning on use.
_RENAMED = {"mean_se": "avg_se", "GroupStats": "ResidueStats", "group_stats": "residue_stats",
            "group_convergence": "residue_convergence"}


def __getattr__(name):
    if name in _RENAMED:
        warnings.warn(f"{__name__}.{name} is deprecated and will be removed in 0.5; "
                      f"use {_RENAMED[name]}.", FutureWarning, stacklevel=2)
        return globals()[_RENAMED[name]]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

"""
How each site is sampled inside one replica: the sequence of its protonation
states over the frames analysed (after ``begin_ps``), its changes of state,
the time it spends in each state, and how long it remembers its state.

These are diagnostics of the sampling, not error bars: the uncertainty of a
fraction is the standard error over replicas (``stats``). A replica cannot
show a process slower than itself, so every number here can only reveal
missing sampling, never prove sampling sufficient. Hayes et al. (2017):
"Fluctuations in alchemical λ space cannot become statistically independent
until barrier crossing occurs, though slower dynamics in the environment may
further limit independence."

The memory is the integrated autocorrelation time τ of the protonation state
(1 protonated, 0 deprotonated) over the assigned frames, not of λ itself:
λ forgets its value within one well in about a picosecond, which says
nothing about protonation. τ is in the convention

    τ = 1/2 + Σ_{t≥1} ρ(t),   N_eff = N / (2τ),

so an uncorrelated series has τ = 1/2; the statistical inefficiency of
Chodera (2016) is 2τ. It is estimated with Geyer's (1992) initial positive
and initial monotone sequence estimators; Sokal's (1997) automatic window
(Madras & Sokal, 1988) is computed only to detect a slow tail, which the
window cuts off. Huang, Harris & Shen (2018) estimated τ as the first zero of
the autocorrelation function and note that "this definition worked well for
most residues, but not so for residues that have S values that are not
converged". τ is biased low in short series, and is then marked as not
reliable.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import math
from dataclasses import dataclass, fields
from typing import Optional, Sequence, Tuple

import numpy as np

from .inputs import XVGData
from .protonation import DEPROTONATED_ABOVE, _site_lambda_coords, site_frame_counts
from .residues import Residue

__all__ = ["SOKAL_WINDOW", "RELIABLE_SPAN_TAU", "SLOW_TAIL_RATIO", "THINNED_SPACING_PS",
           "site_states", "integrated_autocorrelation_time", "ReplicaSampling",
           "replica_sampling", "ResidueSampling", "residue_sampling"]

#: c of Sokal's automatic window: the smallest lag M with M >= c * τ(M). The
#: window is Sokal's (1997); the value 5 is a project choice.
SOKAL_WINDOW = 5.0
#: τ is reliable only when the assigned frames span at least this many τ. A
#: project choice, from simulated two-state series (protonation-states.md,
#: "Sampling inside one replica": the median estimate is 0.87 of the true τ).
RELIABLE_SPAN_TAU = 50
#: ... and when Geyer's τ is at most this many times Sokal's (no slow tail). A
#: project choice (protonation-states.md, "Sampling inside one replica").
SLOW_TAIL_RATIO = 2.0
#: Changes of state are also counted at this common spacing (ps), because their
#: number depends on how often λ was written. A project choice: the spacing of
#: the bundled data (protonation-states.md, "Sampling inside one replica").
THINNED_SPACING_PS = 100.0

_NAN = float("nan")


def site_states(site, xvg_data) -> np.ndarray:
    """
    The protonation state of a site in each frame of one replica: 1
    protonated, 0 deprotonated, -1 unassigned.

    Single-site groups: lambda < 0.2 / lambda > 0.8 (eq 18). Histidines: state
    1 "on" / one of states 2..k "on" (eq 19); a frame with no state on, or
    (impossible when the λ sum to 1) with two on, is unassigned. The counts of
    site_frame_counts, so the protonated fraction of the assigned frames is
    site_fraction.

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData, or any mapping coord id -> (n, 2) array.

    Returns:
        An int8 array, one value per frame.
    """
    prot, deprot = site_frame_counts(site, xvg_data)
    states = np.full(prot.shape, -1, dtype=np.int8)
    states[(prot == 1) & (deprot == 0)] = 1
    states[(prot == 0) & (deprot == 1)] = 0
    return states


def _autocovariance(x: np.ndarray) -> np.ndarray:
    """
    Autocovariance of a series at lags 0..n-1,
    γ(t) = (1/n) Σ_{i<n-t} (x_i - x̄)(x_{i+t} - x̄), the 1/n normalisation of
    Geyer (1992) and Sokal (1997); by FFT, zero-padded so that nothing wraps.
    """
    n = x.size
    d = x - x.mean()
    size = 1 << int(2 * n - 1).bit_length()
    f = np.fft.rfft(d, size)
    return np.fft.irfft(f.real ** 2 + f.imag ** 2, size)[:n] / n


def integrated_autocorrelation_time(x, window: float = SOKAL_WINDOW) -> Tuple[float, float]:
    """
    Integrated autocorrelation time of a series, in frames, τ = 1/2 + Σ ρ(t).

    - Geyer (1992), the value to report: the sums of adjacent autocorrelations
      Γ_m = ρ(2m) + ρ(2m+1) are kept while positive (initial positive
      sequence) and made non-increasing (initial monotone sequence);
      τ = -1/2 + Σ Γ_m.
    - Sokal (1997; Madras & Sokal, 1988): τ(M) = 1/2 + Σ_{t=1}^{M} ρ(t) at the
      smallest window M with M >= ``window`` * τ(M). It cuts off a slow tail
      of ρ, so Geyer's τ much above it reveals one.

    Args:
        x: the series (here 1 protonated, 0 deprotonated, over the assigned
            frames).
        window: c of Sokal's window.

    Returns:
        (Geyer's τ, Sokal's τ). Both NaN for a constant series or fewer than
        two values: with no change, the series holds no information on its
        memory. Geyer's τ is NaN too when no Γ_m is positive.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    if n < 2 or np.all(x == x[0]):
        return _NAN, _NAN
    rho = _autocovariance(x)
    rho = rho / rho[0]

    pairs = n // 2
    big_gamma = rho[0:2 * pairs:2] + rho[1:2 * pairs:2]
    negative = np.flatnonzero(big_gamma <= 0)
    m = int(negative[0]) if negative.size else pairs
    tau = -0.5 + float(np.minimum.accumulate(big_gamma[:m]).sum()) if m else _NAN
    if not tau > 0:
        tau = _NAN

    taus = 0.5 + np.cumsum(rho[1:])                   # τ(M), M = 1..n-1
    ok = np.arange(1, n) >= window * taus
    tau_sokal = float(taus[int(np.argmax(ok))] if ok.any() else taus[-1])
    return tau, tau_sokal


@dataclass(frozen=True)
class ReplicaSampling:
    """
    How one site is sampled in one replica, over the frames analysed. A value
    that does not apply is None (flags, counts) or NaN (numbers).

    Attributes:
        n_frames: Frames analysed.
        n_assigned: Frames protonated or deprotonated.
        unassigned_share: Share of the frames in neither state.
        dt_ps: Output interval: the time between the first and last frames
            divided by the intervals between them.
        window_ns: Time the frames cover, n_frames * dt_ps.
        start_state: State of the first assigned frame (1 protonated, 0
            deprotonated); None without one.
        transitions: Changes of protonation state between consecutive
            assigned frames: unassigned frames are skipped, so a site that
            leaves a state and comes back without being assigned to the other
            does not count. For a histidine, only between state 1 and states
            2..k. The number depends on the output interval: λ written every
            1 ps shows more brief crossings than every 100 ps.
        transitions_100ps: The same over the frames at every 100 ps from the
            first frame (the first at or after each multiple), so that
            replicas written at different intervals compare; None when λ was
            written less often than every 100 ps.
        tautomer_transitions: Histidines: changes between neutral states
            (2 <-> 3) between consecutive assigned frames, which do not change
            the protonated fraction; None for single-site groups.
        time_protonated_ns, time_deprotonated_ns: Time in each state, keeping
            the last state through unassigned frames (frames before the first
            assigned one count in neither).
        longest_dwell_share: The longest stay in one state (as above), as a
            share of the frames analysed.
        proton_first_half, proton_second_half: Protonated fraction of the
            first and second halves of the frames.
        tau_ns: Geyer's τ of the state over the assigned frames, converted to
            ns with the time per assigned frame (window_ns / n_assigned), so
            that unassigned frames do not shorten it. NaN when the state
            never changes. A lower bound of the true memory: see the module
            docstring.
        n_eff_tau: n_assigned / (2 τ), the independent samples τ implies.
        tau_reliable: False when the assigned frames span fewer than
            RELIABLE_SPAN_TAU τ, or when Geyer's τ exceeds SLOW_TAIL_RATIO
            times Sokal's (a slow tail); None when τ is undefined. A
            reliable τ is still a lower bound.
    """

    n_frames: int
    n_assigned: int
    unassigned_share: float
    dt_ps: float
    window_ns: float
    start_state: Optional[int]
    transitions: int
    transitions_100ps: Optional[int]
    tautomer_transitions: Optional[int]
    time_protonated_ns: float
    time_deprotonated_ns: float
    longest_dwell_share: float
    proton_first_half: float
    proton_second_half: float
    tau_ns: float
    n_eff_tau: float
    tau_reliable: Optional[bool]


#: The fields of ReplicaSampling, in order.
FIELDS = tuple(f.name for f in fields(ReplicaSampling))


def _changes(states: np.ndarray) -> int:
    """Changes of state between consecutive assigned frames."""
    assigned = states[states >= 0]
    return int(np.count_nonzero(assigned[1:] != assigned[:-1]))


def _thinned_changes(time: np.ndarray, states: np.ndarray, dt_ps: float) -> Optional[int]:
    """_changes over the first frame at or after every THINNED_SPACING_PS ps."""
    if states.size < 2:
        return 0
    if not dt_ps <= THINNED_SPACING_PS + 1e-6:
        return None
    elapsed = time - time[0]
    marks = np.arange(0.0, elapsed[-1] + 1e-6, THINNED_SPACING_PS)
    rows = np.unique(np.searchsorted(elapsed, marks - 1e-6))
    return _changes(states[rows[rows < states.size]])


def _tautomer_changes(coords, xvg_data, states: np.ndarray) -> int:
    """Changes between neutral states 2..k between consecutive assigned frames."""
    on = np.vstack([xvg_data[c][:, 1] > DEPROTONATED_ABOVE for c in coords[1:]])
    tautomer = np.where(states == 0, np.argmax(on, axis=0) + 2, 0)[states >= 0]
    both = (tautomer[1:] > 0) & (tautomer[:-1] > 0)
    return int(np.count_nonzero(both & (tautomer[1:] != tautomer[:-1])))


def _carried(states: np.ndarray) -> np.ndarray:
    """The last assigned state at each frame (-1 before the first one)."""
    last = np.where(states >= 0, np.arange(states.size), -1)
    np.maximum.accumulate(last, out=last)
    return np.where(last >= 0, states[np.maximum(last, 0)], -1)


def _longest_run(values: np.ndarray) -> int:
    """Length of the longest run of equal values."""
    if not values.size:
        return 0
    ends = np.flatnonzero(values[1:] != values[:-1])
    bounds = np.concatenate([[-1], ends, [values.size - 1]])
    return int(np.max(np.diff(bounds)))


def _fraction(states: np.ndarray) -> float:
    """Protonated fraction of the assigned frames (NaN if none)."""
    assigned = states[states >= 0]
    return float(np.count_nonzero(assigned == 1) / assigned.size) if assigned.size else _NAN


def replica_sampling(site, xvg_data) -> ReplicaSampling:
    """
    The sampling of a site in one replica (see ReplicaSampling).

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData (its frames after begin_ps), or any
            mapping coord id -> (n, 2) array of time (ps) and λ.
    """
    coords = _site_lambda_coords(site)
    time = np.asarray(xvg_data[coords[0]][:, 0], dtype=float)
    states = site_states(coords, xvg_data)
    n = int(states.size)
    series = states[states >= 0]
    n_assigned = int(series.size)
    dt_ps = float((time[-1] - time[0]) / (n - 1)) if n >= 2 else _NAN
    window_ps = n * dt_ps

    carried = _carried(states)
    kept = carried[carried >= 0]
    tau, tau_sokal = integrated_autocorrelation_time(series)
    reliable = None
    if not math.isnan(tau):
        reliable = bool(n_assigned >= RELIABLE_SPAN_TAU * tau and tau <= SLOW_TAIL_RATIO * tau_sokal)
    return ReplicaSampling(
        n_frames=n,
        n_assigned=n_assigned,
        unassigned_share=(n - n_assigned) / n if n else _NAN,
        dt_ps=dt_ps,
        window_ns=window_ps / 1000.0,
        start_state=int(series[0]) if n_assigned else None,
        transitions=_changes(states),
        transitions_100ps=_thinned_changes(time, states, dt_ps),
        tautomer_transitions=(_tautomer_changes(coords, xvg_data, states)
                              if len(coords) > 1 else None),
        time_protonated_ns=float(np.count_nonzero(kept == 1)) * dt_ps / 1000.0,
        time_deprotonated_ns=float(np.count_nonzero(kept == 0)) * dt_ps / 1000.0,
        longest_dwell_share=_longest_run(kept) / n if kept.size else _NAN,
        proton_first_half=_fraction(states[:n // 2]),
        proton_second_half=_fraction(states[n // 2:]),
        tau_ns=tau * window_ps / n_assigned / 1000.0 if n_assigned else _NAN,
        n_eff_tau=n_assigned / (2.0 * tau),
        tau_reliable=reliable,
    )


def _as_float(value) -> float:
    return _NAN if value is None else float(value)


@dataclass(frozen=True)
class ResidueSampling:
    """
    The sampling of a residue: one ReplicaSampling per replica and
    chain, ``per_replica[r][c]``, the chains in the residue's order.
    """

    chains: Tuple[str, ...]
    per_replica: Tuple[Tuple[ReplicaSampling, ...], ...]

    def array(self, name: str) -> np.ndarray:
        """
        One field of every replica and chain as a (replicas, chains) float
        array: None is NaN, a flag is 1.0 or 0.0.
        """
        if name not in FIELDS:
            raise ValueError(f"ReplicaSampling has no field {name!r}; fields: {', '.join(FIELDS)}")
        values = [[_as_float(getattr(s, name)) for s in row] for row in self.per_replica]
        return np.array(values, dtype=float).reshape(len(self.per_replica), len(self.chains))


def residue_sampling(residue: Residue, replicas: Sequence[XVGData]) -> ResidueSampling:
    """The sampling of a residue in each replica and chain (as residue_fractions)."""
    return ResidueSampling(chains=residue.chains,
                           per_replica=tuple(tuple(replica_sampling(site, rep) for site in residue.sites)
                                             for rep in replicas))

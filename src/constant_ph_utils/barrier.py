"""
The barrier estimate: how high the double-well barrier of each site should be.

A site spends some of its time at fractional charge, with no clean state
(λ between the cutoffs; the unassigned share). How much is normal depends on
the barrier, on how far its pKa is from the pH, and on its populations. The
yardstick is the **reference site**: the same residue alone in water, at a
reference barrier (7.5 kJ/mol, kilojoules per mole, by default), whose
populations are made equal to the observed ones.

The reference site (``ReferenceSite``). Each λ coordinate k of the site feels
the GROMACS double well, the GROMACS pH term with the coordinate's reference
pKa, and a straight-line tilt t_k λ_k (kJ/mol), fitted so that the share of
each clean state equals the one observed:

    E_k(λ) = V_dw(λ; B) + V_pH(λ; B, pKa_k, pH, T) + t_k λ

(B, the barrier; T, the reference temperature; V_dw and V_pH as in
``constant_ph_utils.potentials``). Nothing else depends on λ in water: the
force field of the model compound is cancelled by the correction potential,
which is fitted to do so. The probability of a value of λ is then the
Boltzmann factor exp(−E/kT), with kT = R T (R, the molar gas constant).

- A single-λ site (Asp, Glu, Lys, Arg) has one coordinate: protonated below
  0.2, deprotonated above 0.8, unassigned in between.
- A histidine has three coordinates (state 1 doubly protonated, states 2 and 3
  the two neutral tautomers) whose sum is held at 1 (GROMACS 2021-beta1
  constant-pH, commit 28807b1, ``constant_ph.cpp`` lines 436-439). State k is
  on when λ_k > 0.8, as the rest of the toolkit counts it; a frame with no state
  on is unassigned. Only the differences of the tilts matter on the plane
  Σλ = 1, so t_1 = 0.

The shares are integrals of exp(−E/kT) over λ, taken on a grid of λ from −0.3
to 1.3 with the trapezoid rule: exact up to a term that falls as the square of
the grid spacing (the composite trapezoidal rule and its error, NIST Digital
Library of Mathematical Functions, DLMF, eqs 3.5.2-3.5.3). For a histidine the
integral over the plane Σλ = 1 is a convolution of the three one-coordinate
factors, summed directly (NumPy's ``convolve``): its terms are all positive, so
it stays accurate whatever the tilts, where a fast Fourier transform loses the
small products to rounding.
The tilt of a single-λ site is found by Brent's method (Brent 1973; SciPy's
``brentq``), the two tilts of a histidine by least squares (SciPy's
``least_squares``). Only the entry at Σλ = 1 of the last convolution is
computed. The largest share a reference site can reach is found once by a
scan of its tilts and the Nelder-Mead method (Nelder and Mead 1965), so that
``allowance_curves`` can skip the fits of a site whose allowance is the floor
whatever its populations.

Reweighting (``reweight``, ``reweight_site``). The frames of a replica run at
the barrier B0 also tell what the site would do at another barrier B: each
frame is weighted by exp(−ΔU/kT), with ΔU the change of the site's double
wells and pH terms from B0 to B at that frame's λ (Zwanzig 1954). Nothing else
in the simulation depends on the barrier, so the weights are exact in
equilibrium. Far from B0 a few frames carry most of the weight. kish_neff
measures how many still count: Kish's effective sample size (Σw)² / Σw²
(Kish 1965; Kong, Liu & Wong 1994) divided by the N frames, that is
(Σw)² / (N Σw²) = 1 / (1 + CV²) with CV the coefficient of variation of the
weights. It is 1 when all weights are equal and 0.1 when the frames count
like a tenth of them. It looks at the weights only, not at the quantity
estimated, so it marks how far the data reach, not an error (Elvira, Martino
& Robert 2022).

The verdict (``check_site``) and the prediction (``predict_barrier``). Each
replica r may show an unassigned share A_r = max(floor 0.05, K × its reference
site's share at its own populations). The excess is the mean over replicas,
weighted equally, of (share − A_r): PASS if <= 0, else FAIL; clear when it is
beyond t SE (one-sided 95 %), SE = s/√n over the replicas, the independent
unit. K is calibrated on the run's healthy
sites (``calibrate_k``): exp(median + 1.645 × 1.4826 × MAD) of the logarithms
of their ratios to their reference sites (Rousseeuw and Croux 1993), with a
bootstrap range (Efron 1979). Reweighted to a grid of barriers, the excess
gives the predicted barrier, its interval (the same search on excess ∓ t SE),
each replica's prediction and the data reach B_N.

The theory, with figures: docs/reference-manual/barrier-estimation.md.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import math
from dataclasses import dataclass
from typing import Sequence, Tuple

import numpy as np
from scipy.optimize import brentq, least_squares

from .potentials import MOLAR_GAS_CONSTANT, double_well, ph_term, site_energy
from .protonation import DEPROTONATED_ABOVE, PROTONATED_BELOW, _check_cutoffs, _site_lambda_coords
from .stats import t_quantile

__all__ = ["REFERENCE_BARRIER", "POPULATION_CLIP", "ReferenceSite", "site_lambdas",
           "site_clean_states", "ReweightedCurve", "reweight", "reweight_site",
           "FLOOR", "CLEAR_LEVEL", "MIN_REPLICAS", "MIN_REPLICA_NS", "allowance",
           "SiteExcess", "site_excess", "SiteCheck", "check_site",
           "HEALTHY_LIMITS", "is_healthy", "KCalibration", "KCalibrationError", "calibrate_k",
           "KISH_NEFF_MIN", "MAX_SHARE_MARGIN", "allowance_curves", "BarrierPrediction", "predict_barrier"]

#: The barrier (kJ/mol) of the reference site: the default barrier of GROMACS
#: and the one of the constant-pH papers (Buslaev et al., JCTC 2022).
REFERENCE_BARRIER = 7.5

_GRID_START, _GRID_STOP = -0.3, 1.3
#: Populations are clipped to [POPULATION_CLIP, 1 − POPULATION_CLIP]: a state
#: never seen would need an infinite tilt.
POPULATION_CLIP = 1e-4


def _grid_index(value: float, spacing: float, what: str) -> int:
    position = (value - _GRID_START) / spacing
    index = int(round(position))
    if abs(position - index) > 1e-6:
        raise ValueError(f"grid_spacing {spacing} does not put {what} ({value}) on a grid point; "
                         f"choose a spacing that divides 0.1, e.g. 0.0005.")
    return index


class ReferenceSite:
    """
    A titratable site alone in water at a reference barrier, its populations
    set by a tilt of each λ coordinate (see the module docstring).

    Args:
        reference_pka: the reference pKa of each λ coordinate, in GROMACS
            order: one value for a single-λ site, three (states 1, 2, 3) for a
            histidine.
        ph: the simulation pH.
        temperature: the reference temperature (K).
        barrier: the barrier (kJ/mol); 7.5 by default.
        protonated_below, deprotonated_above: the cutoffs of the clean states
            (0.2 and 0.8); a histidine uses only deprotonated_above.
        grid_spacing: the spacing of the λ grid (0.0005); it must put −0.3,
            0, 1 and the cutoffs on grid points.

    Attributes:
        n_coordinates: the number of λ coordinates.
        n_states: the number of clean states: 2 for a single-λ site
            (protonated, deprotonated), one per coordinate for a histidine.
        lambdas: the λ grid.
        energies: E_k(λ) without the tilt, one row per coordinate (kJ/mol).
        kT: R T (kJ/mol).
    """

    def __init__(self, reference_pka: Sequence[float], ph: float, temperature: float,
                 barrier: float = REFERENCE_BARRIER, *,
                 protonated_below: float = PROTONATED_BELOW,
                 deprotonated_above: float = DEPROTONATED_ABOVE,
                 grid_spacing: float = 0.0005):
        self.reference_pka = tuple(float(p) for p in reference_pka)
        if not self.reference_pka:
            raise ValueError("reference_pka needs one value per λ coordinate; got none.")
        if not 0 <= protonated_below < deprotonated_above <= 1:
            raise ValueError(f"cutoffs need 0 <= protonated_below < deprotonated_above <= 1; got "
                             f"{protonated_below} and {deprotonated_above}.")
        if not (grid_spacing > 0 and temperature > 0):
            raise ValueError("grid_spacing and temperature must be positive.")
        self.ph, self.temperature, self.barrier = float(ph), float(temperature), float(barrier)
        self.n_coordinates = len(self.reference_pka)
        self.n_states = 2 if self.n_coordinates == 1 else self.n_coordinates
        self.kT = MOLAR_GAS_CONSTANT * self.temperature

        last = _grid_index(_GRID_STOP, grid_spacing, "1.3")
        self.lambdas = _GRID_START + grid_spacing * np.arange(last + 1)
        self.energies = np.array([double_well(self.lambdas, barrier)
                                  + ph_term(self.lambdas, barrier, pka, ph, temperature)
                                  for pka in self.reference_pka])
        # trapezoid rule: half weight at the ends of the grid and at a cutoff,
        # where a grid point belongs half to each side
        self._weights = np.ones_like(self.lambdas)
        self._weights[[0, -1]] = 0.5
        low = _grid_index(protonated_below, grid_spacing, "protonated_below")
        high = _grid_index(deprotonated_above, grid_spacing, "deprotonated_above")
        self._below = np.where(np.arange(last + 1) < low, self._weights, 0.0)
        self._below[low] = 0.5
        self._above = np.where(np.arange(last + 1) > high, self._weights, 0.0)
        self._above[high] = 0.5
        self._max_share = None
        if self.n_coordinates > 1:
            # the convolution of n factors at Σλ = 1
            self._index_of_one = _grid_index(1.0 - (self.n_coordinates - 1) * _GRID_START,
                                             grid_spacing, "Σλ = 1")

    # -------------------------------------------------------------------------
    def _factors(self, tilts: np.ndarray):
        """exp(−E_k/kT) of each coordinate, each scaled by its maximum."""
        energies = self.energies + tilts[:, None] * self.lambdas
        return np.exp(-(energies - energies.min(axis=1, keepdims=True)) / self.kT)

    def _at_sum_one(self, arrays) -> float:
        """
        The integral over the plane Σλ = 1 of the product of the arrays (one per
        coordinate): their convolution read at Σλ = 1. All but the last are
        convolved in full; of the last convolution only the entry at Σλ = 1 is
        needed, the sum over m of pairs[m] × last[k − m], k the grid position of
        Σλ = 1 (docs/reference-manual/barrier-estimation-histidines.md).
        """
        pairs = arrays[0]
        for other in arrays[1:-1]:
            pairs = np.convolve(pairs, other)
        last, k = arrays[-1], self._index_of_one
        m = np.arange(max(0, k - (last.size - 1)), min(k, pairs.size - 1) + 1)
        return float(pairs[m] @ last[k - m])

    def probabilities(self, tilts) -> Tuple[np.ndarray, float]:
        """
        The probability of each clean state, and the unassigned share, for
        given tilts (kJ/mol, one per coordinate; a histidine's first is 0 by
        convention, and only differences matter).

        Returns:
            The tuple (probabilities, unassigned_share), where the
            probabilities sum to 1 − unassigned_share. Single-λ site:
            (protonated, deprotonated); histidine: states 1, 2, 3.
        """
        tilts = np.asarray(tilts, dtype=float).reshape(-1)
        if tilts.size != self.n_coordinates:
            raise ValueError(f"tilts needs {self.n_coordinates} values; got {tilts.size}.")
        factors = self._factors(tilts)
        if self.n_coordinates == 1:
            f = factors[0]
            total = float(f @ self._weights)
            p = np.array([f @ self._below, f @ self._above]) / total
        else:
            weighted = factors * self._weights
            total = self._at_sum_one(list(weighted))
            p = np.array([self._at_sum_one([factors[k] * self._above]
                                           + [weighted[j] for j in range(self.n_coordinates) if j != k])
                          for k in range(self.n_coordinates)]) / total
        return p, float(1.0 - p.sum())

    def fit_tilts(self, populations, clip: float = POPULATION_CLIP) -> np.ndarray:
        """
        The tilts (kJ/mol, one per coordinate) that give these clean-state
        populations.

        Args:
            populations: the share of each clean state among the assigned
                frames (any positive scale; normalised here): (protonated,
                deprotonated) for a single-λ site, states 1, 2, 3 for a
                histidine.
            clip: each share is clipped to [clip, 1 − clip], then the shares
                are normalised again: a state never seen would need an
                infinite tilt.

        Raises:
            ValueError: if the populations are not one per clean state,
                finite, non-negative and with a positive sum.
            RuntimeError: if the least-squares fit of a histidine fails.
        """
        target = self._target(populations, clip)
        if self.n_coordinates == 1:
            goal = math.log(target[1] / target[0])

            def gap(t):
                p, _ = self.probabilities([t])
                return math.log(max(p[1], 1e-300) / max(p[0], 1e-300)) - goal

            limit = 50.0
            while gap(-limit) * gap(limit) > 0:
                limit *= 2
                if limit > 1e5:
                    raise RuntimeError("no tilt gives these populations")
            return np.array([brentq(gap, -limit, limit, xtol=1e-12, rtol=1e-14)])

        goal = np.log(target[1:] / target[0])

        def residuals(free):
            """
            log(P_k / P_1) of the reference site with tilts (0, *free) minus the
            observed log(p_k / p_1), for each state k > 1: least_squares drives
            them to 0.
            """
            p, _ = self.probabilities(np.concatenate([[0.0], free]))
            p = np.maximum(p, 1e-300)
            return np.log(p[1:] / p[0]) - goal

        start = self._start(goal)
        fit = least_squares(residuals, start, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if np.max(np.abs(fit.fun)) > 1e-8:
            raise RuntimeError(f"the tilts of the reference histidine did not converge: "
                               f"residuals {fit.fun}.")
        return np.concatenate([[0.0], fit.x])

    def _start(self, goal: np.ndarray) -> np.ndarray:
        """First guess of a histidine's tilts: from the populations at no tilt."""
        p, _ = self.probabilities(np.zeros(self.n_coordinates))
        p = np.maximum(p, 1e-300)
        return -self.kT * (goal - np.log(p[1:] / p[0]))

    def _target(self, populations, clip: float) -> np.ndarray:
        """
        The populations, checked (ValueError if not one per clean state, finite,
        non-negative and not all zero), normalised, and clipped to
        [clip, 1 − clip].
        """
        p = np.asarray(populations, dtype=float).reshape(-1)
        if p.size != self.n_states:
            raise ValueError(f"populations needs {self.n_states} values, one per clean state; got {p.size}.")
        if not np.all(np.isfinite(p)) or np.any(p < 0) or p.sum() <= 0:
            raise ValueError(f"populations must be finite, non-negative and not all zero; got {p}.")
        p = np.clip(p / p.sum(), clip, 1 - clip)
        return p / p.sum()

    def unassigned_share(self, populations, clip: float = POPULATION_CLIP) -> float:
        """
        The unassigned share of the reference site with these clean-state
        populations (as in ``fit_tilts``): the share of frames it spends with
        no clean state.
        """
        return self.probabilities(self.fit_tilts(populations, clip))[1]

    def max_unassigned_share(self) -> float:
        """
        The largest unassigned share of the reference site over all
        populations, that is over all tilts (computed once, then kept): a scan
        of the tilts around those that make the clean states equally likely,
        ±30 kJ/mol in steps of 3 (of 1 for a single-λ site), refined by the
        Nelder-Mead method (Nelder and Mead 1965; SciPy's ``minimize``).
        ``allowance_curves`` uses it to skip fits that cannot raise an
        allowance above the floor.
        """
        if self._max_share is None:
            from scipy.optimize import minimize

            def share(free):
                return self.probabilities(np.concatenate([[0.0], free])
                                          if self.n_coordinates > 1 else free)[1]

            if self.n_coordinates == 1:
                p, _ = self.probabilities([0.0])
                centre = np.array([-self.kT * math.log(max(p[0], 1e-300) / max(p[1], 1e-300))])
                offsets = np.arange(-30.0, 30.5, 1.0)[:, None]
            else:
                centre = self._start(np.zeros(self.n_coordinates - 1))
                axis = np.arange(-30.0, 30.5, 3.0)
                offsets = np.stack(np.meshgrid(*[axis] * (self.n_coordinates - 1)), -1).reshape(
                    -1, self.n_coordinates - 1)
            values = [share(centre + o) for o in offsets]
            best = centre + offsets[int(np.argmax(values))]
            fit = minimize(lambda x: -share(x), best, method="Nelder-Mead",
                           options=dict(xatol=1e-3, fatol=1e-9))
            self._max_share = max(float(np.max(values)), float(-fit.fun))
        return self._max_share


# ----------------------------------------------------------------------------
# Reweighting to other barriers
# ----------------------------------------------------------------------------
def site_lambdas(site, xvg_data) -> np.ndarray:
    """
    The λ of a site in one replica, shape (frames, n coordinates), in the order
    of its states.

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData, or any mapping coord id -> (n, 2) array.
    """
    return np.column_stack([np.asarray(xvg_data[c])[:, 1] for c in _site_lambda_coords(site)])


def site_clean_states(site, xvg_data, protonated_below: float = PROTONATED_BELOW,
                      deprotonated_above: float = DEPROTONATED_ABOVE) -> np.ndarray:
    """
    The clean state of a site in each frame of one replica, numbered as the
    populations of ``ReferenceSite``, or −1 if the frame is unassigned.

    A single-λ site: 0 protonated (λ < 0.2), 1 deprotonated (λ > 0.8). A
    histidine: k − 1 when state k alone is on (λ_k > 0.8), so its two neutral
    tautomers stay apart. The frames are those of ``site_frame_counts``.

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData, or any mapping coord id -> (n, 2) array.
        protonated_below, deprotonated_above: the cutoffs; a histidine uses
            only deprotonated_above.

    Returns:
        An int8 array, one value per frame.
    """
    _check_cutoffs(protonated_below, deprotonated_above)
    lambdas = site_lambdas(site, xvg_data)
    states = np.full(lambdas.shape[0], -1, dtype=np.int8)
    if lambdas.shape[1] == 1:
        states[lambdas[:, 0] < protonated_below] = 0
        states[lambdas[:, 0] > deprotonated_above] = 1
        return states
    on = lambdas > deprotonated_above
    alone = on.sum(axis=1) == 1
    states[alone] = np.argmax(on[alone], axis=1)
    return states


@dataclass(frozen=True)
class ReweightedCurve:
    """
    What one replica of a site predicts at other barriers, by reweighting its
    frames.

    Attributes:
        barriers: the barriers (kJ/mol), shape (m,).
        unassigned_share: the reweighted share of unassigned frames, (m,).
        populations: the reweighted share of each clean state among the
            assigned frames, (m, number of states); NaN where no assigned frame
            keeps any weight.
        kish_neff: (Σw)² / (N Σw²), Kish's effective sample size as a
            fraction of the frames: the fraction of frames that effectively
            remain, (m,): 1 at the simulated barrier.
        frames: N, the number of frames.
        barrier: the barrier the replica was simulated with (kJ/mol).
    """
    barriers: np.ndarray
    unassigned_share: np.ndarray
    populations: np.ndarray
    kish_neff: np.ndarray
    frames: int
    barrier: float


def reweight(lambdas, states, barrier: float, barriers: Sequence[float],
             reference_pka: Sequence[float], ph: float, temperature: float) -> ReweightedCurve:
    """
    Reweight one replica of a site from the barrier it was simulated with to
    each of ``barriers`` (Zwanzig 1954): frame i gets the weight
    exp(−[U(λ_i; B) − U(λ_i; B0)]/kT), with U the sum of the site's double wells
    and pH terms (``potentials.site_energy``).

    Args:
        lambdas: the site's λ, shape (frames, n coordinates), as from
            ``site_lambdas``.
        states: the clean state of each frame, as from ``site_clean_states``.
        barrier: B0, the barrier of the simulation (kJ/mol).
        barriers: the barriers to reweight to (kJ/mol).
        reference_pka: the reference pKa of each coordinate.
        ph, temperature: the simulation pH and reference temperature (K).

    Raises:
        ValueError: if there are no frames, if ``states`` does not have one
            value per frame, or if a state is out of range.
    """
    lambdas = np.asarray(lambdas, dtype=np.float64)
    if lambdas.ndim != 2 or lambdas.shape[1] != len(reference_pka):
        raise ValueError(f"lambdas must have shape (frames, {len(reference_pka)}); got {lambdas.shape}.")
    frames = lambdas.shape[0]
    if frames == 0:
        raise ValueError("there are no frames to reweight.")
    states = np.asarray(states).reshape(-1)
    if states.size != frames:
        raise ValueError(f"states needs one value per frame ({frames}); got {states.size}.")
    n_states = 2 if lambdas.shape[1] == 1 else lambdas.shape[1]
    if np.any((states < -1) | (states >= n_states)):
        raise ValueError(f"states must lie between -1 and {n_states - 1}.")
    if not temperature > 0:
        raise ValueError("temperature must be positive.")
    barriers = np.asarray(barriers, dtype=np.float64).reshape(-1)
    kT = MOLAR_GAS_CONSTANT * float(temperature)

    start = site_energy(lambdas, barrier, reference_pka, ph, temperature)
    in_state = [states == k for k in range(n_states)]
    none = states == -1
    unassigned = np.empty(barriers.size)
    populations = np.empty((barriers.size, n_states))
    kish = np.empty(barriers.size)
    for j, b in enumerate(barriers):
        log_w = -(site_energy(lambdas, b, reference_pka, ph, temperature) - start) / kT
        w = np.exp(log_w - log_w.max())          # largest weight 1: no overflow
        total = w.sum()
        by_state = np.array([w[mask].sum() for mask in in_state])
        assigned = by_state.sum()
        unassigned[j] = w[none].sum() / total
        populations[j] = by_state / assigned if assigned > 0 else np.nan
        kish[j] = total * total / (frames * float(w @ w))
    return ReweightedCurve(barriers, unassigned, populations, kish, frames, float(barrier))


def reweight_site(site, xvg_data, barrier: float, barriers: Sequence[float],
                  reference_pka: Sequence[float], ph: float, temperature: float) -> ReweightedCurve:
    """``reweight`` on one replica of a site, its states those of ``site_clean_states``."""
    return reweight(site_lambdas(site, xvg_data), site_clean_states(site, xvg_data),
                    barrier, barriers, reference_pka, ph, temperature)


# ----------------------------------------------------------------------------
# The check: allowance, excess and verdict
# ----------------------------------------------------------------------------
#: Every replica may spend this share of its frames unassigned, whatever its
#: reference site says. A project choice (barrier-estimation.md).
FLOOR = 0.05
#: The one-sided level at which a verdict is clear: abs(excess) > t SE, t the
#: Student quantile at this level with n − 1 degrees of freedom.
CLEAR_LEVEL = 0.95
#: A site needs this many usable replicas for a verdict.
MIN_REPLICAS = 2
#: A replica is usable with at least this much data (ns) after the burn-in.
MIN_REPLICA_NS = 10.0


def allowance(reference_share, k: float, floor: float = FLOOR) -> np.ndarray:
    """
    The allowance: the unassigned share a replica may show at its barrier,
    max(floor, K × the unassigned share of its reference site), element by
    element. A site whose replicas show more, on average over replicas
    (``site_excess``), fails: its barrier is too low for its environment. One
    replica above its allowance does not fail the site on its own.
    """
    if not (k > 0 and 0 <= floor < 1):
        raise ValueError(f"allowance needs k > 0 and 0 <= floor < 1; got k={k}, floor={floor}.")
    return np.maximum(floor, k * np.asarray(reference_share, dtype=float))


@dataclass(frozen=True)
class SiteExcess:
    """
    The excess of a site over its allowance, at one or more barriers.

    Attributes:
        excess: the mean over replicas of (unassigned share − allowance).
        by_replica: each replica's unassigned share − allowance.
        standard_error: s/√n, the standard deviation of ``by_replica`` over
            the square root of the number of replicas.
    """
    excess: np.ndarray
    by_replica: np.ndarray
    standard_error: np.ndarray


def site_excess(unassigned_share, allowances) -> SiteExcess:
    """
    The excess of a site over its allowance, its replicas weighted equally,
    and its standard error over replicas (the replica is the independent unit).

    Args:
        unassigned_share, allowances: shape (replicas,) or (replicas, barriers).

    Raises:
        ValueError: with fewer than MIN_REPLICAS replicas or mismatched shapes.
    """
    f = np.asarray(unassigned_share, dtype=float)
    single = f.ndim == 1
    f = f.reshape(f.shape[0], -1)
    a = np.asarray(allowances, dtype=float)
    if a.size != f.size:
        raise ValueError("allowances must have the shape of unassigned_share.")
    a = a.reshape(f.shape)
    n = f.shape[0]
    if n < MIN_REPLICAS:
        raise ValueError(f"a verdict needs at least {MIN_REPLICAS} replicas; got {n}.")
    by_replica = f - a
    excess = by_replica.mean(axis=0)
    se = by_replica.std(axis=0, ddof=1) / math.sqrt(n)
    if single:
        excess, se, by_replica = excess[0], se[0], by_replica[:, 0]
    return SiteExcess(excess, by_replica, se)


@dataclass(frozen=True)
class SiteCheck:
    """
    The verdict of a site at its simulated barrier.

    Attributes:
        excess: the site's excess (SiteExcess, at the simulated barrier).
        t: the one-sided Student quantile at ``level`` with n − 1 degrees of freedom.
        level: the clear level.
        verdict: "PASS" (excess <= 0) or "FAIL".
        clear: abs(excess) > t × standard error; otherwise the verdict is borderline.
    """
    excess: SiteExcess
    t: float
    level: float
    verdict: str
    clear: bool


def check_site(unassigned_share, allowances, level: float = CLEAR_LEVEL) -> SiteCheck:
    """
    PASS or FAIL, clear or borderline, from each replica's unassigned share
    and allowance at the simulated barrier (see ``site_excess``): clear when
    abs(excess) > t × SE.
    """
    if not 0.5 < level < 1:
        raise ValueError(f"level must lie between 0.5 and 1; got {level}.")
    result = site_excess(np.asarray(unassigned_share, dtype=float).reshape(-1),
                         np.asarray(allowances, dtype=float).reshape(-1))
    t = t_quantile(level, len(result.by_replica) - 1)
    verdict = "PASS" if result.excess <= 0 else "FAIL"
    return SiteCheck(result, t, level, verdict, bool(abs(result.excess) > t * result.standard_error))


# ----------------------------------------------------------------------------
# K, from the ordinary sites of the run
# ----------------------------------------------------------------------------
#: The limits of an ordinary ("healthy") site, whose ratio to its reference
#: site calibrates K. Project choices, as constantph-barrier-setup's.
HEALTHY_LIMITS = {
    "unassigned_max": 0.5,           # mean unassigned share below this
    "protonated_min": 0.02,          # mean protonated share at least this ...
    "protonated_max": 0.98,          # ... and at most this
    "protonated_range_max": 0.10,    # replicas agree on the protonated share ...
    "unassigned_range_max": 0.15,    # ... and on the unassigned share
}
#: The normal scale of the MAD: 1/Φ⁻¹(0.75) (Rousseeuw and Croux 1993).
_MAD_SCALE = 1.482602218505602


def is_healthy(unassigned_share, protonated_share, reference_share, multistate: bool = False) -> bool:
    """
    Whether a site is ordinary enough to calibrate K: a single-λ site with at
    least MIN_REPLICAS replicas inside HEALTHY_LIMITS (means over replicas),
    with a positive unassigned share and reference share.

    Args:
        unassigned_share, protonated_share, reference_share: one value per
            replica (the protonated share among the assigned frames).
        multistate: True for a histidine, never healthy.
    """
    f = np.asarray(unassigned_share, dtype=float).reshape(-1)
    p = np.asarray(protonated_share, dtype=float).reshape(-1)
    r = np.asarray(reference_share, dtype=float).reshape(-1)
    if multistate or f.size < MIN_REPLICAS or not (f.size == p.size == r.size):
        return False
    if not (np.all(np.isfinite(f)) and np.all(np.isfinite(p)) and np.all(np.isfinite(r))):
        return False
    limits = HEALTHY_LIMITS
    return bool(0 < f.mean() < limits["unassigned_max"] and r.mean() > 0
                and limits["protonated_min"] <= p.mean() <= limits["protonated_max"]
                and np.ptp(p) <= limits["protonated_range_max"]
                and np.ptp(f) <= limits["unassigned_range_max"])


class KCalibrationError(ValueError):
    """K cannot be calibrated on this run: give it instead (``--barrier-k``)."""


@dataclass(frozen=True)
class KCalibration:
    """
    K and how it was found.

    Attributes:
        k: exp(median(ln r) + z × 1.4826 × MAD(ln r)) over the healthy sites'
            ratios r, z the normal quantile at ``quantile``.
        low, high: the 5 % and 95 % points of K over resamples of the sites.
        n_sites: the number of healthy sites.
        median_ratio: the median of r.
        log_spread: 1.4826 × MAD(ln r), the robust standard deviation of ln r.
        quantile: the share of healthy sites K lets pass (0.95).
    """
    k: float
    low: float
    high: float
    n_sites: int
    median_ratio: float
    log_spread: float
    quantile: float


def _robust_point(log_ratios: np.ndarray, z: float) -> Tuple[float, float]:
    """(exp(median + z × spread), spread) of log ratios, spread = 1.4826 × MAD."""
    centre = float(np.median(log_ratios))
    spread = _MAD_SCALE * float(np.median(np.abs(log_ratios - centre)))
    return math.exp(centre + z * spread), spread


def calibrate_k(ratios, *, quantile: float = 0.95, min_sites: int = 10,
                median_range: Tuple[float, float] = (0.75, 1.33), resamples: int = 2000,
                seed: int = 1) -> KCalibration:
    """
    K from the ratios r = mean unassigned share / mean reference share of the
    healthy sites (``is_healthy``): the robust ``quantile`` point of r, with
    its 5-95 % range from ``resamples`` bootstrap resamples of the sites
    (Efron 1979; fixed ``seed``, so the same run gives the same K).

    Raises:
        KCalibrationError: with fewer than ``min_sites`` healthy sites, or
            when their median ratio lies outside ``median_range``: then the
            reference site does not describe the run's ordinary sites.
    """
    from scipy.stats import norm
    r = np.asarray(ratios, dtype=float).reshape(-1)
    if np.any(~np.isfinite(r)) or np.any(r <= 0):
        raise ValueError("ratios must be finite and positive.")
    if r.size < min_sites:
        raise KCalibrationError(f"K needs at least {min_sites} healthy sites; this run has {r.size}.")
    median = float(np.median(r))
    if not median_range[0] <= median <= median_range[1]:
        raise KCalibrationError(f"the median ratio of the {r.size} healthy sites to their reference sites is "
                                f"{median:.3g}, outside {median_range[0]:g}-{median_range[1]:g}: the reference "
                                f"site does not describe this run's ordinary sites.")
    z = float(norm.ppf(quantile))
    logs = np.log(r)
    k, spread = _robust_point(logs, z)
    rng = np.random.default_rng(seed)
    boots = [_robust_point(rng.choice(logs, logs.size, replace=True), z)[0] for _ in range(resamples)]
    low, high = np.percentile(boots, [5, 95])
    return KCalibration(k, float(low), float(high), int(r.size), median, spread, float(quantile))


# ----------------------------------------------------------------------------
# The predicted barrier
# ----------------------------------------------------------------------------
#: The data reach B_N: the highest barrier up to which every replica keeps at
#: least this kish_neff. A project choice, as constantph-barrier-setup's.
KISH_NEFF_MIN = 0.10


#: ``allowance_curves`` skips the fits of a site when K × its reference site's
#: largest unassigned share, times this margin, stays below the floor.
MAX_SHARE_MARGIN = 1.1


def allowance_curves(curves: Sequence[ReweightedCurve], reference: ReferenceSite, k: float,
                     floor: float = FLOOR) -> np.ndarray:
    """
    Each replica's allowance at each barrier of its curve, from its reweighted
    populations: shape (replicas, barriers). The allowance at a barrier is
    the unassigned share the replica may show if the site had that barrier
    (see ``allowance``); ``predict_barrier`` compares the reweighted shares
    with it. A barrier at which a replica keeps
    no assigned weight takes equal populations. The reference site is fitted
    once per distinct set of populations, and not at all when no population
    can lift the allowance above the floor: K × the largest share of the
    reference site × MAX_SHARE_MARGIN < floor (a histidine at the usual K).
    """
    out = np.empty((len(curves), len(curves[0].barriers)))
    allowance(0.0, k, floor)                                     # checks k and floor
    if k * reference.max_unassigned_share() * MAX_SHARE_MARGIN < floor:
        out.fill(floor)
        return out
    memo = {}
    for i, curve in enumerate(curves):
        for j, populations in enumerate(curve.populations):
            if not np.all(np.isfinite(populations)):
                populations = np.full(reference.n_states, 1.0 / reference.n_states)
            key = tuple(populations)
            if key not in memo:
                memo[key] = reference.unassigned_share(populations)
            out[i, j] = memo[key]
    return allowance(out, k, floor)


def _lowest_passing_from(barriers: np.ndarray, values: np.ndarray, start: int) -> float:
    """The lowest barrier at or above barriers[start] with value <= 0; NaN if none."""
    ok = np.flatnonzero(values[start:] <= 0)
    return float(barriers[start + ok[0]]) if ok.size else math.nan


def _lowest_passing_below(barriers: np.ndarray, values: np.ndarray, start: int) -> float:
    """The lowest barrier from which every value up to barriers[start] is <= 0; NaN if values[start] > 0."""
    if not values[start] <= 0:
        return math.nan
    i = start
    while i > 0 and values[i - 1] <= 0:
        i -= 1
    return float(barriers[i])


@dataclass(frozen=True)
class BarrierPrediction:
    """
    What a site's replicas predict at other barriers.

    Attributes:
        barriers: the grid (kJ/mol), with the simulated barrier on it.
        simulated: B0, the simulated barrier.
        excess: the site's excess at each barrier (SiteExcess).
        allowances: each replica's allowance at each barrier, (replicas, barriers).
        verdict: "PASS" or "FAIL" at the simulated barrier.
        predicted: after a FAIL, the lowest barrier >= B0 predicted to pass
            (B_pred up); after a PASS, the lowest barrier from which every
            barrier up to B0 is predicted to pass (B_pred down). NaN if none on
            the grid.
        interval: (low, high): the same search on excess − t SE and on
            excess + t SE (NaN where none).
        by_replica: the same search on each replica's own excess.
        reach: B_N, the highest barrier >= B0 up to which every replica keeps
            a kish_neff >= ``kish_neff_min``; a replica without any clean
            frame reaches only B0.
        reach_by_replica: each replica's own reach.
        beyond_reach: the prediction lies above the reach, or (after a FAIL)
            no barrier of the grid is predicted to pass.
    """
    barriers: np.ndarray
    simulated: float
    excess: SiteExcess
    allowances: np.ndarray
    verdict: str
    predicted: float
    interval: Tuple[float, float]
    by_replica: Tuple[float, ...]
    reach: float
    reach_by_replica: Tuple[float, ...]
    beyond_reach: bool


def predict_barrier(curves: Sequence[ReweightedCurve], allowances, level: float = CLEAR_LEVEL,
                    kish_neff_min: float = KISH_NEFF_MIN) -> BarrierPrediction:
    """
    The predicted barrier of a site from its replicas' reweighted curves.

    Args:
        curves: one ReweightedCurve per replica, all on the same barriers and
            from the same simulated barrier, which must be on the grid.
        allowances: (replicas, barriers), as from ``allowance_curves``.
        level: the one-sided level of the interval (t with n − 1 degrees of freedom).
        kish_neff_min: the kish_neff that defines the reach.

    Raises:
        ValueError: if the curves disagree on the barriers or on B0, or B0 is
            not on the grid.
    """
    if len(curves) < MIN_REPLICAS:
        raise ValueError(f"a prediction needs at least {MIN_REPLICAS} replicas; got {len(curves)}.")
    barriers = np.asarray(curves[0].barriers, dtype=float)
    simulated = curves[0].barrier
    for curve in curves[1:]:
        if curve.barrier != simulated or not np.array_equal(curve.barriers, barriers):
            raise ValueError("every replica must be reweighted from the same barrier to the same barriers.")
    if np.any(np.diff(barriers) <= 0):
        raise ValueError("the barriers must increase.")
    at = np.flatnonzero(np.isclose(barriers, simulated, rtol=0, atol=1e-9))
    if not at.size:
        raise ValueError(f"the simulated barrier {simulated} is not on the grid of barriers.")
    i0 = int(at[0])
    shares = np.array([c.unassigned_share for c in curves])
    kish = np.array([c.kish_neff for c in curves])
    excess = site_excess(shares, allowances)
    t = t_quantile(level, len(curves) - 1)
    fails = bool(excess.excess[i0] > 0)
    search = _lowest_passing_from if fails else _lowest_passing_below
    predicted = search(barriers, excess.excess, i0)
    interval = (search(barriers, excess.excess - t * excess.standard_error, i0),
                search(barriers, excess.excess + t * excess.standard_error, i0))
    by_replica = tuple(search(barriers, e, i0) for e in excess.by_replica)

    reach_by_replica = []
    for curve, share in zip(curves, kish):
        if not np.any(np.isfinite(curve.populations[i0])):      # no clean frame
            reach_by_replica.append(float(simulated))
            continue
        i = i0
        while i + 1 < barriers.size and share[i + 1] >= kish_neff_min:
            i += 1
        reach_by_replica.append(float(barriers[i]))
    reach = min(reach_by_replica)
    beyond = bool((fails and not np.isfinite(predicted)) or predicted > reach)
    return BarrierPrediction(barriers, float(simulated), excess, np.asarray(allowances, dtype=float),
                             "FAIL" if fails else "PASS", predicted, interval, by_replica, reach,
                             tuple(reach_by_replica), beyond)

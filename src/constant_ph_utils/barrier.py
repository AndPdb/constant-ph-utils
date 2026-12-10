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
``least_squares``).

The theory, with figures: docs/reference-manual/barrier-estimation.md.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import math
from typing import Sequence, Tuple

import numpy as np
from scipy.optimize import brentq, least_squares

from .potentials import MOLAR_GAS_CONSTANT, double_well, ph_term
from .protonation import DEPROTONATED_ABOVE, PROTONATED_BELOW

__all__ = ["REFERENCE_BARRIER", "POPULATION_CLIP", "ReferenceSite"]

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
        coordinate): their convolution read at Σλ = 1.
        """
        out = arrays[0]
        for other in arrays[1:]:
            out = np.convolve(out, other)
        return float(out[self._index_of_one])

    def probabilities(self, tilts) -> Tuple[np.ndarray, float]:
        """
        The probability of each clean state, and the unassigned share, for
        given tilts (kJ/mol, one per coordinate; a histidine's first is 0 by
        convention, and only differences matter).

        Returns:
            (probabilities, unassigned_share): the probabilities sum to
            1 − unassigned_share. Single-λ site: (protonated, deprotonated);
            histidine: states 1, 2, 3.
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

"""
The two λ potentials of GROMACS constant-pH that depend on a site's barrier:
the double well and the pH term, computed as the GROMACS constant-pH build
computes them.

Source. Every equation, potential form and parameter fit below is taken from
one version of GROMACS: **GROMACS 2021-beta1 with the constant-pH code**
(the version string of its ``cmake/gmxVersionInfo.cmake``), at commit
28807b1162cacd9dc797520bc509d12edca13d1a of
https://gitlab.com/gromacs-constantph/constantph (folder gromacs-constantph),
file ``src/gromacs/applied_forces/constant_ph/constant_ph.cpp``. Line numbers
below are of that file. It is the code of Aho et al., JCTC 2022 (Supporting
Information eqs S1 and S7, Table S1), which describes the same potentials.

Every λ coordinate of a titratable site (one for an acid or a base, one per
state for a histidine) feels, besides the force field and the correction
potential, two potentials of its own (``computeForces``, lines 944-972):

- the **double well** V_dw(λ) (``dwpPotential``, lines 85-109): two Gaussian
  wells at λ = 0 and 1, a Gaussian barrier between them at λ = 0.5, and two
  error-function walls that keep λ near [0, 1]::

      V_dw(λ) = −k [exp(−(λ + b)²/2a²) + exp(−(λ − 1 − b)²/2a²)]
                + d exp(−(λ − 0.5)²/2s²)
                + (f/2) [2 + erf(st (λ − 1 − m)) − erf(st (λ + m))]

- the **pH term** V_pH(λ) (``pHPotential``, lines 137-144): a smooth step of
  height R T ln(10) (pKa − pH), centred 2a inside the well that the pH
  favours::

      V_pH(λ) = R T ln(10) (pKa − pH) / (1 + exp(−5 st (λ − λ_step)))
      λ_step = 2a if pKa > pH, else 1 − 2a

Symbols: λ, the coordinate (0 protonated, 1 deprotonated); R, the molar gas
constant (``MOLAR_GAS_CONSTANT``, GROMACS's ``BOLTZ``); T, the reference
temperature (the first ``ref-t`` of the mdp file); pKa, the reference pKa of
the coordinate's state; pH, the simulation pH. The parameters s, f, st, m
(fixed) and a, b, k, d (fitted to the barrier) are those of
``DoubleWellParameters``.

The fitted parameters come from ``init_lambda_dwp`` (lines 156-365), an
iteration that adjusts the wells until each sits at λ = 0 (and 1) with a
Boltzmann width of 0.02; GROMACS runs it once per λ coordinate, with that
coordinate's barrier. Because a changes with the barrier, so does the pH
term. A barrier of 0.45 kJ/mol (kilojoules per mole) or less gives no double
well (k = d = 0: GROMACS's test is barrier − 1 < −0.55, in float, which
0.45 meets), only the walls; a buffer has neither potential.

**Precision.** The default GROMACS build computes these in single precision
(``real`` is ``float``), mixed with the double-precision constants of the C++
source. This module repeats that arithmetic step by step in float32 (NumPy's
single precision), so that its parameters and energies are those of GROMACS:
``tests/test_audit_potentials.py`` compiles the unmodified GROMACS functions
(``tests/gromacs/constant_ph_potentials.cpp``) and compares the two, within
1e-5 kJ/mol. The exponential and error function are computed in double
precision and rounded to single, which can differ from the C library's
single-precision ones by one unit in the last place.

This module is a translation of the GROMACS 2021-beta1 constant-pH code named
above, which is licensed under the GNU Lesser General Public License (LGPL),
version 2.1 or later; the LGPL allows its use in this GPL-3.0-or-later
program, with this notice:

    This file is part of the GROMACS molecular simulation package.
    Copyright (c) 2021,2022, by the GROMACS development team, led by
    Mark Abraham, David van der Spoel, Berk Hess, and Erik Lindahl,
    and including many others, as listed in the AUTHORS file in the
    top-level source directory and at http://www.gromacs.org.
    GROMACS is free software; you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License as published by the
    Free Software Foundation; either version 2.1 of the License, or (at your
    option) any later version.
    (constant_ph.cpp, authors Noora Aho and Paul Bauer.)

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import functools
import warnings
from dataclasses import dataclass
from typing import Sequence

import numpy as np
from scipy.special import erf as _erf64

__all__ = ["MOLAR_GAS_CONSTANT", "DoubleWellParameters", "double_well_parameters",
           "double_well", "ph_term", "site_energy"]

#: R, the molar gas constant in kJ/(mol K): GROMACS's BOLTZ, BOLTZMANN *
#: AVOGADRO / KILO (src/gromacs/math/units.h of GROMACS 2021-beta1 constant-pH,
#: commit 28807b1; NIST CODATA 2018).
MOLAR_GAS_CONSTANT = 1.380649e-23 * 6.02214076e23 / 1e3

_F = np.float32
_ONE, _TWO, _HALF = _F(1), _F(2), _F(0.5)
_LN10 = _F(np.log(10.0))          # std::log(10.0_real): the float nearest ln 10
_MAX_ITERATIONS = 10000           # init_lambda_dwp's max_iter


def _exp(x):
    """std::exp of a float: exp in double precision, rounded to float."""
    return np.exp(np.asarray(x, dtype=np.float64)).astype(_F)


def _erf(x):
    """std::erf of a float: erf in double precision, rounded to float."""
    return _erf64(np.asarray(x, dtype=np.float64)).astype(_F)


def _grid(start, stop, step, keep):
    """
    The values of a float loop variable of init_lambda_dwp, e.g.
    ``for (x = -0.1; x <= 0.2; x = x + 0.001)``: x is a float, the step and
    the bound are doubles, so each step is taken in double and rounded to float.
    """
    out, x = [], _F(start)
    while keep(float(x), stop):
        out.append(x)
        x = _F(float(x) + step)
    return np.array(out, dtype=_F)


_GRID_LE = _grid(-0.1, 0.2, 0.001, lambda x, stop: x <= stop)     # first minimum search
_GRID_LT = _grid(-0.1, 0.2, 0.001, lambda x, stop: x < stop)      # minimum search of each iteration
_GRID_DOWN = _grid(0.5, -0.2, -0.001, lambda x, stop: x > stop)   # x0 and width of the left well


def _sequential_sum(values):
    """A float sum taken term by term, as the C loop takes it."""
    return np.cumsum(values, dtype=_F)[-1] if len(values) else _F(0)


@dataclass(frozen=True)
class DoubleWellParameters:
    """
    The parameters of the GROMACS double well for one barrier, as
    ``init_lambda_dwp`` returns them (all float32).

    Attributes:
        barrier: the barrier (kJ/mol) they were computed for.
        s: width of the central Gaussian (0.3).
        f: height of the walls (1000 kJ/mol).
        st: steepness of the walls and of the pH step (13.5).
        m: position of the walls beyond 0 and 1 (0.2019).
        a: width of the two wells.
        b: shift of the wells, which puts their Boltzmann mean at 0 and 1.
        k: depth of the wells (kJ/mol).
        d: height of the central Gaussian (kJ/mol): half the barrier.
        iterations: iterations init_lambda_dwp took.
        converged: whether it met its tolerance (GROMACS warns, and uses the
            last parameters, when it does not).
    """
    barrier: float
    s: np.float32
    f: np.float32
    st: np.float32
    m: np.float32
    a: np.float32
    b: np.float32
    k: np.float32
    d: np.float32
    iterations: int
    converged: bool


def _double_well32(x, s, f, st, m, a, b, k, d):
    """dwpPotential (GROMACS 2021-beta1 constant-pH, commit 28807b1, constant_ph.cpp lines 85-109), float by float."""
    x = np.asarray(x, dtype=_F)
    s_inv_sq = _ONE / (s * s)
    a_inv_sq = _ONE / (a * a)
    dev_right = x - _ONE - b
    exp_right = _exp(-_HALF * (dev_right * dev_right) * a_inv_sq)
    dev_left = x + b
    exp_left = _exp(-_HALF * (dev_left * dev_left) * a_inv_sq)
    dev_mid = x - _HALF
    exp_mid = _exp(-_HALF * (dev_mid * dev_mid) * s_inv_sq)
    erf_right = _erf(st * (x - _ONE - m))
    erf_left = _erf(st * (x + m))
    return (-k * (exp_right + exp_left) + d * exp_mid
            + f * _HALF * (_TWO + erf_right - erf_left))


@functools.lru_cache(maxsize=None)
def _parameters(barrier32: float) -> DoubleWellParameters:
    """
    init_lambda_dwp (GROMACS 2021-beta1 constant-pH, commit 28807b1,
    constant_ph.cpp lines 156-365) for a barrier already rounded to float.
    """
    s, f = _F(0.3), _F(1000.0)
    e1, e10 = _F(2.185), _F(1.645)
    sig0, eps, vmin0 = _F(0.02), _F(0.005), _F(10.0)
    # st = (e1 - e10) / (2.0 * sig0); m = 2.0 * sig0 * (2.0 * e1 - e10) / (e1 - e10)
    st = _F(float(e1 - e10) / (2.0 * float(sig0)))
    m = _F(2.0 * float(sig0) * (2.0 * float(e1) - float(e10)) / float(e1 - e10))

    iii = _F(barrier32 - 1.0)
    dg = _F(1.0 + float(iii))
    b, a = _F(-0.1), _F(0.05)
    k = d = _F(float(dg) / 2.0)

    def minimum(grid):
        v = _double_well32(grid, s, f, st, m, a, b, k, d)
        return min(float(vmin0), float(v.min()))

    def raise_wells(vmin):
        # k = k + dg / 2.0 + vmin, in double, rounded to float
        return _F(float(k) + float(dg) / 2.0 + vmin)

    k = raise_wells(minimum(_GRID_LE))
    iterations, converged = 0, False
    while True:
        k = raise_wells(minimum(_GRID_LT))
        v = _double_well32(_GRID_DOWN, s, f, st, m, a, b, k, d)
        inside = v <= 0
        x, w = _GRID_DOWN[inside], _exp(-v[inside])
        total_p = _sequential_sum(w)
        x0 = _F(_sequential_sum(x * w) / total_p)
        sig = np.sqrt(_F(_sequential_sum((x - x0) * (x - x0) * w) / total_p))
        b = _F(float(b) + 0.01 * float(x0))
        a = _F(float(a) / (1.0 + 0.01 * float(sig - sig0) / float(sig0)))
        done = False
        if abs(x0) <= eps and abs(sig - sig0) / sig0 <= eps:
            converged = done = True
        if float(iii) < -0.55:                      # no double well up to 0.45 kJ/mol
            k = d = _F(0)
            done = True
        iterations += 1
        if iterations > _MAX_ITERATIONS:
            done = True
        if done:
            break
    if not converged and float(iii) >= -0.55:
        warnings.warn(f"the double well of barrier {barrier32} did not converge in "
                      f"{_MAX_ITERATIONS} iterations; GROMACS warns, and uses the last "
                      f"parameters, as here.", RuntimeWarning, stacklevel=3)
    return DoubleWellParameters(barrier=barrier32, s=s, f=f, st=st, m=m, a=a, b=b, k=k, d=d,
                                iterations=iterations, converged=converged or float(iii) < -0.55)


def double_well_parameters(barrier: float) -> DoubleWellParameters:
    """
    The double-well parameters GROMACS computes for a barrier (kJ/mol)
    (``init_lambda_dwp`` of GROMACS 2021-beta1 constant-pH, commit 28807b1).

    The barrier is first rounded to float, as GROMACS stores it. Results are
    cached: each barrier is computed once (about 0.1 s).
    """
    return _parameters(float(_F(barrier)))


def double_well(lambdas, barrier: float) -> np.ndarray:
    """
    V_dw(λ), the double-well energy (kJ/mol) of a λ coordinate at each value
    of ``lambdas``, for the given barrier, as GROMACS 2021-beta1 constant-pH
    (commit 28807b1) computes it (``dwpPotential``, constant_ph.cpp lines
    85-109; float32, returned as float64).
    """
    p = double_well_parameters(barrier)
    v = _double_well32(lambdas, p.s, p.f, p.st, p.m, p.a, p.b, p.k, p.d)
    return np.asarray(v, dtype=np.float64)


def ph_term(lambdas, barrier: float, reference_pka: float, ph: float,
            temperature: float) -> np.ndarray:
    """
    V_pH(λ), the pH term (kJ/mol) of a λ coordinate whose state has
    ``reference_pka``, at each value of ``lambdas``, for the coordinate's
    barrier, the simulation ``ph`` and the reference ``temperature`` (K), as
    GROMACS 2021-beta1 constant-pH (commit 28807b1) computes it
    (``pHPotential``, constant_ph.cpp lines 137-144).

    It is 0 in the protonated well (λ ≈ 0) and R T ln(10) (pKa − pH) in the
    deprotonated one (λ ≈ 1); its step lies 2a inside the favoured well, with
    a the double-well parameter of the barrier.
    """
    p = double_well_parameters(barrier)
    x = np.asarray(lambdas, dtype=_F)
    pka, ph, temperature = _F(reference_pka), _F(ph), _F(temperature)
    if pka > ph:
        exp_arg = _F(-5) * p.st * (x - _TWO * p.a)
    else:
        exp_arg = _F(-5) * p.st * (x - _ONE + _TWO * p.a)
    # BOLTZ is a double, so the products and the division are taken in double;
    # std::exp(±expArg) and 1 + std::exp(±expArg) are floats
    height = MOLAR_GAS_CONSTANT * float(temperature) * float(_LN10) * float(pka - ph)
    with np.errstate(over="ignore"):
        exp_minus, exp_plus = _exp(-exp_arg), _exp(exp_arg)
        steep = height * exp_minus.astype(np.float64) / (_ONE + exp_minus).astype(np.float64)
        gentle = height / (_ONE + exp_plus).astype(np.float64)
    v = np.where(exp_arg > 5, steep, gentle).astype(_F)
    return np.asarray(v, dtype=np.float64)


def site_energy(lambdas, barrier: float, reference_pka: Sequence[float], ph: float,
                temperature: float) -> np.ndarray:
    """
    The barrier-dependent energy (kJ/mol) of one site: the sum, over its λ
    coordinates, of the double well and the pH term, as GROMACS 2021-beta1
    constant-pH (commit 28807b1, ``computeForces``, constant_ph.cpp lines
    944-972) adds them for each coordinate (one barrier per site, one
    reference pKa per coordinate).

    Args:
        lambdas: λ values of shape (..., n), the last axis the site's n
            coordinates in the order of ``reference_pka`` (n = 1 for an acid or a
            base, 3 for a histidine). A time series of a one-coordinate site
            is passed as ``lam[:, None]``.
        barrier: the site's barrier (kJ/mol).
        reference_pka: the reference pKa of each coordinate's state.
        ph: the simulation pH.
        temperature: the reference temperature (K).

    Raises:
        ValueError: if the last axis of ``lambdas`` is not one per reference pKa.
    """
    lambdas = np.asarray(lambdas, dtype=np.float64)
    if lambdas.ndim == 0 or lambdas.shape[-1] != len(reference_pka):
        raise ValueError(f"lambdas must have shape (..., {len(reference_pka)}), one value per "
                         f"λ coordinate of the site; got {lambdas.shape}.")
    total = np.zeros(lambdas.shape[:-1])
    for i, pka in enumerate(reference_pka):
        total = total + double_well(lambdas[..., i], barrier) + ph_term(
            lambdas[..., i], barrier, pka, ph, temperature)
    return total

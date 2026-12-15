"""
The λ potentials of GROMACS constant-pH (constant_ph_utils.potentials),
audited against the GROMACS C++ code itself.

tests/gromacs/constant_ph_potentials.cpp is an unmodified copy of the GROMACS
functions (dwpPotential, pHPotential, init_lambda_dwp; constant_ph.cpp lines
85-365 of GROMACS 2021-beta1 constant-pH, commit 28807b1 of
https://gitlab.com/gromacs-constantph/constantph) with a main() that prints
their results (see tests/gromacs_harness.py). The audit has three parts:

- **the copy is GROMACS's code**: its block has the md5 of the source's
  lines, and the copy, the port and the references page name the same
  GROMACS version and commit;
- **the port gives GROMACS's numbers**: against the tables the compiled copy
  wrote (always), and against the copy compiled and run now, on barriers,
  pKa, pH, temperatures and λ drawn at random (where a C++ compiler is
  installed, as on GitHub's runners);
- **the numbers are the physics the papers describe**: the barrier height,
  the wells at 0 and 1, the symmetry, the pH step at 2a, the share of
  frames an ideal double well leaves between the cutoffs.

Tolerances. The port repeats GROMACS's single-precision (float32) arithmetic
step by step, but takes exp and erf in double precision rounded to float,
where the C library's float versions can differ by one unit in the last place
(ULP). With GROMACS's own double-well parameters the energies are therefore
identical (pH term) or within 1 ULP (double well); the fitted parameters
differ by at most 1.5e-8, which moves the double well by at most 1e-5 kJ/mol
(kilojoules per mole) on −0.1 ≤ λ ≤ 1.1 and the steep pH step by at most
2e-5 kJ/mol (1e-5 kT). Two builds of GROMACS differ by more: with fused
multiply-add (-march=native) its own double well moves by up to 7.5e-4 kJ/mol.
"""

from pathlib import Path

import numpy as np
import pytest

import constant_ph_utils as cph
from constant_ph_utils import potentials
from tests import gromacs_harness as harness

DWP_TOL = 1e-5          # kJ/mol, double well, −0.1 ≤ λ ≤ 1.1
DWP_RTOL_WALLS = 1e-6   # relative, double well on the walls (λ beyond [−0.1, 1.1], V up to 10³)
PH_TOL = 2e-5           # kJ/mol, pH term
PARAMETER_TOL = 1e-7    # absolute, a b k d
F32 = np.float32

needs_compiler = pytest.mark.skipif(harness.compiler() is None, reason="no C++ compiler")


def _assert_energies(lam, barrier, pka, ph, temperature, gromacs_dwp, gromacs_ph):
    lam = np.asarray(lam, dtype=np.float64)
    dwp = potentials.double_well(lam, barrier)
    inside = (lam >= -0.1) & (lam <= 1.1)
    np.testing.assert_allclose(dwp[inside], gromacs_dwp[inside], rtol=0, atol=DWP_TOL)
    np.testing.assert_allclose(dwp[~inside], gromacs_dwp[~inside], rtol=DWP_RTOL_WALLS, atol=DWP_TOL)
    np.testing.assert_allclose(potentials.ph_term(lam, barrier, pka, ph, temperature), gromacs_ph,
                               rtol=0, atol=PH_TOL)


def _assert_parameters(rows):
    for row in rows:
        p = potentials.double_well_parameters(row[0])
        assert p.barrier == float(F32(row[0]))
        for name, value in zip(harness.PARAMETER_NAMES, row[1:]):
            got = getattr(p, name)
            if name in ("s", "f", "st", "m"):           # fixed: computed once, exactly
                assert got == F32(value), (row[0], name)
            else:
                assert abs(float(got) - float(F32(value))) <= PARAMETER_TOL, (row[0], name, got, value)
        assert p.converged


# ----------------------------------------------------- the copy is GROMACS ---

def test_copy_is_the_verbatim_gromacs_block():
    """The block of the copy has the md5 of constant_ph.cpp lines 85-365, and keeps the LGPL notice."""
    text = harness.SOURCE.read_text()
    assert harness.md5(harness.verbatim_block(text)) == harness.BLOCK_MD5
    assert "GNU Lesser General Public License" in "".join(text.splitlines(True)[:34])
    assert harness.SOURCE_MD5 in text


def test_every_place_names_the_gromacs_version():
    """
    The copy, its tables, the port and the references page all name the GROMACS
    version (2021-beta1) and the commit the code was taken from.
    """
    root = Path(__file__).parent.parent
    texts = {
        "copy": harness.SOURCE.read_text(),
        "parameters table": harness.PARAMETERS_TABLE.read_text(),
        "energies table": harness.ENERGIES_TABLE.read_text(),
        "port": potentials.__doc__,
        "references page": (root / "docs" / "reference-manual" / "README.md").read_text(),
    }
    for where, text in texts.items():
        assert f"GROMACS {harness.GROMACS_VERSION}" in text, where
        assert harness.COMMIT[:7] in text, where
    for name in ("_double_well32", "_parameters", "double_well", "ph_term", "site_energy"):
        doc = " ".join(getattr(potentials, name).__doc__.split())
        assert f"GROMACS {harness.GROMACS_VERSION}" in doc and harness.COMMIT[:7] in doc, name


# ------------------------------------------- against GROMACS's own numbers ---

def test_parameters_equal_the_gromacs_table():
    """init_lambda_dwp for 0-40 kJ/mol every 0.25 and off-grid barriers: s f st m exact, a b k d ≤ 1e-7."""
    rows = harness.read_table(harness.PARAMETERS_TABLE)
    assert len(rows) == len(harness.TABLE_BARRIERS)
    _assert_parameters(rows)


def test_energies_equal_the_gromacs_table():
    """dwpPotential and pHPotential at λ from −0.15 to 1.15, for 6 barriers, pKa above, below and at the pH."""
    table = harness.read_table(harness.ENERGIES_TABLE)
    for case in harness.ENERGY_CASES:
        rows = table[(np.abs(table[:, :4] - np.array(case)) < 1e-9).all(axis=1)]
        assert len(rows) == len(harness.ENERGY_LAMBDAS), case
        _assert_energies(rows[:, 4], *case, rows[:, 5], rows[:, 6])


def test_energy_functions_alone_are_gromacs_bit_for_bit():
    """
    Given GROMACS's own parameters, the port's double well is within 1 ULP of
    GROMACS's and its pH term is identical: what differences remain come from
    the fitted parameters.
    """
    params = {F32(r[0]): r[1:].astype(F32) for r in harness.read_table(harness.PARAMETERS_TABLE)}
    table = harness.read_table(harness.ENERGIES_TABLE)
    for case in harness.ENERGY_CASES:
        rows = table[(np.abs(table[:, :4] - np.array(case)) < 1e-9).all(axis=1)]
        p = params[F32(case[0])]
        lam = rows[:, 4].astype(F32)
        dwp = potentials._double_well32(lam, *p)
        assert np.all(np.abs(dwp - rows[:, 5].astype(F32)) <= np.spacing(np.abs(rows[:, 5].astype(F32)))), case
        gromacs = potentials.DoubleWellParameters(case[0], *p, iterations=0, converged=True)
        original = potentials.double_well_parameters
        try:
            potentials.double_well_parameters = lambda barrier: gromacs
            ph = potentials.ph_term(lam, *case)
        finally:
            potentials.double_well_parameters = original
        assert np.array_equal(ph.astype(F32), rows[:, 6].astype(F32)), case


@pytest.fixture(scope="module")
def gromacs(tmp_path_factory):
    """The copy, compiled now; returns (program, its working folder)."""
    folder = tmp_path_factory.mktemp("gromacs")
    return harness.build(folder), folder


#: How far the copy, compiled on another machine, may print from the committed
#: tables. Its single-precision exp and erf come from the C library, and two
#: versions of glibc can round them differently in the last bit: the fitted
#: parameters then differ by an ULP or two (1 seen on GitHub's Ubuntu 26.04
#: runner against glibc 2.39 here), which moves the energies by < 1e-5 kJ/mol.
PARAMETER_ULPS = 4
ENERGY_TOLERANCE = 2e-5          # kJ/mol: the port's own tolerance for the pH term


def _table_rows(text):
    return [line.split() for line in text.splitlines() if line.strip() and not line.startswith("#")]


@needs_compiler
def test_tables_are_what_the_compiled_copy_prints(gromacs):
    """
    The committed tables are the output of the copy: the same rows, barriers,
    cases and λ exactly, and every value within PARAMETER_ULPS float32 ULPs
    (parameters) or ENERGY_TOLERANCE (energies) of what the copy prints here.
    """
    program, folder = gromacs
    tables = ((harness.PARAMETERS_TABLE, harness.parameters_text(program, folder), 1),
              (harness.ENERGIES_TABLE, harness.energies_text(program, folder), 5))
    for path, text, keys in tables:
        committed, printed = _table_rows(path.read_text()), _table_rows(text)
        assert [r[:keys] for r in committed] == [r[:keys] for r in printed], \
            f"{path.name}: other rows; run python -m tests.gromacs_harness"
        a = np.array([r[keys:] for r in committed], dtype=np.float64)
        b = np.array([r[keys:] for r in printed], dtype=np.float64)
        assert a.shape == b.shape, f"{path.name}: other columns; run python -m tests.gromacs_harness"
        if path == harness.PARAMETERS_TABLE:
            ulps = np.abs(a - b) / np.spacing(np.maximum(np.abs(a), np.abs(b)).astype(np.float32))
            assert ulps.max() <= PARAMETER_ULPS, f"{path.name}: {ulps.max():g} ULPs apart"
        else:
            assert np.abs(a - b).max() <= ENERGY_TOLERANCE, f"{path.name}: {np.abs(a - b).max():g} kJ/mol apart"


@needs_compiler
def test_random_barriers_against_compiled_gromacs(gromacs):
    """init_lambda_dwp, run now, for barriers drawn at random between 0 and 40 kJ/mol."""
    program, folder = gromacs
    rng = np.random.default_rng(20261207)
    barriers = np.round(np.concatenate([rng.uniform(0, 40, 12), rng.uniform(0.3, 0.6, 3)]), 4)
    _assert_parameters(harness.run_parameters(program, barriers, folder))


@needs_compiler
def test_random_energies_against_compiled_gromacs(gromacs):
    """dwpPotential and pHPotential, run now, at random λ, barriers, pKa, pH and temperatures."""
    program, folder = gromacs
    rng = np.random.default_rng(7)
    for _ in range(8):
        case = (round(rng.uniform(0, 30), 3), round(rng.uniform(2, 12), 2),
                round(rng.uniform(2, 10), 2), round(rng.uniform(280, 330), 2))
        lam = np.round(rng.uniform(-0.2, 1.2, 150), 5)
        rows = harness.run_energies(program, case, lam, folder)
        _assert_energies(rows[:, 0], *case, rows[:, 1].astype(np.float64), rows[:, 2].astype(np.float64))


# ------------------------------------------------------------- the physics ---

def test_barrier_height_and_symmetry():
    """
    The double well rises by the barrier from its wells to λ = 0.5 (Aho et al.
    2022, SI eq S1), and is symmetric about 0.5.
    """
    lam = np.linspace(-0.1, 1.1, 24001)
    for barrier in (0.5, 1.0, 2.5, 5.0, 7.5, 10.0, 15.0, 22.5, 30.0, 40.0):
        v = potentials.double_well(lam, barrier)
        assert abs(potentials.double_well([0.5], barrier)[0] - v.min() - barrier) < 0.01, barrier
        np.testing.assert_allclose(v, v[::-1], rtol=1e-5, atol=1e-4)    # float32 λ and 1 − λ


def test_wells_are_where_init_lambda_dwp_puts_them():
    """
    init_lambda_dwp fits the left well so that its Boltzmann distribution, with
    kT = 1 kJ/mol over the λ where V ≤ 0, has mean 0 and width 0.02 within its
    tolerance of 0.005 (relative for the width), summed on its grid of 0.001.
    Recomputed here as an integral on a finer grid: within 0.005 and 1 %.
    """
    lam = np.arange(-0.2, 0.5, 1e-5)
    for barrier in (1.0, 5.0, 7.5, 15.0, 30.0):
        v = potentials.double_well(lam, barrier)
        w = np.where(v <= 0, np.exp(-v), 0.0)
        mean = (lam * w).sum() / w.sum()
        width = np.sqrt(((lam - mean) ** 2 * w).sum() / w.sum())
        assert abs(mean) <= 0.005 and abs(width - 0.02) / 0.02 <= 0.01, (barrier, mean, width)


def test_no_double_well_up_to_045():
    """
    GROMACS sets k = d = 0 when barrier − 1 < −0.55 in float: 0.45 kJ/mol and
    less leave only the walls, flat between them; 0.46 has wells.
    """
    for barrier in (0.0, 0.3, 0.45):
        p = potentials.double_well_parameters(barrier)
        assert (p.k, p.d) == (0, 0)
        assert np.abs(potentials.double_well(np.linspace(0.1, 0.9, 81), barrier)).max() < 1e-3
    assert potentials.double_well_parameters(0.46).k > 0


def test_ideal_double_well_leaves_the_documented_share_between_the_cutoffs():
    """
    The Boltzmann distribution of the double well alone, at 300 K, puts 17 %
    of λ between 0.2 and 0.8 for 7.5 kJ/mol and 30 % for 5.0 kJ/mol
    (protonation-states.md).
    """
    lam = np.linspace(-0.3, 1.3, 160001)
    kt = potentials.MOLAR_GAS_CONSTANT * 300.0
    for barrier, share in ((7.5, 0.1695), (5.0, 0.2989)):
        v = potentials.double_well(lam, barrier)
        w = np.exp(-(v - v.min()) / kt)
        inside = (lam > 0.2) & (lam < 0.8)
        assert abs(w[inside].sum() / w.sum() - share) < 5e-4, barrier


def test_ph_term_step():
    """
    The pH term is 0 at λ ≈ 0 and R T ln(10) (pKa − pH) at λ ≈ 1, with half of
    it at 2a when pKa > pH and at 1 − 2a when pKa < pH (Aho et al. 2022, SI
    eq S7); 2a is 0.087 at 7.5 kJ/mol and 0.073 at 5.0 (protonation-states.md),
    so the term changes with the barrier. At pKa = pH it is 0.
    """
    for barrier, two_a in ((7.5, 0.087), (5.0, 0.073)):
        a = float(potentials.double_well_parameters(barrier).a)
        assert round(2 * a, 3) == two_a
        for pka, ph, step in ((9.0, 6.0, 2 * a), (4.0, 6.0, 1 - 2 * a)):
            height = potentials.MOLAR_GAS_CONSTANT * 300.0 * np.log(10) * (pka - ph)
            ends = potentials.ph_term([-0.1, 1.1], barrier, pka, ph, 300.0)
            np.testing.assert_allclose(ends, [0.0, height], atol=1e-3 * abs(height))
            mid = potentials.ph_term([step], barrier, pka, ph, 300.0)[0]
            assert abs(mid - height / 2) < 1e-3 * abs(height), (barrier, pka)
    assert np.all(potentials.ph_term(np.linspace(-0.1, 1.1, 13), 7.5, 6.0, 6.0, 300.0) == 0)
    at_5, at_15 = (potentials.ph_term([0.1], b, 9.0, 6.0, 300.0)[0] for b in (5.0, 15.0))
    assert abs(at_5 - at_15) > 1.0


def test_site_energy_sums_its_coordinates():
    """
    A site's energy is the sum over its λ coordinates of double well and pH
    term, one barrier per site and one reference pKa per coordinate (a
    histidine: three); a time series of a one-coordinate site is lam[:, None].
    """
    rng = np.random.default_rng(3)
    his = rng.uniform(-0.1, 1.1, (50, 3))
    pka = (6.0, 6.53, 6.92)
    expected = sum(potentials.double_well(his[:, i], 7.5)
                   + potentials.ph_term(his[:, i], 7.5, pka[i], 6.0, 300.0) for i in range(3))
    np.testing.assert_array_equal(potentials.site_energy(his, 7.5, pka, 6.0, 300.0), expected)
    glu = his[:, 0]
    np.testing.assert_array_equal(potentials.site_energy(glu[:, None], 10.0, (4.25,), 6.0, 300.0),
                                  potentials.double_well(glu, 10.0) + potentials.ph_term(glu, 10.0, 4.25, 6.0, 300.0))
    with pytest.raises(ValueError, match=r"shape \(\.\.\., 3\)"):
        potentials.site_energy(glu, 7.5, pka, 6.0, 300.0)


def test_barrier_is_rounded_to_float_and_cached():
    """GROMACS stores a barrier as a float: 7.3 and float32(7.3) are one barrier, computed once."""
    assert potentials.double_well_parameters(7.3) is potentials.double_well_parameters(F32(7.3))
    assert potentials.double_well_parameters(7.5).barrier == 7.5
    assert cph.MOLAR_GAS_CONSTANT == pytest.approx(0.00831446261815324, rel=1e-15)   # CODATA 2018

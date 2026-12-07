"""
The λ double-well barrier estimate (cph-barrier), at function level.

The λ-dynamics settings of an mdp file (constant_ph_utils.mdp): the bundled
MD.mdp, synthetic files written by tests/synth.py, the GROMACS defaults and
key matching, every error, and the matching of atom sets to the sites of
lambdareference.dat.

The reference site (constant_ph_utils.barrier.ReferenceSite): its shares
against two independent integrals (SciPy's quad for a single-λ site; a plain
sum over the plane Σλ = 1 for a histidine), the tilt fit and back, the known
shares of the documentation, and every error.
"""

import warnings

import numpy as np
import pytest
from scipy.integrate import IntegrationWarning, quad

import constant_ph_utils as cph
from constant_ph_utils import mdp
from constant_ph_utils.barrier import ReferenceSite
from constant_ph_utils.potentials import MOLAR_GAS_CONSTANT, double_well, ph_term
from tests.conftest import REFERENCE_DATA
from tests.synth import basic_rows, mdp_text, table_rows

SYSTEM = REFERENCE_DATA / "GTR1I_IF_cph6"


def _sites(rows):
    """The sites of synthetic rows, as build_sites makes them from lambdareference.dat."""
    import pandas as pd
    table = pd.DataFrame(table_rows(rows))
    table["coordinateFile"] = [f"cphmd-coord-{c}.xvg" for c in table["coord"]]
    return cph.build_sites(table)


def _settings(tmp_path, text):
    path = tmp_path / "MD.mdp"
    path.write_text(text)
    return mdp.read_lambda_dynamics_settings(str(path))


# ------------------------------------------------------------- mdp settings ---

def test_bundled_mdp_settings():
    """
    The bundled MD.mdp: pH 6, 300 K, 77 titratable atom sets at 7.5 kJ/mol and
    the charge buffer last at 0; a histidine has three coordinates, one
    reference pKa per state (HSP 6.0, HSE 6.53, HSD 6.92) and initial λ 1 0 0.
    """
    s = mdp.read_lambda_dynamics_settings(str(SYSTEM / "MD.mdp"))
    assert (s.ph, s.temperature, len(s.atom_sets)) == (6.0, 300.0, 78)
    titratable = [a for a in s.atom_sets if not a.is_buffer]
    assert len(titratable) == 77 and {a.barrier for a in titratable} == {7.5}
    buffer = s.atom_sets[-1]
    assert (buffer.group_type, buffer.is_buffer, buffer.barrier, buffer.lambda_coords) == ("BUF", True, 0.0, (86,))
    his = s.atom_sets[10]
    assert (his.group_type, his.lambda_coords, his.reference_pka, his.initial_lambda) == \
        ("HSPT", (11, 12, 13), (6.0, 6.53, 6.92), (1.0, 0.0, 0.0))
    assert [a.reference_pka for a in titratable if a.group_type == "ASPT"][0] == (3.65,)


def test_bundled_sites_match_their_atom_sets():
    """Every site of lambdareference.dat has the atom set with its λ coordinates and its group type."""
    sites = cph.build_sites(cph.read_lambda_reference(str(SYSTEM / "lambdareference.dat")))
    s = mdp.read_lambda_dynamics_settings(str(SYSTEM / "MD.mdp"))
    atom_sets = mdp.site_atom_sets(s, sites)
    assert len(atom_sets) == len(sites) == 77
    for site, atom_set in zip(sites, atom_sets):
        assert atom_set.lambda_coords == tuple(site.lambda_coords) and atom_set.group_type == site.resname


def test_synthetic_mdp_numbers_coordinates_as_gromacs(tmp_path):
    """
    Atom sets are numbered in order, a histidine taking three coordinates: the
    coordinates of every site of tests/synth.py, with a barrier per site.
    """
    rows = basic_rows("A") + basic_rows("B")
    s = _settings(tmp_path, mdp_text(rows, ph=4.5, temperature=310.0, barrier=lambda i, row: 7.5 + i))
    assert (s.ph, s.temperature) == (4.5, 310.0)
    atom_sets = mdp.site_atom_sets(s, _sites(rows))
    assert [a.barrier for a in atom_sets] == [7.5 + i for i in range(len(rows))]
    assert [a.lambda_coords for a in atom_sets[:4]] == [(1,), (2,), (3, 4, 5), (6,)]


def test_keys_match_as_gromacs_matches_them(tmp_path):
    """Case does not matter, '-' and '_' are alike, and text after ';' is a comment."""
    rows = basic_rows("A")
    text = mdp_text(rows)
    odd = (text.replace("lambda-dynamics-simulation-ph = 6.0", "Lambda_Dynamics_Simulation_PH = 6.0 ; the pH")
               .replace("ref-t = 300.0", "REF_T = 300.0 310.0"))
    assert _settings(tmp_path, odd) == mdp.LambdaDynamicsSettings(
        str(tmp_path / "MD.mdp"), 6.0, 300.0, _settings(tmp_path, text).atom_sets)


def test_gromacs_defaults(tmp_path):
    """
    As in read_params.cpp of GROMACS 2021-beta1 constant-pH (commit 28807b1):
    no barrier means 7.5; a buffer has barrier 0
    whatever is written; no number of states means 1.
    """
    rows = [("ASPT", 10, "A", 1)]
    text = (mdp_text(rows).replace("lambda-dynamics-atom-set1-barrier = 7.5\n", "")
            .replace("lambda-dynamics-atom-set2-barrier = 0.0", "lambda-dynamics-atom-set2-barrier = 5.0")
            .replace("lambda-dynamics-group-type1-n-states = 1\n", ""))
    s = _settings(tmp_path, text)
    assert s.atom_sets[0].barrier == mdp.DEFAULT_BARRIER == 7.5
    assert s.atom_sets[0].lambda_coords == (1,)
    assert (s.atom_sets[1].is_buffer, s.atom_sets[1].barrier) == (True, 0.0)


@pytest.mark.parametrize("old, new, message", [
    ("lambda-dynamics = yes", "lambda-dynamics = no", "not a constant-pH run"),
    ("lambda-dynamics-simulation-ph = 6.0\n", "", "simulation-ph' is missing"),
    ("ref-t = 300.0\n", "", "'ref-t' is missing"),
    ("lambda-dynamics-atom-set1-name = ASPT", "lambda-dynamics-atom-set1-name = XYZT", "unknown|no 'lambda-dynamics-group-type"),
    ("lambda-dynamics-atom-set3-initial-lambda = 1.0 0.0 0.0", "lambda-dynamics-atom-set3-initial-lambda = 1.0", "1 initial λ for 3 state"),
    ("lambda-dynamics-group-type3-state-2-reference-pka = 6.53\n", "", "state-2-reference-pka' is missing"),
    ("ref-t = 300.0", "ref-t = 300.0\nref_t = 310.0", "given twice"),
    ("lambda-dynamics-group-type2-name = GLUT", "lambda-dynamics-group-type2-name = ASPT", "both named 'ASPT'"),
    ("lambda-dynamics-simulation-ph = 6.0", "lambda-dynamics-simulation-ph = six", "must be numbers"),
])
def test_mdp_errors(tmp_path, old, new, message):
    text = mdp_text(basic_rows("A"))
    assert old in text
    with pytest.raises(ValueError, match=message):
        _settings(tmp_path, text.replace(old, new))


def test_sites_must_match_their_atom_sets(tmp_path):
    """
    A site without an atom set, an atom set of another group type, or a
    different number of titratable atom sets: the mdp file is not of the
    system of lambdareference.dat.
    """
    rows = basic_rows("A")
    s = _settings(tmp_path, mdp_text(rows))
    with pytest.raises(ValueError, match="no atom set has the λ coordinates"):
        mdp.site_atom_sets(s, _sites(rows + [("GLUT", 99, "A", 1)]))
    with pytest.raises(ValueError, match="atom set 1 is ASPT, but its λ coordinates belong to GLUT"):
        mdp.site_atom_sets(s, _sites([("GLUT", 10, "A", 1)] + rows[1:]))
    with pytest.raises(ValueError, match="5 titratable atom sets, but 4 sites"):
        mdp.site_atom_sets(s, _sites(rows[:4]))
    swapped = [rows[0], rows[2], rows[1]] + rows[3:]          # the histidine before the glutamate
    with pytest.raises(ValueError, match="no atom set has the λ coordinates|belong to"):
        mdp.site_atom_sets(s, _sites(swapped))


# ----------------------------------------------------------- reference site ---

HIS_PKA = (6.0, 6.53, 6.92)   # bundled MD.mdp, states 1-3 of HSPT


def _energy(lam, barrier, pka, ph, temperature, tilt):
    lam = np.asarray(lam, dtype=float)
    return double_well(lam, barrier) + ph_term(lam, barrier, pka, ph, temperature) + tilt * lam


def _quad_shares(pka, ph, temperature, barrier, tilt):
    """Single-λ site by adaptive quadrature: (protonated, deprotonated), unassigned."""
    kT = MOLAR_GAS_CONSTANT * temperature
    lowest = _energy(np.linspace(-0.3, 1.3, 1601), barrier, pka, ph, temperature, tilt).min()

    def density(x):
        return float(np.exp(-(_energy([x], barrier, pka, ph, temperature, tilt)[0] - lowest) / kT))

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", IntegrationWarning)   # the float32 energies are steps of 1 ULP
        parts = [quad(density, a, b, epsabs=0, epsrel=1e-11, limit=500)[0]
                 for a, b in ((-0.3, 0.2), (0.2, 0.8), (0.8, 1.3))]
    total = sum(parts)
    return np.array([parts[0], parts[2]]) / total, parts[1] / total


def _plane_sum(pkas, ph, temperature, barrier, tilts, first, second, cutoff, spacing=0.001):
    """
    Midpoint sum of Π exp(−E_k/kT) over the plane Σλ = 1, the variables λ_first
    and λ_second (the third from the sum), counting only λ_first > cutoff if
    given: the cutoff falls on a cell edge.
    """
    kT = MOLAR_GAS_CONSTANT * temperature
    third = 3 - first - second
    x = np.arange(-0.3 + spacing / 2, 1.3, spacing)
    e_first = _energy(x, barrier, pkas[first], ph, temperature, tilts[first])
    e_second = _energy(x, barrier, pkas[second], ph, temperature, tilts[second])
    total = 0.0
    for start in range(0, len(x), 400):
        lam_first = x[start:start + 400, None]
        lam_third = 1 - lam_first - x[None, :]
        inside = (lam_third > -0.3) & (lam_third < 1.3)
        e_third = np.full(lam_third.shape, np.inf)
        e_third[inside] = _energy(lam_third[inside], barrier, pkas[third], ph, temperature, tilts[third])
        weight = np.exp(-(e_first[start:start + 400, None] + e_second[None, :] + e_third) / kT)
        if cutoff is not None:
            weight = weight * (lam_first > cutoff)
        total += weight.sum()
    return total


@pytest.mark.parametrize("pka, ph, temperature, barrier, tilt", [
    (4.25, 6.0, 300.0, 7.5, 9.0),     # Glu at pH 6, tilted to about 50 %
    (9.5, 6.0, 310.0, 5.0, -3.0),
    (6.0, 6.0, 300.0, 12.0, 1.5),
])
def test_reference_site_equals_quadrature(pka, ph, temperature, barrier, tilt):
    """A single-λ site: its shares equal those of adaptive quadrature within 1e-5 (relative)."""
    expected, expected_unassigned = _quad_shares(pka, ph, temperature, barrier, tilt)
    shares, unassigned = ReferenceSite([pka], ph, temperature, barrier).probabilities([tilt])
    np.testing.assert_allclose(shares, expected, rtol=1e-5)
    assert unassigned == pytest.approx(expected_unassigned, rel=1e-5)


@pytest.mark.parametrize("tilts", [(0.0, 0.0, 0.0), (0.0, -3.0, -5.2)])
def test_reference_histidine_equals_a_sum_over_the_plane(tilts):
    """
    A histidine: its state shares (λ_k > 0.8) and unassigned share equal a plain
    sum over the plane Σλ = 1 within 1e-4 (relative); each state's share is
    summed over its own λ, so that the cutoff falls on cell edges.
    """
    args = (HIS_PKA, 6.0, 300.0, 7.5, tilts)
    total = _plane_sum(*args, 0, 1, None)
    expected = np.array([_plane_sum(*args, k, (k + 1) % 3, 0.8) for k in range(3)]) / total
    shares, unassigned = ReferenceSite(HIS_PKA, 6.0, 300.0).probabilities(tilts)
    np.testing.assert_allclose(shares, expected, rtol=1e-4)
    assert unassigned == pytest.approx(1 - expected.sum(), rel=1e-4)


def test_reference_site_grid_has_converged():
    """The default grid spacing (0.0005) gives the shares of a 5 times finer grid within 1e-6 (relative)."""
    for pkas, populations in (([4.25], [0.5, 0.5]), (HIS_PKA, [0.5, 0.3, 0.2])):
        coarse, fine = (ReferenceSite(pkas, 6.0, 300.0, grid_spacing=s) for s in (0.0005, 0.0001))
        tilts = coarse.fit_tilts(populations)
        assert coarse.probabilities(tilts)[1] == pytest.approx(fine.probabilities(tilts)[1], rel=1e-6)


def test_histidine_tilts_matter_only_by_their_differences():
    """
    The three λ of a histidine add up to 1, so adding the same amount to its
    three tilts adds a constant energy and changes no share, however large.
    """
    site = ReferenceSite(HIS_PKA, 6.0, 300.0)
    tilts = np.array([0.0, -2.98, -5.2])
    shares, unassigned = site.probabilities(tilts)
    for shift in (-50.0, 10.0, 50.0):
        shifted, shifted_unassigned = site.probabilities(tilts + shift)
        np.testing.assert_allclose(shifted, shares, rtol=1e-10)
        assert shifted_unassigned == pytest.approx(unassigned, rel=1e-9)


@pytest.mark.parametrize("pkas, populations", [
    ([4.25], [0.5, 0.5]), ([4.25], [0.999, 0.001]), ([10.4], [0.03, 0.97]), ([3.65], [0.2, 0.8]),
    (HIS_PKA, [1 / 3, 1 / 3, 1 / 3]), (HIS_PKA, [0.9, 0.05, 0.05]), (HIS_PKA, [0.1, 0.3, 0.6]),
    (HIS_PKA, [0.01, 0.98, 0.01]),
])
def test_tilt_fit_round_trip(pkas, populations):
    """The fitted tilts give back the populations (shares among the assigned frames) within 1e-8."""
    site = ReferenceSite(pkas, 6.0, 300.0)
    tilts = site.fit_tilts(populations)
    shares, unassigned = site.probabilities(tilts)
    np.testing.assert_allclose(shares / shares.sum(), populations, rtol=0, atol=1e-8)
    assert 0 < unassigned < 1
    if len(pkas) == 3:
        assert tilts[0] == 0.0


def test_reference_shares_of_the_documentation():
    """
    The shares quoted in the docs, at 300 K: the double well alone (pKa = pH,
    50 %) leaves 16.9 % unassigned at 7.5 kJ/mol and 29.9 % at 5.0, with no
    tilt; a Glu (pKa 4.25) at 50 % leaves 13.8 % at pH 4.5 but 3.9 % at pH 6;
    a histidine at pH 6 between 1 and 2.5 %.
    """
    for barrier, expected in ((7.5, 0.1695), (5.0, 0.2989)):
        site = ReferenceSite([6.0], 6.0, 300.0, barrier)
        assert site.unassigned_share([0.5, 0.5]) == pytest.approx(expected, abs=5e-4)
        assert abs(site.fit_tilts([0.5, 0.5])[0]) < 1e-4
    assert ReferenceSite([4.25], 4.5, 300.0).unassigned_share([0.5, 0.5]) == pytest.approx(0.1376, abs=5e-4)
    assert ReferenceSite([4.25], 6.0, 300.0).unassigned_share([0.5, 0.5]) == pytest.approx(0.0388, abs=5e-4)
    histidine = ReferenceSite(HIS_PKA, 6.0, 300.0)
    for populations in ([1 / 3] * 3, [0.9, 0.05, 0.05], [0.1, 0.3, 0.6]):
        assert 0.01 < histidine.unassigned_share(populations) < 0.025


def test_reference_share_falls_with_the_barrier_and_the_distance_to_the_ph():
    """A Glu at 50 %: less unassigned at a higher barrier, and the farther its pKa from the pH."""
    by_barrier = [ReferenceSite([4.25], 6.0, 300.0, b).unassigned_share([0.5, 0.5]) for b in (5.0, 7.5, 10.0)]
    by_ph = [ReferenceSite([4.25], ph, 300.0).unassigned_share([0.5, 0.5]) for ph in (4.25, 5.0, 6.0, 7.0)]
    assert by_barrier == sorted(by_barrier, reverse=True)
    assert by_ph == sorted(by_ph, reverse=True)


def test_reference_site_cutoffs_and_clipping():
    """
    Stricter cutoffs (0.1, 0.9) leave more frames unassigned; populations are
    normalised (any scale) and clipped to [1e-4, 1 − 1e-4], so a state never
    seen gives a finite tilt; a tilt that favours λ = 1 is negative.
    """
    site = ReferenceSite([4.25], 6.0, 300.0)
    strict = ReferenceSite([4.25], 6.0, 300.0, protonated_below=0.1, deprotonated_above=0.9)
    assert strict.unassigned_share([0.5, 0.5]) > site.unassigned_share([0.5, 0.5])
    assert site.unassigned_share([2, 2]) == pytest.approx(site.unassigned_share([0.5, 0.5]), rel=1e-12)
    np.testing.assert_allclose(site.fit_tilts([1, 0]), site.fit_tilts([1 - 1e-4, 1e-4]), rtol=1e-10)
    assert np.isfinite(site.fit_tilts([0, 1])[0])
    neutral = ReferenceSite([6.0], 6.0, 300.0)
    assert neutral.fit_tilts([0.2, 0.8])[0] < 0 < neutral.fit_tilts([0.8, 0.2])[0]


@pytest.mark.parametrize("call, message", [
    (lambda: ReferenceSite([], 6.0, 300.0), "reference_pka"),
    (lambda: ReferenceSite([4.25], 6.0, 300.0, protonated_below=0.8, deprotonated_above=0.2), "cutoffs"),
    (lambda: ReferenceSite([4.25], 6.0, 300.0, grid_spacing=0.0003), "grid_spacing"),
    (lambda: ReferenceSite([4.25], 6.0, 0.0), "positive"),
    (lambda: ReferenceSite([4.25], 6.0, 300.0).fit_tilts([0.5, 0.3, 0.2]), "2 values"),
    (lambda: ReferenceSite(HIS_PKA, 6.0, 300.0).fit_tilts([0.5, 0.5]), "3 values"),
    (lambda: ReferenceSite([4.25], 6.0, 300.0).fit_tilts([0.5, np.nan]), "finite"),
    (lambda: ReferenceSite([4.25], 6.0, 300.0).fit_tilts([0.5, -0.1]), "non-negative"),
    (lambda: ReferenceSite([4.25], 6.0, 300.0).fit_tilts([0, 0]), "not all zero"),
    (lambda: ReferenceSite(HIS_PKA, 6.0, 300.0).probabilities([0.0, 1.0]), "tilts needs 3"),
])
def test_reference_site_errors(call, message):
    with pytest.raises(ValueError, match=message):
        call()

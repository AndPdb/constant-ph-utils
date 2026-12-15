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

Reweighting (constant_ph_utils.barrier.reweight): frames drawn at random
(fixed seeds) from the exact density of the reference site at 7.5 kJ/mol,
reweighted to 10, 15 and 20, give the shares of the reference site at those
barriers within four standard errors; weights from the double well alone,
without the pH term, miss them (the negative control). At the simulated
barrier the weights are all 1. The clean states of every site of the bundled
replicas agree with site_frame_counts and site_states; and every error.

The check, K and the predictions (cph.allowance, check_site,
calibrate_k, predict_barrier): hand-computed cases of the allowance and its
floor, the excess with replicas weighted equally and its standard error over
replicas, both clear levels, the healthy filter, K against a known
distribution and both of its stops, the predicted barrier up and down, its
interval and per-replica values, and the data reach (including a replica
without clean frames).
"""

import warnings

import numpy as np
import pytest
from scipy.integrate import IntegrationWarning, quad

import constant_ph_utils as cph
from constant_ph_utils import mdp
from constant_ph_utils.barrier import (ReferenceSite, ReweightedCurve, reweight, reweight_site,
                                       site_clean_states, site_lambdas)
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


def test_replace_barriers_changes_only_the_barrier_values(tmp_path):
    """
    The named atom sets get their new barrier; every other line, the buffer
    and the atom sets not named included, stays byte for byte; reading the
    result back gives the new barriers.
    """
    rows = basic_rows("A")
    text = mdp_text(rows)
    out = mdp.replace_barriers(text, {1: 9.0, 3: 12.5}, header="round 2")
    old_lines, new_lines = text.splitlines(), out.splitlines()
    assert new_lines[0] == "; round 2" and len(new_lines) == len(old_lines) + 1
    changed = [(a, b) for a, b in zip(old_lines, new_lines[1:]) if a != b]
    assert changed == [("lambda-dynamics-atom-set1-barrier = 7.5", "lambda-dynamics-atom-set1-barrier = 9"),
                       ("lambda-dynamics-atom-set3-barrier = 7.5", "lambda-dynamics-atom-set3-barrier = 12.5")]
    s = _settings(tmp_path, out)
    assert [a.barrier for a in s.atom_sets] == [9.0, 7.5, 12.5, 7.5, 7.5, 0.0]
    assert mdp.replace_barriers(text, {}) == text


def test_replace_barriers_keeps_how_the_line_is_written():
    """The key as written, the spaces, a comment, CRLF line ends; atom set 1 is not atom set 10."""
    text = ("Lambda_Dynamics_Atom_Set1_Barrier   =   7.5   ; first\r\n"
            "lambda-dynamics-atom-set10-barrier = 3\r\n")
    out = mdp.replace_barriers(text, {1: 10.0})
    assert out == ("Lambda_Dynamics_Atom_Set1_Barrier   =   10   ; first\r\n"
                   "lambda-dynamics-atom-set10-barrier = 3\r\n")
    assert mdp.replace_barriers("lambda-dynamics-atom-set2-barrier=5", {2: 6}) == \
        "lambda-dynamics-atom-set2-barrier=6\n"


def test_replace_barriers_adds_a_missing_barrier_line(tmp_path):
    """An atom set without a barrier (GROMACS's 7.5) gets one after its last line."""
    rows = basic_rows("A")
    text = mdp_text(rows).replace("lambda-dynamics-atom-set2-barrier = 7.5\n", "")
    out = mdp.replace_barriers(text, {2: 11.0})
    lines = out.splitlines()
    i = lines.index("lambda-dynamics-atom-set2-barrier = 11")
    assert lines[i - 1] == "lambda-dynamics-atom-set2-index-group-name = LAMBDA2"
    assert lines[i + 1].startswith("lambda-dynamics-atom-set3-")
    assert _settings(tmp_path, out).atom_sets[1].barrier == 11.0


@pytest.mark.parametrize("text, barriers, message", [
    ("lambda-dynamics-atom-set1-barrier = 7.5\n", {2: 9.0}, "no atom set 2"),
    ("lambda-dynamics-atom-set1-barrier =\n", {1: 9.0}, "line 1: the barrier of atom set 1 has no value"),
    ("lambda-dynamics-atom-set1-barrier = 7.5\nlambda_dynamics_atom_set1_barrier = 8\n", {1: 9.0},
     "line 2: the barrier of atom set 1 is given twice"),
])
def test_replace_barriers_errors(text, barriers, message):
    with pytest.raises(ValueError, match=message):
        mdp.replace_barriers(text, barriers)


def test_replace_barriers_on_the_bundled_mdp(tmp_path):
    """Seven new barriers in the bundled MD.mdp: seven lines change, and read back."""
    text = (SYSTEM / "MD.mdp").read_text()
    new = {5: 12.5, 34: 11.0, 42: 9.0, 43: 11.5, 56: 11.5, 64: 11.0, 69: 9.0}
    out = mdp.replace_barriers(text, new)
    changed = [(a, b) for a, b in zip(text.splitlines(), out.splitlines()) if a != b]
    assert len(changed) == 7 and len(out.splitlines()) == len(text.splitlines())
    s = _settings(tmp_path, out)
    assert {a.number: a.barrier for a in s.atom_sets if a.number in new} == new
    assert all(a.barrier == 7.5 for a in s.atom_sets if a.number not in new and not a.is_buffer)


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


# -------------------------------------------------------------- reweighting ---

def _draw(site, tilts, frames, seed):
    """
    Frames drawn from the exact density of the reference site with these tilts:
    a grid point with probability proportional to exp(−E/kT), then a uniform
    jitter within its cell. A histidine is drawn on its plane Σλ = 1, from a
    grid of λ_1 and λ_2 with λ_3 = 1 − λ_1 − λ_2.
    """
    rng = np.random.default_rng(seed)
    h = site.lambdas[1] - site.lambdas[0]
    factors = site._factors(np.asarray(tilts, dtype=float))
    if site.n_coordinates == 1:
        p = factors[0] / factors[0].sum()
        lam = site.lambdas[rng.choice(p.size, frames, p=p)] + rng.uniform(-h / 2, h / 2, frames)
        return lam[:, None]
    n = site.lambdas.size
    third = site._index_of_one - np.add.outer(np.arange(n), np.arange(n))   # index of λ_3
    inside = (third >= 0) & (third < n)
    p = np.where(inside, np.outer(factors[0], factors[1]) * factors[2][np.clip(third, 0, n - 1)], 0.0).ravel()
    i, j = np.unravel_index(rng.choice(p.size, frames, p=p / p.sum()), (n, n))
    l1 = site.lambdas[i] + rng.uniform(-h / 2, h / 2, frames)
    l2 = site.lambdas[j] + rng.uniform(-h / 2, h / 2, frames)
    return np.column_stack([l1, l2, 1 - l1 - l2])


def _states(lambdas):
    """The clean states of λ (frames, n), by the rule of site_clean_states."""
    return site_clean_states(tuple(range(lambdas.shape[1])), {k: np.column_stack(
        [np.zeros(len(lambdas)), lambdas[:, k]]) for k in range(lambdas.shape[1])})


REWEIGHT_CASES = [  # reference pKa, pH, populations, grid spacing of the draw
    ((4.25,), 4.5, (0.5, 0.5), 0.0005),
    ((4.25,), 6.0, (0.3, 0.7), 0.0005),
    ((10.4,), 6.0, (0.6, 0.4), 0.0005),
    (HIS_PKA, 6.0, (0.3, 0.4, 0.3), 0.002),
]


@pytest.mark.parametrize("pka, ph, populations, spacing", REWEIGHT_CASES)
def test_reweighting_gives_the_reference_site_at_other_barriers(pka, ph, populations, spacing):
    """
    200 000 frames of the reference site at 7.5 kJ/mol, reweighted to 10, 15
    and 20, give its unassigned share and populations at those barriers (same
    tilts) within four standard errors, with Kish's effective frames (kish_neff × frames).
    """
    tilts = ReferenceSite(pka, ph, 300.0).fit_tilts(populations)
    lam = _draw(ReferenceSite(pka, ph, 300.0, grid_spacing=spacing), tilts, 200_000, seed=11)
    barriers = [7.5, 10.0, 15.0, 20.0]
    curve = reweight(lam, _states(lam), 7.5, barriers, pka, ph, 300.0)
    assert curve.frames == 200_000 and curve.barrier == 7.5
    for j, barrier in enumerate(barriers):
        p, unassigned = ReferenceSite(pka, ph, 300.0, barrier=barrier).probabilities(tilts)
        p = p / p.sum()
        n_eff = curve.kish_neff[j] * curve.frames
        assert abs(curve.unassigned_share[j] - unassigned) < 4 * np.sqrt(unassigned * (1 - unassigned) / n_eff) + 1e-6
        se = np.sqrt(p * (1 - p) / (n_eff * (1 - unassigned)))
        assert np.all(np.abs(curve.populations[j] - p) < 4 * se), (barrier, curve.populations[j], p)
    assert curve.kish_neff[0] == pytest.approx(1.0, abs=1e-12)
    assert np.all(np.diff(curve.kish_neff) < 0)


@pytest.mark.parametrize("pka, ph, populations, spacing, frames", [
    ((4.25,), 6.0, (0.5, 0.5), 0.0005, 100_000),
    (HIS_PKA, 8.0, (0.3, 0.4, 0.3), 0.002, 400_000),
])
def test_reweighting_needs_the_ph_term(pka, ph, populations, spacing, frames):
    """
    The negative control: weights from the double well alone, without the pH
    term, give populations at 15 kJ/mol more than six standard errors from the
    reference site's; the full weights stay within four.
    """
    tilts = ReferenceSite(pka, ph, 300.0).fit_tilts(populations)
    lam = _draw(ReferenceSite(pka, ph, 300.0, grid_spacing=spacing), tilts, frames, seed=12)
    states = _states(lam)
    p, unassigned = ReferenceSite(pka, ph, 300.0, barrier=15.0).probabilities(tilts)
    p = p / p.sum()
    curve = reweight(lam, states, 7.5, [15.0], pka, ph, 300.0)
    se = np.sqrt(p * (1 - p) / (curve.kish_neff[0] * frames * (1 - unassigned)))
    assert np.all(np.abs(curve.populations[0] - p) < 4 * se)
    log_w = -sum(double_well(lam[:, k], 15.0) - double_well(lam[:, k], 7.5)
                 for k in range(len(pka))) / (MOLAR_GAS_CONSTANT * 300.0)
    w = np.exp(log_w - log_w.max())
    wrong = np.array([w[states == k].sum() for k in range(len(p))])
    wrong = wrong / wrong.sum()
    assert np.max(np.abs(wrong - p) / se) > 6


def test_reweighting_at_the_simulated_barrier_counts_frames():
    """
    At B0 every weight is 1: the shares are plain counts and kish_neff is 1.
    A state that no frame has gives population 0; a replica with no assigned
    frame gives NaN populations.
    """
    lam = np.array([[0.1], [0.5], [0.9], [0.95], [0.3]])
    curve = reweight(lam, _states(lam), 7.5, [7.5, 12.0], (4.25,), 6.0, 300.0)
    assert curve.unassigned_share[0] == pytest.approx(2 / 5, abs=1e-15)
    np.testing.assert_allclose(curve.populations[0], [1 / 3, 2 / 3], atol=1e-15)
    assert curve.kish_neff[0] == pytest.approx(1.0, abs=1e-15) and curve.kish_neff[1] < 1
    his = np.array([[0.9, 0.05, 0.05], [0.5, 0.5, 0.0], [0.05, 0.9, 0.05]])
    curve = reweight(his, _states(his), 7.5, [7.5], HIS_PKA, 6.0, 300.0)
    np.testing.assert_allclose(curve.populations[0], [0.5, 0.5, 0.0], atol=1e-15)
    middle = np.array([[0.5], [0.6]])
    curve = reweight(middle, _states(middle), 7.5, [7.5, 10.0], (4.25,), 6.0, 300.0)
    assert np.all(np.isnan(curve.populations)) and np.all(curve.unassigned_share == 1.0)


def test_histidine_clean_states_keep_the_tautomers_apart():
    """
    State k − 1 when λ_k alone is above 0.8; unassigned when none is (or, off
    the plane, two are). Single λ: 0 below 0.2, 1 above 0.8, −1 at the cutoffs.
    """
    his = np.array([[0.9, 0.05, 0.05], [0.05, 0.9, 0.05], [0.0, 0.1, 0.9], [0.5, 0.25, 0.25],
                    [0.85, 0.85, -0.7]])
    np.testing.assert_array_equal(_states(his), [0, 1, 2, -1, -1])
    single = np.array([[-0.1], [0.2], [0.5], [0.8], [1.05]])
    np.testing.assert_array_equal(_states(single), [0, -1, -1, -1, 1])
    strict = site_clean_states((0,), {0: np.column_stack([np.zeros(3), [0.15, 0.5, 0.85]])}, 0.1, 0.9)
    np.testing.assert_array_equal(strict, [-1, -1, -1])


@pytest.fixture(scope="module")
def bundled_replicas():
    table = cph.read_lambda_reference(str(SYSTEM / "lambdareference.dat"))
    sites = cph.build_sites(table)
    coords = [c for site in sites for c in site.lambda_coords]
    files = dict(zip(table["coord"], table["coordinateFile"]))
    return sites, [cph.XVGData(str(SYSTEM / f"MD{r}" / "analysis"), lambda_coords=coords, num_threads=4,
                               filenames={c: files[c] for c in coords}) for r in (1, 2, 3)]


def test_clean_states_agree_with_the_frame_counts(bundled_replicas):
    """
    Every site of MD1-MD3: a frame is assigned exactly where site_states
    assigns it, the protonated state (0) is the protonated count of
    site_frame_counts, and a histidine's states 2 and 3 together are its
    deprotonated count.
    """
    sites, replicas = bundled_replicas
    histidines = 0
    for data in replicas:
        for site in sites:
            states = site_clean_states(site, data)
            prot, deprot = cph.site_frame_counts(site, data)
            np.testing.assert_array_equal(states >= 0, cph.site_states(site, data) >= 0)
            np.testing.assert_array_equal(states == 0, prot == 1)
            np.testing.assert_array_equal(states >= 1, deprot == 1)
            assert site_lambdas(site, data).shape == (len(states), len(site.lambda_coords))
            histidines += site.multistate and bool(np.any(states == 2))
    assert histidines > 0


def test_reweight_site_reads_the_replica(bundled_replicas):
    """reweight_site equals reweight on site_lambdas and site_clean_states."""
    sites, replicas = bundled_replicas
    for site in (sites[0], next(s for s in sites if s.multistate)):
        pka = HIS_PKA if site.multistate else (10.4,)        # sites[0] is a Lys
        a = reweight_site(site, replicas[1], 7.5, [7.5, 9.0], pka, 6.0, 300.0)
        b = reweight(site_lambdas(site, replicas[1]), site_clean_states(site, replicas[1]),
                     7.5, [7.5, 9.0], pka, 6.0, 300.0)
        for name in ("unassigned_share", "populations", "kish_neff"):
            np.testing.assert_array_equal(getattr(a, name), getattr(b, name))


@pytest.mark.parametrize("call, message", [
    (lambda: reweight(np.zeros((0, 1)), [], 7.5, [8.0], (4.25,), 6.0, 300.0), "no frames"),
    (lambda: reweight(np.zeros((3, 1)), [0, 1], 7.5, [8.0], (4.25,), 6.0, 300.0), "one value per frame"),
    (lambda: reweight(np.zeros((2, 1)), [0, 2], 7.5, [8.0], (4.25,), 6.0, 300.0), "between -1 and 1"),
    (lambda: reweight(np.zeros((2, 3)), [0, 3], 7.5, [8.0], HIS_PKA, 6.0, 300.0), "between -1 and 2"),
    (lambda: reweight(np.zeros((2, 1)), [0, 1], 7.5, [8.0], HIS_PKA, 6.0, 300.0), "shape"),
    (lambda: reweight(np.zeros((2, 1)), [0, 1], 7.5, [8.0], (4.25,), 6.0, 0.0), "positive"),
    (lambda: site_clean_states((0,), {0: np.zeros((2, 2))}, 0.8, 0.2), "cutoff"),
])
def test_reweight_errors(call, message):
    with pytest.raises(ValueError, match=message):
        call()


# ------------------------------------------------- the check: allowance, excess ---

def test_allowance_is_k_times_the_reference_share_above_the_floor():
    np.testing.assert_allclose(cph.allowance([0.01, 0.04, 0.2], 1.5), [0.05, 0.06, 0.3])
    np.testing.assert_allclose(cph.allowance([0.01, 0.04], 1.5, floor=0.0), [0.015, 0.06])
    for k, floor in ((0.0, 0.05), (1.5, 1.0), (1.5, -0.1)):
        with pytest.raises(ValueError, match="allowance needs"):
            cph.allowance([0.1], k, floor)


def test_site_excess_by_hand():
    """
    Replicas weighted equally; the standard error is s/√n over replicas;
    several barriers at once give one excess per barrier.
    """
    f, a = [0.20, 0.10, 0.12], [0.05, 0.06, 0.05]
    e = np.array([0.15, 0.04, 0.07])
    result = cph.site_excess(f, a)
    assert result.excess == pytest.approx(e.mean())
    assert result.standard_error == pytest.approx(e.std(ddof=1) / np.sqrt(3))
    np.testing.assert_allclose(result.by_replica, e)
    two = cph.site_excess(np.column_stack([f, f]), np.column_stack([a, np.full(3, 0.2)]))
    np.testing.assert_allclose(two.excess, [e.mean(), e.mean() + np.mean(a) - 0.2])
    np.testing.assert_allclose(two.standard_error, [e.std(ddof=1) / np.sqrt(3), np.std(f, ddof=1) / np.sqrt(3)])


def test_check_site_verdicts_and_levels():
    """
    PASS at excess <= 0, FAIL above; clear beyond t × SE, t = 2.920 (95 %) or
    1.886 (90 %) for three replicas: an excess of 2.5 SE is clear at 90 % only.
    """
    f = np.array([0.10, 0.12, 0.14])
    se = np.std(f, ddof=1) / np.sqrt(3)
    allowance = f.mean() - 2.5 * se
    strict = cph.check_site(f, [allowance] * 3)
    loose = cph.check_site(f, [allowance] * 3, level=0.90)
    assert strict.verdict == loose.verdict == "FAIL"
    assert strict.t == pytest.approx(2.920, abs=1e-3) and loose.t == pytest.approx(1.886, abs=1e-3)
    assert not strict.clear and loose.clear
    passing = cph.check_site([0.01, 0.02, 0.015], [0.05] * 3)
    assert passing.verdict == "PASS" and passing.clear
    assert cph.check_site([0.05, 0.05], [0.05, 0.05]).verdict == "PASS"
    with pytest.raises(ValueError, match="at least 2 replicas"):
        cph.check_site([0.2], [0.05])
    with pytest.raises(ValueError, match="level"):
        cph.check_site(f, [0.05] * 3, level=0.4)
    with pytest.raises(ValueError, match="shape"):
        cph.check_site(f, [0.05] * 2)


# ------------------------------------------------------------------------- K ---

def test_healthy_filter():
    """Each limit, and a histidine or a single replica, excludes a site."""
    good = dict(unassigned_share=[0.10, 0.12, 0.11], protonated_share=[0.5, 0.55, 0.52],
                reference_share=[0.03, 0.03, 0.03])
    assert cph.is_healthy(**good)
    assert not cph.is_healthy(**good, multistate=True)
    bad = [dict(unassigned_share=[0.6, 0.6, 0.6]), dict(unassigned_share=[0.0, 0.0, 0.0]),
           dict(unassigned_share=[0.05, 0.25, 0.1]), dict(protonated_share=[0.4, 0.55, 0.5]),
           dict(protonated_share=[0.01, 0.01, 0.01]), dict(protonated_share=[0.99, 0.99, 0.99]),
           dict(reference_share=[0.0, 0.0, 0.0]), dict(protonated_share=[0.5, np.nan, 0.5]),
           dict(unassigned_share=[0.1], protonated_share=[0.5], reference_share=[0.03])]
    for change in bad:
        assert not cph.is_healthy(**{**good, **change}), change


def test_k_by_hand_and_against_a_known_distribution():
    """
    K = exp(median(ln r) + 1.645 × 1.4826 × MAD(ln r)), by hand on eleven
    ratios; on 2000 log-normal ratios (σ = 0.3) it is near exp(1.645 × 0.3)
    and between its own 5 % and 95 % points; the same seed gives the same K;
    one outlier among eleven does not move it.
    """
    logs = np.array([-0.5, -0.3, -0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2, 0.3, 0.5])
    result = cph.calibrate_k(np.exp(logs))
    mad = np.median(np.abs(logs))
    assert result.k == pytest.approx(np.exp(1.6448536 * 1.4826022 * mad), rel=1e-6)
    assert (result.n_sites, result.median_ratio, result.quantile) == (11, pytest.approx(1.0), 0.95)
    assert result.low <= result.k <= result.high
    outlier = cph.calibrate_k(np.exp([0.0] * 10 + [2.0]))     # a failing site among the healthy ones
    assert outlier.k == pytest.approx(1.0, abs=1e-12)               # moves neither the median nor the MAD
    ratios = np.exp(np.random.default_rng(3).normal(0.0, 0.3, 2000))
    result = cph.calibrate_k(ratios)
    assert result.k == pytest.approx(np.exp(1.645 * 0.3), rel=0.05)
    assert result.low <= result.k <= result.high and result.high - result.low < 0.2
    assert cph.calibrate_k(ratios) == result


def test_k_stops():
    """Fewer than ten healthy sites, or a median ratio outside 0.75-1.33, stop K."""
    with pytest.raises(cph.KCalibrationError, match="at least 10 healthy sites; this run has 9"):
        cph.calibrate_k(np.ones(9))
    for scale in (0.7, 1.4):
        with pytest.raises(cph.KCalibrationError, match="median ratio"):
            cph.calibrate_k(np.full(12, scale))
    cph.calibrate_k(np.full(10, 1.3))
    assert issubclass(cph.KCalibrationError, ValueError)
    with pytest.raises(ValueError, match="positive"):
        cph.calibrate_k([1.0] * 10 + [0.0])


# --------------------------------------------------------------- predictions ---

GRID = np.arange(5.0, 12.01, 0.5)          # the simulated barrier, 7.5, is index 5


def _curve(shares, kish=None, populations=(0.5, 0.5), frames=1000, b0=7.5):
    shares = np.asarray(shares, dtype=float)
    kish = np.ones_like(shares) if kish is None else np.asarray(kish, dtype=float)
    pops = np.tile(np.asarray(populations, dtype=float), (shares.size, 1))
    return ReweightedCurve(GRID, shares, pops, kish, frames, b0)


def test_prediction_up_after_a_fail():
    """
    Three replicas whose shares fall by 0.02 per 0.5 kJ/mol from 0.15, 0.17
    and 0.19 at 7.5, against an allowance of 0.051 (so that no crossing falls
    on a grid point): the mean excess, 0.119 at 7.5, reaches 0 at 10.5; each
    replica's at 10, 10.5 and 11; the interval is the same search on
    excess ∓ t SE (SE = s/√n = 0.02/√3).
    """
    slope = 0.04 * (GRID - 7.5)
    curves = [_curve(np.clip(start - slope, 0, 1)) for start in (0.15, 0.17, 0.19)]
    allowances = np.full((3, GRID.size), 0.051)
    result = cph.predict_barrier(curves, allowances)
    assert result.verdict == "FAIL" and result.simulated == 7.5
    assert result.excess.excess[5] == pytest.approx(0.119)
    assert result.predicted == 10.5 and result.by_replica == (10.0, 10.5, 11.0)
    t, se = 2.919986, 0.02 / np.sqrt(3)
    expected = [GRID[np.flatnonzero((0.119 - slope[5:] + sign * t * se) <= 0)[0] + 5] for sign in (-1, 1)]
    assert result.interval == tuple(expected) and result.interval[0] < 10.5 < result.interval[1]
    assert result.reach == 12.0 and not result.beyond_reach


def test_prediction_down_after_a_pass():
    """
    After a PASS the prediction is the lowest barrier from which every
    barrier up to 7.5 passes: here 6.0, where the excess turns positive below.
    A borderline PASS that passes down to the bottom of the grid predicts
    its first barrier, and has no pessimistic end (NaN).
    """
    shares = 0.03 + 0.02 * np.maximum(0, 6.0 - GRID) / 0.5 * 2
    curves = [_curve(shares + d) for d in (-0.001, 0.0, 0.001)]
    result = cph.predict_barrier(curves, np.full((3, GRID.size), 0.05))
    assert result.verdict == "PASS" and result.predicted == 6.0 and result.by_replica == (6.0,) * 3
    near = [_curve(np.full(GRID.size, x)) for x in (0.03, 0.06, 0.055)]
    result = cph.predict_barrier(near, np.full((3, GRID.size), 0.05))
    assert result.verdict == "PASS" and np.isnan(result.interval[1])
    assert result.predicted == 5.0                       # passes down to the bottom of the grid


def test_data_reach_and_replicas_without_clean_frames():
    """
    B_N is the lowest replica's reach (kish_neff >= 0.10 from 7.5 up); a
    replica without any clean frame reaches only 7.5; a prediction above the
    reach, or none on the grid, is flagged.
    """
    falling = np.where(GRID <= 9.0, 1.0, 0.05)
    curves = [_curve(np.full(GRID.size, 0.2)), _curve(np.full(GRID.size, 0.2), kish=falling),
              _curve(np.full(GRID.size, 0.2))]
    result = cph.predict_barrier(curves, np.full((3, GRID.size), 0.05))
    assert result.reach_by_replica == (12.0, 9.0, 12.0) and result.reach == 9.0
    assert np.isnan(result.predicted) and result.beyond_reach
    unassigned = _curve(np.full(GRID.size, 1.0), populations=(np.nan, np.nan))
    late = [_curve(np.clip(0.2 - 0.05 * (GRID - 7.5), 0, 1)) for _ in range(2)] + [unassigned]
    result = cph.predict_barrier(late, np.full((3, GRID.size), 0.051))
    assert result.reach_by_replica == (12.0, 12.0, 7.5) and result.reach == 7.5
    assert result.by_replica[:2] == (10.5, 10.5)        # the two replicas with clean frames
    assert np.isnan(result.predicted) and result.beyond_reach   # 100 % unassigned: never passes


def test_allowance_curves_follow_the_reweighted_populations():
    """
    Each entry is max(floor, K × the reference share at that replica's
    populations at that barrier); no assigned weight means equal populations.
    """
    reference = ReferenceSite([4.25], 6.0, 300.0)
    pops = np.array([[0.5, 0.5], [0.3, 0.7], [np.nan, np.nan]])
    curve = ReweightedCurve(np.array([7.5, 8.0, 8.5]), np.zeros(3), pops, np.ones(3), 10, 7.5)
    got = cph.allowance_curves([curve, curve], reference, 3.0, floor=0.05)
    expected = [max(0.05, 3 * reference.unassigned_share(p)) for p in ([0.5, 0.5], [0.3, 0.7], [0.5, 0.5])]
    np.testing.assert_allclose(got, [expected, expected], rtol=1e-12)
    assert got[0, 0] > 0.05


def test_prediction_errors():
    good = _curve(np.full(GRID.size, 0.2))
    allowances = np.full((2, GRID.size), 0.05)
    with pytest.raises(ValueError, match="at least 2 replicas"):
        cph.predict_barrier([good], allowances[:1])
    with pytest.raises(ValueError, match="same barrier"):
        cph.predict_barrier([good, _curve(np.full(GRID.size, 0.2), b0=8.0)], allowances)
    off = ReweightedCurve(GRID, np.full(GRID.size, 0.2), np.full((GRID.size, 2), 0.5), np.ones(GRID.size), 10, 7.7)
    with pytest.raises(ValueError, match="not on the grid"):
        cph.predict_barrier([off, off], allowances)

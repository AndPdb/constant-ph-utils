"""
The λ double-well barrier estimate (cph-barrier), at function level.

The λ-dynamics settings of an mdp file (constant_ph_utils.mdp): the bundled
MD.mdp, synthetic files written by tests/synth.py, the GROMACS defaults and
key matching, every error, and the matching of atom sets to the sites of
lambdareference.dat.
"""

import pytest

import constant_ph_utils as cph
from constant_ph_utils import mdp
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

"""
Audit of the scientific core at function level, on in-memory data.

Only functions that are part of the stable API are used here:
calculate_fractions (eq 18), calculate_histidine_fractions (eq 19),
XVGData (file loading) and _display_resname (labels).
"""

import numpy as np
import pytest

import analyses
import plot
from tests import reference as ref
from tests.synth import basic_rows, generate, table_rows


def _xvg(lam):
    """(time, lambda) array as the tool stores it."""
    lam = np.asarray(lam, dtype=float)
    return np.column_stack([np.arange(lam.size, dtype=float), lam])


# ------------------------------------------------------------- eq 18 -------

def test_single_site_thresholds_are_strict():
    # exactly 0.2 / 0.8 are not assigned; 0.1999 and 0.8001 are
    prot, deprot = analyses.calculate_fractions(_xvg([0.2, 0.8, 0.1999, 0.8001, 0.8001]))
    assert (prot, deprot) == (pytest.approx(1 / 3), pytest.approx(2 / 3))


def test_intermediate_frames_are_excluded_and_excursions_counted():
    lam = [0.5] * 50 + [0.35, 0.65] * 25 + [-0.09] * 30 + [1.09] * 10
    prot, deprot = analyses.calculate_fractions(_xvg(lam))
    assert prot == pytest.approx(30 / 40) and deprot == pytest.approx(10 / 40)


@pytest.mark.parametrize("seed", range(5))
def test_single_site_fraction_equals_reference(seed):
    data = generate([("GLUT", 20, "A", 1), ("LYST", 40, "A", 1)], seed=seed,
                    unassigned=0.25, n_frames=3000)
    for s, row in enumerate(table_rows(data.rows)):
        for rep in data.replicas:
            lam = data.lam[rep][row["coord"]]
            prot, deprot = analyses.calculate_fractions(_xvg(lam))
            assert prot == data.truth[(s, "A", rep)]
            assert prot == ref.fraction(*ref.counts(dict(coords=[1]), {1: lam}))
            assert prot + deprot == pytest.approx(1.0)


# ------------------------------------------------------------- eq 19 -------

@pytest.mark.parametrize("seed", range(5))
def test_histidine_fraction_equals_reference(seed):
    data = generate([("HSPT", 30, "A", 3)], seed=seed, unassigned=0.2, n_frames=3000)
    for rep in data.replicas:
        arrays = [_xvg(data.lam[rep][c]) for c in (1, 2, 3)]
        got = analyses.calculate_histidine_fractions(arrays)
        assert got == data.truth[(0, "A", rep)]
        assert got == ref.fraction(*ref.counts(dict(coords=[1, 2, 3]), data.lam[rep]))


def test_histidine_state_one_is_the_protonated_state():
    on, off = [0.97, 0.98], [0.02, 0.01]
    hsp = [_xvg(on), _xvg(off), _xvg(off)]          # doubly protonated (HSP/HIP)
    tautomers = [_xvg(off), _xvg([0.97, 0.01]), _xvg([0.01, 0.97])]   # HSE then HSD
    assert analyses.calculate_histidine_fractions(hsp) == 1.0
    assert analyses.calculate_histidine_fractions(tautomers) == 0.0


# ------------------------------------------------------------- loading -----

def test_xvgdata_reads_exactly_what_is_in_the_files(tmp_path):
    lam = {1: [0.0123, -0.0812, 0.5, 1.0834], 2: [1.0, 0.9999, -0.0001, 0.2]}
    for c, values in lam.items():
        with open(tmp_path / f"cphmd-coord-{c}.xvg", "w") as f:
            f.write("# GROMACS-style header\n# Command line: gmx cphmd -numplot 1\n"
                    '@    title "Lambda"\n@TYPE xy\n')
            for t, v in enumerate(values):
                f.write(f"{t * 2.0:10.4f} {v:10.4f}\n")
    data = analyses.XVGData(str(tmp_path), coordids=[1, 2], num_rows=100000, num_threads=2)
    assert len(data) == 2 and 1 in data and 3 not in data
    for c in lam:
        expected = ref.read_xvg(tmp_path / f"cphmd-coord-{c}.xvg")
        assert np.array_equal(data[c], expected)
        assert list(data[c][:, 0]) == [0.0, 2.0, 4.0, 6.0]


# ------------------------------------------------------------- labels ------

@pytest.mark.parametrize("resname, one, three", [
    ("ASPT", "D", "Asp"), ("GLUT", "E", "Glu"), ("HSPT", "H", "His"),
    ("LYST", "K", "Lys"), ("ARGT", "R", "Arg")])
def test_residue_labels(resname, one, three):
    assert plot._display_resname(resname, single_letter=True) == one
    assert plot._display_resname(resname, single_letter=False) == three

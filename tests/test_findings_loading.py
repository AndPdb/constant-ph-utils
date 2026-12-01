"""
Known bugs in loading and parsing the inputs (lambdareference.dat and the
cphmd-coord-N.xvg files), pinned as executable specifications.

Each test asserts the CORRECT behaviour and is marked ``known_bug``: it is
expected to fail until the bug is fixed (see tests/README.md, "Known bugs").
"""

import numpy as np

import analyses
from tests.conftest import assert_user_error, cli_args, known_bug, no_crash, run_cli
from tests.outputs import find, read_fractions
from tests.synth import basic_rows, make_fixture

RTOL = 1e-12


def run(tmp_path, fx, **kw):
    (tmp_path / "out").mkdir(exist_ok=True)
    return run_cli(cli_args(fx, **kw), cwd=tmp_path)


def assert_fractions_equal_truth(fx, res):
    """The run finished and every site's per-replica fractions equal the truth."""
    res.check()
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    assert len(rows) == len(fx.rows)
    for s, (resname, resid, chain, _) in enumerate(fx.rows):
        truth = [fx.truth[(s, chain, rep)] for rep in fx.replicas]
        np.testing.assert_allclose(find(rows, resname, resid).replicas, truth, rtol=RTOL)


# --------------------------------------------------------------- XVGData ---

@known_bug("F02", "XVGData(dir, coordids) works with its default num_rows and num_threads")
def test_xvgdata_works_with_its_defaults(tmp_path):
    """XVGData's defaults must be usable (they were non-callable default_factory ints)."""
    fx = make_fixture(tmp_path, [("GLUT", 20, "A", 1)])
    data = no_crash(TypeError, analyses.XVGData, str(fx.replica_dirs["MD1"]), coordids=[1])
    assert len(data[1]) == len(fx.time["MD1"]), "by default every frame is read"


@known_bug("F53", "XVGData accepts numpy integer coordinate ids")
def test_xvgdata_accepts_numpy_integers(tmp_path):
    """Coordinate ids often come out of numpy/pandas as np.int64."""
    fx = make_fixture(tmp_path, [("GLUT", 20, "A", 1)])
    data = analyses.XVGData(str(fx.replica_dirs["MD1"]), coordids=[1], num_rows=100000,
                            num_threads=1)
    assert np.array_equal(no_crash(TypeError, data.__getitem__, np.int64(1)), data[1])


# ------------------------------------------------------------- XVG files ---

@known_bug("F03", "a missing cphmd-coord-N.xvg is reported by name, not skipped")
def test_missing_xvg_is_reported_by_name(tmp_path):
    """
    A missing coordinate file must stop the run with a clear error naming the
    file, instead of being skipped silently and crashing later.
    """
    fx = make_fixture(tmp_path / "data", basic_rows())
    (fx.replica_dirs["MD2"] / "cphmd-coord-2.xvg").unlink()
    assert_user_error(run(tmp_path, fx), match=r"cphmd-coord-2\.xvg")


@known_bug("F04", "--xvg-rows warns when it truncates the trajectories")
def test_row_cap_warns_when_it_truncates(tmp_path):
    """
    --xvg-rows cuts every trajectory; that changes the results, so it must not
    happen silently.
    """
    fx = make_fixture(tmp_path / "data", basic_rows(), n_frames=12000)
    res = run(tmp_path, fx, run_type="Debug", extra=["--xvg-rows", 6000])
    res.check()
    assert "truncat" in res.output.lower(), "no warning that the trajectories were cut"


@known_bug("F05", "blank lines in an XVG file are skipped")
def test_blank_lines_in_xvg_are_skipped(tmp_path):
    """Blank lines (e.g. a trailing empty line after editing) must not crash the reader."""
    fx = make_fixture(tmp_path / "data", basic_rows())
    for rep in fx.replicas:
        path = fx.replica_dirs[rep] / "cphmd-coord-1.xvg"
        lines = path.read_text().splitlines(keepends=True)
        lines.insert(len(lines) // 2, "\n")
        path.write_text("".join(lines) + "\n")
    assert_fractions_equal_truth(fx, run(tmp_path, fx))


@known_bug("F05", "a malformed XVG line gives an error that names the file")
def test_malformed_xvg_line_names_the_file(tmp_path):
    """With 86+ files per replica, a parse error is useless unless it names the file."""
    fx = make_fixture(tmp_path / "data", basic_rows())
    path = fx.replica_dirs["MD3"] / "cphmd-coord-3.xvg"
    lines = path.read_text().splitlines(keepends=True)
    lines[len(lines) // 2] = "  1234.0000      abc\n"
    path.write_text("".join(lines))
    assert_user_error(run(tmp_path, fx), match=r"cphmd-coord-3\.xvg")


# --------------------------------------------------- lambdareference.dat ---

@known_bug("F06", "lambdareference.dat with trailing blank lines is read correctly")
def test_reference_table_with_trailing_blank_lines(tmp_path):
    """The table parser read raw characters (line[5]) and crashed on blank lines."""
    fx = make_fixture(tmp_path / "data", basic_rows(), table_tail="\n\n")
    assert_fractions_equal_truth(fx, run(tmp_path, fx))


@known_bug("F07", "numeric chain identifiers are accepted")
def test_numeric_chain_identifiers(tmp_path):
    """A table whose chain column is numeric (e.g. '1') must work like any other."""
    fx = make_fixture(tmp_path / "data", basic_rows(chain="1"))
    assert_fractions_equal_truth(fx, run(tmp_path, fx))

"""
Audit of the scientific core at function level, on in-memory data.

Only functions that are part of the stable API are used here:
calculate_fractions (eq 18), calculate_histidine_fractions (eq 19),
XVGData and read_lambda_reference (file loading, phbuilder 1.5 tables),
replica_labels (output names, also the default of plot_protonation_fraction), build_residues / chain_offsets (which residues of a
homomer are pooled), the replica statistics (t_quantile, fraction_stats,
residue_convergence), _display_resname (labels) and the package layout
(dependencies between modules).
"""

import dataclasses
import math

import matplotlib.pyplot as plt
import numpy as np
import pytest

import constant_ph_utils as cph
from constant_ph_utils import plotting
from constant_ph_utils.plotting import style
from tests import reference as ref
from tests.synth import basic_rows, generate, make_fixture, table_rows


def _xvg(lam):
    """(time, lambda) array as the tool stores it."""
    lam = np.asarray(lam, dtype=float)
    return np.column_stack([np.arange(lam.size, dtype=float), lam])


# ------------------------------------------------------------- eq 18 -------

def test_single_site_thresholds_are_strict():
    # exactly 0.2 / 0.8 are not assigned; 0.1999 and 0.8001 are
    prot, deprot = cph.calculate_fractions(_xvg([0.2, 0.8, 0.1999, 0.8001, 0.8001]))
    assert (prot, deprot) == (pytest.approx(1 / 3), pytest.approx(2 / 3))


def test_intermediate_frames_are_excluded_and_excursions_counted():
    lam = [0.5] * 50 + [0.35, 0.65] * 25 + [-0.09] * 30 + [1.09] * 10
    prot, deprot = cph.calculate_fractions(_xvg(lam))
    assert prot == pytest.approx(30 / 40) and deprot == pytest.approx(10 / 40)


@pytest.mark.parametrize("seed", range(5))
def test_single_site_fraction_equals_reference(seed):
    data = generate([("GLUT", 20, "A", 1), ("LYST", 40, "A", 1)], seed=seed,
                    unassigned=0.25, n_frames=3000)
    for s, row in enumerate(table_rows(data.rows)):
        for rep in data.replicas:
            lam = data.lam[rep][row["coord"]]
            prot, deprot = cph.calculate_fractions(_xvg(lam))
            assert prot == data.truth[(s, "A", rep)]
            assert prot == ref.fraction(*ref.counts(dict(coords=[1]), {1: lam}))
            assert prot + deprot == pytest.approx(1.0)


# ------------------------------------------------------------- eq 19 -------

@pytest.mark.parametrize("seed", range(5))
def test_histidine_fraction_equals_reference(seed):
    data = generate([("HSPT", 30, "A", 3)], seed=seed, unassigned=0.2, n_frames=3000)
    for rep in data.replicas:
        arrays = [_xvg(data.lam[rep][c]) for c in (1, 2, 3)]
        got = cph.calculate_histidine_fractions(arrays)
        assert got == data.truth[(0, "A", rep)]
        assert got == ref.fraction(*ref.counts(dict(coords=[1, 2, 3]), data.lam[rep]))


def test_histidine_state_one_is_the_protonated_state():
    on, off = [0.97, 0.98], [0.02, 0.01]
    hsp = [_xvg(on), _xvg(off), _xvg(off)]          # doubly protonated (HSP/HIP)
    tautomers = [_xvg(off), _xvg([0.97, 0.01]), _xvg([0.01, 0.97])]   # CHARMM's HSE then HSD
    assert cph.calculate_histidine_fractions(hsp) == 1.0
    assert cph.calculate_histidine_fractions(tautomers) == 0.0


# ------------------------------------------------------------- loading -----

def test_xvgdata_reads_exactly_what_is_in_the_files(tmp_path):
    lam = {1: [0.0123, -0.0812, 0.5, 1.0834], 2: [1.0, 0.9999, -0.0001, 0.2]}
    for c, values in lam.items():
        with open(tmp_path / f"cphmd-coord-{c}.xvg", "w") as f:
            f.write("# GROMACS-style header\n# Command line: gmx cphmd -numplot 1\n"
                    '@    title "Lambda"\n@TYPE xy\n')
            for t, v in enumerate(values):
                f.write(f"{t * 2.0:10.4f} {v:10.4f}\n")
    data = cph.XVGData(str(tmp_path), lambda_coords=[1, 2], num_rows=100000, num_threads=2)
    assert len(data) == 2 and 1 in data and 3 not in data
    for c in lam:
        expected = ref.read_xvg(tmp_path / f"cphmd-coord-{c}.xvg")
        assert np.array_equal(data[c], expected)
        assert list(data[c][:, 0]) == [0.0, 2.0, 4.0, 6.0]


def _write_xvg(path, values):
    with open(path, "w") as f:
        f.write("@    title \"Lambda\"\n")
        for t, v in enumerate(values):
            f.write(f"{t * 2.0:10.4f} {v:10.4f}\n")


def test_xvg_file_names_come_from_the_table(tmp_path):
    """phbuilder 1.5 names the files lambda-coord-N.xvg; gmx cphmd's default is cphmd-coord-N.xvg."""
    _write_xvg(tmp_path / "lambda-coord-1.xvg", [0.1, 0.9])        # named in the table
    _write_xvg(tmp_path / "cphmd-coord-2.xvg", [0.9, 0.9])         # table name absent: default
    _write_xvg(tmp_path / "lambda-coord-3.xvg", [0.1, 0.1])        # no table name: other default
    data = cph.XVGData(str(tmp_path), lambda_coords=[1, 2, 3], num_threads=1,
                            filenames={1: "lambda-coord-1.xvg", 2: "lambda-coord-2.xvg"})
    assert list(data[1][:, 1]) == [0.1, 0.9] and list(data[2][:, 1]) == [0.9, 0.9]
    assert list(data[3][:, 1]) == [0.1, 0.1]
    with pytest.raises(FileNotFoundError, match=r"lambda-coord-4\.xvg"):
        cph.XVGData(str(tmp_path), lambda_coords=[4], num_threads=1,
                         filenames={4: "lambda-coord-4.xvg"})


def _write_timed_xvg(path, time, values):
    with open(path, "w") as f:
        f.write("# header\n@    title \"Lambda\"\n")
        for t, v in zip(time, values):
            f.write(f"{t:12.4f} {v:10.4f}\n")
        f.write("\n\n")                                   # trailing blank lines


def test_begin_discards_the_start_of_a_replica(tmp_path):
    """
    begin_ps keeps the frames from the first one at least begin_ps after the
    replica's first frame, the same rows for every coordinate: at 1 ps
    spacing from t = 250 ps, 1.5 ns starts at row 1500 (t = 1750 ps).
    """
    time = 250.0 + np.arange(3000)
    lam = {1: np.where(np.arange(3000) % 3 == 0, 0.95, 0.05), 2: np.full(3000, 0.97)}
    for c, values in lam.items():
        _write_timed_xvg(tmp_path / f"cphmd-coord-{c}.xvg", time, values)
    files = {c: ref.read_xvg(tmp_path / f"cphmd-coord-{c}.xvg") for c in lam}
    for begin, row in ((1500.0, 1500), (1500.5, 1501), (0.0, 0), (2999.0, 2999)):
        data = cph.XVGData(str(tmp_path), lambda_coords=[1, 2], num_threads=1, begin_ps=begin)
        assert (data.t0, data.begin_row) == (250.0, row), begin
        for c in lam:
            assert np.array_equal(data[c], files[c][row:]), (begin, c)
    with pytest.raises(ValueError, match=r"begin_ps = 3000 ps discards every frame.*250\.\.3249"):
        cph.XVGData(str(tmp_path), lambda_coords=[1, 2], num_threads=1, begin_ps=3000.0)


def test_begin_applies_after_xvg_rows(tmp_path, capsys):
    """num_rows cuts the end first; begin_ps then cuts the start of what was read."""
    _write_timed_xvg(tmp_path / "cphmd-coord-1.xvg", np.arange(3000.0), np.full(3000, 0.05))
    data = cph.XVGData(str(tmp_path), lambda_coords=[1], num_threads=1, num_rows=1000,
                       begin_ps=600.0)
    assert data.begin_row == 600 and list(data[1][[0, -1], 0]) == [600.0, 999.0]
    with pytest.raises(ValueError, match="discards every frame"):
        cph.XVGData(str(tmp_path), lambda_coords=[1], num_threads=1, num_rows=1000,
                    begin_ps=1000.0)
    capsys.readouterr()                                       # the truncation warnings


@pytest.mark.parametrize("begin", [-1.0, float("nan"), float("inf")])
def test_begin_must_be_a_time_of_at_least_zero(tmp_path, begin):
    """A bad begin_ps is refused before any file is looked for."""
    with pytest.raises(ValueError, match="begin_ps must be a finite time >= 0 ps"):
        cph.XVGData(str(tmp_path), lambda_coords=[1], num_threads=1, begin_ps=begin)


def test_xvg_time_span_reads_the_first_and_last_rows(tmp_path):
    """
    xvg_time_span equals the first and last times of the reference reader, for
    a file longer than its read-back block, with trailing blank lines, and with
    max_rows; a file without data rows is refused.
    """
    path = tmp_path / "long.xvg"
    _write_timed_xvg(path, 100.0 + 2.0 * np.arange(5000), np.full(5000, 0.5))
    time = ref.read_xvg(path)[:, 0]
    assert cph.xvg_time_span(str(path)) == (time[0], time[-1])
    assert cph.xvg_time_span(str(path), max_rows=7) == (time[0], time[6])
    assert cph.xvg_time_span(str(path), max_rows=10**6) == (time[0], time[-1])
    short = tmp_path / "short.xvg"
    _write_timed_xvg(short, [5.0], [0.5])
    assert cph.xvg_time_span(str(short)) == (5.0, 5.0)
    empty = tmp_path / "empty.xvg"
    empty.write_text("# only a header\n@ title\n\n")
    with pytest.raises(ValueError, match="no data rows"):
        cph.xvg_time_span(str(empty))


def test_phbuilder_15_table(tmp_path):
    """phbuilder 1.5: 'state#' header, '_' for an empty chain, a trailing charge-buffer row."""
    path = tmp_path / "lambdareference.dat"
    path.write_text("resname state# resid chain coordinateFile\n"
                    "GLUT 1 20 _ lambda-coord-1.xvg\n"
                    "HSPT 1 30 _ lambda-coord-2.xvg\nHSPT 2 30 _ lambda-coord-3.xvg\n"
                    "HSPT 3 30 _ lambda-coord-4.xvg\n"
                    "BUF 1 - _ lambda-coord-5.xvg\n")
    table = cph.read_lambda_reference(str(path))
    assert list(table["chain"]) == ["", "", "", ""], "'_' is the empty chain"
    assert list(table["coordinateFile"]) == [f"lambda-coord-{c}.xvg" for c in range(1, 5)]
    sites = cph.build_sites(table)
    assert [(s.resname, s.resid, s.lambda_coords) for s in sites] == [("GLUT", 20, (1,)),
                                                              ("HSPT", 30, (2, 3, 4))]


@pytest.mark.parametrize("column, value", [("chain", "../x"), ("chain", "a/b"), ("chain", "a\\b"),
                                           ("resname", "../../GLUT"), ("resname", "..")])
def test_path_characters_in_table_names_are_rejected(tmp_path, column, value):
    """
    Residue names and chains become parts of output file names (the NPZ
    files): a table holding '/', '\\' or '..' in them is rejected when read,
    naming the column and the row.
    """
    row = {"resname": "GLUT", "chain": "A", column: value}
    path = tmp_path / "lambdareference.dat"
    path.write_text("resname coord# resid chain coordinateFile\n"
                    "ASPT 1 10 A cphmd-coord-1.xvg\n"
                    f"{row['resname']} 1 20 {row['chain']} cphmd-coord-2.xvg\n")
    with pytest.raises(ValueError, match=rf"column '{column}' .*\(row 2: "):
        cph.read_lambda_reference(str(path))


def test_npz_writers_keep_files_in_their_folder(tmp_path):
    """
    The NPZ writers refuse a residue name or chain that would put a file
    outside their folder, before writing anything: sites and residues
    built by a script, not read from lambdareference.dat, are checked too.
    """
    fx = make_fixture(tmp_path / "data", basic_rows("A"))
    sites = cph.build_sites(cph.read_lambda_reference(str(fx.table)))
    replicas = [cph.XVGData(str(fx.replica_dirs[r]), lambda_coords=[c for s in sites for c in s.lambda_coords],
                            num_threads=1) for r in fx.replicas]
    folder = tmp_path / "out" / "npz"
    bad_site = dataclasses.replace(sites[0], chain="../..")
    with pytest.raises(ValueError, match="out of their folder"):
        cph.save_running_avg_npz(replicas[0], [*sites, bad_site], str(folder))
    residues = cph.build_residues([*sites, dataclasses.replace(sites[0], resname="../../ASPT")])
    stats = {g: cph.residue_stats(g, replicas) for g in residues}
    with pytest.raises(ValueError, match="out of their folder"):
        cph.save_fraction_npz(residues, stats, str(folder))
    assert not folder.exists() and not list(tmp_path.rglob("*.npz"))


@pytest.mark.parametrize("paths, labels", [
    (["MD1/analysis", "MD2/analysis", "MD3/analysis"], ["MD1", "MD2", "MD3"]),
    (["MD1", "MD2", "MD3"], ["MD1", "MD2", "MD3"]),
    (["pH7/MD1", "pH7/MD2", "pH7/MD3"], ["MD1", "MD2", "MD3"]),
    (["pH7/MD1/analysis", "pH8/MD1/analysis", "pH9/MD1/analysis"], ["pH7", "pH8", "pH9"]),
    (["pH7/MD1", "pH8/MD1", "pH8/MD2"], ["pH7-MD1", "pH8-MD1", "pH8-MD2"]),
    (["x/MD1/analysis"], ["MD1"]),
])
def test_replica_labels(tmp_path, monkeypatch, paths, labels):
    monkeypatch.chdir(tmp_path)
    assert cph.replica_labels(paths) == labels


def test_replica_given_twice_is_rejected(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="twice"):
        cph.replica_labels(["MD1", "MD2", "./MD1/"])


def _one_residue(chains):
    """One Asp present in every chain (pooled when there are several), three replicas."""
    sites = tuple(cph.Site(k, ch, 10, "ASPT", (k + 1,)) for k, ch in enumerate(chains))
    residue = cph.Residue("ASPT", 10, sites)
    values = np.array([[0.2 + 0.1 * k for k in range(len(chains))],
                       [0.4] * len(chains), [0.6] * len(chains)])
    return [residue], {residue: cph.fraction_stats(values)}


@pytest.mark.parametrize("labels, chains, culprit", [
    (["n_replicas", "MD2", "MD3"], ("A",), "'n_replicas'"),
    (["MD1", "dof", "MD3"], ("A",), "'dof'"),
    (["chain", "MD2", "MD3"], ("A",), "'chain'"),
    (["MD1", "proton_avg", "MD3"], ("A",), "'proton_avg'"),
    (["MD1", "MD2", "A_avg"], ("A", "B"), "'A_avg'"),
    (["MD1", "MD2", "chains_differ"], ("A", "B"), "'chains_differ'"),
    (["MD1", "MD2", "MD3"], ("proton", "B"), "'proton'"),
])
def test_names_that_would_overwrite_a_column_are_rejected(labels, chains, culprit):
    """
    Every replica gets a column of protonation_fractions.csv named after its
    folder, and every pooled chain X the columns X_avg, X_se and X_diff. A name
    that equals another column would overwrite it, so the table is refused with
    the offending name instead of being written with a column silently lost.
    """
    residues, stats = _one_residue(chains)
    with pytest.raises(ValueError, match=f"{culprit}.*column|column.*{culprit}"):
        cph.fraction_tables(residues, stats, labels)
    with pytest.raises(ValueError, match=culprit):
        cph.check_output_names(labels, chains if len(chains) > 1 else ())


def test_ordinary_names_keep_every_column():
    """Folders MD1-MD3 and chains A, B: one column per replica and per chain statistic."""
    residues, stats = _one_residue(("A", "B"))
    wide, _ = cph.fraction_tables(residues, stats, ["MD1", "MD2", "MD3"])
    row = wide.iloc[0]
    assert list(row[["MD1", "MD2", "MD3"]]) == pytest.approx([0.25, 0.4, 0.6])
    assert (row["n_replicas"], row["A_avg"], row["B_avg"]) == (3, pytest.approx(0.4), pytest.approx(13 / 30))


def test_plot_functions_only_draw(tmp_path, monkeypatch):
    """
    The plotting functions return figures and write nothing, averaged or per
    chain: every CSV and NPZ file is written by constant_ph_utils.export.
    """
    fx = make_fixture(tmp_path / "data", basic_rows("A") + basic_rows("B"))
    sites = cph.build_sites(cph.read_lambda_reference(str(fx.table)))
    coords = [c for s in sites for c in s.lambda_coords]
    replicas = [cph.XVGData(str(fx.replica_dirs[r]), lambda_coords=coords, num_threads=2)
                for r in fx.replicas]
    residues = cph.build_residues(sites, ["A", "B"])
    before = sorted(tmp_path.rglob("*"))
    workdir = tmp_path / "cwd"
    workdir.mkdir()
    monkeypatch.chdir(workdir)

    opts = plotting.PlotOptions(quality="Publication")
    figures = [plotting.plot_lambda_hist(replicas[0], sites, opts),
               plotting.plot_protonation_running_avg(replicas[0], sites, opts)]
    for per_chain in (False, True):
        figures.append(plotting.plot_protonation_convergence(replicas, residues, opts,
                                                             per_chain=per_chain))
        figures += plotting.plot_protonation_fraction(replicas, residues, per_chain=per_chain)
        figures.append(plotting.single_residue_convergence(residues[0], replicas,
                                                           per_chain=per_chain))
    for fig in figures:
        plt.close(fig)
    assert sorted(p for p in tmp_path.rglob("*") if p != workdir) == before
    assert not any(workdir.iterdir())


# ------------------------------------------------------------- labels ------

@pytest.mark.parametrize("resname, one, three", [
    ("ASPT", "D", "Asp"), ("GLUT", "E", "Glu"), ("HSPT", "H", "His"),
    ("LYST", "K", "Lys"), ("ARGT", "R", "Arg"),
    # Amber groups named after a protonated form: still Asp, Glu, His
    ("ASHT", "D", "Asp"), ("GLHT", "E", "Glu"), ("HIPT", "H", "His")])
def test_residue_labels(resname, one, three):
    assert style._display_resname(resname, single_letter=True) == one
    assert style._display_resname(resname, single_letter=False) == three


# ------------------------------------------------------------ residues -----

def _sites(*chains):
    """Sites from (chain, [(resname, resid), ...]) pairs, in table order."""
    sites, coord = [], 1
    for chain, residues in chains:
        for resname, resid in residues:
            n = 3 if resname == "HSPT" else 1
            sites.append(cph.Site(len(sites), chain, resid, resname,
                                       tuple(range(coord, coord + n))))
            coord += n
    return sites


PROTEIN = [("ASPT", 10), ("GLUT", 20), ("HSPT", 30), ("LYST", 40)]


def _members(residues):
    return [(g.resname, g.resid, g.chains) for g in residues]


def test_without_chains_every_site_is_a_group():
    sites = _sites(("A", PROTEIN), ("B", PROTEIN))
    assert _members(cph.build_residues(sites)) == \
        [(rn, ri, (ch,)) for ch in "AB" for rn, ri in PROTEIN]


def test_chains_are_paired_by_residue_identity_with_offsets():
    # B is renumbered +1000 and lacks GLU; C is numbered alike and has an extra ASP
    sites = _sites(("A", PROTEIN),
                   ("B", [(rn, ri + 1000) for rn, ri in PROTEIN if rn != "GLUT"]),
                   ("C", PROTEIN + [("ASPT", 99)]))
    assert cph.chain_offsets(sites, ["A", "B", "C"]) == {"A": 0, "B": 1000, "C": 0}
    residues = cph.build_residues(sites, ["A", "B", "C"])
    assert _members(residues) == [("ASPT", 10, ("A", "B", "C")), ("GLUT", 20, ("A", "C")),
                                ("HSPT", 30, ("A", "B", "C")), ("LYST", 40, ("A", "B", "C")),
                                ("ASPT", 99, ("C",))]
    his = residues[2]
    assert his.multistate and [s.resid for s in his.sites] == [30, 1030, 30]


def test_reference_chain_is_the_first_listed():
    sites = _sites(("A", PROTEIN), ("B", [(rn, ri + 1000) for rn, ri in PROTEIN]))
    residues = cph.build_residues(sites, ["B", "A"])
    assert _members(residues) == [(rn, ri + 1000, ("B", "A")) for rn, ri in PROTEIN]


def test_chains_not_listed_stay_on_their_own(capsys):
    sites = _sites(("A", PROTEIN), ("B", PROTEIN), ("C", [("GLUT", 20)]))
    residues = cph.build_residues(sites, ["A", "B"])
    assert _members(residues)[-1] == ("GLUT", 20, ("C",))
    assert len(residues) == len(PROTEIN) + 1
    assert "chain C" in capsys.readouterr().out


def test_partial_residues_are_reported(capsys):
    sites = _sites(("A", PROTEIN), ("B", PROTEIN[:3]))
    cph.build_residues(sites, ["A", "B"])
    out = capsys.readouterr().out
    assert "LYST 40" in out and "chain A" in out


def test_tied_offsets_prefer_identical_numbering():
    # one GLU in B: offsets 0 and -10 pair it equally well; 0 wins
    sites = _sites(("A", [("GLUT", 20), ("GLUT", 30)]), ("B", [("GLUT", 20)]))
    assert cph.chain_offsets(sites, ["A", "B"]) == {"A": 0, "B": 0}


def test_ambiguous_offsets_are_rejected():
    # B = {GLU 25}: offsets +5 and -5 pair it equally well, and 0 pairs nothing
    sites = _sites(("A", [("GLUT", 20), ("GLUT", 30)]), ("B", [("GLUT", 25)]))
    with pytest.raises(ValueError, match="cannot tell"):
        cph.build_residues(sites, ["A", "B"])


def test_chains_that_are_not_copies_are_rejected():
    sites = _sites(("A", PROTEIN), ("B", [("ARGT", 1), ("ARGT", 2), ("GLUT", 20)]))
    with pytest.raises(ValueError, match="copies"):
        cph.build_residues(sites, ["A", "B"])


@pytest.mark.parametrize("chains, message", [
    (["A"], "at least two"), (["A", "A"], "more than once"), (["A", "Z"], "chain Z")])
def test_invalid_chain_lists_are_rejected(chains, message):
    sites = _sites(("A", PROTEIN), ("B", PROTEIN))
    with pytest.raises(ValueError, match=message):
        cph.build_residues(sites, chains)


# ---------------------------------------------------- replica statistics ---

@pytest.mark.parametrize("dof", [1, 2, 3, 4, 5, 10, 30])
def test_t_quantile(dof):
    tol = 1e-10 if dof <= 2 else 1e-4           # exact forms for 1-2 dof, 4-decimal tables otherwise
    assert cph.t_quantile(0.975, dof) == pytest.approx(ref.t975(dof), rel=tol)
    assert cph.t_quantile(0.025, dof) == pytest.approx(-ref.t975(dof), rel=tol)
    assert cph.t_quantile(0.975, 1e6) == pytest.approx(1.959964, abs=1e-5)


def test_t_cdf_is_deprecated_but_still_correct():
    """
    t_cdf warns (FutureWarning, shown by default) naming scipy.stats.t.cdf, at
    the caller's line, and still returns Student's t distribution function:
    the closed form for 2 degrees of freedom, 1/2 + t / (2 sqrt(2 + t^2)).
    """
    t = 1.7
    with pytest.warns(FutureWarning, match=r"scipy\.stats\.t\.cdf") as caught:
        value = cph.t_cdf(t, 2)
    assert caught[0].filename == __file__
    assert value == pytest.approx(0.5 + t / (2 * math.sqrt(2 + t * t)), rel=1e-12)


def test_convergence_spread_is_checked():
    """PlotOptions and single_residue_convergence accept 'replicas' or 'se' only."""
    from constant_ph_utils import plotting
    assert plotting.PlotOptions().convergence_spread == "replicas"
    with pytest.raises(ValueError, match="convergence_spread must be 'replicas' or 'se'"):
        plotting.PlotOptions(convergence_spread="band")
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    with pytest.raises(ValueError, match="convergence_spread"):
        plotting.single_residue_convergence(cph.Residue("ASPT", 10, (site,)), [],
                                            convergence_spread="sd")


def test_stricter_cutoffs_count_only_frames_near_the_end_states():
    """
    With 0.1/0.9, λ = 0.15 and 0.85 are no longer assigned: 0.05 0.15 0.5 0.85
    0.95 is 2 of 4 protonated with 0.2/0.8, 1 of 2 with 0.1/0.9. A histidine
    state is "on" above 0.9. The default cutoffs are unchanged, and cutoffs
    that do not leave a gap are refused.
    """
    replica = {1: np.column_stack([np.arange(5.0), [0.05, 0.15, 0.5, 0.85, 0.95]])}
    prot, deprot = cph.site_frame_counts((1,), replica, *cph.STRICT_CUTOFFS)
    assert (list(prot), list(deprot)) == ([1, 0, 0, 0, 0], [0, 0, 0, 0, 1])
    assert cph.site_fraction((1,), replica) == 0.5
    assert cph.site_fraction((1,), replica, 0.1, 0.9) == 0.5
    replica[1][1, 1] = 0.12                                  # protonated with 0.2/0.8 only
    assert cph.site_fraction((1,), replica) == pytest.approx(2 / 4)
    replica[1][3, 1] = 0.5
    assert (cph.site_fraction((1,), replica), cph.site_fraction((1,), replica, 0.1, 0.9)) == \
        (pytest.approx(2 / 3), 0.5)
    his = {c: np.column_stack([np.arange(2.0), v]) for c, v in
           {1: [0.85, 0.95], 2: [0.10, 0.03], 3: [0.05, 0.02]}.items()}
    assert (cph.site_fraction((1, 2, 3), his), cph.site_fraction((1, 2, 3), his, 0.1, 0.9)) == (1.0, 1.0)
    # only deprotonated_above sets a histidine's "on" threshold: 0.85 is on with (0.05, 0.8)
    prot, _ = cph.site_frame_counts((1, 2, 3), his, 0.05, 0.8)
    assert list(prot) == [1, 1]
    his[2][1, 1], his[1][1, 1] = 0.95, 0.03                 # frame 1: state 2 on
    assert (cph.site_fraction((1, 2, 3), his), cph.site_fraction((1, 2, 3), his, 0.1, 0.9)) == (0.5, 0.0)
    for bad in ((0.5, 0.5), (0.3, 0.2), (-0.1, 0.9), (0.1, 1.1)):
        with pytest.raises(ValueError, match="cutoffs need"):
            cph.site_frame_counts((1,), replica, *bad)


def test_cutoff_shift_is_the_change_of_log_odds():
    """
    residue_stats gives the average with 0.1/0.9 and the shift of log10 odds,
    the apparent pKa change at this pH: three replicas 2/3, 1/3 and 2/3
    protonated with 0.2/0.8 (average 5/9, odds 1.25) are 1/2, 0 and 1/2 with
    0.1/0.9 (average 1/3, odds 1/2): a shift of log10(0.5) - log10(1.25).
    Undefined at 0 or 1, or without residue_stats.
    """
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    residue = cph.Residue("ASPT", 10, (site,))
    reps = [{1: np.column_stack([np.arange(3.0), lam])}
            for lam in ([0.05, 0.15, 0.95], [0.85, 0.95, 0.12], [0.05, 0.15, 0.95])]
    s = cph.residue_stats(residue, reps)
    assert (s.avg, s.avg_cutoffs_01_09) == (pytest.approx(5 / 9), pytest.approx((0.5 + 0 + 0.5) / 3))
    assert s.cutoff_shift == pytest.approx(math.log10(0.5) - math.log10(1.25), rel=1e-12)
    stuck = cph.residue_stats(residue, [{1: np.column_stack([np.arange(3.0), [0.05] * 3])}] * 3)
    assert stuck.avg_cutoffs_01_09 == 1.0 and math.isnan(stuck.cutoff_shift)
    plain = cph.fraction_stats([0.2, 0.4, 0.6])
    assert math.isnan(plain.avg_cutoffs_01_09) and math.isnan(plain.cutoff_shift)


def test_replicas_are_the_samples_and_chains_are_averaged():
    values = {"MD1": {"A": 0.2, "B": 0.4}, "MD2": {"A": 0.6, "B": 0.8}, "MD3": {"A": 0.3, "B": 0.5}}
    s = cph.fraction_stats([[0.2, 0.4], [0.6, 0.8], [0.3, 0.5]])
    mean, se, n, reps = ref.replica_level(values)
    assert (s.avg, s.se, s.n_replicas, s.dof) == (pytest.approx(mean), pytest.approx(se), 3, 2)
    np.testing.assert_allclose(s.replica_values, reps)
    half = ref.t975(2) * se
    assert s.ci95 == (pytest.approx(mean - half), pytest.approx(mean + half))     # raw: -0.05 ... 0.98
    assert s.ci95_bounded == (0.0, pytest.approx(mean + half)) and s.ci95_clipped is True
    assert s.chain_avg == (pytest.approx(11 / 30), pytest.approx(17 / 30))
    assert s.chain_n_replicas == (3, 3)


@pytest.mark.parametrize("values, clipped", [
    ([0.0, 0.0, 0.03], True),       # below 0
    ([1.0, 1.0, 0.97], True),       # above 1
    ([0.0, 0.5, 1.0], True),        # both sides: [0, 1]
    ([0.4, 0.5, 0.6], False),       # inside
    ([1.0, 1.0, 1.0], False),       # SE 0: the interval is the point 1, not beyond it
])
def test_interval_clipped_to_fraction_range(values, clipped):
    """
    ci95 stays mean +- t(0.975, 2) SE; ci95_bounded clips it to [0, 1], which
    cannot exclude a true fraction, and ci95_clipped says whether it changed.
    """
    s = cph.fraction_stats(values)
    mean, se, n, _ = ref.replica_level({f"MD{i + 1}": {"A": v} for i, v in enumerate(values)})
    half = ref.t975(2) * se

    def close(x):        # SciPy 1.8's t quantile matches the closed form to ~1e-11 (see test_t_quantile)
        return pytest.approx(x, rel=1e-10, abs=1e-12)

    assert s.ci95 == (close(mean - half), close(mean + half))
    assert s.ci95_bounded == (close(min(max(mean - half, 0.0), 1.0)),
                              close(min(max(mean + half, 0.0), 1.0)))
    assert s.ci95_clipped is clipped


#: Names of 0.3 renamed in 0.4: "group" also names phbuilder's titratable
#: groups (GLUT, HSPT), so the residues reported are Residue, ResidueStats, ...
#: (GroupSampling and group_sampling, new in 0.4, were never released and
#: became ResidueSampling and residue_sampling without an alias.)
RESIDUE_NAMES = {"residues.ResidueGroup": ("ResidueGroup", "Residue"),
                 "residues.build_groups": ("build_groups", "build_residues"),
                 "protonation.group_fractions": ("group_fractions", "residue_fractions"),
                 "stats.GroupStats": ("GroupStats", "ResidueStats"),
                 "stats.group_stats": ("group_stats", "residue_stats"),
                 "stats.group_convergence": ("group_convergence", "residue_convergence")}


@pytest.mark.parametrize("old, new", [
    ("PROT_BELOW", "PROTONATED_BELOW"), ("DEPROT_ABOVE", "DEPROTONATED_ABOVE"),
    ("site_timeseries", "site_running_avg"), ("mean_se", "avg_se"),
    ("sample_frames", "sampled_frames"), ("timeseries_table", "running_avg_table"),
    ("save_timeseries_npz", "save_running_avg_npz"), ("lambda_ids", "site_ids"),
    *RESIDUE_NAMES.values(),
])
def test_package_names_before_0_4_still_work_but_warn(old, new):
    """The 0.3 names of the package still give the same object until 0.5, warning (FutureWarning) at the caller's line."""
    with pytest.warns(FutureWarning, match=rf"{old} is deprecated.*{new}") as caught:
        value = getattr(cph, old)
    assert value is getattr(cph, new) and caught[0].filename == __file__


def test_plotting_name_before_0_4_still_works_but_warns():
    with pytest.warns(FutureWarning, match="plot_protonation_running_avg"):
        assert plotting.plot_protonation_timeseries is plotting.plot_protonation_running_avg


@pytest.mark.parametrize("old, new", [("df", "dof"), ("mean", "avg"), ("n", "n_replicas"),
                                      ("chain_mean", "chain_avg"), ("chain_n", "chain_n_replicas")])
def test_residue_stats_names_before_0_4_still_work_but_warn(old, new):
    """ResidueStats attributes renamed in 0.4 ('df' reads like a DataFrame, mean -> avg, n -> n_replicas)."""
    s = cph.fraction_stats([0.2, 0.4, 0.6])
    with pytest.warns(FutureWarning, match=rf"ResidueStats\.{old} is deprecated.*ResidueStats\.{new}") as caught:
        value = getattr(s, old)
    assert value == getattr(s, new) and caught[0].filename == __file__


@pytest.mark.parametrize("where", list(RESIDUE_NAMES))
def test_module_residue_names_before_0_4_still_work_but_warn(where):
    """Each module's old name (ResidueGroup, GroupStats, ...) is its new one, with a FutureWarning."""
    import importlib
    module = importlib.import_module(f"constant_ph_utils.{where.split('.')[0]}")
    old, new = RESIDUE_NAMES[where]
    with pytest.warns(FutureWarning, match=rf"{old} is deprecated.*use {new}") as caught:
        value = getattr(module, old)
    assert value is getattr(module, new) and caught[0].filename == __file__


@pytest.fixture(scope="module")
def three_replicas(tmp_path_factory):
    """The first residue of a synthetic chain and its three replicas, MD1-MD3."""
    fx = make_fixture(tmp_path_factory.mktemp("renamed") / "data", basic_rows("A"))
    sites = cph.build_sites(cph.read_lambda_reference(str(fx.table)))
    replicas = [cph.XVGData(str(fx.replica_dirs[r]), lambda_coords=[c for s in sites for c in s.lambda_coords],
                            num_threads=1) for r in fx.replicas]
    return cph.build_residues(sites)[0], replicas, list(fx.replicas)


def _same(a, b):
    """Results of two calls are equal: arrays (NaN included), tables, dataclasses, tuples."""
    if isinstance(a, (tuple, list)):
        return len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    if isinstance(a, np.ndarray):
        return np.array_equal(a, b, equal_nan=True)
    if hasattr(a, "equals"):                                  # pandas
        return a.equals(b)
    if dataclasses.is_dataclass(a):
        return all(_same(getattr(a, f.name), getattr(b, f.name)) for f in dataclasses.fields(a))
    return a == b or (a != a and b != b)                      # NaN equals NaN here


#: Functions whose residue parameter is renamed in 0.4: (function, old keyword, other arguments).
RENAMED_PARAMETERS = [
    ("residue_fractions", "group", lambda res, reps, labels, tmp: dict(replicas=reps)),
    ("residue_stats", "group", lambda res, reps, labels, tmp: dict(replicas=reps)),
    ("residue_convergence", "group", lambda res, reps, labels, tmp: dict(replicas=reps)),
    ("convergence_curves", "group", lambda res, reps, labels, tmp: dict(replicas=reps)),
    ("convergence_table", "groups", lambda res, reps, labels, tmp: dict(replicas=reps, labels=labels)),
    ("fraction_tables", "groups",
     lambda res, reps, labels, tmp: dict(stats={res: cph.residue_stats(res, reps)}, labels=labels)),
    ("save_fraction_npz", "groups",
     lambda res, reps, labels, tmp: dict(stats={res: cph.residue_stats(res, reps)}, folder=str(tmp))),
]


@pytest.mark.parametrize("name, old, other", RENAMED_PARAMETERS, ids=[c[0] for c in RENAMED_PARAMETERS])
def test_parameters_renamed_in_0_4_still_accept_the_old_keyword(three_replicas, tmp_path, name, old, other):
    """
    group= / groups= still work until 0.5 with a FutureWarning at the caller's
    line, and give what residue= / residues= give; the signature shows the new name.
    """
    import inspect
    import warnings
    residue, replicas, labels = three_replicas
    func = getattr(cph, name)
    new = {"group": "residue", "groups": "residues"}[old]
    value = residue if old == "group" else [residue]
    assert new in inspect.signature(func).parameters and old not in inspect.signature(func).parameters
    with warnings.catch_warnings():
        warnings.simplefilter("error")                        # the new keyword never warns
        expected = func(**{new: value}, **other(residue, replicas, labels, tmp_path / "new"))
    with pytest.warns(FutureWarning, match=rf"{name}\({old}=\.\.\.\).*{name}\({new}=\.\.\.\)") as caught:
        got = func(**{old: value}, **other(residue, replicas, labels, tmp_path / "old"))
    assert caught[0].filename == __file__ and _same(got, expected)
    with pytest.raises(TypeError, match=f"both '{old}' and '{new}'"):
        func(**{old: value, new: value}, **other(residue, replicas, labels, tmp_path / "both"))


@pytest.mark.parametrize("name, old", [("plot_protonation_fraction", "groups"),
                                       ("plot_protonation_convergence", "groups"),
                                       ("single_residue_convergence", "group")])
def test_plot_parameters_renamed_in_0_4_still_accept_the_old_keyword(three_replicas, name, old):
    """The plotting functions take residue= / residues=; group= / groups= warn until 0.5."""
    residue, replicas, _ = three_replicas
    value = residue if old == "group" else [residue]
    with pytest.warns(FutureWarning, match=rf"{name}\({old}=\.\.\.\)"):
        getattr(plotting, name)(replicas=replicas, **{old: value})
    plt.close("all")


def test_lambda_coords_names_before_0_4_still_work_but_warn(tmp_path):
    """Site.coords and XVGData(coordids=...) are now lambda_coords; the old names warn until 0.5."""
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    with pytest.warns(FutureWarning, match="Site.lambda_coords"):
        assert site.coords == site.lambda_coords == (1,)
    (tmp_path / "cphmd-coord-1.xvg").write_text("0 0.1\n1 0.9\n")
    with pytest.warns(FutureWarning, match=r"XVGData\(lambda_coords=\.\.\.\)"):
        data = cph.XVGData(str(tmp_path), coordids=[1], num_threads=1)
    assert data.lambda_coords == [1] and data[1].shape == (2, 2)


def test_unknown_names_still_raise():
    with pytest.raises(AttributeError):
        cph.no_such_name


def test_interval_of_one_replica_is_undefined_not_clipped():
    """With n = 1 the interval is undefined: NaN bounds and no clipping flag (None)."""
    nan = float("nan")
    s = cph.fraction_stats([[0.3], [nan], [nan]])
    assert all(math.isnan(x) for x in s.ci95_bounded) and s.ci95_clipped is None


def test_each_chain_has_its_own_clipped_interval():
    """
    chain_ci95_bounded: each chain's average +- t(0.975, n - 1) SE over the
    replicas where that chain is defined, clipped to [0, 1]; NaN with fewer
    than two (chain C has one).
    """
    nan = float("nan")
    values = [[0.0, 0.5, 0.3], [0.02, 0.6, nan], [0.04, 0.7, nan]]
    s = cph.fraction_stats(values)
    for c, column in enumerate(zip(*values)):
        defined = [v for v in column if not math.isnan(v)]
        low, high = s.chain_ci95_bounded[c]
        if len(defined) < 2:
            assert math.isnan(low) and math.isnan(high)
            continue
        mean, se = ref.mean_se(defined)
        half = ref.t975(len(defined) - 1) * se
        assert (low, high) == (pytest.approx(max(mean - half, 0.0), rel=1e-10, abs=1e-12),
                               pytest.approx(min(mean + half, 1.0), rel=1e-10))
    assert s.chain_ci95_bounded[0][0] == 0.0                   # chain A's raw interval is below 0


def test_plotting_names_in_the_api_docs_exist():
    """Every name of plotting.__all__ resolves, including the constants python-api.md lists."""
    assert all(hasattr(plotting, name) for name in plotting.__all__)
    assert (plotting.MAX_REPLICA_LINES, plotting.ERROR_BARS) == (20, ("ci95", "se"))
    for name in ("ONE_LETTER", "RESIDUE_OF_GROUP", "PANEL_INCHES", "MAX_REPLICA_LINES",
                 "ERROR_BARS", "CHAIN_COLORS"):
        assert name in plotting.__all__, name


@pytest.mark.parametrize("error_bars", ["ci95", "se"])
@pytest.mark.parametrize("per_chain", [False, True])
def test_one_replica_bars_claim_no_interval(error_bars, per_chain):
    """
    With a single replica (the F37 case) the bars have no error bars, and the
    caption says why instead of naming a 95 % interval or ± SE.
    """
    sites = tuple(cph.Site(k, ch, 10, "ASPT", (k + 1,)) for k, ch in enumerate("AB"))
    residue = cph.Residue("ASPT", 10, sites)
    stats = {residue: cph.fraction_stats([[0.3, 0.5]])}
    figures = plotting.plot_protonation_fraction([None], [residue], stats=stats,
                                                 per_chain=per_chain, error_bars=error_bars)
    for fig in figures:
        caption = " ".join(t.get_text() for t in fig.texts).replace("\n", " ")
        assert "in the one replica, without an interval: one replica gives no standard error" in caption
        assert "95 %" not in caption and "± SE" not in caption and "Dot: the replica." in caption
        assert all(c.errorbar is None for ax in fig.axes for c in ax.containers)
        plt.close(fig)


def test_bar_charts_reject_unknown_error_bars():
    residues, stats = _one_residue(("A",))
    with pytest.raises(ValueError, match="error_bars must be one of 'ci95', 'se'"):
        plotting.plot_protonation_fraction([], residues, stats=stats, error_bars="sd")


def test_fraction_npz_holds_the_clipped_interval(tmp_path):
    """save_fraction_npz writes the clipped interval and the flag as plain numbers (no pickle)."""
    residues, stats = _one_residue(("A",))
    cph.save_fraction_npz(residues, stats, str(tmp_path))
    data = np.load(tmp_path / "ASPT_10_protonation_fraction.npz", allow_pickle=False)
    s = stats[residues[0]]
    assert float(data["ci95_low"]) == 0.0 and float(data["ci95_high"]) == pytest.approx(s.ci95[1])
    assert float(data["ci95_clipped"]) == 1.0 and float(data["res_proton_avg"]) == pytest.approx(0.4)
    one = cph.fraction_stats([[0.3], [float("nan")], [float("nan")]])
    cph.save_fraction_npz(residues, {residues[0]: one}, str(tmp_path / "one"))
    data = np.load(tmp_path / "one" / "ASPT_10_protonation_fraction.npz", allow_pickle=False)
    assert all(math.isnan(float(data[k])) for k in ("ci95_low", "ci95_high", "ci95_clipped"))


def test_undefined_values_are_left_out():
    nan = float("nan")
    s = cph.fraction_stats([[0.2, nan], [nan, nan], [0.4, 0.6]])
    assert (s.n_replicas, s.dof) == (2, 1)
    assert s.avg == pytest.approx(0.35) and s.se == pytest.approx(0.15)
    assert math.isnan(s.replica_values[1])
    one = cph.fraction_stats([[0.3], [nan], [nan]])
    assert one.n_replicas == 1 and math.isnan(one.se) and all(math.isnan(x) for x in one.ci95)


@pytest.mark.parametrize("b_minus_a, inconsistent, flagged", [
    (0.30, False, True),      # consistent and large
    (0.04, False, False),     # consistent but below the practical threshold
    (0.30, True, False),      # large on average but inconsistent across replicas
])
def test_chain_difference_flag(b_minus_a, inconsistent, flagged):
    a = np.array([0.2, 0.3, 0.25])
    noise = np.array([0.5, -0.5, 0.0]) if inconsistent else np.zeros(3)
    v = np.column_stack([a, a + b_minus_a + noise])
    s = cph.fraction_stats(v)
    values = {f"MD{r + 1}": {"A": v[r, 0], "B": v[r, 1]} for r in range(3)}
    assert s.chain_diff[1] == pytest.approx(ref.chain_difference(values, "B")[0])
    assert s.chain_flag == (flagged, flagged)
    assert s.asymmetric is flagged


def test_third_chain_is_compared_with_the_mean_of_the_others():
    v = np.array([[0.2, 0.25, 0.7], [0.3, 0.3, 0.75], [0.25, 0.2, 0.8]])
    s = cph.fraction_stats(v)
    values = {f"MD{r + 1}": dict(zip("ABC", v[r])) for r in range(3)}
    for k, ch in enumerate("ABC"):
        d, flag = ref.chain_difference(values, ch)
        assert s.chain_diff[k] == pytest.approx(d) and s.chain_flag[k] is flag
    assert s.chain_flag[2], "chain C differs from A and B"


def test_one_chain_has_no_chain_test():
    s = cph.fraction_stats([0.2, 0.4, 0.6])
    assert math.isnan(s.chain_diff[0]) and s.chain_flag == (False,)
    assert s.avg == pytest.approx(0.4) and s.se == pytest.approx(0.2 / math.sqrt(3))


def _running(lam):
    """Running protonated fraction of single-site lambda values, every frame assigned."""
    return np.cumsum(np.asarray(lam) < 0.2) / np.arange(1, len(lam) + 1)


def test_convergence_on_elapsed_time():
    """
    Three replicas written at 1, 2 and 1 ps, starting at different times,
    align on the time elapsed since each start, up to the end of the shortest.
    """
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    residue = cph.Residue("ASPT", 10, (site,))
    lam1 = np.array([0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0])          # 1 ps, t = 0..6 (shortest)
    lam2 = np.array([1.0, 0.0, 0.0, 1.0, 0.0])                    # 2 ps, t = 100..108
    lam3 = np.array([0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0])  # 1 ps, t = 20..28
    reps = [{1: np.column_stack([np.arange(7.0), lam1])},
            {1: np.column_stack([100.0 + 2.0 * np.arange(5), lam2])},
            {1: np.column_stack([20.0 + np.arange(9), lam3])}]
    time, mean, se, n = cph.residue_convergence(residue, reps)
    np.testing.assert_array_equal(time, np.arange(7.0))          # elapsed time of the shortest
    at2 = [0, 0, 1, 1, 2, 2, 3]                                   # last MD2 frame at or before t
    columns = np.vstack([_running(lam1), _running(lam2)[at2], _running(lam3)[:7]])
    expected = [ref.mean_se(columns[:, k]) for k in range(7)]
    np.testing.assert_allclose(mean, [m for m, _ in expected], rtol=1e-12)
    np.testing.assert_allclose(se, [s for _, s in expected], rtol=1e-12)
    assert list(n) == [3] * 7


def test_convergence_curves_keep_each_replica():
    """
    convergence_curves gives ConvergenceCurve objects that unpack as the five
    values of 0.3 (chain, time, avg, se, n), and hold each replica's running
    fraction at the points drawn (sampled_frames): the three replicas of
    test_convergence_on_elapsed_time, on the elapsed times of the shortest,
    average to avg. Per chain, each curve has its chain's values.
    """
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    residue = cph.Residue("ASPT", 10, (site,))
    lam1 = np.array([0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0])
    lam2 = np.array([1.0, 0.0, 0.0, 1.0, 0.0])
    lam3 = np.array([0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0])
    reps = [{1: np.column_stack([np.arange(7.0), lam1])},
            {1: np.column_stack([100.0 + 2.0 * np.arange(5), lam2])},
            {1: np.column_stack([20.0 + np.arange(9), lam3])}]
    (curve,) = cph.convergence_curves(residue, reps, max_points=3)
    chain, time, avg, se, n = curve
    assert isinstance(curve, cph.ConvergenceCurve) and chain is None and curve.n_replicas is n
    assert list(curve.points) == list(cph.sampled_frames(7, 3)) == [0, 2, 4, 6]
    expected = np.vstack([_running(lam1), _running(lam2)[[0, 0, 1, 1, 2, 2, 3]], _running(lam3)[:7]])
    np.testing.assert_allclose(curve.replica_values, expected[:, curve.points], rtol=1e-12)
    np.testing.assert_allclose(np.mean(curve.replica_values, axis=0), avg[curve.points], rtol=1e-12)

    dimer = cph.Residue("ASPT", 10, (site, cph.Site(1, "B", 10, "ASPT", (2,))))
    reps = [{1: r[1], 2: np.column_stack([r[1][:, 0], 1.0 - r[1][:, 1]])} for r in reps]
    a, b = cph.convergence_curves(dimer, reps, per_chain=True, max_points=3)
    assert (a.chain, b.chain) == ("A", "B")
    np.testing.assert_allclose(a.replica_values + b.replica_values, 1.0, rtol=1e-12)


def test_convergence_table_has_a_column_per_replica():
    """
    convergence_table(labels=...) adds each replica's values; a label named
    like a column, or curves computed for other points, are refused.
    """
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    residue = cph.Residue("ASPT", 10, (site,))
    rng = np.random.default_rng(3)
    reps = [{1: np.column_stack([np.arange(50.0), rng.choice([0.05, 0.95], 50)])} for _ in range(3)]
    table = cph.convergence_table(reps, [residue], max_points=10, labels=["MD1", "MD2", "MD3"])
    assert list(table.columns[-4:]) == ["n_replicas", "MD1", "MD2", "MD3"]
    np.testing.assert_allclose(table[["MD1", "MD2", "MD3"]].mean(axis=1), table["proton_avg"], rtol=1e-12)
    with pytest.raises(ValueError, match="'time_ps'"):
        cph.convergence_table(reps, [residue], labels=["time_ps", "MD2", "MD3"])
    curves = {residue: cph.convergence_curves(residue, reps, max_points=10)}
    with pytest.raises(ValueError, match="other points"):
        cph.convergence_table(reps, [residue], max_points=20, curves=curves, labels=["MD1", "MD2", "MD3"])
    assert "MD1" not in cph.convergence_table(reps, [residue], max_points=20, curves=curves).columns


def test_convergence_counts_from_the_start_of_each_replica(tmp_path):
    """
    With begin_ps, the convergence time still counts from each replica's first
    frame, so the curves start at begin_ps, and each running fraction starts at
    its first frame kept. A replica whose first frame kept comes later than a
    time of the grid is undefined there. The frame columns of the tables are
    rows of the XVG files.
    """
    site = cph.Site(0, "A", 10, "ASPT", (1,))
    residue = cph.Residue("ASPT", 10, (site,))
    lam = {"MD1": [1, 0, 1, 0, 1, 1, 0, 0, 1, 0],                 # 1 ps from t = 0: shortest
           "MD2": [0, 0, 1, 0, 1, 1],                             # 2 ps from t = 100
           "MD3": [1, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1]}           # 1 ps from t = 20
    time = {"MD1": np.arange(10.0), "MD2": 100.0 + 2.0 * np.arange(6),
            "MD3": 20.0 + np.arange(12.0)}
    replicas = []
    for rep in lam:
        (tmp_path / rep).mkdir()
        _write_timed_xvg(tmp_path / rep / "cphmd-coord-1.xvg", time[rep], lam[rep])
        replicas.append(cph.XVGData(str(tmp_path / rep), lambda_coords=[1], num_threads=1,
                                    begin_ps=3.0))
    assert [r.begin_row for r in replicas] == [3, 2, 3]      # MD2 keeps t = 104 ps on
    t, mean, se, n = cph.residue_convergence(residue, replicas)
    np.testing.assert_array_equal(t, np.arange(3.0, 10.0))       # elapsed 3..9 ps of MD1
    run = {rep: _running(np.array(lam[rep][row:], float))
           for rep, row in zip(lam, (3, 2, 3))}
    md2 = [np.nan, 0, 0, 1, 1, 2, 2]                              # MD2 kept from elapsed 4 ps
    for k in range(7):
        values = [run["MD1"][k], run["MD3"][k]]
        if not np.isnan(md2[k]):
            values.append(run["MD2"][int(md2[k])])
        m, s = ref.mean_se(values)
        assert (mean[k], n[k]) == (pytest.approx(m, rel=1e-12), len(values)), k
        assert se[k] == pytest.approx(s, rel=1e-12), k

    table = cph.convergence_table(replicas, [residue])
    assert list(table["frame"]) == list(range(3, 10))             # MD1's rows
    assert list(table["time_ps"]) == list(np.arange(3.0, 10.0))
    md2_table = cph.running_avg_table(replicas[1], [site])
    assert list(md2_table["frame"]) == [2, 3, 4, 5]
    assert list(md2_table["time_ps"]) == [104.0, 106.0, 108.0, 110.0]


# ---------------------------------------------------------- package layout ---

#: Each module may import only modules of a lower rank: dependencies point one way.
MODULE_RANK = {"_deprecation": -1, "inputs": 0, "potentials": 0.5, "residues": 1, "mdp": 1.5, "neighbours": 1.7,
               "protonation": 2,
               "sampling": 3, "stats": 4, "barrier": 4.5, "barrier_record": 4.6, "export": 5, "plotting.style": 6, "plotting.replica": 7,
               "plotting.convergence": 7, "plotting.bars": 7, "plotting.barrier": 7, "plotting": 8, "cli": 9,
               "barrier_cli": 10}


def _package_imports(path, package_dir):
    """(module, imported module) for every import of a package module in ``path``."""
    import ast
    rel = path.relative_to(package_dir).with_suffix("")
    parts = [p for p in rel.parts if p != "__init__"]
    module = ".".join(parts)
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.ImportFrom) and node.level:
            here = parts[:len(parts) - node.level + (rel.name == "__init__")]
            target = ".".join(here + (node.module.split(".") if node.module else []))
            yield module, target
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module]
            for name in names:
                yield module, name


def test_modules_depend_only_on_earlier_ones():
    """
    inputs -> potentials -> residues -> mdp -> neighbours -> protonation -> sampling -> stats
    -> barrier -> barrier_record -> export -> plotting -> cli -> barrier_cli:
    a module imports only modules before it (the private _deprecation helper
    comes first), and the analysis modules never import matplotlib.
    """
    from pathlib import Path
    package_dir = Path(cph.__file__).parent
    wrong = []
    for path in sorted(package_dir.rglob("*.py")):
        for module, target in _package_imports(path, package_dir):
            if module in ("", "__main__"):                  # the package itself re-exports
                continue
            if target.split(".")[0] == "matplotlib" and MODULE_RANK[module] < MODULE_RANK["plotting.style"]:
                wrong.append(f"{module} imports matplotlib")
            if target in MODULE_RANK and MODULE_RANK[target] >= MODULE_RANK[module]:
                wrong.append(f"{module} imports {target}")
            if target == "" and module not in ("cli", "barrier_cli"):
                wrong.append(f"{module} imports the package __init__")
    assert not wrong, wrong


# ------------------------------------------------------- removed 0.1 functions ---

#: The coordinate-based functions of 0.1, deprecated in 0.2 and removed in 0.3.
REMOVED_IN_0_3 = ("get_replica_fractions", "get_statistics", "get_protonation_timeseries",
                  "get_histidine_replica_fractions", "get_histidine_statistics",
                  "get_histidine_protonation_timeseries", "resid2coordid")


def test_0_1_functions_are_removed():
    """The functions deprecated in 0.2 are gone from the package in 0.3."""
    import importlib.util
    assert not [name for name in REMOVED_IN_0_3 if hasattr(cph, name) or name in cph.__all__]
    assert importlib.util.find_spec("constant_ph_utils._legacy") is None


# ------------------------------------------ numbers quoted in the reference manual ---

def test_coverage_table_of_statistics_md():
    """
    statistics.md: the chance that x̄ ± k SE contains the true mean is
    P(|T| < k) for Student's t with n - 1 degrees of freedom (± 1 SD is
    k = √n), and the half-width t s / √n for n = 3, 5, 10.
    """
    from scipy.stats import t as student_t
    table = {3: (58, 77, 81, 95), 5: (63, 91, 88, 95), 10: (66, 99, 92, 95)}
    for n, percents in table.items():
        tq = student_t.ppf(0.975, n - 1)
        ks = (1.0, math.sqrt(n), 1.96, tq)
        assert tuple(round(100 * (2 * student_t.cdf(k, n - 1) - 1)) for k in ks) == percents, n
    half = [student_t.ppf(0.975, n - 1) / math.sqrt(n) for n in (3, 5, 10)]
    assert [round(h, 2) for h in half] == [2.48, 1.24, 0.72]


def test_double_well_baseline_of_protonation_states_md():
    """
    protonation-states.md, "What the cutoffs count": the Boltzmann density at
    300 K of the GROMACS double-well bias alone (Aho et al., JCTC 2022, SI eq S1,
    parameters of Table S1) puts 17 % (7.5 kJ/mol) and 30 % (5.0 kJ/mol) of λ
    between 0.2 and 0.8; the pH step sits at x0 = 2a (SI eq S7): 0.087 and
    0.073. The barrier heights come out as given.
    """
    from scipy.special import erf
    kt = 0.0083144626 * 300.0
    table_s1 = {7.5: dict(k=4.7431, a=0.0435, b=0.0027, d=3.75, s=0.30, w=1000.0, r=13.5, m=0.2019),
                5.0: dict(k=3.1889, a=0.0363, b=0.0044, d=2.50, s=0.30, w=1000.0, r=13.5, m=0.2019)}
    x = np.linspace(-0.6, 1.6, 440_001)
    for barrier, (share, step) in {7.5: (17, 0.087), 5.0: (30, 0.073)}.items():
        p = table_s1[barrier]
        v = (-p["k"] * (np.exp(-(x - 1 - p["b"]) ** 2 / (2 * p["a"] ** 2))
                        + np.exp(-(x + p["b"]) ** 2 / (2 * p["a"] ** 2)))
             + p["d"] * np.exp(-(x - 0.5) ** 2 / (2 * p["s"] ** 2))
             + 0.5 * p["w"] * (2 - erf(p["r"] * (x + p["m"])) + erf(p["r"] * (x - 1 - p["m"]))))
        assert np.interp(0.5, x, v) - v.min() == pytest.approx(barrier, abs=0.01)
        rho = np.exp(-(v - v.min()) / kt)
        assert round(100 * rho[(x > 0.2) & (x < 0.8)].sum() / rho.sum()) == share
        assert round(2 * p["a"], 3) == step

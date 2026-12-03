"""
Self-tests of the audit tooling: the synthetic data, the reference oracle, the
CSV readers and the CLI harness must be right before anything is judged
against them. Generation and oracle checks run in memory; only file-format
round trips and the harness itself touch (temporary) files.
"""

import math
import warnings

import numpy as np
import pytest

from tests import reference as ref
from tests.conftest import REFERENCE_DATA, assert_user_error, cli_args, run_cli
from tests.outputs import (OutputFormatError, count_rows, find, histogram_total, read_fractions,
                           read_series, tick_time_ns)
from tests.synth import basic_rows, generate, make_fixture, table_rows


def _same(a, b):
    return (math.isnan(a) and math.isnan(b)) or a == b


# ------------------------------------------------- synthetic data + oracle ---

@pytest.mark.parametrize("variant", [
    dict(),
    dict(lengths=[5000, 6500, 5800], dt=2.0),                # unequal replicas, 2 ps output
    dict(replicas=["r1", "r2", "r3"],                         # one replica with no assigned frame
         frac=lambda s, ch, r: None if r == 2 else 0.25 + 0.25 * r),
    dict(unassigned=0.0),
])
def test_oracle_reproduces_synthetic_truth_in_memory(variant):
    data = generate(basic_rows(), seed=3, **variant)
    got = ref.analyse_arrays(table_rows(data.rows), data.lam)
    for s, (resname, resid, chain, _) in enumerate(data.rows):
        site = got[(chain, resname, resid)]
        truth = [data.truth[(s, chain, rep)] for rep in data.replicas]
        for rep, t in zip(data.replicas, truth):
            assert _same(site["replicas"][rep], t), (resname, rep)
            assert _same(site["cumulative"][rep][-1], t), "cumulative series ends at the fraction"
        defined = [t for t in truth if not math.isnan(t)]
        mean, se = ref.mean_se(defined)
        assert (site["n"], site["mean"]) == (len(defined), mean)
        assert _same(site["se"], se)


@pytest.mark.parametrize("fmt", [
    dict(),                                    # phbuilder < 1.3 header
    dict(header="state#"),                     # phbuilder >= 1.3 header
    dict(blank_chain=True),                    # old phbuilder, empty chain id
    dict(table_tail="\n\n"),                   # trailing blank lines
])
def test_oracle_reproduces_synthetic_truth_from_files(tmp_path, fmt):
    fx = make_fixture(tmp_path, basic_rows(), seed=4, **fmt)
    got = ref.analyse(fx.table, fx.replica_dirs)
    chain = "" if fmt.get("blank_chain") else "A"
    for s, (resname, resid, _, _) in enumerate(fx.rows):
        for rep in fx.replicas:
            assert got[(chain, resname, resid)]["replicas"][rep] == fx.truth[(s, "A", rep)]


def test_synthetic_lambdas_are_realistic_and_unambiguous():
    data = generate(basic_rows(), seed=5)
    lam = data.lam["MD1"]
    rows = table_rows(data.rows)
    single = np.concatenate([lam[r["coord"]] for r in rows if r["resname"] != "HSPT"])
    assert single.min() < 0 and single.max() > 1, "lambda excursions beyond [0, 1] are covered"
    assert np.min(np.abs(single[:, None] - np.array([0.2, 0.8]))) >= 0.1, "far from thresholds"
    his = np.vstack([lam[r["coord"]] for r in rows if r["resname"] == "HSPT"])
    assert np.allclose(his.sum(axis=0), 1.0, atol=2e-4), "histidine lambdas sum to 1"


def test_oracle_reader_agrees_with_numpy():
    path = REFERENCE_DATA / "GTR1I_IF_cph6" / "MD1" / "analysis" / "cphmd-coord-1.xvg"
    a = ref.read_xvg(path)
    b = np.loadtxt(path, comments=("#", "@"), usecols=(0, 1))
    assert a.shape == b.shape and np.array_equal(a, b)


def test_oracle_definitions_by_hand():
    site = dict(coords=[1])
    # strict thresholds: exactly 0.2 and 0.8 are not assigned
    lam = {1: np.array([0.2, 0.8, 0.1999, 0.8001, 0.5, -0.09, 1.09])}
    assert ref.counts(site, lam) == (2, 2)
    # histidine: state 1 on = protonated, state 2 or 3 on = deprotonated (eq 19)
    his = dict(coords=[1, 2, 3])
    lam = {1: np.array([0.98, 0.01, 0.02, 0.34]),
           2: np.array([0.01, 0.97, 0.01, 0.33]),
           3: np.array([0.01, 0.02, 0.97, 0.33])}
    assert ref.counts(his, lam) == (1, 2)
    # a (unphysical) frame with two neutral states on counts twice, consistently
    lam = {1: np.array([-0.7]), 2: np.array([0.85]), 3: np.array([0.85])}
    assert ref.counts(his, lam) == (0, 2) and ref.cumulative(his, lam)[-1] == 0.0
    assert math.isnan(ref.fraction(0, 0)), "NaN when nothing is assigned"
    # replica statistics: SE = std(ddof=1) / sqrt(n) = 0.2 / sqrt(3)
    assert ref.mean_se([0.2, 0.4, 0.6]) == pytest.approx((0.4, 0.2 / math.sqrt(3)), abs=1e-15)
    assert math.isnan(ref.mean_se([0.7])[1])


def test_replica_level_chain_estimator():
    # the replica is the sample: chains averaged within each replica first
    values = {"MD1": {"A": 0.2, "B": 0.4}, "MD2": {"A": 0.6, "B": 0.8}, "MD3": {"A": 0.3, "B": 0.5}}
    mean, se, n, reps = ref.replica_level(values)
    # replica values 0.3, 0.7, 0.4: mean 1.4/3; squared deviations sum 0.26/3, /2 -> var 0.0433
    assert reps == pytest.approx([0.3, 0.7, 0.4])
    assert (n, mean, se) == (3, pytest.approx(1.4 / 3), pytest.approx(math.sqrt(0.13 / 3) / math.sqrt(3)))
    nan = float("nan")
    mean, se, n, reps = ref.replica_level({"MD1": {"A": 0.2, "B": nan},   # undefined chain skipped
                                           "MD2": {"A": nan, "B": nan},   # undefined replica skipped
                                           "MD3": {"A": 0.4, "B": 0.6}})
    assert (n, mean, se) == (2, pytest.approx(0.35), pytest.approx(0.15))
    assert math.isnan(reps[1])


def test_reference_t_quantiles_and_chain_difference():
    assert ref.t975(1) == pytest.approx(12.7062, abs=1e-4)
    assert ref.t975(2) == pytest.approx(4.3027, abs=1e-4)
    # B is 0.3 above A in every replica: a consistent and large difference
    shifted = {r: {"A": a, "B": a + 0.3} for r, a in (("MD1", 0.2), ("MD2", 0.3), ("MD3", 0.25))}
    assert ref.chain_difference(shifted, "B") == (pytest.approx(0.3), True)
    # consistent but below the practical threshold
    small = {r: {"A": a, "B": a + 0.05} for r, a in (("MD1", 0.2), ("MD2", 0.3), ("MD3", 0.25))}
    assert ref.chain_difference(small, "B") == (pytest.approx(0.05), False)
    # large but inconsistent: d = +0.6, -0.6, +0.3 -> mean 0.1, SE 0.37
    noisy = {"MD1": {"A": 0.2, "B": 0.8}, "MD2": {"A": 0.8, "B": 0.2}, "MD3": {"A": 0.3, "B": 0.6}}
    assert ref.chain_difference(noisy, "B")[1] is False


def test_convergence_oracle():
    nan = float("nan")
    mean, se, n = ref.convergence([np.array([nan, nan, 0.5, 0.5, 0.9]),
                                   np.array([1.0, 1.0, 1.0, 0.5]),
                                   np.array([nan, 0.5, 0.5, 0.5, 0.5])])
    assert len(mean) == 4, "cut to the shortest replica"
    assert list(n) == [1, 2, 3, 3], "replicas not yet defined are skipped"
    assert mean[0] == 1.0 and math.isnan(se[0]), "one defined replica: no SE"
    assert mean[1] == pytest.approx(0.75) and se[1] == pytest.approx(0.25)     # ddof=1
    assert mean[2] == pytest.approx(2 / 3) and se[2] == pytest.approx(1 / 6)
    assert se[3] == 0.0
    # on equal-length replicas the last point equals the per-site mean
    data = generate(basic_rows(), seed=6)
    got = ref.analyse_arrays(table_rows(data.rows), data.lam)
    for site in got.values():
        m, s, _ = ref.convergence(list(site["cumulative"].values()))
        assert m[-1] == pytest.approx(site["mean"], abs=1e-15)
        assert s[-1] == pytest.approx(site["se"], abs=1e-15)


# ------------------------------------------------------------ CSV readers ---

def test_csv_readers_never_hide_data(tmp_path):
    p = tmp_path / "fr.csv"
    p.write_text("resname,resid,prot_avg,prot_se,replica_1,replica_2,replica_3\n"
                 "GLUT,20,0.5,0.1,0.4,0.6,0.5\nGLUT,20,0.7,0.1,0.6,0.8,0.7\n")
    with pytest.raises(OutputFormatError):
        read_fractions(p)                                  # two rows for one residue
    p.write_text("chain,resname,resid,proton_avg,proton_se,n_replicas,MD1,MD2,MD3\n"
                 ",GLUT,20,0.5,0.1,3,0.4,0.6,0.5\nA,GLUT,20,0.7,,1,0.7,,\n")
    rows = read_fractions(p, labels=["MD1", "MD2", "MD3"])
    assert set(rows) == {("", "GLUT", 20), ("A", "GLUT", 20)}, "blank chain ids are kept"
    assert rows[("A", "GLUT", 20)].n == 1 and math.isnan(rows[("A", "GLUT", 20)].se)
    assert len(rows[("", "GLUT", 20)].replicas) == 3
    with pytest.raises(OutputFormatError):
        read_fractions(p)                                  # replica columns not identified
    with pytest.raises(OutputFormatError):
        read_fractions(p, labels=["MD1", "MD2", "MD4"])    # a replica column is missing
    with pytest.raises(OutputFormatError):
        find(rows, "GLUT", 20)                             # ambiguous without a chain
    assert find(rows, "GLUT", 20, chain="A").avg == 0.7

    # per-(replica, chain) columns, 'NA' cells, a chain literally called 'NA'
    p.write_text("chain,resname,resid,proton_avg,proton_se,MD1_A,MD1_B,MD2_A,MD2_B,MD3_A,MD3_B\n"
                 "NA,GLUT,20,0.5,0.1,0.4,0.6,NA,0.5,0.45,0.55\n")
    row = read_fractions(p, labels=["MD1", "MD2", "MD3"])[("NA", "GLUT", 20)]
    assert len(row.replicas) == 6 and math.isnan(row.replicas[2])
    p.write_text("resname,resid,prot_avg,prot_se,replica_1,replica_2,replica_3\n"
                 "GLUT,20,0.5,0.1,0.4,undefined,0.6\n")
    with pytest.raises(OutputFormatError):
        read_fractions(p)                                  # a non-numeric cell is named
    p.write_text("resname,resid,prot_avg\nHSPT,30,0.5\nHSPT,30,0.6\nHSPT,31,0.2\n")
    assert count_rows(p, "HSPT", 30) == 2 and count_rows(p, "HSPT", 99) == 0

    s = tmp_path / "ts.csv"
    s.write_text("resname,resid,frame,proton_running_avg\n"
                 "HSPT,30,0,1.0\nHSPT,30,1,0.5\nHSPT,30,0,1.0\nHSPT,30,1,0.5\n")
    assert len(read_series(s)[(None, "HSPT", 30)]) == 2, "identical repeated blocks collapse"
    s.write_text("resname,resid,frame,proton_running_avg\nHSPT,30,0,1.0\nHSPT,30,0,0.0\n")
    with pytest.raises(OutputFormatError):
        read_series(s)                                     # conflicting values are not hidden


# ---------------------------------------------------------------- harness ---

def fake_main(argv):
    """A stand-in for the command line's main(argv), to test the harness itself."""
    import logging
    import sys
    import matplotlib.pyplot as plt
    mode = argv[0]
    warnings.warn("tool warning", UserWarning)
    print("to stdout")
    print("to stderr", file=sys.stderr)
    plt.plot([0, 1])
    plt.savefig("fig.png")
    if mode == "exit3":
        sys.exit(3)
    if mode == "keyerror":
        {}[1]
    if mode == "valueerror":
        raise ValueError("bad input: cphmd-coord-2.xvg")
    if mode == "badformat":
        plt.savefig("fig.xyz")
    if mode == "logging":
        logging.warning("logged warning")


def test_harness_records_outputs_warnings_and_figures(tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")      # pytest -W error must not leak into the run
        res = run_cli(["ok"], cwd=tmp_path, main=fake_main).check()
    assert "to stdout" in res.stdout and "to stderr" in res.stderr
    assert "UserWarning: tool warning" in res.stderr and len(res.warnings) == 1
    assert (tmp_path / "fig.png").stat().st_size > 0, "figures are really rendered"
    assert "fig.png" in res.figures and res.figures["fig.png"].axes
    quick = run_cli(["ok"], cwd=tmp_path, main=fake_main, render=False).check()
    assert (tmp_path / "fig.png").stat().st_size == 0 and "fig.png" in quick.figures


def test_harness_captures_logging(tmp_path):
    res = run_cli(["logging"], cwd=tmp_path, main=fake_main).check()
    assert "logged warning" in res.stderr


def test_tick_time_reads_shared_and_plain_axes():
    import matplotlib.pyplot as plt
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True)
    for ax in (top, bottom):
        ax.plot([0, 6000, 12000], [0, 1, 2])
    ax_ns = fig.add_subplot(3, 3, 9)
    ax_ns.plot([0, 6, 12], [0, 1, 2])
    ax_ns.set_xticks([0, 5, 10], ["0 ns", "5 ns", "10 ns"])
    fig.canvas.draw()
    top.set_xticks([0, 5000, 10000], ["0", "5", "10"]); top.tick_params(labelbottom=False)
    bottom.set_xticks([0, 5000, 10000], ["0", "5", "10"])
    assert tick_time_ns(top, 12000) == pytest.approx(12.0)     # labels hidden by sharex
    assert tick_time_ns(ax_ns, 12) == pytest.approx(12.0)      # "5 ns" style labels
    fig2, ax2 = plt.subplots()
    ax2.plot([1e6, 1e6 + 10], [0, 1])                          # ScalarFormatter offset
    fig2.canvas.draw()
    with pytest.raises(OutputFormatError):
        tick_time_ns(ax2, 1e6 + 10)
    plt.close("all")


def test_histogram_total_reads_bars_and_outlines():
    import matplotlib.pyplot as plt
    values = np.random.default_rng(0).normal(size=1234)
    fig, (bars, outline) = plt.subplots(1, 2)
    bars.hist(values, bins=50)
    outline.stairs(*np.histogram(values, bins=50), fill=True)
    assert histogram_total(bars) == histogram_total(outline) == 1234
    plt.close(fig)


def test_harness_error_contract(tmp_path):
    exit3 = run_cli(["exit3"], cwd=tmp_path, main=fake_main)
    assert isinstance(exit3.exc, SystemExit) and exit3.exc.code == 3
    assert_user_error(exit3)
    value = run_cli(["valueerror"], cwd=tmp_path, main=fake_main)
    assert_user_error(value, match=r"cphmd-coord-2\.xvg")
    with pytest.raises(AssertionError):
        assert_user_error(value, match=r"cphmd-coord-9\.xvg")      # someone else's message
    crash = run_cli(["keyerror"], cwd=tmp_path, main=fake_main)
    with pytest.raises(AssertionError):
        assert_user_error(crash)                                   # a bare KeyError is a crash
    with pytest.raises(AssertionError):
        assert_user_error(run_cli(["ok"], cwd=tmp_path, main=fake_main))
    bad = run_cli(["badformat"], cwd=tmp_path, main=fake_main, render=False)
    assert isinstance(bad.exc, ValueError), "format still validated without rendering"


def test_make_run_refuses_name_reuse(make_run):
    def version(base):
        return None, ["--version"]

    def other(base):
        return None, ["--version"]

    _, res = make_run("harness_version", version)
    assert res.ok and "constant-ph-utils" in res.stdout
    assert make_run("harness_version", version)[1] is res, "cached"
    with pytest.raises(AssertionError):
        make_run("harness_version", other)


def test_cli_harness_runs_the_real_program(tmp_path):
    fx = make_fixture(tmp_path / "data", basic_rows())
    (tmp_path / "out").mkdir()
    res = run_cli(cli_args(fx, run_type="Debug"), cwd=tmp_path).check()
    for rep in ("MD1", "MD2", "MD3"):
        assert {f"{rep}_histograms.png", f"{rep}_running_avg.png"} <= set(res.figures)
        assert (tmp_path / "out" / f"{rep}_histograms.png").stat().st_size > 0
    assert "Done" in res.stdout

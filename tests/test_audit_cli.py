"""
End-to-end audit through the command line, on synthetic systems whose
protonation fractions are known exactly.

Every number the tool writes is compared with the exact truth and with the
independent reference implementation (tests/reference.py).
"""

import importlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import constant_ph_utils as cph
from tests import reference as ref
from tests.conftest import assert_user_error, cli_args, run_cli
from tests.outputs import find, histogram_total, read_fractions, read_series, tick_time_ns
from tests.synth import basic_rows, make_fixture

RTOL = 1e-12


def build_single(base):
    fx = make_fixture(base / "data", basic_rows(), seed=11)
    return fx, cli_args(fx)


def build_debug(base):
    fx = make_fixture(base / "data", basic_rows(), seed=12)
    return fx, cli_args(fx, run_type="Debug")


def build_dimer(base):
    rows = basic_rows("A") + basic_rows("B")
    fx = make_fixture(base / "data", rows, seed=13)
    return fx, cli_args(fx, extra=["--chains", "A", "B"])


@pytest.fixture(scope="module")
def single(make_run):
    fx, res = make_run("audit_single", build_single)
    return fx, res.check()


@pytest.fixture(scope="module")
def oracle(single):
    fx, _ = single
    return ref.analyse(fx.table, fx.replica_dirs)


# ----------------------------------------------------------- single chain ---

def test_publication_run_writes_all_outputs(single):
    fx, res = single
    out = res.cwd / "out"
    prefix = "-".join(fx.replicas)                    # MD1-MD2-MD3
    pngs = [f"{r}_{kind}.png" for r in fx.replicas for kind in ("histograms", "running_avg")]
    for name in pngs + [f"{prefix}_convergence.png"]:
        assert (out / name).stat().st_size > 0, name
    bars = [f for n, f in res.figures.items() if n.startswith(f"{prefix}_protonation_fraction")]
    assert bars, sorted(res.figures)
    # Fraction axes say what the CSV columns hold: the protonated fraction
    for fig in bars:
        labels = {ax.get_ylabel() for ax in fig.axes if ax.get_visible() and ax.get_ylabel()}
        assert labels == {"Protonated fraction"}, labels
    csvs = [f"{r}_protonation_running_avg.csv" for r in fx.replicas]
    for name in csvs + ["protonation_convergence.csv", "protonation_fractions.csv"]:
        assert (out / "csv" / name).exists(), name


def test_fractions_equal_exact_truth_and_reference(single, oracle):
    fx, res = single
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    assert len(rows) == len(fx.rows), "one row per titratable site (histidine once)"
    for s, (resname, resid, chain, _) in enumerate(fx.rows):
        row = find(rows, resname, resid)
        truth = [fx.truth[(s, chain, rep)] for rep in fx.replicas]
        np.testing.assert_allclose(row.replicas, truth, rtol=RTOL)
        site = oracle[(chain, resname, resid)]
        assert row.avg == pytest.approx(site["mean"], rel=RTOL)
        assert row.se == pytest.approx(site["se"], rel=RTOL)
        assert (row.avg, row.se) == pytest.approx(ref.mean_se(truth), rel=RTOL)


@pytest.mark.parametrize("rep", ["MD1", "MD2", "MD3"])
def test_running_avg_equal_reference(single, oracle, rep):
    fx, res = single
    series = read_series(res.cwd / f"out/csv/{rep}_protonation_running_avg.csv")
    assert len(series) == len(fx.rows)
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        expected = site["cumulative"][rep][df["frame"].to_numpy()]
        np.testing.assert_allclose(df["proton_running_avg"], expected, rtol=RTOL, equal_nan=True)


def test_convergence_equals_reference(single, oracle):
    fx, res = single
    series = read_series(res.cwd / "out/csv/protonation_convergence.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        mean, se, n = ref.convergence([site["cumulative"][r] for r in fx.replicas])
        frames = df["frame"].to_numpy()
        both = n[frames] == len(fx.replicas)      # frames where every replica is defined
        assert both.mean() > 0.99
        np.testing.assert_allclose(df["proton_avg"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["proton_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)


def test_time_axes_at_1_ps_spacing(single):
    """
    With lambda written every 1 ps (phbuilder's default), the last point of
    each time-series and convergence panel is labelled at the run's end time.
    (The 2 ps case is the F28 regression test.)
    """
    fx, res = single
    ends = {rep: fx.time[rep][-1] / 1000 for rep in fx.replicas}
    expected = {f"{rep}_running_avg.png": ends[rep] for rep in fx.replicas}
    expected[f"{'-'.join(fx.replicas)}_convergence.png"] = min(ends.values())
    for name, t_end in expected.items():
        checked = 0
        for ax in res.figures[name].axes:
            xs = [l.get_xdata()[-1] for l in ax.lines if len(l.get_xdata()) > 2]
            xs += [max(c.get_offsets()[:, 0]) for c in ax.collections if len(c.get_offsets()) > 2]
            if ax.get_visible() and xs:          # a panel with data (lines or points)
                t = tick_time_ns(ax, max(xs))
                assert 0.95 * t_end <= t <= 1.01 * t_end, (name, t, t_end)
                checked += 1
        assert checked, f"{name}: no panel with data"


def test_histograms_contain_every_frame(single):
    fx, res = single
    for rep in fx.replicas:
        panels = [ax for ax in res.figures[f"{rep}_histograms.png"].axes if ax.patches]
        n_coords = sum(k for *_, k in fx.rows)
        assert len(panels) == n_coords, "one lambda histogram per coordinate"
        for ax in panels:
            assert histogram_total(ax) == len(fx.time[rep])


# ------------------------------------------------------------------ modes ---

def test_debug_mode_makes_only_per_replica_plots(make_run):
    fx, res = make_run("audit_debug", build_debug)
    res.check()
    for rep in fx.replicas:
        assert {f"{rep}_histograms.png", f"{rep}_running_avg.png"} <= set(res.figures)
        assert (res.cwd / f"out/csv/{rep}_protonation_running_avg.csv").exists()
    assert not any("convergence" in n or "protonation_fraction" in n for n in res.figures)
    assert not (res.cwd / "out/csv/protonation_fractions.csv").exists()


def test_statistics_report_n_df_and_t_interval(single):
    """
    Every SE comes with n, its degrees of freedom and a 95 % interval from
    Student's t, clipped to [0, 1] with a flag saying when clipping changed it;
    the raw interval can be rebuilt from proton_avg and proton_se.
    """
    fx, res = single
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv")
    clipped = 0
    for (chain, resname, resid), site in ref.analyse(fx.table, fx.replica_dirs).items():
        line = table[(table.resname == resname) & (table.resid == resid)].iloc[0]
        assert (line["n_replicas"], line["dof"]) == (3, 2)
        half = ref.t975(2) * site["se"]
        low, high = site["mean"] - half, site["mean"] + half
        assert (line["ci95_low"], line["ci95_high"]) == \
            (pytest.approx(max(low, 0.0), rel=1e-9, abs=1e-12), pytest.approx(min(high, 1.0), rel=1e-9))
        assert bool(line["ci95_clipped"]) == (low < 0 or high > 1)
        rebuilt = line["proton_avg"] - ref.t975(2) * line["proton_se"]
        assert rebuilt == pytest.approx(low, rel=1e-9, abs=1e-12)
        clipped += bool(line["ci95_clipped"])
    assert 0 < clipped < len(table)          # both cases occur in this fixture
    assert "weighted equally" in res.output and "clipped to [0, 1]" in res.output
    assert "average ± SE over the 3 replicas" in res.output


def test_dimer_averages_chains_within_each_replica(make_run):
    """
    --chains A B: the replica is the independent sample. Each replica's value
    is the mean of its two chains; mean and SE are taken over the 3 replica
    values (n = 3, dof = 2). Each chain also gets its own mean and SE, and every
    (replica, chain) value is in the long table.
    """
    fx, res = make_run("audit_dimer", build_dimer)
    res.check()
    csv = res.cwd / "out/csv/protonation_fractions.csv"
    rows = read_fractions(csv, labels=fx.replicas)
    assert len(rows) == len(basic_rows("A")), "one row per residue of the homodimer"
    table = pd.read_csv(csv)
    long = pd.read_csv(res.cwd / "out/csv/protonation_fractions_long.csv")
    for resname, resid, _, _ in basic_rows("A"):
        values = {rep: {ch: fx.true_fraction(resname, resid, ch, rep) for ch in ("A", "B")}
                  for rep in fx.replicas}
        mean, se, n, rep_values = ref.replica_level(values)
        row = find(rows, resname, resid)
        assert row.n == n == 3
        np.testing.assert_allclose(row.replicas, rep_values, rtol=RTOL)
        assert row.avg == pytest.approx(mean, rel=RTOL)
        assert row.se == pytest.approx(se, rel=RTOL)
        line = table[(table.resname == resname) & (table.resid == resid)].iloc[0]
        assert line["chain"] == "A+B" and line["dof"] == 2
        for ch in ("A", "B"):
            m, s = ref.mean_se([values[rep][ch] for rep in fx.replicas])
            assert line[f"{ch}_avg"] == pytest.approx(m, rel=RTOL)
            assert line[f"{ch}_se"] == pytest.approx(s, rel=RTOL)
            assert line[f"{ch}_diff"] == pytest.approx(ref.chain_difference(values, ch)[0], abs=1e-12)
        mine = long[(long.resname == resname) & (long.resid == resid)]
        assert len(mine) == 6, "3 replicas x 2 chains"
        for r in mine.itertuples():
            assert r.proton_fraction == pytest.approx(values[r.replica][r.site_chain], rel=RTOL)


def build_asymmetric_dimer(base):
    # (site, chain, replica) -> fraction; s % 5 is the site within its chain
    def frac(s, ch, r):
        s, a = s % 5, 0.30 + 0.05 * r
        if s == 0:                                   # ASP 10: B is 0.3 higher in every replica
            return a + (0.30 if ch == "B" else 0.0)
        if s == 1:                                   # GLU 20: B is 0.04 higher in every replica
            return a + (0.04 if ch == "B" else 0.0)
        if s == 3:                                   # LYS 40: large but inconsistent differences
            return [[0.2, 0.8], [0.8, 0.2], [0.4, 0.6]][r][ch == "B"]
        return a
    fx = make_fixture(base / "data", basic_rows("A") + basic_rows("B"), seed=14, frac=frac)
    return fx, cli_args(fx, extra=["--chains", "A", "B"])


def test_chain_differences_are_flagged(make_run):
    """
    A chain is flagged only when it differs from the other chain consistently
    across replicas (paired t test) AND by more than 0.1 in fraction.
    """
    fx, res = make_run("audit_asymmetric", build_asymmetric_dimer)
    res.check()
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv", keep_default_na=False)
    flagged = {(r.resname, r.resid): r.chains_differ for r in table.itertuples()}
    for resname, resid, _, _ in basic_rows("A"):
        values = {rep: {ch: fx.true_fraction(resname, resid, ch, rep) for ch in "AB"}
                  for rep in fx.replicas}
        expected = "+".join(ch for ch in "AB" if ref.chain_difference(values, ch)[1])
        assert flagged[(resname, resid)] == expected, (resname, resid)
    assert flagged[("ASPT", 10)] == "A+B", "the consistent 0.3 difference is flagged"
    assert flagged[("GLUT", 20)] == "", "a consistent difference below 0.1 is not"
    assert flagged[("LYST", 40)] == "", "an inconsistent difference is not"
    assert "differ between chains" in res.output and "ASPT 10" in res.output


def build_unequal_lengths(base):
    fx = make_fixture(base / "data", basic_rows(), seed=15, lengths=[6000, 8000, 7000])
    return fx, cli_args(fx)


def test_unequal_replicas_are_weighted_equally_and_reported(make_run):
    """
    Replicas of different lengths count once each in the fractions, and the run
    says so; convergence ends at the end of the shortest replica.
    """
    fx, res = make_run("audit_unequal", build_unequal_lengths)
    res.check()
    assert "differ in length" in res.output and "counts once" in res.output
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    oracle = ref.analyse(fx.table, fx.replica_dirs)
    for (chain, resname, resid), site in oracle.items():
        row = find(rows, resname, resid)
        assert row.avg == pytest.approx(site["mean"], rel=RTOL)      # unweighted mean of full runs
    conv = read_series(res.cwd / "out/csv/protonation_convergence.csv")
    shortest = min(fx.time[rep][-1] for rep in fx.replicas)
    for df in conv.values():
        assert df["time_ps"].iloc[-1] == pytest.approx(shortest)


# ------------------------------------------------------------------ --begin ---

T_START = (0.0, 250.0, 1000.0)       # each replica's first time (ps)
PREFIX = 1000                        # 1 ns at 1 ps, every site deprotonated


def build_begin(base):
    """A 1-ns start in one state before 6 ns of known fractions, replicas starting at different times."""
    fx = make_fixture(base / "data", basic_rows(), seed=17, t_start=T_START, prefix_frames=PREFIX)
    return fx, cli_args(fx, extra=["--begin", 1, "--npz-output"])


def test_begin_discards_the_start_of_every_replica(make_run):
    """
    --begin 1 drops the 1-ns start of every replica, whatever its first time:
    the fractions equal the truth of the frames after it, and the reference
    with the same cut. Times and frame numbers stay those of the XVG files;
    the convergence time counts from each replica's start, so it begins at
    1 ns. The run says how much of each replica was discarded.
    """
    fx, res = make_run("audit_begin", build_begin)
    res.check()
    oracle = ref.analyse(fx.table, fx.replica_dirs, begin_ps=1000.0)
    full = ref.analyse(fx.table, fx.replica_dirs)
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    for s, (resname, resid, chain, _) in enumerate(fx.rows):
        row = find(rows, resname, resid)
        truth = [fx.truth[(s, chain, rep)] for rep in fx.replicas]
        np.testing.assert_allclose(row.replicas, truth, rtol=RTOL)
        site = oracle[(chain, resname, resid)]
        assert (row.avg, row.se) == (pytest.approx(site["mean"], rel=RTOL),
                                     pytest.approx(site["se"], rel=RTOL))
        assert full[(chain, resname, resid)]["mean"] != pytest.approx(site["mean"], abs=0.01), \
            "the start changes the fraction: the fixture tests the cut"

        for rep, t0 in zip(fx.replicas, T_START):
            df = find(read_series(res.cwd / f"out/csv/{rep}_protonation_running_avg.csv"),
                      resname, resid)
            assert df["frame"].iloc[0] == PREFIX and df["time_ps"].iloc[0] == t0 + 1000.0
            expected = site["cumulative"][rep][df["frame"].to_numpy() - PREFIX]
            np.testing.assert_allclose(df["proton_running_avg"], expected, rtol=RTOL)

        conv = find(read_series(res.cwd / "out/csv/protonation_convergence.csv"), resname, resid)
        assert conv["time_ps"].iloc[0] == 1000.0 and conv["frame"].iloc[0] == PREFIX
        assert conv["time_ps"].iloc[-1] == pytest.approx(fx.time["MD1"][-1])
        mean, se, n = ref.convergence([site["cumulative"][r] for r in fx.replicas])
        idx = conv["frame"].to_numpy() - PREFIX
        np.testing.assert_allclose(conv["proton_avg"], mean[idx], rtol=RTOL)

    npz = np.load(res.cwd / "out/npz_proton_fraction/ASPT_10_protonation_fraction.npz")
    site = oracle[("A", "ASPT", 10)]
    assert npz["res_proton_avg"] == pytest.approx(site["mean"], rel=RTOL)
    assert ("Note: --begin 1 ns: the frames before 1 ns of each replica are discarded "
            "(MD1 1000 of 7000 frames, 14.3 %; MD2 1000 of 7000 frames, 14.3 %; "
            "MD3 1000 of 7000 frames, 14.3 %)") in res.output
    assert "more than half" not in res.output


def test_begin_zero_changes_nothing(tmp_path):
    """--begin 0 writes the same bytes as a run without --begin: every CSV, NPZ and figure."""
    fx = make_fixture(tmp_path / "data", basic_rows(), seed=18, t_start=(0.0, 250.0, 1000.0))
    outputs = {}
    for name, extra in (("default", []), ("zero", ["--begin", 0])):
        res = run_args(tmp_path, cli_args(fx, out=name, extra=["--npz-output", "--res-ids", 20,
                                                               *extra]))
        res.check()
        outputs[name] = {p.relative_to(tmp_path / name): p.read_bytes()
                         for p in (tmp_path / name).rglob("*") if p.is_file()}
        outputs[name + " log"] = res.stdout
    assert outputs["zero"].keys() == outputs["default"].keys() and len(outputs["zero"]) > 20
    changed = [str(p) for p in outputs["zero"] if outputs["zero"][p] != outputs["default"][p]]
    assert not changed, changed
    assert outputs["zero log"] == outputs["default log"]


def test_begin_after_xvg_rows_and_more_than_half(tmp_path):
    """
    --xvg-rows cuts each replica first, --begin then cuts the start of what is
    left: rows 2000..2999 here. Discarding more than half of a replica warns.
    """
    fx = make_fixture(tmp_path / "data", basic_rows(), seed=19, t_start=T_START)
    res = run_args(tmp_path, cli_args(fx, extra=["--xvg-rows", 3000, "--begin", 2]))
    res.check()
    table = ref.read_table(fx.table)
    lam = {rep: {row["coord"]: fx.lam[rep][row["coord"]][2000:3000] for row in table}
           for rep in fx.replicas}
    oracle = ref.analyse_arrays(table, lam)
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    for (chain, resname, resid), site in oracle.items():
        row = find(rows, resname, resid)
        np.testing.assert_allclose(row.replicas, [site["replicas"][r] for r in fx.replicas],
                                   rtol=RTOL)
    assert ("Warning: --begin 2 ns discards more than half of replica(s) MD1 (67 %), "
            "MD2 (67 %), MD3 (67 %)") in res.output


def test_bad_begin_stops_the_run_before_loading(tmp_path):
    """
    A negative or non-finite --begin, or one beyond the end of a replica (also
    after --xvg-rows), stops the run before any data is loaded, naming the
    replicas and their lengths.
    """
    fx = make_fixture(tmp_path / "data", basic_rows(), seed=20, lengths=[6000, 4001, 6000])
    for value in ("-1", "nan", "inf"):
        res = run_args(tmp_path, cli_args(fx, extra=["--begin", value]))
        assert_user_error(res, match=r"--begin must be a time of at least 0 ns")
        assert "Loading XVG data" not in res.output
    res = run_args(tmp_path, cli_args(fx, extra=["--begin", 4.5]))
    assert_user_error(res, match=r"--begin 4\.5 ns is beyond the end of replica\(s\) MD2 \(4 ns\): "
                                 r"no frame would be left")
    assert "Loading XVG data" not in res.output
    res = run_args(tmp_path, cli_args(fx, extra=["--begin", 1.5, "--xvg-rows", 1001]))
    assert_user_error(res, match=r"MD1 \(1 ns\), MD2 \(1 ns\), MD3 \(1 ns\), read with --xvg-rows 1001")
    assert "Loading XVG data" not in res.output


# ----------------------------------------------------- not estimable ---

def test_interval_of_a_residue_that_never_changed_state_is_empty(tmp_path):
    """
    Asp10 is protonated in every frame of every replica: its standard error
    is 0, but with no change of state the replicas say nothing about its
    populations, so its 95 % interval is left empty (CSV and NPZ), not
    [1, 1]. The other residues keep theirs.
    """
    fx = make_fixture(tmp_path / "data", basic_rows(), seed=24,
                      frac=lambda s, chain, r: 1.0 if s == 0 else 0.2 + 0.15 * s + 0.03 * r)
    res = run_args(tmp_path, cli_args(fx, extra=["--npz-output"]))
    res.check()
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv")
    stuck = table[table.resid == 10].iloc[0]
    assert (stuck.proton_avg, stuck.proton_se, stuck.n_replicas) == (1.0, 0.0, 3)
    assert stuck[["ci95_low", "ci95_high", "ci95_clipped"]].isna().all()
    others = table[table.resid != 10]
    assert others[["ci95_low", "ci95_high", "ci95_clipped"]].notna().all().all()
    npz = np.load(res.cwd / "out/npz_proton_fraction/ASPT_10_protonation_fraction.npz")
    assert np.isnan([npz["ci95_low"], npz["ci95_high"], npz["ci95_clipped"]]).all()


# ------------------------------------------------- per-chain plots (--chain-plots) ---

def build_chain_plots(base):
    fx = make_fixture(base / "data", basic_rows("A") + basic_rows("B"), seed=16)
    return fx, cli_args(fx, extra=["--chains", "A", "B", "--chain-plots", "both", "--res-ids", 30])


def test_chain_plots_both_draws_each_chain(make_run):
    """
    --chain-plots both writes the averaged figures and per-chain ones (_chains):
    one bar per residue and chain, at that chain's mean over replicas, and one
    convergence curve per chain, equal to the reference for that chain alone.
    """
    fx, res = make_run("audit_chain_plots", build_chain_plots)
    res.check()
    prefix = "-".join(fx.replicas)
    for name in (f"{prefix}_convergence.png", f"{prefix}_convergence_chains.png",
                 "Res_30.png", "Res_30_chains.png"):
        assert name in res.figures, sorted(res.figures)
    pages = [f for n, f in res.figures.items() if n.startswith(f"{prefix}_protonation_fraction_chains")]
    assert pages, sorted(res.figures)
    for name in ("Res_30.png", "Res_30_chains.png"):
        assert res.figures[name].axes[0].get_ylabel() == "Protonated fraction"
    bars = [p for fig in pages for ax in fig.axes for p in ax.patches]
    expected = [np.mean([fx.true_fraction(rn, ri, ch, rep) for rep in fx.replicas])
                for rn, ri, _, _ in basic_rows("A") for ch in "AB"]
    np.testing.assert_allclose(sorted(b.get_height() for b in bars), sorted(expected), rtol=RTOL)
    assert len({b.get_facecolor() for b in bars}) == 2, "one colour per chain"

    conv_fig = res.figures[f"{prefix}_convergence_chains.png"]
    curves = [sum(len(l.get_xdata()) > 2 for l in ax.lines) for ax in conv_fig.axes if ax.lines]
    assert curves == [2] * len(basic_rows("A")), "one curve per chain in every panel"

    table = pd.read_csv(res.cwd / "out/csv/protonation_convergence_chains.csv")
    for (ch, rn, ri), site in ref.analyse(fx.table, fx.replica_dirs).items():
        df = table[(table.site_chain == ch) & (table.resname == rn) & (table.resid == ri)]
        mean, se, n = ref.convergence([site["cumulative"][r] for r in fx.replicas])
        frames = df["frame"].to_numpy()
        both = n[frames] == len(fx.replicas)
        np.testing.assert_allclose(df["proton_avg"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["proton_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)


def test_default_chain_plots_average_but_csv_has_each_chain(make_run):
    """Without --chain-plots the figures average the chains; the CSVs still hold each chain."""
    fx, res = make_run("audit_dimer", build_dimer)
    res.check()
    assert not any("_chains" in n for n in res.figures), sorted(res.figures)
    table = pd.read_csv(res.cwd / "out/csv/protonation_convergence_chains.csv")
    assert set(table["site_chain"]) == {"A", "B"}


def build_dimer_separate(base):
    rows = basic_rows("A") + basic_rows("B")
    fx = make_fixture(base / "data", rows, seed=13)
    return fx, cli_args(fx, extra=["--chains", "A", "B", "--chain-plots", "separate"])


def test_chain_plots_separate_csv_has_both_views(make_run):
    """
    --chain-plots separate draws only the per-chain figures, but the CSVs hold
    both views: the averaged convergence as well as each chain's, equal to
    those of the default run.
    """
    fx, res = make_run("audit_dimer_separate", build_dimer_separate)
    res.check()
    prefix = "-".join(fx.replicas)
    assert f"{prefix}_convergence_chains.png" in res.figures
    assert f"{prefix}_convergence.png" not in res.figures
    _, default = make_run("audit_dimer", build_dimer)
    for name in ("protonation_convergence.csv", "protonation_convergence_chains.csv"):
        got = (res.cwd / "out/csv" / name).read_text()
        assert got == (default.cwd / "out/csv" / name).read_text(), name


def build_single_separate(base):
    fx = make_fixture(base / "data", basic_rows(), seed=17)
    return fx, cli_args(fx, extra=["--chain-plots", "separate"])


def test_chain_plots_need_pooled_chains(make_run):
    """--chain-plots separate on a single chain: a note, and the averaged figures."""
    fx, res = make_run("audit_single_separate", build_single_separate)
    res.check()
    assert "--chain-plots separate needs chains" in res.output
    assert f"{'-'.join(fx.replicas)}_convergence.png" in res.figures
    assert not any("_chains" in n for n in res.figures)


# ------------------------------------------------------ inputs and outputs ---

def build_phbuilder_15(base):
    # phbuilder 1.5: 'state#' header, '_' for an empty chain, a charge-buffer row
    # last, files named lambda-coord-N.xvg (gmx cphmd -o lambda.xvg -numplot 1)
    rows = basic_rows(chain="_")
    n_coords = sum(k for *_, k in rows)
    fx = make_fixture(base / "data", rows, seed=18, header="state#", file_prefix="lambda",
                      table_tail=f"BUF 1 - _ lambda-coord-{n_coords + 1}.xvg\n")
    return fx, cli_args(fx, extra=["--plot-type", "Publication"])


def test_phbuilder_15_system(make_run):
    """A phbuilder 1.5 system is analysed like any other: same numbers, no chain label."""
    fx, res = make_run("audit_phbuilder_15", build_phbuilder_15)
    res.check()
    assert "charge-buffer" in res.output
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    assert len(rows) == len(fx.rows)
    for s, (resname, resid, chain, _) in enumerate(fx.rows):
        row = find(rows, resname, resid, chain="")
        truth = [fx.truth[(s, chain, rep)] for rep in fx.replicas]
        np.testing.assert_allclose(row.replicas, truth, rtol=RTOL)
    titles = [ax.get_title() for ax in res.figures["MD1_running_avg.png"].axes]
    assert titles and not any(":" in t for t in titles), titles


def run_args(tmp_path, args):
    (tmp_path / "out").mkdir(exist_ok=True)
    return run_cli(args, cwd=tmp_path)


def test_table_names_with_path_characters_stop_the_run(tmp_path):
    """
    A residue name read from lambdareference.dat that would put its NPZ file
    outside <dir-plot> ('../../ASPT') stops the run with a clear error, before
    any output.
    """
    fx = make_fixture(tmp_path / "data", [("../../ASPT", 10, "A", 1), *basic_rows()[1:]])
    res = run_args(tmp_path, cli_args(fx, extra=["--npz-output"]))
    assert_user_error(res, match=r"column 'resname' .*'\.\./\.\./ASPT'")
    assert not list(tmp_path.rglob("*.npz")) and not list((tmp_path / "out").iterdir())


def test_bad_inputs_stop_the_run_before_loading(tmp_path):
    """Every input is checked first: nothing is loaded when one of them is wrong."""
    fx = make_fixture(tmp_path / "data", basic_rows())
    args = cli_args(fx)
    paths = [str(fx.replica_dirs[r]) for r in fx.replicas]

    missing = [a if a != paths[1] else paths[1] + "_gone" for a in map(str, args)]
    missing = [a if a != paths[2] else paths[2] + "_gone" for a in missing]
    res = run_args(tmp_path, missing)
    assert_user_error(res, match=r"MD2/analysis_gone.*MD3/analysis_gone")
    assert "Loading XVG data" not in res.output

    no_table = [a if a != str(fx.root) else str(tmp_path) for a in map(str, args)]
    assert_user_error(run_args(tmp_path, no_table), match="lambdareference.dat")

    twice = list(map(str, args))
    twice[twice.index(paths[2])] = paths[0]
    assert_user_error(run_args(tmp_path, twice), match="twice")

    threads = list(map(str, args))
    threads[threads.index("--threads") + 1] = "0"
    assert_user_error(run_args(tmp_path, threads), match="--threads")


def test_names_that_would_overwrite_a_column_stop_the_run_before_loading(tmp_path):
    """
    A replica folder named like a column of protonation_fractions.csv
    ('n_replicas'), or a pooled chain whose columns would take another column's
    name ('proton' gives proton_avg), stops the run before any data is loaded,
    naming the culprit.
    """
    fx = make_fixture(tmp_path / "named_n", basic_rows(), replicas=("n_replicas", "MD2", "MD3"), seed=15)
    res = run_args(tmp_path, cli_args(fx))
    assert_user_error(res, match=r"replica folder 'n_replicas'.*column 'n_replicas'")
    assert "Loading XVG data" not in res.output

    fx = make_fixture(tmp_path / "chain_proton", basic_rows("proton") + basic_rows("B"), seed=16)
    res = run_args(tmp_path, cli_args(fx, extra=["--chains", "proton", "B"]))
    assert_user_error(res, match=r"chain 'proton'.*'proton_avg'")
    assert "Loading XVG data" not in res.output


def test_grid_rows_follow_the_panels_by_default(tmp_path):
    """Without --plot-rows a grid has exactly the rows its panels need (2 in per row)."""
    fx = make_fixture(tmp_path / "data", basic_rows())
    args = list(map(str, cli_args(fx, run_type="Debug")))
    i = args.index("--plot-rows")
    del args[i:i + 2]                                          # default: automatic
    res = run_args(tmp_path, args)
    res.check()
    assert res.figures["MD1_histograms.png"].get_figheight() == pytest.approx(4.0)   # 7 panels, 5 cols
    assert res.figures["MD1_running_avg.png"].get_figheight() == pytest.approx(2.0)   # 5 panels


# ------------------------------------------------------------ entry points ---

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("command", [["-m", "constant_ph_utils"], [str(ROOT / "run.py")]],
                         ids=["python -m constant_ph_utils", "run.py"])
def test_entry_points_run_the_command_line(tmp_path, command):
    """
    `python -m constant_ph_utils` (with the package importable) and the
    checkout's run.py (without installing, from any folder) run the
    command line of cph-analysis.
    """
    env = {**os.environ, "PYTHONPATH": str(ROOT / "src")} if command[0] == "-m" else None
    done = subprocess.run([sys.executable, *command, "--version"], cwd=tmp_path, env=env,
                          capture_output=True, text=True, timeout=60)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == f"constant-ph-utils {cph.__version__}"


def test_pyproject_command_and_version_resolve():
    """
    The cph-analysis entry point and the version that pyproject.toml declares
    name real objects, so that an installed package has a working command.
    """
    tomllib = pytest.importorskip("tomllib")                  # Python >= 3.11
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())
    module, _, func = project["project"]["scripts"]["cph-analysis"].partition(":")
    assert callable(getattr(importlib.import_module(module), func))
    module, _, name = project["tool"]["setuptools"]["dynamic"]["version"]["attr"].rpartition(".")
    assert getattr(importlib.import_module(module), name) == cph.__version__


def test_requirement_files_match_pyproject():
    """
    requirements.txt (for running from a checkout without installing) and
    environment.yml (the conda environment) list the same requirements as
    pyproject.toml, which pip installs with the package.
    """
    tomllib = pytest.importorskip("tomllib")                  # Python >= 3.11
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    expected = [req.replace(" ", "") for req in project["dependencies"]]

    def entries(text):
        """The lines of a requirement file, without comments and spaces."""
        lines = (line.split("#")[0].replace(" ", "") for line in text.splitlines())
        return [line for line in lines if line]

    assert entries((ROOT / "requirements.txt").read_text()) == expected

    # environment.yml: the "- name" lines after "dependencies:", but pip (which
    # installs the package); conda-forge's matplotlib-base is matplotlib
    conda = [line.lstrip("-").replace("matplotlib-base", "matplotlib") for line in
             entries((ROOT / "environment.yml").read_text().split("dependencies:", 1)[1])]
    assert [name for name in conda if name != "pip"] == ["python" + project["requires-python"], *expected]

def test_analysis_api_does_not_load_matplotlib():
    """The analysis API imports without matplotlib; only constant_ph_utils.plotting needs it."""
    code = ("import sys, constant_ph_utils; "
            "assert 'matplotlib' not in sys.modules, 'matplotlib imported'; "
            "import constant_ph_utils.plotting; assert 'matplotlib' in sys.modules")
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                          env={**os.environ, "PYTHONPATH": str(ROOT / "src")})
    assert done.returncode == 0, done.stderr

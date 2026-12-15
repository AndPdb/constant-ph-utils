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
from tests.outputs import (bar_errors, find, histogram_total, read_flag, read_fractions, read_long,
                           read_npz, read_series, tick_time_ns)
from tests.synth import basic_rows, generate, make_fixture, table_rows, write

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


def replica_columns_equal_reference(fx, res, oracle, name="protonation_convergence.csv"):
    """Each replica column of a convergence table equals its running fraction on elapsed time."""
    series = read_series(res.cwd / f"out/csv/{name}")
    times = {}
    for rep in fx.replicas:
        t = ref.read_xvg(next(fx.replica_dirs[rep].glob("*-coord-1.xvg")))[:, 0]
        times[rep] = t
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        cut = {rep: len(times[rep]) - len(site["cumulative"][rep]) for rep in fx.replicas}
        grid, values = ref.convergence_elapsed(
            {rep: (times[rep][cut[rep]:] - times[rep][0], site["cumulative"][rep]) for rep in fx.replicas})
        rows = np.searchsorted(grid, df["time_ps"].to_numpy())
        np.testing.assert_allclose(grid[rows], df["time_ps"], rtol=RTOL)
        for rep in fx.replicas:
            np.testing.assert_allclose(df[rep], values[rep][rows], rtol=RTOL, equal_nan=True)
        np.testing.assert_allclose(df[list(fx.replicas)].mean(axis=1), df["proton_avg"], rtol=RTOL)


def test_convergence_table_has_each_replica(single, oracle):
    """
    protonation_convergence.csv has one column per replica, its running
    fraction aligned on elapsed time (reference), averaging to proton_avg.
    """
    fx, res = single
    replica_columns_equal_reference(fx, res, oracle)


def test_convergence_panels_show_each_replica(single):
    """
    Each convergence panel draws the three replicas as thin lines, equal to
    the replica columns of protonation_convergence.csv, under their average,
    equal to proton_avg; the replicas are named in a legend.
    """
    fx, res = single
    fig = res.figures[f"{'-'.join(fx.replicas)}_convergence.png"]
    series = read_series(res.cwd / "out/csv/protonation_convergence.csv")
    panels = [ax for ax in fig.axes if ax.lines]
    assert len(panels) == len(series)
    for ax, df in zip(panels, series.values()):
        lines = {l.get_gid(): l for l in ax.lines if l.get_gid()}
        assert set(lines) == {"average"} | {f"replica:{r}" for r in fx.replicas}
        for rep in fx.replicas:
            np.testing.assert_allclose(lines[f"replica:{rep}"].get_ydata(), df[rep], rtol=RTOL)
        np.testing.assert_allclose(lines["average"].get_ydata(), df["proton_avg"], rtol=RTOL)
        assert not ax.collections, "no ± SE band"
    legend = [t.get_text() for t in fig.legends[0].get_texts()]
    assert legend == list(fx.replicas)


def build_spread_se(base):
    fx = make_fixture(base / "data", basic_rows(), seed=11)
    return fx, cli_args(fx, extra=["--convergence-spread", "se", "--res-ids", 20])


def test_convergence_spread_se_draws_the_band(make_run):
    """--convergence-spread se: the average ± SE band of 0.3, no replica lines, no legend."""
    fx, res = make_run("audit_spread_se", build_spread_se, render=False)
    res.check()
    fig = res.figures[f"{'-'.join(fx.replicas)}_convergence.png"]
    series = read_series(res.cwd / "out/csv/protonation_convergence.csv")
    for ax, df in zip([ax for ax in fig.axes if ax.lines], series.values()):
        data = [l for l in ax.lines if len(l.get_xdata()) > 2]
        assert [l.get_gid() for l in data] == ["average"]
        np.testing.assert_allclose(data[0].get_ydata(), df["proton_avg"], rtol=RTOL)
        (band,) = ax.collections                                  # average ± SE, as in 0.3
        y = np.vstack([p.vertices for p in band.get_paths()])[:, 1]
        y = y[np.isfinite(y)]
        low, high = df["proton_avg"] - df["proton_se"], df["proton_avg"] + df["proton_se"]
        assert band.get_gid() == "se"
        assert (y.min(), y.max()) == (pytest.approx(np.nanmin(low)), pytest.approx(np.nanmax(high)))
    assert not fig.legends and any("Shaded: average ± SE" in t.get_text() for t in fig.texts)
    single_fig = res.figures["Res_20.png"].axes[0]
    assert not any((l.get_gid() or "").startswith("replica") for l in single_fig.lines)


def build_heptamer(base):
    chains = "ABCDEFG"
    fx = make_fixture(base / "data", [r for ch in chains for r in basic_rows(ch)], n_frames=600,
                      seed=35)
    return fx, cli_args(fx, extra=["--chains", *chains, "--chain-plots", "separate"])


def test_many_replica_lines_become_a_range(make_run):
    """
    Seven chains of three replicas would draw 21 lines per panel, more than
    20: each chain's replicas are shaded as their range instead, under the
    chain's average, and the subtitle says so.
    """
    fx, res = make_run("audit_heptamer", build_heptamer, render=False)      # the artists suffice
    res.check()
    fig = res.figures[f"{'-'.join(fx.replicas)}_convergence_chains.png"]
    for ax in [ax for ax in fig.axes if ax.lines]:
        assert not any((l.get_gid() or "").startswith("replica:") for l in ax.lines)
        assert sorted(c.get_gid() for c in ax.collections) == \
            [f"replica range:{ch}" for ch in "ABCDEFG"]
        assert sum((l.get_gid() or "").startswith("average:") for l in ax.lines) == 7
    assert any("Shaded: range of the replicas, for each chain" in t.get_text() for t in fig.texts)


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


# ---------------------------------------------------------- bar charts ---

GROUP_OF_LETTER = {"D": "ASPT", "E": "GLUT", "H": "HSPT", "K": "LYST", "R": "ARGT"}


def bar_key(label):
    """'D10' -> ('ASPT', 10): the residue of a bar's tick label (one-letter codes)."""
    return GROUP_OF_LETTER[label[0]], int(label[1:])


def bar_pages(fx, res, chains=False):
    stem = "-".join(fx.replicas) + "_protonation_fraction"
    return [f for n, f in sorted(res.figures.items())
            if n.startswith(stem) and n.startswith(stem + "_chains") is chains]


def caption(fig):
    return " ".join(t.get_text() for t in fig.texts).replace("\n", " ")


def interval(values):
    """The oracle's average and 95 % interval over replicas, clipped to [0, 1]."""
    mean, se = ref.mean_se(values)
    half = ref.t975(len(values) - 1) * se
    return mean, min(max(mean - half, 0.0), 1.0), min(max(mean + half, 0.0), 1.0)


def test_bars_show_the_clipped_95_interval(single, oracle):
    """
    By default each bar's error bar is the 95 % interval of the tables: the
    average over replicas ± t(0.975, n - 1) SE, clipped to [0, 1], as the
    oracle computes it (clipped and unclipped ones both occur here); the
    caption says so.
    """
    fx, res = single
    pages = bar_pages(fx, res)
    bars = [b for fig in pages for b in bar_errors(fig)]
    assert len(bars) == len(fx.rows)
    clipped = 0
    for label, height, low, high in bars:
        resname, resid = bar_key(label)
        mean, lo, hi = interval(list(oracle[("A", resname, resid)]["replicas"].values()))
        assert height == pytest.approx(mean, rel=RTOL)
        assert (low, high) == (pytest.approx(lo, rel=1e-9, abs=1e-12), pytest.approx(hi, rel=1e-9)), label
        clipped += lo == 0.0 or hi == 1.0
    assert 0 < clipped < len(bars)
    for fig in pages:
        text = caption(fig)
        assert "average over replicas and its 95 % interval (Student's t, clipped to [0, 1]" in text
        assert "± SE" not in text and "never changed state" not in text


def build_error_bars_se(base):
    fx = make_fixture(base / "data", basic_rows(), seed=11)        # the data of `single`
    return fx, cli_args(fx, extra=["--fraction-error-bars", "se"])


def test_fraction_error_bars_se_draws_one_se(make_run, oracle):
    """--fraction-error-bars se: the bars of 0.3, average ± 1 SE, and their caption."""
    fx, res = make_run("audit_error_bars_se", build_error_bars_se)
    res.check()
    pages = bar_pages(fx, res)
    for label, height, low, high in (b for fig in pages for b in bar_errors(fig)):
        site = oracle[("A", *bar_key(label))]
        assert height == pytest.approx(site["mean"], rel=RTOL)
        assert (low, high) == (pytest.approx(site["mean"] - site["se"], rel=1e-9, abs=1e-12),
                               pytest.approx(site["mean"] + site["se"], rel=1e-9)), label
    assert all(caption(f).startswith("Bars: average ± SE over replicas (n ≤ 3; replicas "
                                     "weighted equally). Dots: replicas.") for f in pages)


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
    replica_columns_equal_reference(fx, res, oracle)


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
        for rep in fx.replicas:                     # equal spacing: the same frames after the start
            np.testing.assert_allclose(conv[rep], site["cumulative"][rep][idx], rtol=RTOL)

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
    [1, 1], and its bar has no error bar, which the caption explains. The
    other residues keep theirs.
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
    for fig in bar_pages(fx, res):
        labels = [b[0] for b in bar_errors(fig)]
        for label, height, low, high in bar_errors(fig):
            assert bool(np.isnan([low, high]).all()) is (label == "D10"), label
        # the note is on the page of D10 only
        assert ("No interval: the residue never changed state." in caption(fig)) is ("D10" in labels)


# --------------------------------------------------- sampling checks ---

CHECKS = cph.export.CHECK_COLUMNS
FLAGS = ("few_samples", "slow_modes", "never_left", "some_never_left", "once_only",
         "disagree_without_exchange", "high_unassigned")

#: One residue per check (site index: what it is built to show)
SAMPLING_ROWS = basic_rows() + [("ASPT", 60, "A", 1), ("GLUT", 70, "A", 1), ("LYST", 80, "A", 1)]
#  0 ASPT 10  protonated in every frame: never_left
#  1 GLUT 20  deprotonated for 300 frames, then protonated: once_only
#  2 HSPT 30  histidine with memory (tautomer changes)
#  3 LYST 40  protonated in MD1, deprotonated in MD2 and MD3: disagree_without_exchange
#             (and few_samples: 1, 0, 0 give x̄(1 - x̄) / SE² = 2)
#  4 ARGT 50  40 % more frames unassigned in MD2: high_unassigned
#  5 ASPT 60  fractions 0.2, 0.5, 0.8 with fast flips: slow_modes and few_samples
#  6 GLUT 70  nothing to flag
#  7 LYST 80  protonated in every frame of MD1 only: some_never_left (and few_samples)


def single_site_lambda(states, rng):
    """λ of a single site from states 1 (protonated), 2 (deprotonated), 0 (unassigned)."""
    states = np.asarray(states)
    lam = np.where(states == 1, 0.05, np.where(states == 2, 0.95, 0.5))
    return np.round(lam + rng.uniform(-0.03, 0.03, states.size), 4)


def build_sampling(base, extra=()):
    frac = lambda s, chain, r: (0.2, 0.5, 0.8)[r] if s == 5 else 0.45 + 0.02 * r
    data = generate(SAMPLING_ROWS, n_frames=3000, markov_tau=8.0, frac=frac, seed=31)
    first = {}
    for row in table_rows(SAMPLING_ROWS):
        first.setdefault((row["resname"], row["resid"]), row["coord"])
    coord = [first[(rn, ri)] for rn, ri, _, _ in SAMPLING_ROWS]
    rng = np.random.default_rng(31)
    for r, rep in enumerate(data.replicas):
        n = data.time[rep].size
        lam = data.lam[rep]
        lam[coord[0]] = single_site_lambda(np.full(n, 1), rng)
        lam[coord[1]] = single_site_lambda(np.r_[np.full(300, 2), np.full(n - 300, 1)], rng)
        lam[coord[3]] = single_site_lambda(np.full(n, 1 if r == 0 else 2), rng)
        if r == 1:
            lam[coord[4]][rng.choice(n, int(0.4 * n), replace=False)] = 0.5
        if r == 0:
            lam[coord[7]] = single_site_lambda(np.full(n, 1), rng)
    fx = write(data, base / "data")
    return fx, cli_args(fx, extra=["--npz-output", *extra])


def oracle_checks(fx, pooled=False):
    """{(resname, resid): (reference checks, {replica: {chain: sampling}})} of a fixture."""
    fractions = ref.analyse(fx.table, fx.replica_dirs)
    sampled = ref.analyse_sampling(fx.table, fx.replica_dirs)
    by_residue = {}
    for (chain, resname, resid), site in fractions.items():
        key = (resname, resid) if pooled else (chain, resname, resid)
        entry = by_residue.setdefault(key, ({r: {} for r in fx.replicas}, {r: {} for r in fx.replicas}))
        for r in fx.replicas:
            entry[0][r][chain] = site["replicas"][r]
            entry[1][r][chain] = sampled[(chain, resname, resid)][r]
    return {key: (ref.residue_checks(values, samp), samp) for key, (values, samp) in by_residue.items()}


def assert_checks_equal(row, expected, where):
    for name in CHECKS:
        got, want = row[name], expected[name]
        if name in FLAGS:
            assert read_flag(pd.Series([got], name=name))[0] == want, (where, name, got, want)
        else:
            assert float(got) == pytest.approx(want, rel=1e-10, nan_ok=True), (where, name, got, want)


@pytest.fixture(scope="module")
def sampling_run(make_run):
    fx, res = make_run("audit_sampling", build_sampling)
    return fx, res.check()


def test_sampling_checks_equal_the_reference(sampling_run):
    """Every check column of protonation_fractions.csv equals the reference, residue by residue."""
    fx, res = sampling_run
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv", keep_default_na=False,
                        na_values={c: [""] for c in CHECKS})
    tail = list(CHECKS) + ["proton_avg_cutoffs_01_09", "cutoff_shift"]
    assert list(table.columns[-len(tail):]) == tail
    for (chain, resname, resid), (expected, _) in oracle_checks(fx).items():
        row = table[(table.resname == resname) & (table.resid == resid)].iloc[0]
        assert_checks_equal(row, expected, (resname, resid))


def test_each_residue_shows_what_it_was_built_for(sampling_run):
    """The designed cases, read from the table, and the interval only where estimable."""
    fx, res = sampling_run
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv").set_index("resid")
    flags = {name: read_flag(table[name]) for name in FLAGS}
    expected = {10: {"never_left"}, 20: {"once_only"}, 30: set(),
                40: {"never_left", "disagree_without_exchange", "few_samples"},
                50: {"high_unassigned"}, 60: {"slow_modes", "few_samples"}, 70: set(),
                80: {"some_never_left", "few_samples"}}
    for resid, raised in expected.items():
        assert {name for name in FLAGS if flags[name][resid]} == raised, resid
    assert table.loc[[10, 40], ["ci95_low", "ci95_high"]].isna().all().all()
    assert table.drop([10, 40])[["ci95_low", "ci95_high"]].notna().all().all()
    assert table.loc[10, "exit_rate_max_per_ns"] == pytest.approx(3 / (3 * 3.0))   # 3 × 3 ns
    assert read_flag(table["few_samples"])[10] is None                          # SE 0: undefined


def test_long_table_has_the_sampling_of_each_replica(sampling_run):
    """
    protonation_fractions_long.csv: every sampling field of every residue and
    replica equals the reference; counts are whole numbers, and fields that do
    not apply are empty (tautomer changes of a single site, τ of a site that
    never changes state).
    """
    fx, res = sampling_run
    long = read_long(res.cwd / "out/csv/protonation_fractions_long.csv")
    for (chain, resname, resid), (_, samp) in oracle_checks(fx).items():
        for rep in fx.replicas:
            row = long.loc[(chain, resname, resid, rep, chain)]
            for name, want in samp[rep][chain].items():
                got = row[name]
                if want is None:
                    assert pd.isna(got), (resid, rep, name, got)
                elif isinstance(want, bool):
                    assert got is want, (resid, rep, name, got)
                else:
                    assert float(got) == pytest.approx(want, rel=1e-10, nan_ok=True), (resid, rep, name)
    text = (res.cwd / "out/csv/protonation_fractions_long.csv").read_text()
    assert ",3000," in text and ",3000.0," not in text                 # n_frames, a whole number
    assert long.loc[("A", "HSPT", 30, "MD1", "A"), "tautomer_transitions"] > 0


def test_npz_files_hold_the_checks_and_the_sampling(sampling_run):
    """Each NPZ file: the checks as scalars and the sampling as (replicas, chains) arrays, no pickle."""
    fx, res = sampling_run
    checks = oracle_checks(fx)
    for (chain, resname, resid), (expected, samp) in checks.items():
        npz = read_npz(res.cwd / f"out/npz_proton_fraction/{resname}_{resid}_protonation_fraction.npz")
        for name in CHECKS:
            want = expected[name]
            want = float("nan") if want is None else float(want)
            assert float(npz[name]) == pytest.approx(want, rel=1e-10, nan_ok=True), (resid, name)
        assert npz["transitions"].shape == (3, 1)
        assert list(npz["transitions"][:, 0]) == [samp[r][chain]["transitions"] for r in fx.replicas]
        tau = [samp[r][chain]["tau_reliable"] for r in fx.replicas]
        np.testing.assert_array_equal(npz["tau_reliable"][:, 0],
                                      [np.nan if t is None else float(t) for t in tau])


def test_sampling_messages_name_the_flagged_residues(sampling_run):
    """Counts and names only, never 'nan'; nothing is said of residues without a flag."""
    _, res = sampling_run
    out = res.output
    assert "Note: 2 residue(s) never changed state in any replica: ASPT 10, LYST 40." in out
    assert "below 0.33 per ns" in out                                          # 3 / 9 ns
    assert "Note: 1 residue(s) changed state exactly once in every replica: GLUT 20." in out
    assert ("Warning: 3 residue(s) rest on few independent samples (x̄(1 - x̄) / SE² of 20 "
            "or less): LYST 40 2, ASPT 60 7.34, LYST 80 6.86.") in out
    assert "Warning: 1 residue(s) differ between replicas more than" in out and "ASPT 60 118." in out
    assert "Warning: 1 residue(s) sit in different states in different replicas and never " \
           "changed state: LYST 40." in out
    assert "Warning: 1 residue(s) are unassigned (λ between 0.2 and 0.8) in more than 30 % " \
           "of the frames of a replica: ARGT 50 0.4" in out
    assert "nan" not in out.lower() and "converged" not in out
    assert "GLUT 70" not in out and "HSPT 30" not in out


def build_sampling_limit(base):
    return build_sampling(base, extra=["--unassigned-max", 0.5])


def test_unassigned_limit_is_an_option(make_run, tmp_path):
    """--unassigned-max sets the limit of high_unassigned; a share outside [0, 1] stops the run."""
    _, res = make_run("audit_sampling_limit", build_sampling_limit)
    res.check()
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv").set_index("resid")
    assert not read_flag(table["high_unassigned"]).any() and "unassigned (λ" not in res.output
    fx = make_fixture(tmp_path / "data", basic_rows())
    for value in ("-0.1", "1.5", "nan"):
        res = run_args(tmp_path, cli_args(fx, extra=["--unassigned-max", value]))
        assert_user_error(res, match="--unassigned-max must be a share between 0 and 1")
        assert "Loading XVG data" not in res.output


def build_sampling_dimer(base):
    """A dimer whose chain B never leaves the protonated state at Asp10; chain A titrates."""
    data = generate(basic_rows("A") + basic_rows("B"), n_frames=2000, markov_tau=8.0, seed=32)
    rng = np.random.default_rng(32)
    b_asp = next(row["coord"] for row in table_rows(data.rows)
                 if (row["resname"], row["resid"], row["chain"]) == ("ASPT", 10, "B"))
    for rep in data.replicas:
        data.lam[rep][b_asp] = single_site_lambda(np.full(data.time[rep].size, 1), rng)
    fx = write(data, base / "data")
    return fx, cli_args(fx, extra=["--chains", "A", "B", "--chain-plots", "both"])


def test_dimer_checks_take_the_worst_chain(make_run):
    """
    Pooled chains: each check is made per chain and the residue takes the
    worst. Chain B of Asp10 never changed state but chain A did: the residue
    has some_never_left, not never_left, and keeps its interval; the long
    table shows each chain's own sampling.
    """
    fx, res = make_run("audit_sampling_dimer", build_sampling_dimer)
    res.check()
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv")
    for (resname, resid), (expected, _) in oracle_checks(fx, pooled=True).items():
        row = table[(table.resname == resname) & (table.resid == resid)].iloc[0]
        assert row["chain"] == "A+B"
        assert_checks_equal(row, expected, (resname, resid))
    asp = table[table.resid == 10].iloc[0]
    assert (read_flag(asp[["never_left", "some_never_left"]]).tolist(), np.isfinite(asp.ci95_low)) == \
        ([False, True], True)
    long = read_long(res.cwd / "out/csv/protonation_fractions_long.csv")
    assert (long.loc[("A+B", "ASPT", 10, slice(None), "B"), "transitions"] == 0).all()
    assert (long.loc[("A+B", "ASPT", 10, slice(None), "A"), "transitions"] > 0).all()
    assert "never changed state" not in res.output


def test_bar_of_a_chain_that_never_changed_state_has_no_interval(make_run):
    """
    Per-chain bars carry each chain's own 95 % interval over replicas,
    clipped to [0, 1]: chain B of Asp10 never changed state, so its bar has
    none and the caption says why, while chain A's bar and the averaged bar
    of Asp10 keep theirs.
    """
    fx, res = make_run("audit_sampling_dimer", build_sampling_dimer)
    res.check()
    oracle = ref.analyse(fx.table, fx.replica_dirs)
    pages = bar_pages(fx, res, chains=True)
    bars = [b for fig in pages for b in bar_errors(fig)]
    assert len(bars) == 2 * len(basic_rows())
    for k, (label, height, low, high) in enumerate(bars):
        chain = "AB"[k % 2]                                  # the chains of a residue, in order
        mean, lo, hi = interval(list(oracle[(chain, *bar_key(label))]["replicas"].values()))
        assert height == pytest.approx(mean, rel=RTOL)
        if (label, chain) == ("D10", "B"):
            assert np.isnan([low, high]).all()
        else:
            assert (low, high) == (pytest.approx(lo, rel=1e-9, abs=1e-12),
                                   pytest.approx(hi, rel=1e-9)), (label, chain)
    assert any("No interval: the chain never changed state." in caption(f) for f in pages)
    averaged = [b for fig in bar_pages(fx, res) for b in bar_errors(fig)]
    assert np.isfinite(next(b for b in averaged if b[0] == "D10")[2:]).all()


def test_long_lists_of_names_are_cut_at_ten(tmp_path):
    """Twelve residues that never change state: ten names, and how many more."""
    rows = [("LYST", 100 + i, "A", 1) for i in range(12)]
    fx = make_fixture(tmp_path / "data", rows, n_frames=300, frac=lambda s, c, r: 1.0, seed=33)
    res = run_args(tmp_path, cli_args(fx))
    res.check()
    names = ", ".join(f"LYST {100 + i}" for i in range(10))
    assert f"Note: 12 residue(s) never changed state in any replica: {names}, and 2 more." in res.output


# ------------------------------------------------- cutoff sensitivity ---

def test_cutoff_sensitivity_columns(tmp_path):
    """
    Asp10 has frames at λ = 0.15 and 0.85, counted with 0.2/0.8 but not with
    0.1/0.9: its average and log-odds shift with the stricter cutoffs equal the
    reference, in the CSV and the NPZ file. The other residues have no frame
    between the two pairs of cutoffs: shift 0.
    """
    data = generate(basic_rows(), n_frames=3000, seed=34)
    for rep in data.replicas:
        lam = data.lam[rep][1]                                      # Asp10
        lam[np.flatnonzero(lam < 0.2)[::3]] = 0.15
        lam[np.flatnonzero(lam > 0.8)[::5]] = 0.85
    fx = write(data, tmp_path / "data")
    res = run_args(tmp_path, cli_args(fx, extra=["--npz-output"]))
    res.check()
    table = pd.read_csv(res.cwd / "out/csv/protonation_fractions.csv").set_index("resid")
    assert list(table.columns[-2:]) == ["proton_avg_cutoffs_01_09", "cutoff_shift"]
    for (chain, resname, resid), site in ref.analyse(fx.table, fx.replica_dirs).items():
        shift = ref.log_odds_shift(site["mean"], site["mean_01_09"])
        assert table.loc[resid, "proton_avg_cutoffs_01_09"] == pytest.approx(site["mean_01_09"], rel=RTOL)
        assert table.loc[resid, "cutoff_shift"] == pytest.approx(shift, rel=1e-10, abs=1e-15)
        npz = read_npz(res.cwd / f"out/npz_proton_fraction/{resname}_{resid}_protonation_fraction.npz")
        assert float(npz["res_proton_avg_cutoffs_01_09"]) == pytest.approx(site["mean_01_09"], rel=RTOL)
        assert (abs(shift) > 0.01) is (resid == 10), resid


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
    panels = [ax for ax in conv_fig.axes if ax.lines]
    averages = [sorted(l.get_gid() for l in ax.lines if (l.get_gid() or "").startswith("average"))
                for ax in panels]
    assert averages == [["average:A", "average:B"]] * len(basic_rows("A")), "one average per chain"
    thin = [sum((l.get_gid() or "").startswith("replica:") for l in ax.lines) for ax in panels]
    assert thin == [6] * len(basic_rows("A")), "each replica of each chain"

    table = pd.read_csv(res.cwd / "out/csv/protonation_convergence_chains.csv")
    for (ch, rn, ri), site in ref.analyse(fx.table, fx.replica_dirs).items():
        df = table[(table.site_chain == ch) & (table.resname == rn) & (table.resid == ri)]
        mean, se, n = ref.convergence([site["cumulative"][r] for r in fx.replicas])
        frames = df["frame"].to_numpy()
        both = n[frames] == len(fx.replicas)
        np.testing.assert_allclose(df["proton_avg"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["proton_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)


def test_default_chain_plots_average_but_csv_has_each_chain(make_run):
    """
    Without --chain-plots the figures average the chains; the CSVs still hold
    each chain, with each replica's values.
    """
    fx, res = make_run("audit_dimer", build_dimer)
    res.check()
    assert not any("_chains" in n for n in res.figures), sorted(res.figures)
    table = pd.read_csv(res.cwd / "out/csv/protonation_convergence_chains.csv")
    assert set(table["site_chain"]) == {"A", "B"}
    # Each replica column: that chain's running fraction (per-chain table), the
    # average of the chains (averaged table); equal spacing, so frame by frame
    oracle = ref.analyse(fx.table, fx.replica_dirs)
    averaged = pd.read_csv(res.cwd / "out/csv/protonation_convergence.csv")
    for resname, resid, _, _ in basic_rows("A"):
        cum = {ch: oracle[(ch, resname, resid)]["cumulative"] for ch in "AB"}
        for ch in "AB":
            rows = table[(table.resid == resid) & (table.site_chain == ch)]
            for rep in fx.replicas:
                np.testing.assert_allclose(rows[rep], cum[ch][rep][rows["frame"]], rtol=RTOL)
        rows = averaged[averaged.resid == resid]
        for rep in fx.replicas:                     # the chains defined at each frame
            pair = np.vstack([cum["A"][rep][rows["frame"]], cum["B"][rep][rows["frame"]]])
            with np.errstate(invalid="ignore"):
                expected = np.nansum(pair, axis=0) / np.isfinite(pair).sum(axis=0)
            np.testing.assert_allclose(rows[rep], expected, rtol=RTOL)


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
    # 2 in per row, plus 0.4 in for the title
    assert res.figures["MD1_histograms.png"].get_figheight() == pytest.approx(4.4)   # 7 panels, 5 cols
    assert res.figures["MD1_running_avg.png"].get_figheight() == pytest.approx(2.4)   # 5 panels


def test_one_row_grids_keep_their_panels(tmp_path):
    """
    A grid of one row (five residues, five columns, no --plot-rows) keeps
    panels of full height: the margin of the title (and subtitle) is added to
    the figure, not taken from the panels (in 0.3 a one-row convergence grid
    squeezed them to a few tenths of an inch).
    """
    fx = make_fixture(tmp_path / "data", basic_rows(), n_frames=1000, seed=36)
    args = list(map(str, cli_args(fx)))
    i = args.index("--plot-rows")
    del args[i:i + 2]                                          # default: as many rows as needed
    (tmp_path / "out").mkdir()
    res = run_cli(args, cwd=tmp_path, render=False)
    res.check()
    for name in ("MD1_running_avg.png", f"{'-'.join(fx.replicas)}_convergence.png"):
        assert res.figures[name].get_figheight() < 3.0, "one row"
        fig = res.figures[name]
        for ax in fig.axes:
            if ax.get_visible() and ax.get_title():
                assert ax.get_position().height * fig.get_figheight() > 1.0, (name, ax.get_title())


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
    The cph-analysis and cph-barrier entry points and the version that
    pyproject.toml declares name real objects, so that an installed package
    has working commands.
    """
    tomllib = pytest.importorskip("tomllib")                  # Python >= 3.11
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())
    assert set(project["project"]["scripts"]) == {"cph-analysis", "cph-barrier"}
    for command in project["project"]["scripts"].values():
        module, _, func = command.partition(":")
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

"""
End-to-end audit through the command line, on synthetic systems whose
protonation fractions are known exactly.

Every number the tool writes is compared with the exact truth and with the
independent reference implementation (tests/reference.py).
"""

import numpy as np
import pytest

from tests import reference as ref
from tests.conftest import cli_args
from tests.outputs import find, read_fractions, read_series, tick_time_ns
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
    pngs = [f"{r}_{kind}.png" for r in fx.replicas for kind in ("histograms", "timeseries")]
    for name in pngs + [f"{prefix}_convergence.png"]:
        assert (out / name).stat().st_size > 0, name
    assert any(n.startswith(f"{prefix}_protonfraction") for n in res.figures)
    csvs = [f"{r}_protonation_timeseries.csv" for r in fx.replicas]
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
def test_timeseries_equal_reference(single, oracle, rep):
    fx, res = single
    series = read_series(res.cwd / f"out/csv/{rep}_protonation_timeseries.csv")
    assert len(series) == len(fx.rows)
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        expected = site["cumulative"][rep][df["frame"].to_numpy()]
        np.testing.assert_allclose(df["prot_fraction"], expected, rtol=RTOL, equal_nan=True)


def test_convergence_equals_reference(single, oracle):
    fx, res = single
    series = read_series(res.cwd / "out/csv/protonation_convergence.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        mean, se, n = ref.convergence([site["cumulative"][r] for r in fx.replicas])
        frames = df["frame"].to_numpy()
        both = n[frames] == len(fx.replicas)      # frames where every replica is defined
        assert both.mean() > 0.99
        np.testing.assert_allclose(df["prot_mean"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["prot_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)


def test_time_axes_at_1_ps_spacing(single):
    """
    With lambda written every 1 ps (phbuilder's default), the last point of
    each time-series and convergence panel is labelled at the run's end time.
    (The 2 ps case is the F28 regression test.)
    """
    fx, res = single
    ends = {rep: fx.time[rep][-1] / 1000 for rep in fx.replicas}
    expected = {f"{rep}_timeseries.png": ends[rep] for rep in fx.replicas}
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
            assert sum(p.get_height() for p in ax.patches) == len(fx.time[rep])


# ------------------------------------------------------------------ modes ---

def test_debug_mode_makes_only_per_replica_plots(make_run):
    fx, res = make_run("audit_debug", build_debug)
    res.check()
    for rep in fx.replicas:
        assert {f"{rep}_histograms.png", f"{rep}_timeseries.png"} <= set(res.figures)
        assert (res.cwd / f"out/csv/{rep}_protonation_timeseries.csv").exists()
    assert not any("convergence" in n or "protonfraction" in n for n in res.figures)
    assert not (res.cwd / "out/csv/protonation_fractions.csv").exists()


def test_dimer_pools_every_chain_of_every_replica(make_run):
    """
    --chains A B, as the current tool does it: every chain of every replica is
    one sample, so mean and SE are taken over replicas x chains values. (How
    chains should enter the STD/SE is still open and will be revisited.)
    """
    fx, res = make_run("audit_dimer", build_dimer)
    res.check()
    rows = read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)
    assert len(rows) == len(basic_rows("A")), "one row per residue of the homodimer"
    for resname, resid, _, _ in basic_rows("A"):
        values = {rep: {ch: fx.true_fraction(resname, resid, ch, rep) for ch in ("A", "B")}
                  for rep in fx.replicas}
        mean, se, n = ref.pooled(values)
        row = find(rows, resname, resid)
        assert n == 6 and len(row.replicas) == 6, "3 replicas x 2 chains"
        np.testing.assert_allclose(sorted(row.replicas),
                                   sorted(v for by_chain in values.values() for v in by_chain.values()),
                                   rtol=RTOL)
        assert row.avg == pytest.approx(mean, rel=RTOL)
        assert row.se == pytest.approx(se, rel=RTOL)

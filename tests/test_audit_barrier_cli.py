"""
cph-barrier, end to end, and the two shortcuts that make it fast.

The shortcuts (constant_ph_utils.barrier): the sum of a histidine over its
plane, read at Σλ = 1 without the rest of the last convolution, equals the
full convolution; the largest unassigned share of a reference site bounds
every share it can take; and allowance_curves gives the same allowances with
and without skipping the fits that cannot lift the allowance above the floor.

Synthetic systems (tests/synth.py, three replicas, with their mdp file): the
outputs and their columns, the verdicts against a floor above and below the
synthetic unassigned share, K calibrated on twelve identical ordinary sites,
the stop when K cannot be calibrated (nothing written), round 1 written to
the outputs, and every input error. The rounds after the first:
test_audit_barrier_record.py.

The bundled system (slow): with K = 1.5, every number of barrier_check.csv
and of the failing sites' curves equals the independent implementation of
tests/reference.py; without --barrier-k the run stops and names the two
healthy sites.
"""

import json

import numpy as np
import pandas as pd
import pytest

import constant_ph_utils as cph
from constant_ph_utils.barrier import ReweightedCurve
from constant_ph_utils.barrier_cli import main as barrier_main
from tests import reference as ref
from tests.conftest import REFERENCE_DATA, assert_user_error, run_cli
from tests.synth import make_fixture, mdp_text

SYSTEM = REFERENCE_DATA / "GTR1I_IF_cph6"
REPLICAS = {r: SYSTEM / r / "analysis" for r in ("MD1", "MD2", "MD3")}
LABELS = list(REPLICAS)


def run_barrier(args, cwd):
    return run_cli([*args], cwd, main=barrier_main)


# ----------------------------------------------------------------- shortcuts ---

@pytest.mark.parametrize("seed", [0, 1, 2])
def test_sum_at_one_equals_the_full_convolution(seed):
    """The new _at_sum_one equals the last convolution read at Σλ = 1, to rounding."""
    site = cph.ReferenceSite((6.0, 6.53, 6.92), 6.0, 300.0)
    rng = np.random.default_rng(seed)
    arrays = [rng.random(site.lambdas.size) for _ in range(3)]
    full = np.convolve(np.convolve(arrays[0], arrays[1]), arrays[2])[site._index_of_one]
    assert site._at_sum_one(arrays) == pytest.approx(full, rel=1e-13)
    tilted = list(site._factors(np.array([0.0, -4.788, -7.248])) * site._weights)
    full = np.convolve(np.convolve(tilted[0], tilted[1]), tilted[2])[site._index_of_one]
    assert site._at_sum_one(tilted) == pytest.approx(full, rel=1e-13)


@pytest.mark.parametrize("pka, ph", [((6.0, 6.53, 6.92), 6.0), ((6.0, 6.53, 6.92), 9.0),
                                     ((4.25,), 6.0), ((4.25,), 4.25)])
def test_largest_share_bounds_every_share(pka, ph):
    """
    No populations give a reference share above max_unassigned_share, and
    some come close: within 0.1 % among 40 random populations of a single-λ
    site, within 2 % for a histidine, whose two populations leave more room.
    """
    site = cph.ReferenceSite(pka, ph, 300.0)
    largest = site.max_unassigned_share()
    rng = np.random.default_rng(0)
    shares = [site.unassigned_share(p) for p in rng.dirichlet(np.ones(site.n_states) * 0.7, 40)]
    assert max(shares) <= largest * (1 + 1e-9)
    assert max(shares) >= largest * (0.98 if site.n_coordinates > 1 else 0.999)
    assert site.max_unassigned_share() is largest              # computed once


def test_largest_share_of_the_documentation():
    """A histidine at pH 6 never exceeds 2.2 %, so K × it stays under the 0.05 floor up to K = 2.2."""
    assert cph.ReferenceSite((6.0, 6.53, 6.92), 6.0, 300.0).max_unassigned_share() == \
        pytest.approx(0.02125, abs=5e-5)
    assert cph.ReferenceSite((4.25,), 4.25, 300.0).max_unassigned_share() == pytest.approx(0.1695, abs=5e-4)


@pytest.mark.parametrize("pka, k", [((6.0, 6.53, 6.92), 1.5), ((6.0, 6.53, 6.92), 3.0), ((4.25,), 1.5)])
def test_allowances_are_the_same_with_and_without_the_skip(monkeypatch, pka, k):
    """Skipping the fits (K × largest share below the floor) changes no allowance."""
    site = cph.ReferenceSite(pka, 6.0, 300.0)
    rng = np.random.default_rng(3)
    barriers = np.array([7.5, 8.0, 9.0])
    curves = [ReweightedCurve(barriers, np.zeros(3), rng.dirichlet(np.ones(site.n_states), 3),
                              np.ones(3), 100, 7.5) for _ in range(3)]
    skipped = cph.allowance_curves(curves, site, k)
    monkeypatch.setattr(site, "max_unassigned_share", lambda: np.inf)
    fitted = cph.allowance_curves(curves, site, k)
    np.testing.assert_array_equal(skipped, fitted)
    skips = k * cph.ReferenceSite(pka, 6.0, 300.0).max_unassigned_share() * cph.MAX_SHARE_MARGIN < 0.05
    assert skips == (len(pka) == 3 and k == 1.5)


# ------------------------------------------------------------ synthetic runs ---

ROWS = [("ASPT", 10, "A", 1), ("GLUT", 20, "A", 1), ("HSPT", 30, "A", 3), ("LYST", 40, "A", 1)]


def _system(root, rows=ROWS, ph=6.0, dt=2.0, n_frames=6000, **gen):
    fx = make_fixture(root, rows, dt=dt, n_frames=n_frames, **gen)
    (fx.root / "MD.mdp").write_text(mdp_text(rows, ph=ph))
    return fx


def _args(fx, *extra, out="out", mdp=None):
    return ["--lambdaref-path", fx.root, "--paths-md", *fx.replica_dirs.values(),
            "--mdp", *(mdp or [fx.root / "MD.mdp"]), "--out", out, "--begin", 0,
            "--grid", 7.5, 10, 0.5, "--threads", 2, *extra]


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory):
    base = tmp_path_factory.mktemp("barrier_synthetic")
    fx = _system(base / "system", frac=lambda s, chain, r: 0.5)
    res = run_barrier(_args(fx, "--barrier-k", 1), base)
    return fx, res.check()


def test_synthetic_outputs(synthetic):
    """One row per site, one curve row per site, replica and barrier; round 1 and K recorded."""
    fx, res = synthetic
    check = pd.read_csv(res.cwd / "out/barrier_check.csv")
    curves = pd.read_csv(res.cwd / "out/barrier_curves.csv")
    assert list(check.resid) == [10, 20, 30, 40]
    assert len(curves) == 4 * 3 * 6 and set(curves.replica) == set(fx.replicas)
    for label in fx.replicas:
        for name in ("unassigned_share", "reference_share", "allowance", "predicted_barrier", "reach",
                     "transitions"):
            assert f"{name}_{label}" in check.columns
    assert set(check["round"]) == {1} and set(check.round_kind) == {"search"} and not check.seeded.any()
    assert set(check.k) == {1.0}
    record = json.loads((res.cwd / "out/barrier_k.json").read_text())
    assert (record["k"], record["source"], record["round"], record["round_kind"]) == (1.0, "given", 1, "search")
    assert sorted(p.name for p in (res.cwd / "out").iterdir()) == [
        "barrier_check.csv", "barrier_curves.csv", "barrier_k.json", "barriers_next.csv",
        "barriers_next.mdp", "figures", "next_round.json", "next_round.mdp", "pass_fail_record.csv"]
    his = curves[curves.resid == 30]
    assert his[["population_1", "population_2", "population_3"]].notna().all().all()
    assert curves[curves.resid == 10].population_3.isna().all()


def test_synthetic_shares_and_verdicts(synthetic):
    """
    10 % of the frames are unassigned in every replica, and the populations
    are 50/50: each allowance is max(0.05, K × the reference share), the
    excess 0.1 minus it, and a site FAILs exactly when 0.1 is above its allowance.
    """
    fx, res = synthetic
    check = pd.read_csv(res.cwd / "out/barrier_check.csv")
    mdp = cph.read_lambda_dynamics_settings(str(fx.root / "MD.mdp"))
    for (_, row), atom_set in zip(check.iterrows(), [a for a in mdp.atom_sets if not a.is_buffer]):
        site = cph.ReferenceSite(atom_set.reference_pka, 6.0, 300.0)
        for label in fx.replicas:
            share = row[f"unassigned_share_{label}"]
            assert share == pytest.approx(0.1, abs=1e-12)
            assert row[f"allowance_{label}"] == pytest.approx(
                max(0.05, site.unassigned_share(_populations(fx, row, label))), rel=1e-12)
        expected = np.mean([0.1 - row[f"allowance_{label}"] for label in fx.replicas])
        assert row.excess == pytest.approx(expected, abs=1e-12)
        assert row.verdict == ("FAIL" if expected > 0 else "PASS")
    figures = sorted(p.name for p in (res.cwd / "out/figures").glob("*.png"))
    assert figures == sorted(f"barrier_A_{r.resname}_{r.resid}.png" for _, r in check.iterrows()
                             if r.verdict == "FAIL")


def _populations(fx, row, label):
    """The clean-state populations of a synthetic site in one replica, counted from its λ."""
    curves = pd.read_csv(fx.root.parent / "out/barrier_curves.csv")
    at = curves[(curves.resid == row.resid) & (curves.replica == label) & (curves.barrier == row.barrier)]
    return at.filter(like="population_").dropna(axis=1).iloc[0].to_numpy()


def test_version_and_help(tmp_path):
    """cph-barrier --version names the package; the inputs are required; it takes no subcommand."""
    res = run_cli(["--version"], tmp_path, main=barrier_main)
    assert res.ok and res.stdout.strip() == f"constant-ph-utils {cph.__version__}"
    assert_user_error(run_cli([], tmp_path, main=barrier_main), r"--lambdaref-path")
    required = ["--lambdaref-path", "x", "--paths-md", "a", "b", "--mdp", "m", "--out", "o"]
    assert_user_error(run_cli(["check", *required], tmp_path, main=barrier_main),
                      r"unrecognized arguments: check")


def test_a_high_floor_passes_every_site(tmp_path):
    fx = _system(tmp_path / "system", frac=lambda s, chain, r: 0.5)
    res = run_barrier(_args(fx, "--barrier-k", 1, "--floor", 0.2), tmp_path).check()
    check = pd.read_csv(res.cwd / "out/barrier_check.csv")
    assert set(check.verdict) == {"PASS"} and not (res.cwd / "out/figures").exists()
    assert "4 PASS, 0 FAIL" in res.stdout


def test_k_calibrated_on_twelve_ordinary_sites(tmp_path):
    """
    Twelve Glu at their reference pKa, 50/50 and 17 % unassigned in every
    replica: all are healthy, their ratios are equal, so K is that ratio.
    """
    rows = [("GLUT", 10 + i, "A", 1) for i in range(12)]
    fx = _system(tmp_path / "system", rows=rows, ph=4.25, frac=lambda s, chain, r: 0.5, unassigned=0.17)
    res = run_barrier(_args(fx), tmp_path).check()
    record = json.loads((res.cwd / "out/barrier_k.json").read_text())
    reference = cph.ReferenceSite((4.25,), 4.25, 300.0).unassigned_share([0.5, 0.5])
    assert record["source"] == "calibrated" and record["calibration"]["n_sites"] == 12
    assert record["k"] == pytest.approx(0.17 / reference, rel=1e-9)
    assert len(record["healthy_sites"]) == 12 and "calibrated on 12 healthy sites" in res.stdout


def test_without_k_a_synthetic_run_stops(tmp_path):
    fx = _system(tmp_path / "system")
    res = run_barrier(_args(fx), tmp_path)
    assert_user_error(res, r"K cannot be calibrated.*at least 10 healthy sites.*--barrier-k")
    assert not (tmp_path / "out").exists()                      # nothing written: the folder stays free


def test_one_mdp_per_replica(tmp_path):
    """--mdp may name one file per replica; with the same settings the outputs are the same."""
    fx = _system(tmp_path / "system", frac=lambda s, chain, r: 0.5)
    one = run_barrier(_args(fx, "--barrier-k", 1, out="one"), tmp_path).check()
    three = run_barrier(_args(fx, "--barrier-k", 1, out="three", mdp=[fx.root / "MD.mdp"] * 3), tmp_path).check()
    pd.testing.assert_frame_equal(pd.read_csv(one.cwd / "one/barrier_check.csv"),
                                  pd.read_csv(three.cwd / "three/barrier_check.csv"))


def _ladder(fx):
    """A second mdp file whose Glu has another barrier."""
    path = fx.root / "MD2.mdp"
    path.write_text(mdp_text(ROWS, barrier=lambda i, row: 9.0 if row[0] == "GLUT" else 7.5))
    return [fx.root / "MD.mdp", path, fx.root / "MD.mdp"]


def _other_ph(fx):
    path = fx.root / "MD2.mdp"
    path.write_text(mdp_text(ROWS, ph=7.0))
    return [fx.root / "MD.mdp", path, fx.root / "MD.mdp"]


@pytest.mark.parametrize("change, message", [
    (lambda fx, a: a[:a.index("--paths-md") + 2] + a[a.index("--mdp"):], r"at least 2 replicas"),
    (lambda fx, a: _swap(a, "--mdp", [fx.root / "MD.mdp"] * 2), r"one mdp file for every replica"),
    (lambda fx, a: _swap(a, "--mdp", _ladder(fx)), r"same barriers \(a ladder"),
    (lambda fx, a: _swap(a, "--mdp", _other_ph(fx)), r"pH 7 and 300 K.*share them"),
    (lambda fx, a: _swap(a, "--mdp", [fx.root / "none.mdp"]), r"--mdp: file\(s\) not found"),
    (lambda fx, a: a + ["--grid", 10, 7.5, 0.5], r"--grid needs 0 <= START <= STOP"),
    (lambda fx, a: a + ["--clear-level", 1.2], r"--clear-level must lie between 0.5 and 1"),
    (lambda fx, a: a + ["--kish-neff", 0], r"--kish-neff must be a fraction"),
    (lambda fx, a: a + ["--floor", 1], r"--floor must be a share"),
    (lambda fx, a: a + ["--barrier-k", "big"], r"neither 'robust95' nor a number"),
    (lambda fx, a: a + ["--barrier-k", -1], r"K must be a positive number"),
])
def test_input_errors(tmp_path, change, message):
    fx = _system(tmp_path / "system", n_frames=600)
    res = run_barrier([str(x) for x in change(fx, _args(fx, "--barrier-k", 1))], tmp_path)
    assert_user_error(res, message)
    assert not (tmp_path / "out").exists()


def _swap(args, option, values):
    """Replace the values of an option."""
    args = list(args)
    i = args.index(option)
    j = i + 1
    while j < len(args) and not str(args[j]).startswith("--"):
        j += 1
    return args[:i + 1] + list(values) + args[j:]


def test_short_replicas_stop_the_run(tmp_path):
    """Every replica needs 10 ns after --begin: 6000 frames of 1 ps are 6 ns."""
    fx = _system(tmp_path / "system", dt=1.0)
    assert_user_error(run_barrier(_args(fx, "--barrier-k", 1), tmp_path),
                      r"MD1 \(6 ns\), MD2 \(6 ns\), MD3 \(6 ns\) have less than 10 ns")


# ------------------------------------------------------------ bundled system ---

@pytest.fixture(scope="module")
def golden(tmp_path_factory):
    base = tmp_path_factory.mktemp("barrier_golden")
    args = ["--lambdaref-path", SYSTEM, "--paths-md", *REPLICAS.values(), "--mdp", SYSTEM / "MD.mdp",
            "--out", "out", "--barrier-k", 1.5, "--threads", 8]
    return run_barrier([str(a) for a in args], base).check()


@pytest.fixture(scope="module")
def failing(golden):
    check = pd.read_csv(golden.cwd / "out/barrier_check.csv")
    return [(r.resname, r.resid) for _, r in check.iterrows() if r.verdict == "FAIL"]


@pytest.fixture(scope="module")
def oracle(failing):
    return ref.barrier_check(SYSTEM / "lambdareference.dat", REPLICAS, SYSTEM / "MD.mdp", 1.5, only=failing)


@pytest.mark.slow
def test_bundled_failing_sites(golden, failing):
    """Seven sites fail at 7.5 kJ/mol with K = 1.5, as the reference manual reports."""
    assert failing == [("GLUT", 78), ("ASPT", 333), ("GLUT", 363), ("GLUT", 364), ("GLUT", 472),
                       ("GLUT", 513), ("HSPT", 559)]
    assert sorted(p.name for p in (golden.cwd / "out/figures").glob("*.png")) == sorted(
        f"barrier_A_{name}_{resid}.png" for name, resid in failing)


@pytest.mark.slow
def test_bundled_verdicts_match_the_reference(golden, oracle):
    """Every site: shares, transitions, verdict and clear exactly; excess and allowances to 1e-5."""
    check = pd.read_csv(golden.cwd / "out/barrier_check.csv")
    assert len(check) == len(oracle) == 77
    for _, row in check.iterrows():
        site = oracle[(row.chain, row.resname, row.resid)]
        assert (row.verdict, bool(row.clear)) == (site["verdict"], site["clear"]), (row.resname, row.resid)
        assert row.excess == pytest.approx(site["excess"], abs=1e-5)
        assert row.excess_se == pytest.approx(site["excess_se"], abs=1e-5)
        for label in LABELS:
            assert row[f"unassigned_share_{label}"] == pytest.approx(site["shares"][label], abs=1e-12)
            assert row[f"transitions_{label}"] == site["transitions"][label]
            assert row[f"allowance_{label}"] == pytest.approx(site["allowance"][label], abs=1e-5)
            assert row[f"reference_share_{label}"] == pytest.approx(site["reference"][label], rel=5e-3, abs=1e-7)


@pytest.mark.slow
def test_bundled_predictions_match_the_reference(golden, oracle, failing):
    """The failing sites: predicted barrier, interval, each replica's prediction and the reach, exactly."""
    check = pd.read_csv(golden.cwd / "out/barrier_check.csv")
    for name, resid in failing:
        row = check[(check.resname == name) & (check.resid == resid)].iloc[0]
        site = oracle[(row.chain, name, resid)]
        assert row.predicted_barrier == site["predicted"], (name, resid)
        assert (row.interval_low, row.interval_high) == site["interval"], (name, resid)
        assert [row[f"predicted_barrier_{label}"] for label in LABELS] == \
            [site["by_replica"][label] for label in LABELS], (name, resid)
        assert row.reach == site["reach"]


@pytest.mark.slow
def test_bundled_curves_match_the_reference(golden, oracle, failing):
    """The failing sites' curves: shares and kish_neff to 1e-9, allowances to 1e-5."""
    curves = pd.read_csv(golden.cwd / "out/barrier_curves.csv")
    for name, resid in failing:
        site = oracle[("A", name, resid)]["curves"]
        for label in LABELS:
            part = curves[(curves.resname == name) & (curves.resid == resid) & (curves.replica == label)]
            np.testing.assert_array_equal(part.barrier, site["barriers"])
            np.testing.assert_allclose(part.unassigned_share, site["shares"][label], rtol=1e-9, atol=1e-12)
            np.testing.assert_allclose(part.kish_neff, site["kish"][label], rtol=1e-9)
            np.testing.assert_allclose(part.allowance, site["allowances"][label], atol=1e-5)


@pytest.mark.slow
def test_bundled_run_without_k_stops_naming_the_healthy_sites(tmp_path):
    """Two sites of the bundled run are healthy, too few to calibrate K: the run stops and names them."""
    args = ["--lambdaref-path", SYSTEM, "--paths-md", *REPLICAS.values(), "--mdp", SYSTEM / "MD.mdp",
            "--out", "out", "--threads", 8]
    res = run_barrier([str(a) for a in args], tmp_path)
    assert_user_error(res, r"this run has 2\. Healthy site\(s\): LYST 79, ASPT 127\. Give K with --barrier-k")
    assert not (tmp_path / "out").exists()

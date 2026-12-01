"""
Known bugs of multi-chain systems (homomers analysed with --chains, and
multi-chain tables analysed without it), pinned as executable specifications.

Each test asserts the CORRECT behaviour and is marked ``known_bug``: it is
expected to fail until the bug is fixed (see tests/README.md, "Known bugs").

Statistics follow the current tool on purpose: with --chains, every chain of
every replica is one sample (pooled mean and SE). How chains should enter the
STD/SE will be decided together with the fixes; only bugs independent of that
choice are pinned here. Output contract assumed: with --chains, a residue
paired across chains is reported in ONE (pooled) row of protonation_fractions.csv.
"""

import pytest

from tests import reference as ref
from tests.conftest import assert_user_error, cli_args, known_bug, run_cli
from tests.outputs import columns, count_rows, find, read_fractions, read_series
from tests.synth import make_fixture

RTOL = 1e-12


def small_rows(chain, offset=0):
    """A small protein per chain: an acid, a 3-state histidine and a base."""
    return [("ASPT", 10 + offset, chain, 1), ("HSPT", 30 + offset, chain, 3),
            ("LYST", 40 + offset, chain, 1)]


def pooled_truth(fx, resname, resid_by_chain):
    """Pooled mean and SE over every (replica, chain) value of one residue."""
    return ref.pooled({rep: {ch: fx.true_fraction(resname, rid, ch, rep)
                             for ch, rid in resid_by_chain.items()}
                       for rep in fx.replicas})


def fractions(fx, res):
    return read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)


def keys_of(rows):
    return {(rn, ri) for (_, rn, ri) in rows}


def assert_pooled(rows, fx, resname, resid, resid_by_chain):
    mean, se, _ = pooled_truth(fx, resname, resid_by_chain)
    row = find(rows, resname, resid)
    assert row.avg == pytest.approx(mean, rel=RTOL), (resname, resid, "mean")
    assert row.se == pytest.approx(se, rel=RTOL), (resname, resid, "SE")


def chains_run(base, rows, chains, seed, **kw):
    fx = make_fixture(base / "data", rows, seed=seed)
    extra = list(kw.pop("extra", []))
    if chains:
        extra += ["--chains", *chains]
    return fx, cli_args(fx, extra=extra, **kw)


# ------------------------------------------------- chain pairing (--chains) ---

def build_f09(base):
    return chains_run(base, small_rows("A") + [("HSPT", 60, "A", 3)] + small_rows("B"),
                      ["A", "B"], seed=21)


@known_bug("F09", "a histidine present in one chain only is analysed from that chain")
def test_histidine_present_in_one_chain_only(make_run):
    """
    Chain A has an extra C-terminal histidine (HSPT 60). The run must finish;
    His 60 is averaged over chain A only, the paired residues over both.
    """
    fx, res = make_run("f09", build_f09, render=False)
    res.check()
    rows = fractions(fx, res)
    assert_pooled(rows, fx, "HSPT", 60, {"A": 60})
    for resname, resid, _, _ in small_rows("A"):
        assert_pooled(rows, fx, resname, resid, {"A": resid, "B": resid})


def build_f10(base):
    return chains_run(base, small_rows("A") + small_rows("B") + small_rows("C"),
                      ["A", "B", "C"], seed=22)


@known_bug("F10", "--chains A B C uses all three chains")
def test_three_chains_are_all_used(make_run):
    """A homotrimer: every residue pools 3 replicas x 3 chains, chain C included."""
    fx, res = make_run("f10", build_f10, render=False)
    res.check()
    rows = fractions(fx, res)
    for resname, resid, _, _ in small_rows("A"):
        assert_pooled(rows, fx, resname, resid, {ch: resid for ch in "ABC"})


@known_bug("F11", "an invalid --chains list is rejected with a clear message")
@pytest.mark.parametrize("chains, message", [(["A"], r"(?i)chain"), (["A", "Z"], r"\bZ\b")],
                         ids=["single-chain", "unknown-chain"])
def test_invalid_chain_list_is_rejected_clearly(tmp_path, chains, message):
    """--chains needs at least two chains that exist in lambdareference.dat."""
    fx, args = chains_run(tmp_path, small_rows("A") + small_rows("B"), chains, seed=23)
    (tmp_path / "out").mkdir()
    assert_user_error(run_cli(args, cwd=tmp_path), match=message)


def build_f12(base):
    return chains_run(base, small_rows("A") + small_rows("B") + small_rows("C"),
                      ["A", "B"], seed=24)


@known_bug("F12", "chains of the table not listed in --chains do not break the A/B outputs")
def test_unlisted_chain_does_not_scramble_outputs(make_run):
    """
    A dimer (A, B) inside a table that also has chain C, analysed with
    --chains A B: the run finishes, and each replica's chain-A and chain-B
    files hold the data of that replica and chain.
    """
    fx, res = make_run("f12", build_f12, render=False)
    res.check()
    oracle = ref.analyse(fx.table, fx.replica_dirs)
    n_coords = sum(k for *_, k in small_rows("A"))      # lambda histograms: one per coordinate
    for rep in fx.replicas:
        for ch in ("A", "B"):
            fig = res.figures[f"{rep}_{ch}_histograms.png"]
            assert len([ax for ax in fig.axes if ax.patches]) == n_coords, (rep, ch)
            series = read_series(res.cwd / f"out/csv/{rep}_{ch}_protonation_timeseries.csv")
            df = find(series, "ASPT", 10)
            expected = oracle[(ch, "ASPT", 10)]["cumulative"][rep][df["frame"].to_numpy()]
            # the running fraction is undefined (NaN) until the first assigned frame
            assert df["prot_fraction"].to_numpy() == pytest.approx(expected, rel=RTOL, nan_ok=True), (rep, ch)


def build_f13(base):
    return chains_run(base, small_rows("A") + small_rows("B"), ["B", "A"], seed=25)


@known_bug("F13", "--chains works whichever chain comes first")
def test_reference_chain_need_not_come_first(make_run):
    """--chains B A on a table listing chain A first gives the pooled A+B results."""
    fx, res = make_run("f13", build_f13, render=False)
    res.check()
    rows = fractions(fx, res)
    for resname, resid, _, _ in small_rows("A"):
        assert_pooled(rows, fx, resname, resid, {"A": resid, "B": resid})


def build_f14(base):
    return chains_run(base, small_rows("A") + small_rows("B") + [("GLUT", 70, "B", 1)],
                      ["A", "B"], seed=26)


@known_bug("F14", "a residue present only in the second chain is not dropped")
def test_residue_only_in_second_chain_is_kept(make_run):
    """Chain B has an extra GLU 70: it must appear in the results, from chain B only."""
    fx, res = make_run("f14", build_f14, render=False)
    res.check()
    rows = fractions(fx, res)
    assert ("GLUT", 70) in keys_of(rows), "GLU 70 of chain B was dropped"
    assert_pooled(rows, fx, "GLUT", 70, {"B": 70})


def build_f15(base):
    rows_a = [("ASPT", 10, "A", 1), ("GLUT", 20, "A", 1), ("HSPT", 30, "A", 3), ("LYST", 40, "A", 1)]
    rows_b = [("ASPT", 10, "B", 1), ("HSPT", 30, "B", 3), ("LYST", 40, "B", 1)]
    return chains_run(base, rows_a + rows_b, ["A", "B"], seed=27)


@known_bug("F15", "chains are paired by residue identity, not by position")
def test_gap_in_the_middle_of_a_chain(make_run):
    """
    Chain B lacks GLU 20. Pairing must follow residue identity: GLU 20 comes
    from chain A only, every other residue pools both chains.
    """
    fx, res = make_run("f15", build_f15, render=False)
    res.check()
    rows = fractions(fx, res)
    assert_pooled(rows, fx, "GLUT", 20, {"A": 20})
    for resname, resid in (("ASPT", 10), ("HSPT", 30), ("LYST", 40)):
        assert_pooled(rows, fx, resname, resid, {"A": resid, "B": resid})


# --------------------------------------------- per-chain outputs (--chains) ---

def build_offset_dimer(base):
    return chains_run(base, small_rows("A") + small_rows("B", offset=1000), ["A", "B"], seed=28)


@known_bug("F16", "the second chain's time series carry that chain's residues")
def test_second_chain_timeseries_have_its_own_residues(make_run):
    """
    Chain B is numbered 1010-1040. Its time-series CSV must list chain B's
    residue numbers and chain B's data, not chain A's.
    """
    fx, res = make_run("offset_dimer", build_offset_dimer, render=False)
    res.check()
    oracle = ref.analyse(fx.table, fx.replica_dirs)
    for rep in fx.replicas:
        series = read_series(res.cwd / f"out/csv/{rep}_B_protonation_timeseries.csv")
        assert {ri for (_, _, ri) in series} == {1010, 1030, 1040}, rep
        for resname, resid, ch, _ in small_rows("B", offset=1000):
            df = find(series, resname, resid)
            expected = oracle[(ch, resname, resid)]["cumulative"][rep][df["frame"].to_numpy()]
            assert df["prot_fraction"].to_numpy() == pytest.approx(expected, rel=RTOL, nan_ok=True)


@known_bug("F32", "the second chain's figures have no empty panels")
def test_second_chain_figures_have_no_empty_panels(make_run):
    """Unused grid cells are removed for every chain, not only for the first one."""
    fx, res = make_run("offset_dimer", build_offset_dimer, render=False)
    res.check()
    for rep in fx.replicas:
        for kind in ("histograms", "timeseries"):
            fig = res.figures[f"{rep}_B_{kind}.png"]
            empty = [ax for ax in fig.axes if ax.get_visible() and ax.axison
                     and not (ax.patches or ax.lines or ax.collections)]
            assert not empty, f"{rep}_B_{kind}.png has {len(empty)} empty panels"


# ------------------------------------- multi-chain table without --chains ---

def build_two_chains(base):
    return chains_run(base, small_rows("A") + small_rows("B"), None, seed=29,
                      extra=["--npz-output"])


@known_bug("F20", "same-numbered histidines of different chains are both analysed")
def test_same_numbered_histidines_in_two_chains(make_run):
    """Without --chains, His 30 of chain A and His 30 of chain B are two results."""
    fx, res = make_run("two_chains", build_two_chains, render=False)
    res.check()
    n = count_rows(res.cwd / "out/csv/protonation_fractions.csv", "HSPT", 30)
    assert n == 2, f"{n} row(s) for His 30, expected one per chain"


@known_bug("C01", "outputs identify the chain of every residue")
def test_outputs_identify_the_chain(make_run):
    """
    Without --chains, a two-chain table gives one result per (chain, residue):
    the CSV has a 'chain' column with each chain's own values, and no NPZ file
    overwrites another.
    """
    fx, res = make_run("two_chains", build_two_chains, render=False)
    res.check()
    assert "chain" in columns(res.cwd / "out/csv/protonation_fractions.csv"), \
        "protonation_fractions.csv has no chain column"
    rows = fractions(fx, res)
    for s, (resname, resid, ch, _) in enumerate(fx.rows):
        truth = [fx.truth[(s, ch, rep)] for rep in fx.replicas]
        assert find(rows, resname, resid, chain=ch).replicas == pytest.approx(truth, rel=RTOL)
    npz = [f for f in res.cwd.rglob("*.npz") if f.parent.name == "npz_protfrac"]
    assert len(npz) == len(fx.rows), f"{len(npz)} fraction NPZ files for {len(fx.rows)} residues"

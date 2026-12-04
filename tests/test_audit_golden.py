"""
Golden audit on the reference system tests/reference_data/GTR1I_IF_cph6/ (CpHMD of GTR1/NPF2.10 at
pH 6; 85 lambda coordinates, 77 sites, three replicas of ~564, ~404 and
~512 ns sampled every 100 ps): every number the CLI writes must equal the
independent reference implementation computed from the raw XVG files.
"""

import numpy as np
import pandas as pd
import pytest

import constant_ph_utils as cph
from tests import reference as ref
from tests.conftest import REFERENCE_DATA
from tests.outputs import find, read_flag, read_fractions, read_long, read_series

pytestmark = pytest.mark.slow

RTOL = 1e-12
SYSTEM = REFERENCE_DATA / "GTR1I_IF_cph6"
REPLICAS = {r: SYSTEM / r / "analysis" for r in ("MD1", "MD2", "MD3")}


def build_golden(base):
    args = ["--lambdaref-path", SYSTEM, "--paths-md", *REPLICAS.values(),
            "--dir-plot", "out", "--csv-output", "out/csv", "--run-type", "Publication",
            "--threads", 8]
    return None, args


@pytest.fixture(scope="module")
def golden(make_run):
    # figures are not drawn (render=False): this test is about the numbers
    _, res = make_run("golden", build_golden, render=False)
    return res.check()


@pytest.fixture(scope="module")
def oracle():
    return ref.analyse(SYSTEM / "lambdareference.dat", REPLICAS)


@pytest.fixture(scope="module")
def oracle_sampling():
    return ref.analyse_sampling(SYSTEM / "lambdareference.dat", REPLICAS)


def test_every_site_matches_the_reference(golden, oracle):
    rows = read_fractions(golden.cwd / "out/csv/protonation_fractions.csv", labels=list(REPLICAS))
    assert len(oracle) == 77 and len(rows) == 77
    for (chain, resname, resid), site in oracle.items():
        row = find(rows, resname, resid)
        np.testing.assert_allclose(row.replicas, [site["replicas"][r] for r in REPLICAS], rtol=RTOL)
        assert row.avg == pytest.approx(site["mean"], rel=RTOL), (resname, resid)
        assert row.se == pytest.approx(site["se"], rel=RTOL, abs=1e-15), (resname, resid)


@pytest.mark.parametrize("rep", list(REPLICAS))
def test_running_avg_match_the_reference(golden, oracle, rep):
    series = read_series(golden.cwd / f"out/csv/{rep}_protonation_running_avg.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        expected = site["cumulative"][rep][df["frame"].to_numpy()]
        np.testing.assert_allclose(df["proton_running_avg"], expected, rtol=RTOL, equal_nan=True)


def test_convergence_matches_the_reference(golden, oracle):
    """
    The convergence table equals the reference, and each replica's column its
    running fraction (all replicas start at 0 ps and are written every
    100 ps, so frame by frame).
    """
    series = read_series(golden.cwd / "out/csv/protonation_convergence.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        mean, se, n = ref.convergence([site["cumulative"][r] for r in REPLICAS])
        frames = df["frame"].to_numpy()
        for rep in REPLICAS:
            np.testing.assert_allclose(df[rep], site["cumulative"][rep][frames], rtol=RTOL,
                                       equal_nan=True)
        both = n[frames] == len(REPLICAS)
        np.testing.assert_allclose(df["proton_avg"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["proton_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)


def test_sampling_matches_the_reference(oracle_sampling):
    """
    Every field of the sampling of every site in every replica equals the
    independent reference, computed from the raw XVG files.
    """
    table_path = SYSTEM / "lambdareference.dat"
    table = ref.read_table(table_path)
    sites = {(s.chain, s.resname, s.resid): s
             for s in cph.build_sites(cph.read_lambda_reference(str(table_path)))}
    titrating = unreliable = 0
    for rep, folder in REPLICAS.items():
        data = cph.XVGData(str(folder), lambda_coords=[row["coord"] for row in table], num_threads=4,
                           filenames={row["coord"]: row["file"] for row in table})
        for site in ref.sites(table):
            key = (site["chain"], site["resname"], site["resid"])
            got = cph.replica_sampling(sites[key], data)
            expected = oracle_sampling[key][rep]
            for name in cph.sampling.FIELDS:
                g, e = getattr(got, name), expected[name]
                if e is None or isinstance(e, bool):
                    assert g is e, (rep, key, name, g, e)
                else:
                    assert g == pytest.approx(e, rel=1e-10, nan_ok=True), (rep, key, name, g, e)
            titrating += got.transitions > 0
            unreliable += got.tau_reliable is False
    assert titrating and unreliable                     # both cases occur in the bundled data


def test_intervals_are_empty_exactly_where_no_replica_changed_state(golden):
    """
    The 95 % interval is not estimable, and left empty, for exactly the
    residues whose state never changes in any replica (from the reference's
    own frame states); every other interval is written.
    """
    table = ref.read_table(SYSTEM / "lambdareference.dat")
    lam = {rep: {row["coord"]: ref.read_xvg(folder / row["file"])[:, 1] for row in table}
           for rep, folder in REPLICAS.items()}
    rows = pd.read_csv(golden.cwd / "out/csv/protonation_fractions.csv")
    stuck = 0
    for site in ref.sites(table):
        changed = False
        for rep in REPLICAS:
            states = [s for s in ref.states(site, lam[rep]) if s >= 0]
            changed |= any(a != b for a, b in zip(states, states[1:]))
        row = rows[(rows.resname == site["resname"]) & (rows.resid == site["resid"])].iloc[0]
        assert row[["ci95_low", "ci95_high"]].isna().all() == (not changed), site["resid"]
        stuck += not changed
    assert stuck == 38


FLAGS = ("few_samples", "slow_modes", "never_left", "some_never_left", "once_only",
         "disagree_without_exchange", "high_unassigned")


def test_sampling_columns_match_the_reference(golden, oracle, oracle_sampling):
    """
    Every sampling check of protonation_fractions.csv and every sampling field
    of protonation_fractions_long.csv equal the reference, for every residue
    and replica; and the bundled results quoted in the documentation hold.
    """
    table = pd.read_csv(golden.cwd / "out/csv/protonation_fractions.csv")
    long = read_long(golden.cwd / "out/csv/protonation_fractions_long.csv")
    flagged = {name: set() for name in FLAGS}
    for (chain, resname, resid), site in oracle.items():
        samp = {r: {chain: oracle_sampling[(chain, resname, resid)][r]} for r in REPLICAS}
        expected = ref.residue_checks({r: {chain: site["replicas"][r]} for r in REPLICAS}, samp)
        row = table[(table.resname == resname) & (table.resid == resid)].iloc[0]
        for name in cph.export.CHECK_COLUMNS:
            if name in FLAGS:
                got = read_flag(pd.Series([row[name]], name=name))[0]
                assert got == expected[name], (resid, name)
                if got:
                    flagged[name].add(f"{resname} {resid}")
            else:
                assert row[name] == pytest.approx(expected[name], rel=1e-10, nan_ok=True), (resid, name)
        for rep in REPLICAS:
            cells = long.loc[(chain, resname, resid, rep, chain)]
            for name, want in samp[rep][chain].items():
                if want is None:
                    assert pd.isna(cells[name]), (resid, rep, name)
                elif isinstance(want, bool):
                    assert cells[name] is want, (resid, rep, name)
                else:
                    assert float(cells[name]) == pytest.approx(want, rel=1e-10, nan_ok=True), \
                        (resid, rep, name)
    # The bundled results quoted in statistics.md, protonation-states.md and the release notes
    assert len(flagged["never_left"]) == 38
    assert flagged["once_only"] == {"GLUT 75", "GLUT 78"}
    assert flagged["few_samples"] == {"ASPT 333", "GLUT 473"}
    assert flagged["slow_modes"] == {"GLUT 341", "GLUT 445", "GLUT 473"}
    assert flagged["high_unassigned"] == {"GLUT 472"}
    assert not flagged["disagree_without_exchange"]
    reliable = long["tau_reliable"]
    assert (int((reliable == False).sum()), int(reliable.notna().sum())) == (12, 92)   # noqa: E712
    clipped = read_flag(table["ci95_clipped"])
    assert (int((clipped == True).sum()), int(clipped.notna().sum())) == (30, 39)     # noqa: E712


def test_cutoff_sensitivity_matches_the_reference(golden, oracle):
    """
    The average with the cutoffs 0.1/0.9 and the shift of log10 odds equal the
    reference for every residue; the numbers quoted in protonation-states.md
    hold (shift defined for 38 residues, |shift| median 0.05, quartiles 0.01
    and 0.09, largest 0.30).
    """
    table = pd.read_csv(golden.cwd / "out/csv/protonation_fractions.csv")
    shifts = []
    for (chain, resname, resid), site in oracle.items():
        row = table[(table.resname == resname) & (table.resid == resid)].iloc[0]
        expected = ref.log_odds_shift(site["mean"], site["mean_01_09"])
        assert row["proton_avg_cutoffs_01_09"] == pytest.approx(site["mean_01_09"], rel=RTOL)
        assert row["cutoff_shift"] == pytest.approx(expected, rel=1e-10, nan_ok=True), resid
        if np.isfinite(expected):
            shifts.append(abs(expected))
    assert len(shifts) == 38
    assert [round(float(x), 2) for x in np.percentile(shifts, [25, 50, 75, 100])] == \
        [0.01, 0.05, 0.09, 0.30]



def test_uncertainty_numbers_quoted_in_statistics_md(oracle, oracle_sampling):
    """
    The bundled numbers of the uncertainty recipe (statistics.md, "Why
    replicas, and not frames"; protonation-states.md, "What the cutoffs
    count"), recomputed by the reference implementation: the seven residues
    whose average lies between 0.1 and 0.9; how much more their replicas
    scatter than tau and than the counts of changes of state predict, in
    variance (the docs quote the medians, 1.6 and 13; the ranges, 1.1 to 4.2
    and 4 to 43, are checked too); Glu473 pooled over frames (0.647, not
    0.613); and
    the unassigned share of the acids titrating near pH 6 (12-21 %).
    """
    titrating = {key: site for key, site in oracle.items() if 0.1 < site["mean"] < 0.9}
    assert {f"{rn} {ri}" for _, rn, ri in titrating} == {
        "HSPT 313", "ASPT 333", "GLUT 364", "GLUT 473", "GLUT 513", "HSPT 559", "HSPT 564"}
    by_tau, by_counts = [], []
    for key, site in titrating.items():
        f = np.array([site["replicas"][r] for r in REPLICAS])
        samp = [oracle_sampling[key][r] for r in REPLICAS]
        s2 = np.var(f, ddof=1)
        by_tau.append(s2 / np.mean(f * (1 - f) / np.array([s["n_eff_tau"] for s in samp])))
        by_counts.append(s2 / np.mean((2 * f * (1 - f)) ** 2 / np.array([s["transitions"] for s in samp])))
    assert [round(float(x), 1) for x in (min(by_tau), np.median(by_tau), max(by_tau))] == [1.1, 1.6, 4.2]
    assert [round(float(x)) for x in (min(by_counts), np.median(by_counts), max(by_counts))] == [4, 13, 43]

    glu473 = oracle[("A", "GLUT", 473)]
    assigned = np.array([oracle_sampling[("A", "GLUT", 473)][r]["n_assigned"] for r in REPLICAS])
    f = np.array([glu473["replicas"][r] for r in REPLICAS])
    assert (round(glu473["mean"], 3), round(glu473["se"], 3)) == (0.613, 0.188)
    assert round(float((f * assigned).sum() / assigned.sum()), 3) == 0.647
    assert round(float(np.sqrt(0.6 * 0.4 / 5000)), 3) == 0.007
    assert round(glu473["se"] / float(np.sqrt(glu473["mean"] * (1 - glu473["mean"]) / 5000))) == 27

    shares = [oracle_sampling[("A", rn, ri)][r]["unassigned_share"]
              for rn, ri in (("ASPT", 333), ("GLUT", 364), ("GLUT", 513)) for r in REPLICAS]
    assert (round(100 * min(shares)), round(100 * max(shares))) == (12, 21)

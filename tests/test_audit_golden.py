"""
Golden audit on the reference system tests/reference_data/GTR1I_IF_cph6/ (CpHMD of GTR1/NPF2.10 at
pH 6; 85 lambda coordinates, 77 sites, three replicas of ~564, ~404 and
~512 ns sampled every 100 ps): every number the CLI writes must equal the
independent reference implementation computed from the raw XVG files.
"""

import numpy as np
import pytest

from tests import reference as ref
from tests.conftest import REFERENCE_DATA
from tests.outputs import find, read_fractions, read_series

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
    series = read_series(golden.cwd / "out/csv/protonation_convergence.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        mean, se, n = ref.convergence([site["cumulative"][r] for r in REPLICAS])
        frames = df["frame"].to_numpy()
        both = n[frames] == len(REPLICAS)
        np.testing.assert_allclose(df["proton_avg"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["proton_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)

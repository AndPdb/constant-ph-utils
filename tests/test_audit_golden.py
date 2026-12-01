"""
Golden audit on the bundled example data (example/: 86 lambda coordinates, 78 sites,
two replicas of ~159 and ~176 ns): every number the CLI writes must equal the
independent reference implementation computed from the raw XVG files.
"""

import numpy as np
import pytest

from tests import reference as ref
from tests.conftest import EXAMPLE_DATA
from tests.outputs import find, read_fractions, read_series

pytestmark = pytest.mark.slow

RTOL = 1e-12
REPLICAS = {"MD1": EXAMPLE_DATA / "MD1" / "analysis", "MD2": EXAMPLE_DATA / "MD2" / "analysis"}


def build_golden(base):
    args = ["--lambdaref-path", EXAMPLE_DATA, "--paths-md", *REPLICAS.values(),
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
    return ref.analyse(EXAMPLE_DATA / "lambdareference.dat", REPLICAS)


def test_every_site_matches_the_reference(golden, oracle):
    rows = read_fractions(golden.cwd / "out/csv/protonation_fractions.csv", labels=list(REPLICAS))
    assert len(oracle) == 78 and len(rows) == 78
    for (chain, resname, resid), site in oracle.items():
        row = find(rows, resname, resid)
        np.testing.assert_allclose(row.replicas, [site["replicas"][r] for r in REPLICAS], rtol=RTOL)
        assert row.avg == pytest.approx(site["mean"], rel=RTOL), (resname, resid)
        assert row.se == pytest.approx(site["se"], rel=RTOL, abs=1e-15), (resname, resid)


@pytest.mark.parametrize("rep", list(REPLICAS))
def test_timeseries_match_the_reference(golden, oracle, rep):
    series = read_series(golden.cwd / f"out/csv/{rep}_protonation_timeseries.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        expected = site["cumulative"][rep][df["frame"].to_numpy()]
        np.testing.assert_allclose(df["prot_fraction"], expected, rtol=RTOL, equal_nan=True)


def test_convergence_matches_the_reference(golden, oracle):
    series = read_series(golden.cwd / "out/csv/protonation_convergence.csv")
    for (chain, resname, resid), site in oracle.items():
        df = find(series, resname, resid)
        mean, se, n = ref.convergence([site["cumulative"][r] for r in REPLICAS])
        frames = df["frame"].to_numpy()
        both = n[frames] == len(REPLICAS)
        np.testing.assert_allclose(df["prot_mean"][both], mean[frames][both], rtol=RTOL)
        np.testing.assert_allclose(df["prot_se"][both], se[frames][both], rtol=RTOL, atol=1e-15)

"""
Known bugs in histidine (multistate) handling and in replica statistics,
pinned as executable specifications.

Each test asserts the CORRECT behaviour and is marked ``known_bug``: it is
expected to fail until the bug is fixed (see tests/README.md, "Known bugs").
"""

import math

import numpy as np
import pandas as pd
import pytest

import analyses
from tests import reference as ref
from tests.conftest import cli_args, known_bug
from tests.outputs import count_rows, find, read_fractions
from tests.synth import basic_rows, make_fixture

RTOL = 1e-12


def fractions(fx, res):
    return read_fractions(res.cwd / "out/csv/protonation_fractions.csv", labels=fx.replicas)


# ------------------------------------------------------------- histidine ---

def build_hipt(base):
    fx = make_fixture(base / "data", basic_rows(his="HIPT"), seed=31)
    return fx, cli_args(fx)


@known_bug("F17", "Amber HIPT histidines are analysed as one multistate residue")
def test_amber_histidine_is_one_multistate_residue(make_run):
    """
    phbuilder's Amber force field names the 3-state histidine HIPT. It must be
    analysed like CHARMM's HSPT: one result, N1 / (N1 + N2 + N3).
    """
    fx, res = make_run("hipt", build_hipt, render=False)
    res.check()
    n = count_rows(res.cwd / "out/csv/protonation_fractions.csv", "HIPT", 30)
    assert n == 1, f"{n} rows for HIPT 30: its 3 states were analysed separately"
    truth = [fx.true_fraction("HIPT", 30, "A", rep) for rep in fx.replicas]
    assert find(fractions(fx, res), "HIPT", 30).replicas == pytest.approx(truth, rel=RTOL)


def build_single(base):
    fx = make_fixture(base / "data", basic_rows(), seed=32)
    return fx, cli_args(fx)


@known_bug("F18", "each histidine appears once in the time-series and convergence outputs")
def test_histidine_appears_once_in_series_outputs(make_run):
    """
    A histidine has 3 lambda coordinates but is one residue: one block in the
    time-series and convergence CSVs, and one panel per residue.
    """
    fx, res = make_run("his_once", build_single, render=False)
    res.check()
    csvs = [f"{rep}_protonation_timeseries.csv" for rep in fx.replicas]
    for name in csvs + ["protonation_convergence.csv"]:
        df = pd.read_csv(res.cwd / "out/csv" / name)
        key = (["chain"] if "chain" in df.columns else []) + ["resname", "resid", "frame"]
        dup = df.duplicated(subset=key).sum()
        assert dup == 0, f"{name}: {dup} repeated rows (histidine written more than once)"
    figures = [f"{rep}_timeseries.png" for rep in fx.replicas] + [f"{'-'.join(fx.replicas)}_convergence.png"]
    for name in figures:
        panels = [ax for ax in res.figures[name].axes
                  if any(len(line.get_xdata()) > 2 for line in ax.lines)]
        assert len(panels) == len(fx.rows), f"{name}: {len(panels)} panels for {len(fx.rows)} residues"


def build_res_ids_his(base):
    # the histidine is mostly protonated (p = 0.80 / 0.85 / 0.90 in MD1-MD3, mean
    # 0.85), so its fraction and 1 - p differ clearly, and so do mean and replicas
    frac = lambda s, ch, r: 0.80 + 0.05 * r if s == 2 else 0.3 + 0.1 * r
    fx = make_fixture(base / "data", basic_rows(), seed=33, frac=frac)
    return fx, cli_args(fx, extra=["--res-ids", 30])


@known_bug("F19", "--res-ids on a histidine plots its protonated fraction (blocked by F01 first)")
def test_single_residue_plot_of_a_histidine(make_run):
    """
    The single-residue convergence plot of His 30 must end at the replica mean
    of its protonated fraction (about 0.85), not at 1 - p (about 0.15).
    """
    fx, res = make_run("res_ids_his", build_res_ids_his, render=False)
    res.check()
    names = [n for n in res.figures if n.startswith("Res_") and "30" in n]
    assert len(names) == 1, f"no single-residue figure for residue 30: {sorted(res.figures)}"
    ax = res.figures[names[0]].axes[0]
    # the replica-mean curve: a real data line, labelled with the residue
    curves = [l for l in ax.get_lines() if len(l.get_ydata()) > 2]
    labelled = [l for l in curves if "30" in l.get_label()]
    curve = (labelled or curves)[0]
    expected = np.mean([fx.true_fraction("HSPT", 30, "A", rep) for rep in fx.replicas])
    assert curve.get_ydata()[-1] == pytest.approx(expected, abs=2e-3)


# ------------------------------------------------------------ statistics ---

@known_bug("F25", "a fraction without any assigned frame is undefined (NaN), not 0")
def test_fraction_without_assigned_frames_is_nan():
    """If every frame is intermediate, the protonated fraction is undefined."""
    lam = np.full(200, 0.5)
    prot, deprot = analyses.calculate_fractions(np.column_stack([np.arange(200.0), lam]))
    assert math.isnan(prot) and math.isnan(deprot), (prot, deprot)


def build_undefined_replica(base):
    # GLU 20 (site 1) never reaches a physical state in MD3
    frac = lambda s, ch, r: None if (s == 1 and r == 2) else 0.2 + 0.15 * r + 0.05 * s
    fx = make_fixture(base / "data", basic_rows(), seed=34, frac=frac)
    return fx, cli_args(fx)


@known_bug("F25", "a replica without any assigned frame is left out of mean and SE")
def test_replica_without_assigned_frames_is_left_out(make_run):
    """
    GLU 20 is never protonated or deprotonated in MD3: that replica has no
    defined fraction. It is reported as undefined and left out of mean and SE
    (n = 2), instead of entering them as 0.
    """
    fx, res = make_run("undefined_replica", build_undefined_replica, render=False)
    res.check()
    row = find(fractions(fx, res), "GLUT", 20)
    assert math.isnan(row.replicas[2]), f"MD3 reported as {row.replicas[2]}, not undefined"
    defined = [fx.true_fraction("GLUT", 20, "A", rep) for rep in ("MD1", "MD2")]
    mean, se = ref.mean_se(defined)
    assert row.avg == pytest.approx(mean, rel=RTOL)
    assert row.se == pytest.approx(se, rel=RTOL)

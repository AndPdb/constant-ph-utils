"""
Bugs of the command line and the plots, pinned as executable specifications.

Each test asserts the CORRECT behaviour. All these bugs are fixed now, so the
known_bug markers are gone and the tests guard against regressions. The
assertions check observable behaviour (files, panel contents, what the axis
labels say), not one particular way of fixing the bug.
"""

import re

import numpy as np
import pytest

from constant_ph_utils.plotting import style
from tests.conftest import cli_args, run_cli
from tests.outputs import tick_time_ns
from tests.synth import basic_rows, make_fixture

RESIDUES = {"Asp10", "Glu20", "His30", "Lys40", "Arg50"}          # basic_rows, three-letter
RESIDUE_IN_TITLE = re.compile(r"\b(Asp|Glu|His|Lys|Arg)\s?-?(\d+)\b")


def drawn_panels(fig):
    """Visible axes that actually hold data (bars, lines with points, scatter, images)."""
    return [ax for ax in fig.axes
            if ax.get_visible() and ax.axison
            and (ax.patches or ax.images
                 or any(len(c.get_offsets()) > 2 or len(c.get_paths()) > 0 for c in ax.collections)
                 or any(len(l.get_xdata()) > 2 for l in ax.lines))]


def last_x(ax):
    """Largest x coordinate of the data drawn in a panel (lines or point collections)."""
    xs = [l.get_xdata()[-1] for l in ax.lines if len(l.get_xdata()) > 2]
    xs += [np.max(c.get_offsets()[:, 0]) for c in ax.collections if len(c.get_offsets()) > 2]
    return max(xs)


def last_point_times_ns(fig, name):
    """Time (ns) that each data panel's x-axis labels give to its last plotted point."""
    panels = drawn_panels(fig)
    assert panels, f"{name}: no panel with data"
    return [tick_time_ns(ax, last_x(ax)) for ax in panels]


def residues_in_titles(fig):
    return {f"{m.group(1)}{m.group(2)}" for ax in drawn_panels(fig)
            for m in [RESIDUE_IN_TITLE.search(ax.get_title())] if m}


def run(tmp_path, fx, **kw):
    (tmp_path / "out").mkdir(exist_ok=True)
    return run_cli(cli_args(fx, **kw), cwd=tmp_path)


# ---------------------------------------------------------------- --res-ids ---

def test_res_ids_produces_the_plot(tmp_path):
    """
    F01, fixed: kept as a regression test.

    Every Publication run with --res-ids crashed after the other figures were
    written. The plot is documented as Res_<resid>.png and must hold data.
    """
    fx = make_fixture(tmp_path / "data", basic_rows())
    res = run(tmp_path, fx, extra=["--res-ids", 20])
    res.check()
    names = [n for n in res.figures if n.startswith("Res_") and "20" in n]
    assert names, sorted(res.figures)
    assert drawn_panels(res.figures[names[0]]), f"{names[0]} is empty"


# ---------------------------------------------------------------- time axes ---

def build_2ps(base):
    fx = make_fixture(base / "data", basic_rows(), n_frames=6000, dt=2.0)   # 12 ns at 2 ps
    return fx, cli_args(fx)


# F28, fixed: kept as a regression test.
def test_time_axes_with_2_ps_spacing(make_run):
    """
    With lambda written every 2 ps, the last point of a 12 ns run must sit at
    ~12 ns on the time-series and convergence axes (it was labelled ~6 ns:
    the axis assumed one frame per ps). The tolerance is one-sided, so a
    plot that leaves out the last few frames is still accepted.
    """
    fx, res = make_run("time_2ps", build_2ps, render=False)
    res.check()
    ends = {rep: fx.time[rep][-1] / 1000 for rep in fx.replicas}
    expected = {f"{rep}_running_avg.png": ends[rep] for rep in fx.replicas}
    expected[f"{'-'.join(fx.replicas)}_convergence.png"] = min(ends.values())   # cut to the shortest
    for name, t_end in expected.items():
        for t in last_point_times_ns(res.figures[name], name):
            assert 0.95 * t_end <= t <= 1.01 * t_end, \
                f"{name}: last point labelled {t:.2f} ns, run ends at {t_end:.2f} ns"


def build_short(base):
    fx = make_fixture(base / "data", basic_rows(), n_frames=4000)      # 4 ns
    return fx, cli_args(fx)


# F29, fixed: kept as a regression test.
def test_short_runs_are_analysed(make_run):
    """The tick computation divided by zero for runs ending at or before 5 ns."""
    fx, res = make_run("short_run", build_short, render=False)
    res.check()
    for rep in fx.replicas:
        assert drawn_panels(res.figures[f"{rep}_running_avg.png"]), rep


# --------------------------------------------------------------- grid layout ---

def assert_every_panel_kept(fx, res):
    """No grid drops data: a histogram per coordinate, a time series per residue."""
    n_coords = sum(k for *_, k in fx.rows)
    for rep in fx.replicas:
        assert len(drawn_panels(res.figures[f"{rep}_histograms.png"])) == n_coords, f"{rep} histograms"
        assert len(drawn_panels(res.figures[f"{rep}_running_avg.png"])) >= len(fx.rows), f"{rep} time series"
    conv = f"{'-'.join(fx.replicas)}_convergence.png"
    assert len(drawn_panels(res.figures[conv])) >= len(fx.rows), conv


# F30, fixed: kept as a regression test.
def test_too_small_grid_drops_nothing(tmp_path):
    """
    --plot-rows 2 --plot-cols 2 leaves 4 cells for 7 coordinates (5
    residues): every grid must grow, not silently drop data.
    """
    fx = make_fixture(tmp_path / "data", basic_rows())
    res = run(tmp_path, fx, rows=2, cols=2)
    res.check()
    assert_every_panel_kept(fx, res)


# F31, fixed: kept as a regression test.
@pytest.mark.parametrize("rows, cols", [(1, 8), (8, 1)], ids=["one-row", "one-column"])
def test_single_row_or_column_grid(tmp_path, rows, cols):
    """plt.subplots squeezes a 1-row/1-column grid to a 1-D array; indexing it as 2-D crashed."""
    fx = make_fixture(tmp_path / "data", basic_rows())
    res = run(tmp_path, fx, rows=rows, cols=cols)
    res.check()
    assert_every_panel_kept(fx, res)


# ----------------------------------------------------------- flag propagation ---

def build_flags(base):
    fx = make_fixture(base / "data", basic_rows())
    return fx, cli_args(fx, cols=3, extra=["--plot-type", "Publication", "--no-single-letter"])


# F34, fixed: kept as a regression test.
def test_plot_flags_reach_every_grid(make_run):
    """
    With --plot-type Publication --no-single-letter --plot-cols 3, the
    histogram, time-series and convergence grids are titled with residue
    names (e.g. 'Glu20', not 'coord_2-lambda_2') and laid out on 3 columns.
    """
    fx, res = make_run("plot_flags", build_flags, render=False)
    res.check()
    names = [f"{rep}_{kind}.png" for rep in fx.replicas for kind in ("histograms", "running_avg")]
    names.append(f"{'-'.join(fx.replicas)}_convergence.png")
    for name in names:
        panels = drawn_panels(res.figures[name])
        titles = [ax.get_title() for ax in panels]
        assert titles, f"{name}: no panel with data"
        assert all(RESIDUE_IN_TITLE.search(t) for t in titles), f"{name}: {titles}"
        assert residues_in_titles(res.figures[name]) == RESIDUES, f"{name}: {titles}"
        specs = [ax.get_subplotspec() for ax in panels]
        assert all(ss is not None for ss in specs), f"{name}: panels not on a grid"
        ncols = {ss.get_gridspec().ncols for ss in specs}
        assert ncols == {3}, f"{name}: laid out on {ncols} columns"


# ---------------------------------------------------------- output locations ---

# F35, fixed: kept as a regression test.
def test_replica_paths_without_parent(tmp_path):
    """`--paths-md MD1 MD2 MD3` (run from the folder holding them) must work."""
    make_fixture(tmp_path, basic_rows(), layout="flat")           # tmp_path/MD1, MD2, MD3
    (tmp_path / "out").mkdir()
    args = ["--lambdaref-path", ".", "--paths-md", "MD1", "MD2", "MD3",
            "--dir-plot", "out", "--run-type", "Publication", "--plot-rows", 3, "--threads", 2]
    res = run_cli(args, cwd=tmp_path)
    res.check()
    hist = [n for n in res.figures if n.endswith("_histograms.png")]
    assert len(hist) == 3, hist


# F35, fixed: kept as a regression test.
def test_sibling_replicas_get_distinct_outputs(tmp_path):
    """
    pH7/MD1, pH7/MD2 and pH7/MD3: three histogram figures, time-series figures
    and time-series CSVs, not one of each overwritten three times.
    """
    fx = make_fixture(tmp_path / "pH7", basic_rows(), layout="flat")
    res = run(tmp_path, fx)
    res.check()
    out = tmp_path / "out"
    hist = {n for n in res.figures if n.endswith("_histograms.png")}
    assert len(hist) == 3, f"histogram figures: {sorted(hist)}"
    for pattern in ("*_histograms.png", "*_running_avg.png", "csv/*_protonation_running_avg.csv"):
        files = sorted(p.name for p in out.glob(pattern))
        assert len(files) == 3, f"{pattern}: {files}"


# F36, fixed: kept as a regression test.
def test_npz_files_go_to_the_output_folder(tmp_path):
    """--npz-output must write every NPZ under --dir-plot, never in the CWD or the input folders."""
    fx = make_fixture(tmp_path / "data", basic_rows())
    res = run(tmp_path, fx, extra=["--npz-output"])
    res.check()
    out = (tmp_path / "out").resolve()
    npz = [p.resolve() for p in tmp_path.rglob("*.npz")]
    assert npz, "no NPZ file written"
    stray = [p for p in npz if out not in p.parents]
    assert not stray, f"NPZ files outside --dir-plot: {[str(p.relative_to(tmp_path.resolve())) for p in stray]}"


# F38, fixed: kept as a regression test.
def test_missing_output_folder_is_created(tmp_path):
    fx = make_fixture(tmp_path / "data", basic_rows())
    args = cli_args(fx, out="new/plots", run_type="Debug")
    res = run_cli(args, cwd=tmp_path)
    res.check()
    assert any((tmp_path / "new/plots").rglob("*.png")), "no figure in the created folder"


# --------------------------------------------------------------------- labels ---

# C03, fixed: kept as a regression test.
@pytest.mark.parametrize("resname, one, three", [("CYST", "C", "Cys"), ("TYRT", "Y", "Tyr")])
def test_cys_and_tyr_labels(resname, one, three):
    assert style._display_resname(resname, single_letter=False) == three
    assert style._display_resname(resname, single_letter=True) == one


def build_many_lys(base):
    rows = [("LYST", 100 + i, "A", 1) for i in range(80)]
    fx = make_fixture(base / "data", rows, seed=41)
    return fx, cli_args(fx)


@pytest.mark.slow
# C04, fixed: kept as a regression test.
def test_bar_chart_rows_keep_their_height(make_run):
    """
    80 lysines need 4 bar-chart rows. Each row must keep its height (about
    2.2 inch), whether the page grows or the rows continue on the next page;
    they used to be squeezed into one 170 mm page. All 80 bars are drawn.
    """
    fx, res = make_run("many_lys", build_many_lys, render=False)
    res.check()
    pages = [f for n, f in res.figures.items() if re.search(r"prot\w*frac", n)]
    assert pages, sorted(res.figures)
    bars = 0
    for fig in pages:
        bar_axes = [ax for ax in drawn_panels(fig) if ax.patches]
        rows = {round(ax.get_position().y0, 3) for ax in bar_axes}
        inch_per_row = fig.get_figheight() / len(rows)
        assert inch_per_row >= 2.0, f"{len(rows)} rows on a {fig.get_figheight():.2f} in page"
        bars += sum(len(ax.patches) for ax in bar_axes)
    assert bars == len(fx.rows), f"{bars} bars drawn for {len(fx.rows)} residues"


# ------------------------------------------------- single replica (exception) ---

SE_UNDEFINED = re.compile(
    r"(?i)\bn\w*\s*=\s*1\b|\b(single|one|1)\s+replica\b|\b(fewer|less) than (2|two) replicas"
    r"|\b(SE|standard errors?)\b[^\n]*\b(undefined|cannot|not (be )?(computed|defined))")


# F37, fixed: kept as a regression test.
def test_single_replica_publication_warns(tmp_path):
    """
    The only test with fewer than three replicas, by design: with one replica
    the standard error is undefined, and the run must say so (it silently
    produced NaN error bars, plus cryptic numpy warnings). Any wording that
    names the single replica / n = 1 or the undefined SE is accepted, printed,
    warned or logged. Asp10 never changes state: the note on it does not
    speak of a standard error of 0, which one replica does not have.
    """
    fx = make_fixture(tmp_path / "data", basic_rows(), replicas=["MD1"],
                      frac=lambda s, chain, r: 1.0 if s == 0 else 0.3 + 0.1 * s)
    res = run(tmp_path, fx)
    res.check()
    assert SE_UNDEFINED.search(res.output), "no warning that the SE is undefined with one replica"
    assert "over the 1 replica," in res.output and "1 replicas" not in res.output
    assert "never changed state in any replica: ASPT 10." in res.output
    assert "standard error of 0" not in res.output
    conv = res.figures["MD1_convergence.png"]
    assert not any((l.get_gid() or "").startswith("replica") for ax in conv.axes for l in ax.lines)
    assert any("the running fraction of the replica" in t.get_text() for t in conv.texts)

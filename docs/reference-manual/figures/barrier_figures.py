"""
The figures of docs/reference-manual/barrier-estimation.md, computed with
constant_ph_utils itself (potentials and barrier.ReferenceSite).

Regenerate them from the repository root:

    python docs/reference-manual/figures/barrier_figures.py

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.tri import Triangulation  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
from constant_ph_utils.barrier import ReferenceSite  # noqa: E402
from constant_ph_utils.potentials import (MOLAR_GAS_CONSTANT, double_well,  # noqa: E402
                                          double_well_parameters, ph_term)

# Palette: the first three categorical slots of a colour-blind-safe set, a
# blue ramp for ordered values, greys for structure; text never in a series colour.
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RAMP = ["#84b9f3", "#257de0", "#0f4a96"]           # light to dark: 5, 7.5, 10 kJ/mol
TEXT, SECONDARY, GRID, REGION = "#191919", "#666666", "#e6e6e6", "#f2f2f2"
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])

T = 300.0
KT = MOLAR_GAS_CONSTANT * T
GLU, HIS = 4.25, (6.0, 6.53, 6.92)
LAM = np.linspace(-0.15, 1.15, 1301)

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "font.size": 9.5, "axes.titlesize": 10,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.edgecolor": SECONDARY,
    "axes.labelcolor": TEXT, "xtick.color": SECONDARY, "ytick.color": SECONDARY,
    "text.color": TEXT, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.8,
    "legend.frameon": False, "figure.facecolor": "white", "savefig.facecolor": "white",
})


def regions(ax, low=0.2, high=0.8, label=True, y=None):
    """Shade the unassigned region between the cutoffs, and name the three."""
    ax.axvspan(low, high, color=REGION, zorder=0, lw=0)
    for x in (low, high):
        ax.axvline(x, color=SECONDARY, lw=0.8, ls=":", zorder=1)
    if label:
        top = ax.get_ylim()[1] if y is None else y
        for x, name in ((low / 2 - 0.05, "protonated"), (0.5, "unassigned"), ((1 + high) / 2 + 0.05, "deprotonated")):
            ax.text(x, top, name, ha="center", va="top", color=SECONDARY, fontsize=8.5)


def save(fig, name):
    fig.savefig(HERE / name, bbox_inches="tight")
    plt.close(fig)
    print("wrote", HERE / name)


# ---------------------------------------------------------------- figure 1 ---
def potentials_figure():
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.4))
    for barrier, colour in zip((5.0, 7.5, 10.0), RAMP):
        v = double_well(LAM, barrier)
        left.plot(LAM, v, color=colour)
        left.text(0.5, v[np.argmin(abs(LAM - 0.5))] - 0.15, f"{barrier:g} kJ/mol",
                  ha="center", va="top", color=TEXT, fontsize=8.5)
    left.set(ylim=(-8, 9), xlim=(-0.15, 1.15), xlabel="λ", ylabel="energy (kJ/mol)",
             title="a  The double well, at three barriers")
    regions(left, y=8.8)

    dw = double_well(LAM, 7.5)
    ph = ph_term(LAM, 7.5, GLU, 6.0, T)
    right.plot(LAM, dw, color=SECONDARY, lw=1.2, ls="--")
    right.plot(LAM, ph, color=ORANGE)
    right.plot(LAM, dw + ph, color=BLUE)
    step = 1 - 2 * float(double_well_parameters(7.5).a)
    right.annotate(f"step at 1 − 2a = {step:.3f}", xy=(step, -5.0), xytext=(0.3, -10.5),
                   color=TEXT, fontsize=8.5, arrowprops=dict(arrowstyle="->", color=SECONDARY, lw=0.8))
    right.text(0.3, -1.4, "pH term", color=TEXT, fontsize=8.5)
    right.text(0.5, 4.3, "double well + pH term", ha="center", color=TEXT, fontsize=8.5)
    right.annotate("double well alone", xy=(0.975, -3.0), xytext=(0.5, -5.2), ha="center",
                   color=SECONDARY, fontsize=8.5, arrowprops=dict(arrowstyle="->", color=SECONDARY, lw=0.8))
    right.set(ylim=(-16, 9), xlim=(-0.15, 1.15), xlabel="λ", ylabel="energy (kJ/mol)",
              title="b  A Glu (pKa 4.25) at pH 6, 7.5 kJ/mol")
    regions(right, y=8.8)
    fig.tight_layout()
    save(fig, "barrier-potentials.png")


# ---------------------------------------------------------------- figure 2 ---
def reference_site_figure():
    site = ReferenceSite([GLU], 6.0, T)
    tilt = site.fit_tilts([0.5, 0.5])[0]
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.4))
    e = double_well(LAM, 7.5) + ph_term(LAM, 7.5, GLU, 6.0, T)
    left.plot(LAM, e, color=SECONDARY, lw=1.2, ls="--")
    left.plot(LAM, tilt * LAM, color=ORANGE)
    left.plot(LAM, e + tilt * LAM, color=BLUE)
    left.text(0.02, -16.5, "no tilt: 97 % deprotonated", color=SECONDARY, fontsize=8.5)
    left.text(0.7, 4.5, f"tilt: {tilt:.2f} λ", va="top", color=TEXT, fontsize=8.5)
    left.text(0.33, 9.6, "with the tilt: 50/50", color=TEXT, fontsize=8.5)
    left.set(ylim=(-18, 14), xlim=(-0.15, 1.15), xlabel="λ", ylabel="energy (kJ/mol)",
             title="a  A straight-line tilt sets the populations")
    regions(left, y=13.7)

    for ph, colour, at, y in ((4.5, ORANGE, 0.5, 0.45), (6.0, BLUE, 0.5, 0.011)):
        s = ReferenceSite([GLU], ph, T)
        t = s.fit_tilts([0.5, 0.5])[0]
        energy = double_well(LAM, 7.5) + ph_term(LAM, 7.5, GLU, ph, T) + t * LAM
        density = np.exp(-(energy - energy.min()) / KT)
        density /= density.sum() * (LAM[1] - LAM[0])
        share = s.unassigned_share([0.5, 0.5])
        right.semilogy(LAM, density, color=colour)
        right.text(at, y, f"pH {ph:g}: {100 * share:.1f} % unassigned", ha="center", va="center",
                   color=TEXT, fontsize=8.5)
    right.set(ylim=(1e-3, 30), xlim=(-0.15, 1.15), xlabel="λ", ylabel="probability density",
              title="b  Glu at 50 %: how often it is in between")
    regions(right, y=25)
    fig.tight_layout()
    save(fig, "barrier-reference-site.png")


# ---------------------------------------------------------------- figure 3 ---
def reference_share_figure():
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.4))
    distance = np.linspace(0, 3, 25)
    for barrier, colour in zip((5.0, 7.5, 10.0), RAMP):
        shares = [100 * ReferenceSite([GLU], GLU + d, T, barrier).unassigned_share([0.5, 0.5]) for d in distance]
        left.plot(distance, shares, color=colour)
        left.text(0.3, shares[2] + 1.0, f"{barrier:g} kJ/mol", va="bottom", color=TEXT, fontsize=8.5)
    left.set(xlim=(0, 3), ylim=(0, 40), xlabel="pH − pKa", ylabel="unassigned (%)",
             title="a  A site at 50 %: the farther the pH, the less")

    protonated = np.linspace(0.02, 0.98, 33)
    for ph, colour in ((4.5, ORANGE), (6.0, BLUE)):
        site = ReferenceSite([GLU], ph, T)
        shares = [100 * site.unassigned_share([p, 1 - p]) for p in protonated]
        right.plot(100 * protonated, shares, color=colour)
        i = int(np.argmax(shares))
        right.text(100 * protonated[i], shares[i] + 0.8, f"pH {ph:g}", ha="center", color=TEXT, fontsize=8.5)
    right.set(xlim=(0, 100), ylim=(0, 16), xlabel="protonated (%)", ylabel="unassigned (%)",
              title="b  A Glu at 7.5 kJ/mol, by its populations")
    fig.tight_layout()
    save(fig, "barrier-reference-share.png")


# ---------------------------------------------------------------- figure 4 ---
def histidine_figure():
    h = 0.004
    x = np.arange(-0.25, 1.25 + h / 2, h)
    l1, l2 = np.meshgrid(x, x, indexing="ij")
    l3 = 1 - l1 - l2
    inside = (l3 > -0.25) & (l3 < 1.25)
    e = np.full(l1.shape, np.inf)
    e[inside] = sum(double_well(lam[inside], 7.5) + ph_term(lam[inside], 7.5, pka, 6.0, T)
                    for lam, pka in zip((l1, l2, l3), HIS))
    density = np.exp(-(e - e[inside].min()) / KT)
    # barycentric map: state 1 at the top, state 2 bottom left, state 3 bottom right
    top, left_corner, right_corner = np.array([0.5, np.sqrt(3) / 2]), np.array([0.0, 0.0]), np.array([1.0, 0.0])
    px = l1 * top[0] + l2 * left_corner[0] + l3 * right_corner[0]
    py = l1 * top[1] + l2 * left_corner[1] + l3 * right_corner[1]
    keep = inside & (density > 1e-7)

    fig, (ax, path_ax) = plt.subplots(1, 2, figsize=(9, 3.9), gridspec_kw={"width_ratios": [1.05, 1]})
    tri = Triangulation(px[keep], py[keep])
    shown = ax.tripcolor(tri, np.log10(density[keep]), cmap=SEQUENTIAL, vmin=-6, vmax=0, shading="gouraud")
    corners = np.array([top, left_corner, right_corner, top])
    ax.plot(corners[:, 0], corners[:, 1], color=SECONDARY, lw=0.8)
    for k, corner in enumerate((top, left_corner, right_corner)):   # λ_k = 0.8: the edge of state k
        others = [c for j, c in enumerate((top, left_corner, right_corner)) if j != k]
        a, b = (0.8 * corner + 0.2 * o for o in others)
        ax.plot([a[0], b[0]], [a[1], b[1]], color=TEXT, lw=1.0, ls="--")
    ax.text(*(top + [0, 0.05]), "state 1 (doubly protonated)", ha="center", fontsize=8.5)
    ax.text(*(left_corner + [-0.02, -0.09]), "state 2", ha="center", fontsize=8.5)
    ax.text(*(right_corner + [0.02, -0.09]), "state 3", ha="center", fontsize=8.5)
    ax.text(0.5, -0.17, "dashed: λ = 0.8, the edge of each clean state", ha="center", color=SECONDARY, fontsize=8)
    ax.set(aspect="equal", xlim=(-0.2, 1.2), ylim=(-0.22, 1.02), title="a  A histidine at pH 6: where it is")
    ax.axis("off")
    ax.set_title("a  A histidine at pH 6: where it is", loc="left")
    bar = fig.colorbar(shown, ax=ax, shrink=0.75, pad=0.01)
    bar.set_label("log₁₀ probability (0: the most likely point)", color=TEXT)
    bar.outline.set_visible(False)

    s = np.linspace(-0.1, 1.1, 601)
    single = double_well(s, 7.5) - double_well(np.array([0.0]), 7.5)[0]
    edge = (double_well(1 - s, 7.5) + double_well(s, 7.5) + double_well(np.zeros_like(s), 7.5)
            - double_well(np.array([1.0]), 7.5)[0] - 2 * double_well(np.array([0.0]), 7.5)[0])
    path_ax.plot(s, single, color=ORANGE)
    path_ax.plot(s, edge, color=BLUE)
    path_ax.text(0.5, single[300] + 0.6, f"one λ: {single[300]:.1f} kJ/mol", ha="center", fontsize=8.5)
    path_ax.text(0.5, edge[300] + 0.6, f"histidine, state 1 → 2: {edge[300]:.1f} kJ/mol", ha="center", fontsize=8.5)
    path_ax.set(xlim=(-0.1, 1.1), ylim=(-2, 19), xlabel="progress of the change of state",
                ylabel="double-well energy (kJ/mol)", title="b  Two λ cross at once: twice the barrier")
    fig.tight_layout()
    save(fig, "barrier-histidine.png")


# ---------------------------------------------------------------- figure 5 ---
def numerics_figure():
    def protonated_share(spacing, half):
        site = ReferenceSite([GLU], 6.0, T, grid_spacing=spacing)
        f = site._factors(np.array([9.68]))[0]
        weights = site._below.copy()
        if not half:
            weights[weights == 0.5] = 0.0
            weights[0] = 0.5
        return (f @ weights) / (f @ site._weights)

    exact = protonated_share(0.00005, True)
    spacings = np.array([0.005, 0.0025, 0.002, 0.001, 0.0005, 0.00025])
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    for half, colour, name in ((False, ORANGE, "no half weight at the cutoff"), (True, BLUE, "trapezoid rule (the code)")):
        error = [abs(protonated_share(s, half) / exact - 1) for s in spacings]
        ax.loglog(spacings, error, color=colour, marker="o", ms=4)
        ax.text(spacings[0] * 1.08, error[0], name, va="center", fontsize=8.5)
    ax.axvline(0.0005, color=SECONDARY, lw=0.8, ls=":")
    ax.text(0.00053, 1e-6, "default", color=SECONDARY, fontsize=8)
    ax.set(xlim=(0.0002, 0.04), xlabel="grid spacing h", ylabel="relative error",
           title="Error of a share against the grid spacing")
    fig.tight_layout()
    save(fig, "barrier-grid-error.png")


if __name__ == "__main__":
    potentials_figure()
    reference_site_figure()
    reference_share_figure()
    histidine_figure()
    numerics_figure()

"""
The figures of docs/reference-manual/barrier-estimation-histidines.md: the
reference histidine of His559, replica MD1, of the bundled run
tests/reference_data/GTR1I_IF_cph6 (pH 6, 300 K, barrier 7.5 kJ/mol, the first
5 ns dropped), computed with constant_ph_utils itself. It also prints the
numbers that page quotes.

Regenerate them from the repository root:

    python docs/reference-manual/figures/barrier_histidine_figures.py

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "src"))
import constant_ph_utils as cph  # noqa: E402
from constant_ph_utils import mdp  # noqa: E402
from constant_ph_utils.barrier import ReferenceSite  # noqa: E402

SYSTEM = REPO / "tests" / "reference_data" / "GTR1I_IF_cph6"
# Palette: categorical slots of a colour-blind-safe set; text never in a series colour.
BLUE, DARK, ORANGE, GREY, TEXT = "#257de0", "#0f4a96", "#f37b3f", "#c9ced6", "#191919"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#8a929e", "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT})


def save(fig, name):
    fig.savefig(HERE / name, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def entry_by_sum(pairs, last, k):
    """Entry k of np.convolve(pairs, last), as the sum written out on the page."""
    m = np.arange(max(0, k - (last.size - 1)), k + 1)
    return float(pairs[m] @ last[k - m])


def main():
    table = cph.read_lambda_reference(str(SYSTEM / "lambdareference.dat"))
    sites = cph.build_sites(table)
    settings = mdp.read_lambda_dynamics_settings(str(SYSTEM / "MD.mdp"))
    atom_sets = mdp.site_atom_sets(settings, sites)
    site, atoms = next((s, a) for s, a in zip(sites, atom_sets) if s.resid == 559)
    files = dict(zip(table["coord"], table["coordinateFile"]))
    data = cph.XVGData(str(SYSTEM / "MD1" / "analysis"), lambda_coords=list(site.lambda_coords),
                       num_threads=1, filenames={c: files[c] for c in site.lambda_coords},
                       begin_ps=5000)
    curve = cph.reweight_site(site, data, atoms.barrier, [atoms.barrier], atoms.reference_pka,
                              settings.ph, settings.temperature)
    populations = curve.populations[0]
    ref = ReferenceSite(atoms.reference_pka, settings.ph, settings.temperature)
    tilts = ref.fit_tilts(populations)
    share = ref.unassigned_share(populations)
    print(f"His559 MD1: {curve.frames} frames, unassigned {curve.unassigned_share[0]:.4f}, "
          f"populations {np.round(populations, 4)}, tilts {np.round(tilts, 3)}, "
          f"reference unassigned share {share!r}")

    weighted = ref._factors(tilts) * ref._weights
    lam = np.asarray(ref.lambdas)
    h = lam[1] - lam[0]
    k = ref._index_of_one
    pairs = np.convolve(weighted[0], weighted[1])
    full = np.convolve(pairs, weighted[2])
    print(f"total: entry {k} of both passes {full[k]!r}, written-out sum "
          f"{entry_by_sum(pairs, weighted[2], k)!r}")
    for m in (600, 1200, 1800, 2600, 3200, 3800):
        print(f"  m {m}: P {pairs[m]:.4g}, c {weighted[2][k - m]:.4g}, "
              f"product {pairs[m] * weighted[2][k - m]:.4g}")

    # The three energies
    fig, ax = plt.subplots(figsize=(7.0, 3.6))
    for row, t_k, name, col in zip(ref.energies, tilts, ["E₁ (λ₁)", "E₂ (λ₂)", "E₃ (λ₃)"],
                                   [DARK, BLUE, ORANGE]):
        ax.plot(lam, row + t_k * lam, color=col, lw=1.8, label=f"{name}, tilt {t_k:+.2f}")
    ax.set(xlabel="λ", ylabel="energy (kJ/mol)", xlim=(-0.3, 1.3), ylim=(-7, 12))
    ax.set_title("His559, MD1: the energy of each λ in the reference histidine", color=TEXT,
                 fontsize=10.5, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper center", ncol=2)
    save(fig, "barrier-histidine-energies.png")

    # The three weights
    fig, ax = plt.subplots(figsize=(7.0, 3.3))
    for arr, name, col in zip(weighted, ["λ₁ (doubly protonated)", "λ₂ (first neutral tautomer)",
                                         "λ₃ (second neutral tautomer)"], [DARK, BLUE, ORANGE]):
        ax.plot(lam, arr / weighted.max(), color=col, lw=1.8, label=name)
    ax.set(xlabel="λ", ylabel="weight (largest = 1)", xlim=(-0.3, 1.3))
    ax.set_title("His559, MD1: the weight of each λ value", color=TEXT, fontsize=10.5,
                 loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    save(fig, "barrier-histidine-weights.png")

    # The triangle, with frames of MD1 on it
    n = lam.size
    step = 8
    ii, jj = np.meshgrid(np.arange(0, n, step), np.arange(0, n, step), indexing="ij")
    third = k - ii - jj
    ok = (third >= 0) & (third < n)
    w = np.full(ii.shape, np.nan)
    w[ok] = weighted[0][ii[ok]] * weighted[1][jj[ok]] * weighted[2][third[ok]]
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    with np.errstate(divide="ignore"):                  # weight 0 far outside the corners
        shade = np.log10(w / np.nanmax(w)).T
    mesh = ax.pcolormesh(lam[::step], lam[::step], shade, cmap="Blues", vmin=-4, vmax=0,
                         shading="nearest")
    frames = cph.site_lambdas(site, data)
    pick = np.random.default_rng(0).choice(len(frames), 600, replace=False)
    ax.plot(frames[pick, 0], frames[pick, 1], ".", color=ORANGE, ms=3, alpha=0.7,
            label="600 frames of His559 in MD1")
    for (x, y, name) in [(1, 0, "state 1\n(λ₁ = 1)"), (0, 1, "state 2\n(λ₂ = 1)"),
                         (0, 0, "state 3\n(λ₃ = 1)")]:
        ax.annotate(name, (x, y), xytext=(x + 0.12, y + 0.12), fontsize=8.5, color=TEXT)
    colorbar = fig.colorbar(mesh, ax=ax, shrink=0.8)
    colorbar.set_label("weight of the reference histidine\n(log₁₀, largest = 0)")
    ax.set(xlabel="λ₁", ylabel="λ₂", xlim=(-0.3, 1.3), ylim=(-0.3, 1.3), aspect="equal")
    ax.set_title("The triangle λ₁ + λ₂ + λ₃ = 1 (λ₃ = 1 − λ₁ − λ₂)", color=TEXT, fontsize=10.5,
                 loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    save(fig, "barrier-histidine-triangle.png")

    # Every entry of the second pass, and the one that is used
    total = 3 * lam[0] + h * np.arange(full.size)
    fig, ax = plt.subplots(figsize=(7.0, 3.3))
    ax.plot(total, full / full.max(), color=GREY, lw=1.8, label=f"{full.size} entries, all computed")
    ax.plot([total[k]], [full[k] / full.max()], "o", color=ORANGE, ms=9, mec="white",
            label="the only one used: λ₁ + λ₂ + λ₃ = 1")
    ax.set(xlabel="λ₁ + λ₂ + λ₃", ylabel="weight (largest = 1)")
    ax.set_title("The second pass: the weight of every possible sum", color=TEXT, fontsize=10.5,
                 loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    save(fig, "barrier-histidine-second-pass.png")


if __name__ == "__main__":
    main()

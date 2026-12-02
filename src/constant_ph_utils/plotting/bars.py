"""
Publication-ready bar charts of the protonation fractions.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import os
from collections import OrderedDict
from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

from ..export import fraction_tables, replica_labels
from ..inputs import XVGData
from ..residues import ResidueGroup
from ..stats import group_stats
from .style import CHAIN_COLORS, _chain_colors, _chain_label, _chains_of, _group_name, _stats_note

__all__ = ["plot_protonation_fraction"]


def plot_protonation_fraction(replicas: List[XVGData], groups: Sequence[ResidueGroup],
                              stats=None, labels: Optional[Sequence[str]] = None,
                              npz_dir: Optional[str] = None, single_letter=False,
                              max_bars_per_subplot=25, show_replicas=True, csv_output=None,
                              per_chain: bool = False):
    """
    Protonated fraction of each residue group: mean +- SE over replicas
    (fraction_stats: chains averaged within each replica, replicas weighted
    equally), with one dot per replica. Residues of the same type share an
    axis; the figures are publication-sized pages, and a residue type with
    more rows than a page holds continues on the next page.

    Args:
        replicas: one XVGData per replica, holding every site of the groups.
        groups: the residues to show (build_groups).
        stats: {group: GroupStats}; computed if omitted.
        labels: one label per replica for the CSV columns; default: the
            replicas' folders named as on the command line (replica_labels).
        npz_dir: if given, also save each residue's statistics there as
            [<chains>_]<resname>_<resid>_protonation_fraction.npz.
        csv_output: if given, also write protonation_fractions.csv (one row per
            residue) and protonation_fractions_long.csv (one row per residue,
            replica and chain) in this folder; see export.fraction_tables.
        per_chain: one bar per chain of each residue, side by side in the
            chains' colours (each chain's mean +- SE over replicas, dots: its
            replicas), instead of one bar for the average over the chains.

    Returns:
        The list of Figures.
    """
    if stats is None:
        stats = {g: group_stats(g, replicas) for g in groups}
    if labels is None:
        labels = replica_labels([x.analysis_dir for x in replicas])
    all_chains = _chains_of(groups)
    by_type = OrderedDict()             # residue type -> its groups, in table order
    for group in groups:
        by_type.setdefault(group.resname, []).append(group)

    if npz_dir:
        os.makedirs(npz_dir, exist_ok=True)

    colors = _chain_colors(groups)
    bar_color = CHAIN_COLORS[0]

    # Collect per-type data first so we can size the figure: for each residue,
    # its label and its bars (avg, se, replica values, colour)
    group_data = OrderedDict()  # {resname: [(label, [bar, ...]), ...]}
    for resname, members in by_type.items():
        entries = []
        for group in members:
            s = stats[group]
            if per_chain:
                bars_ = [(s.chain_mean[k], s.chain_se[k], s.values[:, k], colors[ch])
                         for k, ch in enumerate(group.chains)]
            else:
                bars_ = [(s.mean, s.se, s.replica_values, bar_color)]
            entries.append((_group_name(group, single_letter, all_chains), bars_))

            if npz_dir:
                stem = f"{group.resname}_{group.resid}"
                if set(group.chains) != all_chains and any(group.chains):
                    stem = f"{_chain_label(group)}_{stem}"
                np.savez(os.path.join(npz_dir, f"{stem}_protonation_fraction.npz"),
                         res_prot_avg=s.mean, res_prot_se=s.se, n=s.n,
                         replica_values=s.replica_values, values=s.values,
                         chains=np.array(group.chains))

        group_data[resname] = entries

    if csv_output:
        wide, long = fraction_tables(groups, stats, labels)
        os.makedirs(csv_output, exist_ok=True)
        wide.to_csv(os.path.join(csv_output, "protonation_fractions.csv"), index=False)
        long.to_csv(os.path.join(csv_output, "protonation_fractions_long.csv"), index=False)

    # --- Bar positions: one slot per residue; with per-chain bars, the chains
    # of a residue sit side by side and the residue takes one slot more ---
    bar_width = 0.5

    def positions(entries):
        """x of every bar, x of every residue's tick, and the slots used."""
        xs, ticks, cursor = [], [], 0.0
        for _, bars_ in entries:
            xs += [cursor + k * bar_width for k in range(len(bars_))]
            ticks.append(cursor + (len(bars_) - 1) * bar_width / 2)
            cursor += (len(bars_) - 1) * bar_width + 1.0
        return xs, ticks, cursor

    # --- Layout: bin-pack groups into rows so small groups share a line ---
    # Split large groups into chunks so no subplot has more than
    # max_bars_per_subplot slots (a residue is never split)
    groups_list = []

    for rn, entries in group_data.items():
        chunk = []
        for entry in entries:
            if chunk and positions(chunk + [entry])[2] > max_bars_per_subplot:
                groups_list.append((rn, chunk))
                chunk = []
            chunk.append(entry)
        groups_list.append((rn, chunk))

    max_slots = max(positions(g[1])[2] for g in groups_list)

    # each element: list of (resname, entries)
    layout_rows = []
    current_row = []
    current_slots = 0
    for g in groups_list:
        n_bars = positions(g[1])[2]
        if current_slots + n_bars > max_slots and current_row:
            layout_rows.append(current_row)
            current_row = [g]
            current_slots = n_bars
        else:
            current_row.append(g)
            current_slots += n_bars
    if current_row:
        layout_rows.append(current_row)

    # --- Figure dimensions (publication-ready) ---
    fig_width = 180 / 25.4       # mm → inches
    max_fig_height = 170 / 25.4      # mm → inches
    row_height = 2.2             # inches per row (including labels + padding)
    rows_per_figure = max(1, int(max_fig_height / row_height))

    # --- Group rows so that no residue type is split across figures ---
    # 1. Find the row-span of each residue type
    resname_spans = {}
    for i, row in enumerate(layout_rows):
        for g in row:
            rn = g[0]
            if rn not in resname_spans:
                resname_spans[rn] = [i, i]
            else:
                resname_spans[rn][1] = i

    # 2. Merge overlapping spans (e.g. ASP rows 0-1 + ARG rows 1-2 → block 0-2)
    spans = sorted(resname_spans.values())
    merged_blocks = [spans[0]]
    for start, end in spans[1:]:
        if start <= merged_blocks[-1][1]:
            merged_blocks[-1][1] = max(merged_blocks[-1][1], end)
        else:
            merged_blocks.append([start, end])

    # 3. Pack merged blocks into figures, never splitting a block that fits on
    #    a page; a block taller than a page continues on the following pages
    #    (squeezing it would shrink every row below its readable height)
    figure_pages = []
    current_page = []
    current_row_count = 0
    for start, end in merged_blocks:
        block_rows = layout_rows[start:end + 1]
        for i in range(0, len(block_rows), rows_per_figure):
            chunk = block_rows[i:i + rows_per_figure]
            if current_row_count + len(chunk) <= rows_per_figure:
                current_page.extend(chunk)
                current_row_count += len(chunk)
            else:
                if current_page:
                    figure_pages.append(current_page)
                current_page = list(chunk)
                current_row_count = len(chunk)
    if current_page:
        figure_pages.append(current_page)

    # --- Render each figure page ---
    figures = []
    dot_color = "#333333"
    dot_spread = 0.12
    y_top = 1.15
    label_pad = 5

    for fig_rows in figure_pages:
        n_fig_rows = len(fig_rows)

        fig_height = min(max_fig_height, n_fig_rows * row_height)
        fig = plt.figure(figsize=(fig_width, fig_height))
        outer_gs = GridSpec(n_fig_rows, 1, figure=fig, hspace=0.55,
                            top=1.0 - 0.02, bottom=0.08)
        # caption above the page (kept by bbox_inches='tight' when saving)
        what = ("each chain's mean ± SE over replicas (n ≤ {n}; replicas weighted equally)"
                if per_chain else
                "mean ± SE over replicas (n ≤ {n}; " + _stats_note(groups) + ")")
        fig.text(0.0, 1.0, "Bars: " + what.format(n=len(replicas)) + "." +
                 (" Dots: replicas." if show_replicas else ""),
                 ha="left", va="bottom", fontsize=7, color="0.3")
        if per_chain:
            from matplotlib.patches import Patch
            fig.legend(handles=[Patch(color=c, label=f"chain {ch}") for ch, c in colors.items()],
                       loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=len(colors),
                       fontsize=7, frameon=False)

        for row_idx, row_groups in enumerate(fig_rows):
            # Width ratios proportional to bar count → equal physical bar width
            width_ratios = [positions(g[1])[2] + 1 for g in row_groups]
            # Make the gap between subplots match the gap between bars within a subplot
            avg_data_range = np.mean(width_ratios)
            wspace = (1.0 - bar_width) / avg_data_range
            inner_gs = outer_gs[row_idx].subgridspec(
                1, len(row_groups), width_ratios=width_ratios, wspace=wspace)

            for col_idx, (resname, entries) in enumerate(row_groups):
                ax = fig.add_subplot(inner_gs[0, col_idx])
                x, ticks, n_slots = positions(entries)
                bar_list = [b for _, bars_ in entries for b in bars_]
                avgs = [b[0] for b in bar_list]
                ses = [b[1] for b in bar_list]
                reps = [b[2] for b in bar_list]
                bar_colors = [b[3] for b in bar_list]
                n = len(avgs)
                bars = ax.bar(x, avgs, yerr=ses, capsize=3 if not per_chain else 2,
                              width=bar_width, color=bar_colors, edgecolor=bar_colors,
                              error_kw=dict(lw=0.8, capthick=0.8))

                # Per-replica averages as a dot plot on top of each bar
                dot_top = np.full(n, -np.inf)
                if show_replicas:
                    dot_x, dot_y = [], []
                    for i_bar, (xi, rep_vals) in enumerate(zip(x, reps)):
                        rep_vals = np.asarray(rep_vals, dtype=float)
                        rep_vals = rep_vals[np.isfinite(rep_vals)]   # undefined replicas: no dot
                        if rep_vals.size == 0:
                            continue
                        spread = dot_spread * (0.6 if per_chain else 1.0)
                        offsets = (np.linspace(-spread, spread, rep_vals.size)
                                   if rep_vals.size > 1 else np.zeros(1))
                        dot_x.extend(xi + offsets)
                        dot_y.extend(rep_vals)
                        dot_top[i_bar] = rep_vals.max()
                    ax.scatter(dot_x, dot_y, s=6, facecolors='white',
                               edgecolors=dot_color, linewidths=0.5, zorder=5)

                # Keep bar_label where nothing is in the way; re-anchor to the
                # top dot only on the bars where the label would overlap it
                cap = np.asarray(avgs, dtype=float) + \
                    np.nan_to_num(np.asarray(ses, dtype=float))
                ax_pts = ax.get_window_extent().height * 72.0 / fig.dpi
                pts_per_unit = ax_pts / y_top
                r_pts = np.sqrt(6.0 / np.pi)
                clash = (dot_top - cap) * pts_per_unit + r_pts > label_pad

                # side-by-side bars are narrow: their values are written upright
                text_kw = dict(fontsize=5, rotation=90) if per_chain else dict(fontsize=6)
                ax.bar_label(bars,
                             labels=["" if c or not np.isfinite(a) else f"{a:.2f}"
                                     for a, c in zip(avgs, clash)],
                             padding=label_pad, **text_kw)
                for xi, a, t, c in zip(x, avgs, dot_top, clash):
                    if c:
                        ax.annotate(f"{a:.2f}", (xi, t),
                                    textcoords="offset points",
                                    xytext=(0, label_pad),
                                    ha="center", va="bottom", **text_kw)

                ax.set_xticks(ticks)
                ax.set_xticklabels([name for name, _ in entries], fontsize=8,
                                   rotation=45, ha='right')
                ax.set_xlim(-1.0, n_slots)
                ax.set_ylim(0.0, y_top)
                ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                ax.tick_params(axis='both', which='both', labelsize=8)

                # Only leftmost axis in each row gets the y-label
                if col_idx == 0:
                    ax.set_ylabel("Protonation Fraction", fontsize=9)
                else:
                    ax.set_yticklabels([])

        figures.append(fig)

    return figures

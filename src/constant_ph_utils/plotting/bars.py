"""
Publication-ready bar charts of the protonation fractions.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import textwrap
from collections import OrderedDict
from typing import List, Sequence

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

from .._deprecation import renamed_parameters
from ..inputs import XVGData
from ..residues import Residue
from ..stats import residue_stats
from .style import CHAIN_COLORS, _chain_colors, _chains_of, _residue_name, _stats_note

__all__ = ["ERROR_BARS", "plot_protonation_fraction"]

#: What the error bars of the bar charts can show (plot_protonation_fraction).
ERROR_BARS = ("ci95", "se")

CAPTION_CHARS = 120     # characters per caption line: 7-pt text across the 180-mm page
CAPTION_CHARS_LEGEND = 90   # ... when the chains' legend shares the top of the page


def _check_error_bars(error_bars: str) -> None:
    if error_bars not in ERROR_BARS:
        raise ValueError(f"error_bars must be one of {', '.join(map(repr, ERROR_BARS))}, "
                         f"not {error_bars!r}.")


def _bar_errors(avg, se, interval, error_bars):
    """(below, above): the error bar's extent under and over the bar's top; NaN if none."""
    if error_bars == "se":
        return se, se
    low, high = interval
    return avg - low, high - avg


def _not_estimable(n_replicas, interval, error_bars) -> bool:
    """A 95 % bar left out although the replicas allow one: the site never changed state."""
    return error_bars == "ci95" and n_replicas >= 2 and not np.isfinite(interval[0])


def _value_labels(ax, x, heights, above, labels, padding, text_kw):
    """
    Each bar's value above the end of its error bar, or above the bar without
    one: the placement of Axes.bar_label for upward bars, written out because
    matplotlib before 3.7 fails there on a bar whose error is NaN.
    """
    for xi, h, up, label in zip(x, heights, above, labels):
        top = h + up if np.isfinite(up) else h
        ax.annotate(label if np.isfinite(h) else "", (xi, top), xytext=(0, padding),
                    textcoords="offset points", ha="center", va="bottom", **text_kw)


@renamed_parameters(groups="residues")
def plot_protonation_fraction(replicas: List[XVGData], residues: Sequence[Residue],
                              stats=None, single_letter=False, max_bars_per_subplot=25,
                              show_replicas=True, per_chain: bool = False,
                              error_bars: str = "ci95"):
    """
    Protonated fraction of each residue: the average over replicas
    (fraction_stats: chains averaged within each replica, replicas weighted
    equally) with its 95 % interval, and one dot per replica. Residues of the
    same type share an axis; the figures are publication-sized pages, and a
    residue type with more rows than a page holds continues on the next page.

    The error bars show, with error_bars 'ci95' (the default), the 95 %
    interval of the tables: Student's t over the replicas, clipped to [0, 1]
    (ResidueStats.ci95_bounded); none where it is undefined (one replica) or not
    estimable (the residue never changed state). With 'se', ± 1 standard
    error, the bars of 0.3: with three replicas a 58 % interval. With a single
    replica there is no error bar in either case, and the caption says so.

    Args:
        replicas: one XVGData per replica, holding every site of the residues.
        residues: the residues to show (build_residues).
        stats: {residue: ResidueStats}; computed if omitted.
        single_letter: one-letter residue codes in the labels.
        max_bars_per_subplot: bar slots per axis (a residue is never split).
        show_replicas: draw one dot per replica on each bar.
        per_chain: one bar per chain of each residue, side by side in the
            chains' colours (each chain's average over replicas and its
            interval, ResidueStats.chain_ci95_bounded, or ± SE; dots: its
            replicas), instead of one bar for the average over the chains.
        error_bars: 'ci95' or 'se', as above (ERROR_BARS).

    Returns:
        The list of Figures. The numbers are export.fraction_tables, and
        export.save_fraction_npz saves them per residue.
    """
    _check_error_bars(error_bars)
    if stats is None:
        stats = {g: residue_stats(g, replicas) for g in residues}
    all_chains = _chains_of(residues)
    by_type = OrderedDict()             # residue type -> its residues, in table order
    for residue in residues:
        by_type.setdefault(residue.resname, []).append(residue)

    colors = _chain_colors(residues)
    bar_color = CHAIN_COLORS[0]

    # Collect per-type data first so we can size the figure: for each residue,
    # its label and its bars (avg, (error below, error above), replica values,
    # colour, never changed state)
    group_data = OrderedDict()  # {resname: [(label, [bar, ...]), ...]}
    for resname, members in by_type.items():
        entries = []
        for residue in members:
            s = stats[residue]
            if per_chain:
                bars_ = [(s.chain_avg[k],
                          _bar_errors(s.chain_avg[k], s.chain_se[k], s.chain_ci95_bounded[k],
                                      error_bars),
                          s.values[:, k], colors[ch],
                          _not_estimable(s.chain_n_replicas[k], s.chain_ci95_bounded[k],
                                         error_bars))
                         for k, ch in enumerate(residue.chains)]
            else:
                bars_ = [(s.avg, _bar_errors(s.avg, s.se, s.ci95_bounded, error_bars),
                          s.replica_values, bar_color,
                          _not_estimable(s.n_replicas, s.ci95_bounded, error_bars))]
            entries.append((_residue_name(residue, single_letter, all_chains), bars_))

        group_data[resname] = entries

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

    # --- Layout: bin-pack residue types into rows so small types share a line ---
    # Split large types into chunks so no subplot has more than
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
        note = "replicas weighted equally" if per_chain else _stats_note(residues)
        single = len(replicas) < 2
        if single:                      # no standard error, so no interval of any kind
            what = (("each chain's protonated fraction" if per_chain else "protonated fraction")
                    + " in the one replica, without an interval: one replica gives no "
                    "standard error")
        elif error_bars == "se":
            what = ("each chain's average ± SE over replicas" if per_chain else
                    "average ± SE over replicas") + f" (n ≤ {len(replicas)}; {note})"
        else:
            what = (("each chain's average" if per_chain else "average") +
                    f" over replicas and its 95 % interval (Student's t, clipped to [0, 1]; "
                    f"n ≤ {len(replicas)}; {note})")
        page_bars = [b for row in fig_rows for _, entries in row for _, bars_ in entries
                     for b in bars_]
        stuck = (" No interval: " + ("the chain" if per_chain else "the residue") +
                 " never changed state." if any(b[4] for b in page_bars) else "")
        dots = (" Dot: the replica." if single else " Dots: replicas.") if show_replicas else ""
        if error_bars == "se" and not single:     # the caption of 0.3, on one line
            caption = "Bars: " + what + "." + dots
        else:                           # wrapped to the page, the notes on a line of their own
            width = CAPTION_CHARS_LEGEND if per_chain else CAPTION_CHARS
            caption = "\n".join(textwrap.fill(part, width) for part in
                                ("Bars: " + what + ".", (stuck + dots).strip()) if part)
        fig.text(0.0, 1.0, caption, ha="left", va="bottom", fontsize=7, color="0.3")
        if per_chain:
            from matplotlib.patches import Patch
            fig.legend(handles=[Patch(color=c, label=f"chain {ch}") for ch, c in colors.items()],
                       loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=len(colors),
                       fontsize=7, frameon=False)

        for row_idx, row_residues in enumerate(fig_rows):
            # Width ratios proportional to bar count → equal physical bar width
            width_ratios = [positions(g[1])[2] + 1 for g in row_residues]
            # Make the gap between subplots match the gap between bars within a subplot
            avg_data_range = np.mean(width_ratios)
            wspace = (1.0 - bar_width) / avg_data_range
            inner_gs = outer_gs[row_idx].subgridspec(
                1, len(row_residues), width_ratios=width_ratios, wspace=wspace)

            for col_idx, (resname, entries) in enumerate(row_residues):
                ax = fig.add_subplot(inner_gs[0, col_idx])
                x, ticks, n_slots = positions(entries)
                bar_list = [b for _, bars_ in entries for b in bars_]
                avgs = [b[0] for b in bar_list]
                errors = np.array([b[1] for b in bar_list], dtype=float).T   # (2, bars)
                reps = [b[2] for b in bar_list]
                bar_colors = [b[3] for b in bar_list]
                n = len(avgs)
                # An undefined or not estimable error has no error bar; with
                # none defined (e.g. a single replica) the bars get none at all,
                # as matplotlib before 3.7 fails on error bars that are all NaN
                yerr = errors if np.isfinite(errors).any() else None
                ax.bar(x, avgs, yerr=yerr, capsize=3 if not per_chain else 2,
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
                cap = np.asarray(avgs, dtype=float) + np.nan_to_num(errors[1])
                ax_pts = ax.get_window_extent().height * 72.0 / fig.dpi
                pts_per_unit = ax_pts / y_top
                r_pts = np.sqrt(6.0 / np.pi)
                clash = (dot_top - cap) * pts_per_unit + r_pts > label_pad

                # side-by-side bars are narrow: their values are written upright
                text_kw = dict(fontsize=5, rotation=90) if per_chain else dict(fontsize=6)
                _value_labels(ax, x, avgs, errors[1],
                              ["" if c or not np.isfinite(a) else f"{a:.2f}"
                               for a, c in zip(avgs, clash)],
                              label_pad, text_kw)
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
                    ax.set_ylabel("Protonated fraction", fontsize=9)
                else:
                    ax.set_yticklabels([])

        figures.append(fig)

    return figures

"""
Convergence over replicas: the convergence grid, its table and the
single-residue convergence plot.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from typing import List, Sequence

import matplotlib.pyplot as plt
import numpy as np

from ..inputs import XVGData
from ..residues import ResidueGroup
from ..stats import convergence_curves, group_stats, sampled_frames
from .style import (SUBTITLE_TOP, PlotOptions, _chain_colors, _chain_legend, _chains_of,
                    _finish, _grid, _group_name, _panel_title, _stats_note, _time_axis)

__all__ = ["plot_protonation_convergence", "single_residue_convergence"]


def _draw_convergence(ax, group, curves, stats, max_points, colors=None, label="running average"):
    """
    Average +- SE band against elapsed time (ns) and the average over the full runs as
    a dashed line: one curve for the group, or one per chain in its colour.
    """
    for chain, time, mean, se, n in curves:
        idx = sampled_frames(len(mean), max_points)
        t_ns = time[idx] / 1000.0
        if chain is None:
            ax.plot(t_ns, mean[idx], label=label)
            ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], alpha=0.5, label="± SE")
            full, line_color = stats.avg, "0.3"
            full_label = "average over full runs"
        else:
            color = colors[chain]
            ax.plot(t_ns, mean[idx], color=color, label=f"chain {chain}")
            ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], color=color, alpha=0.3)
            full, line_color = stats.chain_avg[group.chains.index(chain)], color
            full_label = None
        if np.isfinite(full):
            ax.axhline(full, color=line_color, linestyle="--", linewidth=0.8, label=full_label)
    _time_axis(ax)


def plot_protonation_convergence(replicas: List[XVGData], groups: Sequence[ResidueGroup],
                                 opts: PlotOptions = PlotOptions(), stats=None,
                                 per_chain: bool = False, curves=None):
    """
    Running protonated fraction of each residue over replicas: one panel per
    residue group, with the average +- SE over replicas (group_convergence)
    against the time elapsed since the start of each replica, up to the end of
    the shortest one, and the average over the full runs as a dashed line.

    Args:
        replicas: one XVGData per replica, holding every site of the groups.
        groups: the residues to show (build_groups).
        opts: grid layout and titles.
        stats: {group: GroupStats} for the dashed line; computed if omitted.
        per_chain: one curve per chain of each residue, in the chain's colour,
            instead of the average over the chains.
        curves: {group: stats.convergence_curves(group, replicas, per_chain)};
            computed if omitted. Pass them to export.convergence_table too, to
            export the plotted points without computing them twice.

    Returns:
        The Figure.
    """
    if stats is None:
        stats = {g: group_stats(g, replicas) for g in groups}
    dirs = ", ".join(dict.fromkeys(x.analysis_dir for x in replicas))
    subtitle = ("Shaded: average ± SE over replicas for each chain (replicas weighted equally). "
                "Dashed: each chain's average over the full runs." if per_chain else
                f"Shaded: average ± SE over replicas ({_stats_note(groups)}). "
                "Dashed: average over the full runs.")
    fig, axes = _grid(len(groups), opts,
                      dirs if opts.quality == "Debug" else "Protonation convergence",
                      subtitle=subtitle)
    all_chains = _chains_of(groups)
    colors = _chain_colors(groups)
    if curves is None:
        curves = {g: convergence_curves(g, replicas, per_chain, opts.max_points) for g in groups}
    for ax, group in zip(axes, groups):
        ax.set_title(_group_name(group, opts.single_letter, all_chains)
                     if opts.quality == "Publication"
                     else _panel_title(group.sites[0], opts, False))
        _draw_convergence(ax, group, curves[group], stats[group], opts.max_points, colors)
        ax.set_ylim(-0.1, 1.1)
    if per_chain:
        _chain_legend(fig, colors, fig.get_figheight())
    return _finish(fig, axes, opts.cols, "Time (ns)", top=SUBTITLE_TOP)


def single_residue_convergence(group: ResidueGroup, replicas: List[XVGData],
                               single_letter=True, all_chains=None, stats=None,
                               max_points=2000, per_chain: bool = False):
    """
    Convergence of one residue, as one panel of plot_protonation_convergence:
    the average +- SE over replicas of its running protonated fraction against
    the time elapsed since the start of each replica, up to the end of the
    shortest one, and the average over the full runs as a dashed line.
    Single-site residues and histidines alike.

    Args:
        group: the residue (a ResidueGroup).
        replicas: one XVGData per replica, holding the group's sites.
        single_letter: one-letter residue code in the title and legend.
        all_chains: the chains of the whole analysis; the label names the
            residue's chains when they differ.
        stats: the group's GroupStats for the dashed line; computed if omitted.
        max_points: about this many points are drawn (always including the last frame).
        per_chain: one curve per chain, in the chain's colour.

    Returns:
        The Figure.
    """
    name = _group_name(group, single_letter, all_chains)
    if stats is None:
        stats = group_stats(group, replicas)
    fig, ax = plt.subplots()
    _draw_convergence(ax, group, convergence_curves(group, replicas, per_chain, max_points), stats,
                      max_points, _chain_colors([group]), label=name)
    if per_chain:
        ax.plot([], [], color="0.3", linestyle="--", linewidth=0.8,
                label="average over full runs")       # legend entry for the dashed lines
    ax.set_ylim(0, 1.1)
    ax.set_ylabel("Protonated fraction")
    ax.set_xlabel("Time (ns)")
    ax.legend()
    ax.set_title(f"Convergence {name} (n = {stats.n_replicas} replicas)")
    return fig

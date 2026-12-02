"""
Convergence over replicas: the convergence grid, its table and the
single-residue convergence plot.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..inputs import XVGData
from ..residues import ResidueGroup
from ..stats import group_convergence, group_stats
from .style import (SUBTITLE_TOP, PlotOptions, _chain_colors, _chain_label, _chain_legend,
                    _chains_of, _finish, _grid, _group_name, _panel_title, _sample,
                    _stats_note, _time_axis, _write_csv)

__all__ = ["convergence_table", "plot_protonation_convergence", "single_residue_convergence"]


def _convergence_curves(group: ResidueGroup, replicas, per_chain: bool = False):
    """
    The group's running fraction over replicas, [(None, time, mean, se, n)], or
    each chain's on its own, [(chain, time, mean, se, n), ...] (group_convergence).
    """
    if not per_chain:
        return [(None, *group_convergence(group, replicas))]
    return [(site.chain, *group_convergence(ResidueGroup(group.resname, group.resid, (site,)),
                                            replicas))
            for site in group.sites]


def _curves_frames(group: ResidueGroup, curves, max_points: int) -> List[pd.DataFrame]:
    """The plotted points of a group's convergence curves, as CSV blocks."""
    frames = []
    for chain, time, mean, se, n in curves:
        idx = _sample(len(mean), max_points)
        block = {"chain": _chain_label(group)}
        if chain is not None:
            block["sample_chain"] = chain
        block.update(resname=group.resname, resid=group.resid, frame=idx, time_ps=time[idx],
                     prot_mean=mean[idx], prot_se=se[idx], n=n[idx])
        frames.append(pd.DataFrame(block))
    return frames


def convergence_table(replicas: List[XVGData], groups: Sequence[ResidueGroup],
                      per_chain: bool = False, max_points: int = 2000) -> pd.DataFrame:
    """
    The points of the convergence curves (as plotted) as one table: columns
    chain, [sample_chain,] resname, resid, frame, time_ps, prot_mean, prot_se, n.
    ``per_chain`` gives one curve per chain of each group (sample_chain).
    """
    frames = [f for g in groups
              for f in _curves_frames(g, _convergence_curves(g, replicas, per_chain), max_points)]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _draw_convergence(ax, group, curves, stats, max_points, colors=None, label="running mean"):
    """
    Mean +- SE band against elapsed time (ns) and the mean over the full runs as
    a dashed line: one curve for the group, or one per chain in its colour.
    """
    for chain, time, mean, se, n in curves:
        idx = _sample(len(mean), max_points)
        t_ns = time[idx] / 1000.0
        if chain is None:
            ax.plot(t_ns, mean[idx], label=label)
            ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], alpha=0.5, label="± SE")
            full, line_color = stats.mean, "0.3"
            full_label = "mean over full runs"
        else:
            color = colors[chain]
            ax.plot(t_ns, mean[idx], color=color, label=f"chain {chain}")
            ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], color=color, alpha=0.3)
            full, line_color = stats.chain_mean[group.chains.index(chain)], color
            full_label = None
        if np.isfinite(full):
            ax.axhline(full, color=line_color, linestyle="--", linewidth=0.8, label=full_label)
    _time_axis(ax)


def plot_protonation_convergence(replicas: List[XVGData], groups: Sequence[ResidueGroup],
                                 opts: PlotOptions = PlotOptions(), stats=None,
                                 csv_path: Optional[str] = None, per_chain: bool = False):
    """
    Running protonated fraction of each residue over replicas: one panel per
    residue group, with the mean +- SE over replicas (group_convergence)
    against the time elapsed since the start of each replica, up to the end of
    the shortest one, and the mean over the full runs as a dashed line.

    Args:
        replicas: one XVGData per replica, holding every site of the groups.
        groups: the residues to show (build_groups).
        opts: grid layout and titles.
        stats: {group: GroupStats} for the dashed line; computed if omitted.
        csv_path: if given, also write the plotted points there, with columns
            chain, resname, resid, frame (0-based index in the shortest
            replica), time_ps (elapsed), prot_mean, prot_se, n (replicas);
            per chain, also sample_chain (convergence_table).
        per_chain: one curve per chain of each residue, in the chain's colour,
            instead of the average over the chains.

    Returns:
        The Figure.
    """
    if stats is None:
        stats = {g: group_stats(g, replicas) for g in groups}
    dirs = ", ".join(dict.fromkeys(x.analysis_dir for x in replicas))
    subtitle = (f"Shaded: mean ± SE over replicas for each chain (replicas weighted equally). "
                f"Dashed: each chain's mean over the full runs." if per_chain else
                f"Shaded: mean ± SE over replicas ({_stats_note(groups)}). "
                f"Dashed: mean over the full runs.")
    fig, axes = _grid(len(groups), opts,
                      dirs if opts.quality == "Debug" else "Protonation convergence",
                      subtitle=subtitle)
    all_chains = _chains_of(groups)
    colors = _chain_colors(groups)
    frames = []
    for ax, group in zip(axes, groups):
        ax.set_title(_group_name(group, opts.single_letter, all_chains)
                     if opts.quality == "Publication"
                     else _panel_title(group.sites[0], opts, False))
        curves = _convergence_curves(group, replicas, per_chain)
        _draw_convergence(ax, group, curves, stats[group], opts.max_points, colors)
        ax.set_ylim(-0.1, 1.1)
        if csv_path:
            frames += _curves_frames(group, curves, opts.max_points)
    if csv_path:
        _write_csv(frames, csv_path)
    if per_chain:
        _chain_legend(fig, colors, fig.get_figheight())
    return _finish(fig, axes, opts.cols, "Time (ns)", top=SUBTITLE_TOP)


def single_residue_convergence(group: ResidueGroup, replicas: List[XVGData],
                               single_letter=True, all_chains=None, stats=None,
                               max_points=2000, per_chain: bool = False):
    """
    Convergence of one residue, as one panel of plot_protonation_convergence:
    the mean +- SE over replicas of its running protonated fraction against
    the time elapsed since the start of each replica, up to the end of the
    shortest one, and the mean over the full runs as a dashed line.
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
    _draw_convergence(ax, group, _convergence_curves(group, replicas, per_chain), stats,
                      max_points, _chain_colors([group]), label=name)
    if per_chain:
        ax.plot([], [], color="0.3", linestyle="--", linewidth=0.8,
                label="mean over full runs")       # legend entry for the dashed lines
    ax.set_ylim(0, 1.1)
    ax.set_ylabel("Protonation fraction")
    ax.set_xlabel("Time (ns)")
    ax.legend()
    ax.set_title(f"Convergence {name} (n = {stats.n} replicas)")
    return fig

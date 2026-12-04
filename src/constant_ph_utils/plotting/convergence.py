"""
Convergence over replicas: the convergence grid, its table and the
single-residue convergence plot.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import warnings
from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np

from .._deprecation import renamed_parameters
from ..export import replica_labels
from ..inputs import XVGData
from ..residues import Residue
from ..stats import convergence_curves, residue_stats, sampled_frames
from .style import (MAX_REPLICA_LINES, SUBTITLE_TOP, PlotOptions, _chain_colors, _chain_legend,
                    _chains_of, _check_spread, _finish, _grid, _residue_name, _panel_title,
                    _replica_colors, _stats_note, _time_axis)

__all__ = ["plot_protonation_convergence", "single_residue_convergence"]


def _replica_names(replicas) -> List[str]:
    """The replicas' labels, as in the output files ('replica 1', ... without folders)."""
    dirs = [getattr(rep, "analysis_dir", None) for rep in replicas]
    if all(dirs):
        try:
            return replica_labels(dirs)
        except ValueError:
            pass
    return [f"replica {k + 1}" for k in range(len(replicas))]


def _shows_lines(curves, spread: str) -> bool:
    """Whether a panel draws each replica as a line (not a band, not one replica)."""
    lines = sum(len(c.replica_values) for c in curves)
    return spread == "replicas" and len(curves[0].replica_values) > 1 and lines <= MAX_REPLICA_LINES


def _draw_convergence(ax, residue, curves, stats, max_points, colors=None, label="running average",
                      spread: str = "replicas", names: Optional[Sequence[str]] = None):
    """
    The convergence of one residue in one panel, against elapsed time (ns), and
    the average over the full runs as a dashed line; one curve for the residue,
    or one per chain in its colour.

    spread 'se': the average over replicas and its ± SE band (as in 0.3).
    spread 'replicas': each replica's running fraction as a thin line (in its
    own colour, or its chain's), under the average as a thick line; above
    MAX_REPLICA_LINES lines in the panel, the replicas' range is shaded
    instead; with one replica, its line is the average. Lines carry a gid:
    'average' or 'average:<chain>', 'replica:<name>' or
    'replica:<name>:<chain>'.
    """
    names = list(names) if names is not None else [f"replica {k + 1}" for k in
                                                   range(len(curves[0].replica_values))]
    lines = _shows_lines(curves, spread)
    for curve in curves:
        chain, time, mean, se, n = curve
        idx = sampled_frames(len(mean), max_points)
        t_ns = time[idx] / 1000.0
        suffix = "" if chain is None else f":{chain}"
        color = None if chain is None else colors[chain]
        if spread == "se":
            ax.plot(t_ns, mean[idx], color=color, label=label if chain is None else f"chain {chain}",
                    gid=f"average{suffix}")
            ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], color=color,
                            alpha=0.5 if chain is None else 0.3,
                            label="± SE" if chain is None else None, gid=f"se{suffix}")
        else:
            if not np.array_equal(curve.points, idx):
                raise ValueError("the curves hold each replica's values at other points: compute "
                                 "them with convergence_curves(..., max_points) of this plot.")
            values = curve.replica_values
            if lines:
                for name, row in zip(names, values):
                    ax.plot(t_ns, row, lw=0.7, zorder=2,
                            color=colors[chain] if chain is not None else _replica_colors(names)[name],
                            alpha=0.5 if chain is not None else 0.9,
                            label=name if chain is None else None, gid=f"replica:{name}{suffix}")
            elif len(values) > 1:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)  # times with no replica yet
                    low, high = np.nanmin(values, axis=0), np.nanmax(values, axis=0)
                ax.fill_between(t_ns, low, high, color=color or "C0", alpha=0.3, zorder=1,
                                label="replica range" if chain is None else None,
                                gid=f"replica range{suffix}")
            ax.plot(t_ns, mean[idx], color=color or "0.15", lw=1.8, zorder=3,
                    label=label if chain is None else f"chain {chain}", gid=f"average{suffix}")
        if chain is None:
            full, line_color, full_label = stats.avg, "0.3", "average over full runs"
        else:
            full, line_color = stats.chain_avg[residue.chains.index(chain)], color
            full_label = None
        if np.isfinite(full):
            ax.axhline(full, color=line_color, linestyle="--", linewidth=0.8, label=full_label)
    _time_axis(ax)


def _subtitle(residues, curves, spread: str, per_chain: bool, n_replicas: int) -> str:
    """What the convergence grid shows."""
    if spread == "se":
        return ("Shaded: average ± SE over replicas for each chain (replicas weighted equally). "
                "Dashed: each chain's average over the full runs." if per_chain else
                f"Shaded: average ± SE over replicas ({_stats_note(residues)}). "
                "Dashed: average over the full runs.")
    if n_replicas < 2:
        return ("Line: the running fraction of each chain. Dashed: its value over the full run."
                if per_chain else
                "Line: the running fraction of the replica. Dashed: its value over the full run.")
    lines = any(_shows_lines(c, spread) for c in curves.values())
    if per_chain:
        spread_text = ("Thin lines: each replica, in its chain's colour" if lines else
                       "Shaded: range of the replicas, for each chain")
        return (f"{spread_text}; thick lines: each chain's average over replicas (replicas "
                f"weighted equally). Dashed: each chain's average over the full runs.")
    spread_text = "Thin lines: each replica" if lines else "Shaded: range of the replicas"
    return (f"{spread_text}; thick line: their average ({_stats_note(residues)}). "
            "Dashed: average over the full runs.")


@renamed_parameters(groups="residues")
def plot_protonation_convergence(replicas: List[XVGData], residues: Sequence[Residue],
                                 opts: PlotOptions = PlotOptions(), stats=None,
                                 per_chain: bool = False, curves=None):
    """
    Running protonated fraction of each residue over replicas: one panel per
    residue, against the time elapsed since the start of each replica,
    up to the end of the shortest one, with the average over the full runs as
    a dashed line. With opts.convergence_spread 'replicas' (the default), each
    replica's running fraction is a thin line under their average
    (residue_convergence), with a legend of the replicas; above
    MAX_REPLICA_LINES lines in a panel, their range is shaded instead. With
    'se', the average ± SE band of 0.3.

    Args:
        replicas: one XVGData per replica, holding every site of the residues.
        residues: the residues to show (build_residues).
        opts: grid layout and titles.
        stats: {residue: ResidueStats} for the dashed line; computed if omitted.
        per_chain: one curve per chain of each residue, in the chain's colour,
            instead of the average over the chains.
        curves: {residue: stats.convergence_curves(residue, replicas, per_chain,
            opts.max_points)}; computed if omitted. Pass them to
            export.convergence_table too, to export the plotted points without
            computing them twice.

    Returns:
        The Figure.
    """
    if stats is None:
        stats = {g: residue_stats(g, replicas) for g in residues}
    if curves is None:
        curves = {g: convergence_curves(g, replicas, per_chain, opts.max_points) for g in residues}
    spread = opts.convergence_spread
    names = _replica_names(replicas)
    dirs = ", ".join(dict.fromkeys(str(getattr(x, "analysis_dir", "")) for x in replicas))
    fig, axes = _grid(len(residues), opts,
                      dirs if opts.quality == "Debug" else "Protonation convergence",
                      subtitle=_subtitle(residues, curves, spread, per_chain, len(replicas)))
    all_chains = _chains_of(residues)
    colors = _chain_colors(residues)
    for ax, residue in zip(axes, residues):
        ax.set_title(_residue_name(residue, opts.single_letter, all_chains)
                     if opts.quality == "Publication"
                     else _panel_title(residue.sites[0], opts, False))
        _draw_convergence(ax, residue, curves[residue], stats[residue], opts.max_points, colors,
                          spread=spread, names=names)
        ax.set_ylim(-0.1, 1.1)
    if per_chain:
        _chain_legend(fig, colors, fig.get_figheight())
    elif any(_shows_lines(c, spread) for c in curves.values()):
        _chain_legend(fig, _replica_colors(names), fig.get_figheight(), prefix="")
    return _finish(fig, axes, opts.cols, "Time (ns)", top=SUBTITLE_TOP)


@renamed_parameters(group="residue")
def single_residue_convergence(residue: Residue, replicas: List[XVGData],
                               single_letter=True, all_chains=None, stats=None,
                               max_points=2000, per_chain: bool = False,
                               convergence_spread: str = "replicas"):
    """
    Convergence of one residue, as one panel of plot_protonation_convergence:
    its running protonated fraction over replicas against the time elapsed
    since the start of each replica, up to the end of the shortest one, each
    replica a thin line under their average (or the average ± SE band with
    convergence_spread 'se'), and the average over the full runs as a dashed
    line. Single-site residues and histidines alike.

    Args:
        residue: the Residue to show (build_residues).
        replicas: one XVGData per replica, holding the residue's sites.
        single_letter: one-letter residue code in the title and legend.
        all_chains: the chains of the whole analysis; the label names the
            residue's chains when they differ.
        stats: the residue's ResidueStats for the dashed line; computed if omitted.
        max_points: about this many points are drawn (always including the last frame).
        per_chain: one curve per chain, in the chain's colour.
        convergence_spread: 'replicas' or 'se', as PlotOptions.convergence_spread.

    Returns:
        The Figure.
    """
    _check_spread(convergence_spread)
    name = _residue_name(residue, single_letter, all_chains)
    if stats is None:
        stats = residue_stats(residue, replicas)
    fig, ax = plt.subplots()
    _draw_convergence(ax, residue, convergence_curves(residue, replicas, per_chain, max_points), stats,
                      max_points, _chain_colors([residue]), label=name,
                      spread=convergence_spread, names=_replica_names(replicas))
    if per_chain:
        ax.plot([], [], color="0.3", linestyle="--", linewidth=0.8,
                label="average over full runs")       # legend entry for the dashed lines
    ax.set_ylim(0, 1.1)
    ax.set_ylabel("Protonated fraction")
    ax.set_xlabel("Time (ns)")
    ax.legend()
    ax.set_title(f"Convergence {name} (n = {stats.n_replicas} replicas)")
    return fig

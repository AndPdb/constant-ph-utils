"""
Figures of one replica: the λ histograms and the running average of the
protonated fraction.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import warnings
from typing import Sequence

import numpy as np

from ..stats import sampled_frames
from ..protonation import site_running_avg
from ..residues import Site
from .style import PlotOptions, _finish, _grid, _panel_title, _spans_chains, _time_axis

__all__ = ["plot_lambda_hist", "plot_protonation_running_avg"]


def plot_lambda_hist(xvg_data, sites: Sequence[Site], opts: PlotOptions = PlotOptions()):
    """
    Histograms of lambda in one replica: one panel per lambda coordinate (a
    multistate histidine has one panel per state).

    Args:
        xvg_data: the replica's XVGData.
        sites: the sites to show; all their coordinates must be in xvg_data.
        opts: grid layout and titles.

    Returns:
        The Figure.
    """
    panels = [(site, coord) for site in sites for coord in site.lambda_coords]
    fig, axes = _grid(len(panels), opts,
                      xvg_data.analysis_dir if opts.quality == "Debug" else "Lambda distributions")
    show_chain = _spans_chains(sites)
    for ax, (site, coord) in zip(axes, panels):
        # One filled outline per panel: the same picture as ax.hist, which
        # would draw each of the 500 bins as its own patch (about 7x slower).
        counts, edges = np.histogram(xvg_data[coord][:, 1], bins=500)
        ax.stairs(counts, edges, fill=True)
        ax.set_xlim(-0.125, 1.125)
        ax.set_title(_panel_title(site, opts, show_chain, coord))
    return _finish(fig, axes, opts.cols)


def plot_protonation_running_avg(xvg_data, sites: Sequence[Site],
                                opts: PlotOptions = PlotOptions()):
    """
    Running protonated fraction of each site in one replica against simulated
    time: one panel per site (a histidine is one site, eq 19).

    Args:
        xvg_data: the replica's XVGData.
        sites: the sites to show; all their coordinates must be in xvg_data.
        opts: grid layout and titles.

    Returns:
        The Figure. The plotted points are export.running_avg_table, and
        export.save_running_avg_npz saves the full series.
    """
    fig, axes = _grid(len(sites), opts,
                      xvg_data.analysis_dir if opts.quality == "Debug"
                      else "Running average of the protonated fraction")
    show_chain = _spans_chains(sites)
    for ax, site in zip(axes, sites):
        time, frac = site_running_avg(site, xvg_data)
        idx = sampled_frames(len(frac), opts.max_points)
        ax.plot(time[idx] / 1000.0, frac[idx])
        ax.set_ylim(-0.1, 1.1)
        _time_axis(ax)
        ax.set_title(_panel_title(site, opts, show_chain))
    return _finish(fig, axes, opts.cols, "Time (ns)")


# Names before 0.4: still importable until 0.5, with a FutureWarning on use.
_RENAMED = {"plot_protonation_timeseries": "plot_protonation_running_avg"}


def __getattr__(name):
    if name in _RENAMED:
        warnings.warn(f"{__name__}.{name} is deprecated and will be removed in 0.5; "
                      f"use {_RENAMED[name]}.", FutureWarning, stacklevel=2)
        return globals()[_RENAMED[name]]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

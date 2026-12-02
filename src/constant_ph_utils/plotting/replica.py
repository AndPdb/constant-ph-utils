"""
Figures of one replica: the λ histograms and the protonation time series.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import os
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from ..protonation import site_timeseries
from ..residues import Site
from .style import (PlotOptions, _finish, _grid, _panel_title, _sample, _spans_chains,
                    _time_axis, _write_csv)

__all__ = ["plot_lambda_hist", "plot_protonation_timeseries"]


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
    panels = [(site, coord) for site in sites for coord in site.coords]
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


def plot_protonation_timeseries(xvg_data, sites: Sequence[Site],
                                opts: PlotOptions = PlotOptions(),
                                csv_path: Optional[str] = None,
                                npz_dir: Optional[str] = None):
    """
    Running protonated fraction of each site in one replica against simulated
    time: one panel per site (a histidine is one site, eq 19).

    Args:
        xvg_data: the replica's XVGData.
        sites: the sites to show; all their coordinates must be in xvg_data.
        opts: grid layout and titles.
        csv_path: if given, also write the plotted points there, with columns
            chain, resname, resid, frame (0-based index), time_ps, prot_fraction.
        npz_dir: if given, also save each site's full series there, as
            [<chain>_]<resname>_<resid>_protonation_timeseries.npz.

    Returns:
        The Figure.
    """
    fig, axes = _grid(len(sites), opts,
                      xvg_data.analysis_dir if opts.quality == "Debug" else "Protonation time-series")
    show_chain = _spans_chains(sites)
    frames = []
    for ax, site in zip(axes, sites):
        time, frac = site_timeseries(site, xvg_data)
        idx = _sample(len(frac), opts.max_points)
        ax.plot(time[idx] / 1000.0, frac[idx])
        ax.set_ylim(-0.1, 1.1)
        _time_axis(ax)
        ax.set_title(_panel_title(site, opts, show_chain))
        if csv_path:
            frames.append(pd.DataFrame({
                "chain": site.chain, "resname": site.resname, "resid": site.resid,
                "frame": idx, "time_ps": time[idx], "prot_fraction": frac[idx]}))
        if npz_dir:
            stem = f"{site.resname}_{site.resid}"
            stem = f"{site.chain}_{stem}" if site.chain else stem
            os.makedirs(npz_dir, exist_ok=True)
            np.savez(os.path.join(npz_dir, f"{stem}_protonation_timeseries.npz"),
                     time_ps=time, res_prot_ts=frac)
    if csv_path:
        _write_csv(frames, csv_path)
    return _finish(fig, axes, opts.cols, "Time (ns)")

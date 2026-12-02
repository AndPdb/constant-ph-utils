"""
Plotting functions for constant-ph-utils.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from dataclasses import dataclass
from typing import List, Optional, Sequence

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MaxNLocator
from analyses import *
from collections import OrderedDict

#: One-letter codes of the titratable residue types.
ONE_LETTER = {"Arg": "R", "Lys": "K", "Glu": "E", "Asp": "D", "His": "H",
              "Cys": "C", "Tyr": "Y"}


def _display_resname(resname, single_letter=False):
    """Clean residue name for publication labels: strip the trailing T of
    phbuilder group names, HSP/HIP -> HIS, title case.
    If single_letter=True, convert to one-letter amino acid code.
    """
    name = resname.rstrip("T")
    if name in ("HSP", "HIP"):
        name = "HIS"
    name = name[0] + name[1:].lower()

    if single_letter:
        return ONE_LETTER.get(name, name)

    return name


def _group_coordids_by_resname(coordids, lambda_ref):
    """Group coordids by their three-letter residue name.

    Returns an OrderedDict: {resname: [coordid, ...]} preserving
    the order in which each residue type first appears.
    """
    groups = OrderedDict()
    for cid in coordids:
        resname = lambda_ref.iloc[cid - 1]["resname"]
        groups.setdefault(resname, []).append(cid)
    return groups


def _write_fraction_csv(group_data, path):
    """One row per residue: mean, SE, and each replica's value."""
    n_rep = max((len(r) for _, _, _, reps in group_data.values()
                 for r in reps), default=0)
    rows = []
    for resname, (labels, avgs, ses, reps) in group_data.items():
        for resid, avg, se, rep in zip(labels, avgs, ses, reps):
            row = {"resname": resname, "resid": int(resid),
                   "prot_avg": avg, "prot_se": se}
            for k in range(n_rep):
                row[f"replica_{k+1}"] = rep[k] if k < len(rep) else np.nan
            rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)


# ------------------------------------------------------------ grid figures ---

@dataclass(frozen=True)
class PlotOptions:
    """
    Layout and labels of the overview grids (lambda histograms, time series,
    convergence).

    Attributes:
        rows: rows of the grid. None sizes the grid to its panels. A grid too
            small for its panels gets the rows it needs, so no panel is dropped.
        cols: columns of the grid.
        quality: 'Debug' titles each panel with its coordinate and site
            ('lambda') ids; 'Publication' with the residue name.
        single_letter: one-letter residue codes in Publication titles.
        max_points: about this many points per curve are drawn and exported
            (a regular stride, always including the last frame).
    """
    rows: Optional[int] = None
    cols: int = 5
    quality: str = "Debug"
    single_letter: bool = False
    max_points: int = 2000

    def __post_init__(self):
        if self.cols < 1 or (self.rows is not None and self.rows < 1):
            raise ValueError(f"plot grids need at least one row and one column "
                             f"(rows={self.rows}, cols={self.cols}).")
        if self.quality not in ("Debug", "Publication"):
            raise ValueError(f"plot quality must be 'Debug' or 'Publication', "
                             f"not {self.quality!r}.")
        if self.max_points < 2:
            raise ValueError(f"max_points must be at least 2, not {self.max_points}.")


#: Size in inches of one grid cell (5 x 21 cells: about the former 15 x 40 in page).
PANEL_INCHES = (3.0, 2.0)


def _grid(n_panels: int, opts: PlotOptions, suptitle: str):
    """
    A figure with an opts.cols-column grid, and its first ``n_panels`` axes in
    reading order. The grid has opts.rows rows, or more if those cannot hold
    every panel; unused cells are removed.
    """
    cols = opts.cols
    rows = max(opts.rows or 0, -(-n_panels // cols), 1)
    fig, axes = plt.subplots(rows, cols, squeeze=False,
                             figsize=(PANEL_INCHES[0] * cols, PANEL_INCHES[1] * rows))
    axes = list(axes.flat)
    for ax in axes[n_panels:]:
        ax.remove()
    fig.suptitle(suptitle, fontsize=16, va="top", y=1 - 0.08 / fig.get_figheight())
    return fig, axes[:n_panels]


def _finish(fig, axes, cols: int, xlabel: Optional[str] = None):
    """
    Label the x axis under the lowest panel of each column, and lay the grid
    out keeping a fixed margin (in inches) for the figure title.
    """
    if xlabel:
        for i, ax in enumerate(axes):
            if i + cols >= len(axes):
                ax.set_xlabel(xlabel)
    fig.tight_layout(rect=[0, 0, 1, 1 - 0.4 / fig.get_figheight()],
                     pad=1.0, h_pad=2.0, w_pad=2.0)
    return fig


def _panel_title(site: Site, opts: PlotOptions, show_chain: bool,
                 coord: Optional[int] = None) -> str:
    """
    Title of a site's panel, or of one of its coordinates (histograms).

    Publication: residue name ('Glu20', 'E20'), prefixed by the chain ('A:E20')
    when the figure holds several chains, and suffixed by the state for each
    coordinate of a multistate residue. Debug: coordinate and site ids.
    """
    if opts.quality == "Publication":
        title = f"{_display_resname(site.resname, opts.single_letter)}{site.resid}"
        if show_chain and site.chain:
            title = f"{site.chain}:{title}"
        if coord is not None and site.multistate:
            title += f" state {site.coords.index(coord) + 1}"
        return title
    if coord is None and site.multistate:
        coords = f"{site.coords[0]}-{site.coords[-1]}"
    else:
        coords = str(coord if coord is not None else site.coords[0])
    return f"coord_{coords}-lambda_{site.index + 1}"


def _spans_chains(sites: Sequence[Site]) -> bool:
    return len({s.chain for s in sites}) > 1


def _sample(n: int, max_points: int) -> np.ndarray:
    """Frames drawn and exported: a regular stride of about max_points frames, plus the last."""
    if n == 0:
        return np.arange(0)
    idx = np.arange(0, n, max(1, n // max_points))
    return idx if idx[-1] == n - 1 else np.append(idx, n - 1)


def _time_axis(ax):
    """x axis in ns of simulated time: a few round ticks, never an offset."""
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.ticklabel_format(axis="x", useOffset=False)


def _write_csv(frames: List[pd.DataFrame], path: str):
    if frames:
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        pd.concat(frames, ignore_index=True).to_csv(path, index=False)


def _site_series(site: Site, xvg_data, chain_mapping=None):
    """
    (time in ps, running protonated fraction) of a site in one replica, read
    directly or, for another chain, through ``chain_mapping``; None if this
    XVGData holds neither.
    """
    coords = site.coords
    if all(c in xvg_data for c in coords):
        source = coords
    elif chain_mapping and all(chain_mapping.get(c) in xvg_data for c in coords):
        source = [chain_mapping[c] for c in coords]
    else:
        return None
    return site_timeseries(coords, {c: xvg_data[s] for c, s in zip(coords, source)})


def _convergence(site: Site, xvg_data_list, chain_mapping=None):
    """
    Mean and SE over replicas (and chains) of a site's running fraction, frame
    by frame up to the end of the shortest replica.

    Returns:
        (time in ps of the shortest replica, mean, se), or None if no replica
        holds the site.
    """
    series = [s for s in (_site_series(site, x, chain_mapping) for x in xvg_data_list)
              if s is not None]
    if not series:
        return None
    n = min(len(t) for t, _ in series)
    time = min(series, key=lambda s: len(s[0]))[0]
    stack = np.vstack([frac[:n] for _, frac in series])
    mean = np.mean(stack, axis=0)
    se = np.std(stack, axis=0, ddof=1) / np.sqrt(len(stack))
    return time[:n], mean, se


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


def plot_protonation_convergence(xvg_data_list: List[XVGData], sites: Sequence[Site],
                                 opts: PlotOptions = PlotOptions(), chain_mapping=None,
                                 csv_path: Optional[str] = None):
    """
    Mean +- SE over replicas of each site's running protonated fraction,
    against simulated time up to the end of the shortest replica: one panel
    per site.

    Args:
        xvg_data_list: one XVGData per replica (per replica and chain with
            --chains: every chain of every replica is one sample).
        sites: the sites to show, with their coordinate ids in the first chain.
        opts: grid layout and titles.
        chain_mapping: coordinate id in the first chain -> the equivalent id in
            another chain, for the XVGData of the other chains.
        csv_path: if given, also write the plotted points there, with columns
            resname, resid, frame (0-based index), time_ps, prot_mean, prot_se.

    Returns:
        The Figure.
    """
    dirs = ", ".join(dict.fromkeys(x.analysis_dir for x in xvg_data_list))
    fig, axes = _grid(len(sites), opts,
                      dirs if opts.quality == "Debug" else "Protonation convergence")
    show_chain = _spans_chains(sites)
    frames = []
    for ax, site in zip(axes, sites):
        ax.set_title(_panel_title(site, opts, show_chain))
        conv = _convergence(site, xvg_data_list, chain_mapping)
        if conv is None:
            ax.text(0.5, 0.5, "no data", ha="center", va="center", transform=ax.transAxes)
            continue
        time, mean, se = conv
        idx = _sample(len(mean), opts.max_points)
        t_ns = time[idx] / 1000.0
        ax.plot(t_ns, mean[idx])
        ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], alpha=0.5)
        ax.set_ylim(-0.1, 1.1)
        _time_axis(ax)
        if csv_path:
            frames.append(pd.DataFrame({
                "resname": site.resname, "resid": site.resid, "frame": idx,
                "time_ps": time[idx], "prot_mean": mean[idx], "prot_se": se[idx]}))
    if csv_path:
        _write_csv(frames, csv_path)
    return _finish(fig, axes, opts.cols, "Time (ns)")


def plot_protonation_fraction(xvg_data_list: List[XVGData], lambda_ref,
                              chain_mapping={}, npz_output=False, single_letter=False,
                              max_bars_per_subplot=25, show_replicas=True, csv_output=None):
    """Plot protonation fractions, one figure per residue type.
    All residues of the same type are shown as bars on a single axis.
    """
    all_coordids = list(range(1, len(xvg_data_list[0].coordids) + 1))
    groups = _group_coordids_by_resname(all_coordids, lambda_ref)

    if npz_output:
        npz_dir = "npz_protfrac"
        if not os.path.exists(npz_dir):
            os.makedirs(npz_dir)

    # Collect per-group data first so we can size the figure
    group_data = OrderedDict()  # {resname: (labels, avgs, ses, reps)}
    for resname, cids in groups.items():
        labels = []
        avgs = []
        ses = []
        reps = []

        prv_resid = 0
        seen_resids = set()

        for coordid in cids:
            index = coordid - 1
            resid = lambda_ref.iloc[index]['resid']

            if lambda_ref.iloc[index]['resname'] == "HSPT":
                if resid in seen_resids:
                    continue
                seen_resids.add(resid)
                if resid != prv_resid:
                    hist_coordids = [coordid, coordid + 1, coordid + 2]
                    prv_resid = resid
                proton_avg, proton_se = get_histidine_statistics(
                    hist_coordids, xvg_data_list, chain_mapping)
                proton_reps = get_histidine_replica_fractions(
                    hist_coordids, xvg_data_list, chain_mapping)
            else:
                proton_avg, deproton_avg, proton_se, deproton_se = \
                    get_statistics(coordid, xvg_data_list, chain_mapping)
                proton_reps, _ = get_replica_fractions(
                    coordid, xvg_data_list, chain_mapping)

            labels.append(str(resid))
            avgs.append(proton_avg)
            ses.append(proton_se)
            reps.append(proton_reps)

            if npz_output:
                rn = lambda_ref.iloc[index]['resname']
                np.savez(f"{npz_dir}/{rn}_{resid}_protonation_fraction.npz",
                         res_prot_avg=proton_avg, res_prot_se=proton_se)

        group_data[resname] = (labels, avgs, ses, reps)

        if csv_output:
            os.makedirs(csv_output, exist_ok=True)
            _write_fraction_csv(group_data, os.path.join(
                                csv_output, "protonation_fractions.csv"))

    # --- Layout: bin-pack groups into rows so small groups share a line ---
    # Split large groups into chunks so no subplot has more than max_bars_per_subplot bars
    groups_list = []

    for rn, (lbl, avg, se, rep) in group_data.items():
        n = len(lbl)
        if n <= max_bars_per_subplot:
            groups_list.append((rn, lbl, avg, se, rep))
        else:
            for i in range(0, n, max_bars_per_subplot):
                groups_list.append((rn, lbl[i:i+max_bars_per_subplot],
                                    avg[i:i+max_bars_per_subplot],
                                    se[i:i+max_bars_per_subplot],
                                    rep[i:i+max_bars_per_subplot]))

    max_slots = max(len(g[1]) for g in groups_list)

    # each element: list of (resname, labels, avgs, ses, reps)
    layout_rows = []
    current_row = []
    current_slots = 0
    for g in groups_list:
        n_bars = len(g[1])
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

    # 3. Pack merged blocks into figures, never splitting a block
    figure_pages = []
    current_page = []
    current_row_count = 0
    for start, end in merged_blocks:
        block_rows = layout_rows[start:end + 1]
        block_size = len(block_rows)
        if current_row_count + block_size <= rows_per_figure:
            current_page.extend(block_rows)
            current_row_count += block_size
        else:
            if current_page:
                figure_pages.append(current_page)
            current_page = list(block_rows)
            current_row_count = block_size
    if current_page:
        figure_pages.append(current_page)

    # --- Render each figure page ---
    figures = []
    bar_color = "#4472C4"
    bar_width = 0.5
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

        for row_idx, row_groups in enumerate(fig_rows):
            # Width ratios proportional to bar count → equal physical bar width
            width_ratios = [len(g[1]) + 1 for g in row_groups]
            # Make the gap between subplots match the gap between bars within a subplot
            avg_data_range = np.mean(width_ratios)
            wspace = (1.0 - bar_width) / avg_data_range
            inner_gs = outer_gs[row_idx].subgridspec(
                1, len(row_groups), width_ratios=width_ratios, wspace=wspace)

            for col_idx, (resname, labels, avgs, ses, reps) in enumerate(row_groups):
                ax = fig.add_subplot(inner_gs[0, col_idx])
                n = len(avgs)
                x = np.arange(n)
                bars = ax.bar(x, avgs, yerr=ses, capsize=3, width=bar_width,
                              color=bar_color, edgecolor=bar_color,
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
                        offsets = (np.linspace(-dot_spread, dot_spread, rep_vals.size)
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

                ax.bar_label(bars,
                             labels=["" if c else f"{a:.2f}"
                                     for a, c in zip(avgs, clash)],
                             padding=label_pad, fontsize=6)
                for xi, a, t, c in zip(x, avgs, dot_top, clash):
                    if c:
                        ax.annotate(f"{a:.2f}", (xi, t),
                                    textcoords="offset points",
                                    xytext=(0, label_pad),
                                    ha="center", va="bottom", fontsize=6)

                display_name = _display_resname(resname, single_letter)
                res_labels = [f"{display_name}{lid}" for lid in labels]
                ax.set_xticks(x)
                ax.set_xticklabels(res_labels, fontsize=8,
                                   rotation=45, ha='right')
                ax.set_xlim(-1.0, n)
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


def single_residue_convergence(site: Site, xvg_data_list: List[XVGData], chain_mapping=None,
                               single_letter=True, max_points=2000):
    """
    Convergence of one site: mean +- SE over replicas (and chains) of its
    running protonated fraction, against simulated time up to the end of the
    shortest replica. Single-site residues and multistate histidines alike.

    Args:
        site: the residue (a Site).
        xvg_data_list, chain_mapping: as for plot_protonation_convergence.
        single_letter: one-letter residue code in the title and legend.
        max_points: about this many points are drawn (always including the last frame).

    Returns:
        The Figure.
    """
    name = f"{_display_resname(site.resname, single_letter)}{site.resid}"
    conv = _convergence(site, xvg_data_list, chain_mapping)
    if conv is None:
        raise ValueError(
            f"No data for residue {name} (coordinates {list(site.coords)}) "
            f"in any replica or chain.")
    time, mean, se = conv
    idx = _sample(len(mean), max_points)
    t_ns = time[idx] / 1000.0

    fig, ax = plt.subplots()
    ax.plot(t_ns, mean[idx], label=name)
    ax.fill_between(t_ns, (mean - se)[idx], (mean + se)[idx], alpha=0.5)
    _time_axis(ax)
    ax.set_ylim(0, 1.1)
    ax.set_ylabel("Protonation fraction")
    ax.set_xlabel("Time (ns)")
    ax.legend()
    ax.set_title(f"Convergence {name}")
    return fig

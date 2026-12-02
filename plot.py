"""
Plotting functions for constant-ph-utils.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MaxNLocator
from analyses import *
from collections import OrderedDict

#: One-letter codes of the titratable residue types.
ONE_LETTER = {"Arg": "R", "Lys": "K", "Glu": "E", "Asp": "D", "His": "H",
              "Cys": "C", "Tyr": "Y"}

#: phbuilder groups named after one form of their residue (without the
#: trailing T): CHARMM HSPT, Amber HIPT, ASHT and GLHT.
RESIDUE_OF_GROUP = {"HSP": "HIS", "HIP": "HIS", "ASH": "ASP", "GLH": "GLU"}


def _display_resname(resname, single_letter=False):
    """Clean residue name for publication labels: strip the trailing T of
    phbuilder group names, name the residue (HSP/HIP -> HIS, ASH -> ASP,
    GLH -> GLU), title case.
    If single_letter=True, convert to one-letter amino acid code.
    """
    name = resname.rstrip("T")
    name = RESIDUE_OF_GROUP.get(name, name)
    name = name[0] + name[1:].lower()

    if single_letter:
        return ONE_LETTER.get(name, name)

    return name


def _chain_label(group: ResidueGroup) -> str:
    """The chains of a group as written in outputs: 'A', or 'A+B' when pooled."""
    return "+".join(group.chains)


def _chains_of(groups: Sequence[ResidueGroup]) -> set:
    return {ch for g in groups for ch in g.chains}


def _group_name(group: ResidueGroup, single_letter: bool, all_chains=None) -> str:
    """
    Label of a residue group: 'Glu20' or 'E20', prefixed by its chains
    ('A:E20', 'B:E70') when they are not all the chains of the results
    (``all_chains``): several chains analysed separately, or a residue missing
    from some of the chains pooled with --chains.
    """
    name = f"{_display_resname(group.resname, single_letter)}{group.resid}"
    if all_chains is not None and set(group.chains) != set(all_chains) and any(group.chains):
        name = f"{_chain_label(group)}:{name}"
    return name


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


def _grid(n_panels: int, opts: PlotOptions, suptitle: str, subtitle: Optional[str] = None):
    """
    A figure with an opts.cols-column grid, and its first ``n_panels`` axes in
    reading order. The grid has opts.rows rows, or more if those cannot hold
    every panel; unused cells are removed. ``subtitle`` is a line of smaller
    text under the title (call _finish with top=SUBTITLE_TOP then).
    """
    cols = opts.cols
    rows = max(opts.rows or 0, -(-n_panels // cols), 1)
    fig, axes = plt.subplots(rows, cols, squeeze=False,
                             figsize=(PANEL_INCHES[0] * cols, PANEL_INCHES[1] * rows))
    axes = list(axes.flat)
    for ax in axes[n_panels:]:
        ax.remove()
    height = fig.get_figheight()
    fig.suptitle(suptitle, fontsize=16, va="top", y=1 - 0.08 / height)
    if subtitle:
        fig.text(0.5, 1 - 0.38 / height, subtitle, ha="center", va="top", fontsize=10)
    return fig, axes[:n_panels]


#: Top margin (inches) kept for the title, and for a title with a subtitle.
TITLE_TOP, SUBTITLE_TOP = 0.4, 0.65


def _finish(fig, axes, cols: int, xlabel: Optional[str] = None, top: float = TITLE_TOP):
    """
    Label the x axis under the lowest panel of each column, and lay the grid
    out keeping a fixed margin (in inches) for the figure title.
    """
    if xlabel:
        for i, ax in enumerate(axes):
            if i + cols >= len(axes):
                ax.set_xlabel(xlabel)
    fig.tight_layout(rect=[0, 0, 1, 1 - top / fig.get_figheight()],
                     pad=1.0, h_pad=2.0, w_pad=2.0)
    return fig


def _stats_note(groups: Sequence[ResidueGroup]) -> str:
    """How the replica statistics are made, for figure captions."""
    pooled = any(len(g.sites) > 1 for g in groups)
    return ("replicas weighted equally" +
            ("; chains averaged within each replica" if pooled else ""))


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


#: Colours of the chains in per-chain plots (the first is the averaged bar colour).
CHAIN_COLORS = ("#4472C4", "#ED7D31", "#70AD47", "#7030A0", "#FFC000", "#A5A5A5",
                "#264478", "#9E480E")


def _chain_colors(groups: Sequence[ResidueGroup]) -> Dict[str, str]:
    """One colour per chain, in the order the chains first appear in the groups."""
    chains = list(dict.fromkeys(ch for g in groups for ch in g.chains))
    return {ch: CHAIN_COLORS[k % len(CHAIN_COLORS)] for k, ch in enumerate(chains)}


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


def _chain_legend(fig, colors: Dict[str, str], height: float):
    """Legend of the chain colours, in the top margin of a figure."""
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=c, lw=2, label=f"chain {ch}") for ch, c in colors.items()]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1 - 0.05 / height),
               ncol=len(handles), fontsize=9, frameon=False)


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
            replicas' folders named as by run_analysis.py (replica_labels).
        npz_dir: if given, also save each residue's statistics there as
            [<chains>_]<resname>_<resid>_protonation_fraction.npz.
        csv_output: if given, also write protonation_fractions.csv (one row per
            residue) and protonation_fractions_long.csv (one row per residue,
            replica and chain) in this folder; see analyses.fraction_tables.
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
                # An undefined SE (n < 2) has no error bar; with none defined (a
                # single replica) the bars get none at all, as matplotlib before
                # 3.7 fails on error bars that are all NaN
                yerr = ses if np.isfinite(np.asarray(ses, dtype=float)).any() else None
                bars = ax.bar(x, avgs, yerr=yerr, capsize=3 if not per_chain else 2,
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

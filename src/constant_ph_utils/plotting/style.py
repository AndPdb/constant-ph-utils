"""
The shared look of the figures: residue labels, layout options, grid
figures and chain colours.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from dataclasses import dataclass
from typing import Dict, Optional, Sequence

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from ..residues import ResidueGroup, Site

__all__ = ["ONE_LETTER", "RESIDUE_OF_GROUP", "PlotOptions", "PANEL_INCHES", "CHAIN_COLORS",
           "MAX_REPLICA_LINES"]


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


@dataclass(frozen=True)
class PlotOptions:
    """
    Layout and labels of the overview grids (lambda histograms, running averages,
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
        convergence_spread: how the convergence plots show the spread of the
            replicas: 'replicas' draws each replica as a thin line under their
            average (or their range, above MAX_REPLICA_LINES lines in a
            panel); 'se' draws the average ± SE band of 0.3.
    """
    rows: Optional[int] = None
    cols: int = 5
    quality: str = "Debug"
    single_letter: bool = False
    max_points: int = 2000
    convergence_spread: str = "replicas"

    def __post_init__(self):
        if self.cols < 1 or (self.rows is not None and self.rows < 1):
            raise ValueError(f"plot grids need at least one row and one column "
                             f"(rows={self.rows}, cols={self.cols}).")
        if self.quality not in ("Debug", "Publication"):
            raise ValueError(f"plot quality must be 'Debug' or 'Publication', "
                             f"not {self.quality!r}.")
        if self.max_points < 2:
            raise ValueError(f"max_points must be at least 2, not {self.max_points}.")
        _check_spread(self.convergence_spread)


#: Above this many replica lines in a panel, their range is shaded instead (a
#: project choice, for legibility; output-files.md, "Convergence").
MAX_REPLICA_LINES = 20


def _check_spread(spread: str) -> None:
    if spread not in ("replicas", "se"):
        raise ValueError(f"convergence_spread must be 'replicas' or 'se', not {spread!r}.")


#: Size in inches of one grid cell (5 x 21 cells: about the former 15 x 40 in page).
PANEL_INCHES = (3.0, 2.0)


#: Top margin (inches) kept for the title, and for a title with a subtitle.
TITLE_TOP, SUBTITLE_TOP = 0.4, 0.65


def _grid(n_panels: int, opts: PlotOptions, suptitle: str, subtitle: Optional[str] = None):
    """
    A figure with an opts.cols-column grid, and its first ``n_panels`` axes in
    reading order. The grid has opts.rows rows, or more if those cannot hold
    every panel; unused cells are removed. Each cell is PANEL_INCHES, and the
    margin for the title (TITLE_TOP, or SUBTITLE_TOP with ``subtitle``, a line
    of smaller text under it) is added on top. Call _finish with the same top.
    """
    cols = opts.cols
    rows = max(opts.rows or 0, -(-n_panels // cols), 1)
    top = SUBTITLE_TOP if subtitle else TITLE_TOP
    fig, axes = plt.subplots(rows, cols, squeeze=False,
                             figsize=(PANEL_INCHES[0] * cols, PANEL_INCHES[1] * rows + top))
    axes = list(axes.flat)
    for ax in axes[n_panels:]:
        ax.remove()
    height = fig.get_figheight()
    # the title sits in the top margin kept by _finish: tight_layout must not
    # make room for it a second time
    fig.suptitle(suptitle, fontsize=16, va="top", y=1 - 0.08 / height).set_in_layout(False)
    if subtitle:
        fig.text(0.5, 1 - 0.38 / height, subtitle, ha="center", va="top", fontsize=10)
    return fig, axes[:n_panels]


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
            title += f" state {site.lambda_coords.index(coord) + 1}"
        return title
    if coord is None and site.multistate:
        coords = f"{site.lambda_coords[0]}-{site.lambda_coords[-1]}"
    else:
        coords = str(coord if coord is not None else site.lambda_coords[0])
    return f"coord_{coords}-lambda_{site.index + 1}"


def _spans_chains(sites: Sequence[Site]) -> bool:
    return len({s.chain for s in sites}) > 1


def _time_axis(ax):
    """x axis in ns of simulated time: a few round ticks, never an offset."""
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.ticklabel_format(axis="x", useOffset=False)


#: Colours of the chains in per-chain plots (the first is the averaged bar colour).
CHAIN_COLORS = ("#4472C4", "#ED7D31", "#70AD47", "#7030A0", "#FFC000", "#A5A5A5",
                "#264478", "#9E480E")


def _chain_colors(groups: Sequence[ResidueGroup]) -> Dict[str, str]:
    """One colour per chain, in the order the chains first appear in the groups."""
    chains = list(dict.fromkeys(ch for g in groups for ch in g.chains))
    return {ch: CHAIN_COLORS[k % len(CHAIN_COLORS)] for k, ch in enumerate(chains)}


def _chain_legend(fig, colors: Dict[str, str], height: float, prefix: str = "chain "):
    """Legend of the chain (or replica) colours, in the top margin of a figure."""
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=c, lw=2, label=f"{prefix}{ch}") for ch, c in colors.items()]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.0, 1 - 0.05 / height),
               ncol=len(handles), fontsize=9, frameon=False)


def _replica_colors(labels: Sequence[str]) -> Dict[str, str]:
    """One colour per replica (matplotlib's cycle, C0, C1, ...) for its thin line."""
    return {label: f"C{k % 10}" for k, label in enumerate(labels)}

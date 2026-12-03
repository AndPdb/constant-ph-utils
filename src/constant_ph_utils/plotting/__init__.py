"""
The figures of constant-ph-utils (needs matplotlib).

- ``replica``: the λ histograms and protonation time series of one replica;
- ``convergence``: the convergence over replicas, as a grid or for one residue;
- ``bars``: the protonation-fraction bar charts;
- ``style``: the shared options, labels, layout and colours.

Every function returns its figures and writes nothing: save them with
``fig.savefig(...)`` and close them with ``plt.close(fig)``. The numbers behind
the figures are written by ``constant_ph_utils.export``.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from .bars import plot_protonation_fraction
from .convergence import plot_protonation_convergence, single_residue_convergence
from .replica import plot_lambda_hist, plot_protonation_timeseries
from .style import CHAIN_COLORS, ONE_LETTER, PANEL_INCHES, RESIDUE_OF_GROUP, PlotOptions

__all__ = [
    "PlotOptions", "plot_lambda_hist", "plot_protonation_timeseries",
    "plot_protonation_convergence", "single_residue_convergence",
    "plot_protonation_fraction",
    "ONE_LETTER", "RESIDUE_OF_GROUP", "PANEL_INCHES", "CHAIN_COLORS",
]

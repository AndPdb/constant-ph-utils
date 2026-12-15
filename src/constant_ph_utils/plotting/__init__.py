"""
The figures of constant-ph-utils (needs matplotlib).

- ``replica``: the λ histograms and the running average of the protonated
  fraction in one replica;
- ``convergence``: the convergence over replicas, as a grid or for one residue;
- ``bars``: the protonation-fraction bar charts;
- ``barrier``: the curves of the barrier estimate of one site;
- ``style``: the shared options, labels, layout and colours.

Every function returns its figures and writes nothing: save them with
``fig.savefig(...)`` and close them with ``plt.close(fig)``. The numbers behind
the figures are written by ``constant_ph_utils.export``.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""


from .bars import ERROR_BARS, plot_protonation_fraction
from .barrier import plot_barrier_curves
from .convergence import plot_protonation_convergence, single_residue_convergence
from .replica import plot_lambda_hist, plot_protonation_running_avg
from .style import (CHAIN_COLORS, MAX_REPLICA_LINES, ONE_LETTER, PANEL_INCHES, RESIDUE_OF_GROUP,
                    PlotOptions)

__all__ = [
    "PlotOptions", "plot_lambda_hist", "plot_protonation_running_avg",
    "plot_protonation_convergence", "single_residue_convergence",
    "plot_protonation_fraction", "plot_barrier_curves",
    "ONE_LETTER", "RESIDUE_OF_GROUP", "PANEL_INCHES", "CHAIN_COLORS", "MAX_REPLICA_LINES",
    "ERROR_BARS",
]

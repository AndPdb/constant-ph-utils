"""
constant-ph-utils: analysis and plotting for GROMACS constant-pH MD simulations.

The analysis API is importable from the package itself, e.g.
``from constant_ph_utils import XVGData, build_groups, group_stats``. Its
modules, each depending only on those before it:

- ``inputs``: the XVG files and ``lambdareference.dat``;
- ``residues``: titratable sites and the residue groups across chains;
- ``protonation``: the protonation state of each frame (eqs 18-19) and the
  protonated fraction of a site;
- ``stats``: statistics over replicas and convergence;
- ``export``: replica labels, the tables behind the figures, and the CSV
  and NPZ writers.

The figures are drawn by ``constant_ph_utils.plotting``, which needs
matplotlib; the command line is ``cph-analysis`` (``constant_ph_utils.cli``).

Copyright (C) 2026  Andrea Pasquadibisceglie
Contact: https://orcid.org/0000-0002-1630-6982

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.  See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
this program.  If not, see <https://www.gnu.org/licenses/>.
"""

__version__ = "0.3.0"

from .inputs import load_xvg, XVGData, read_lambda_reference, BUFFER_GROUP
from .residues import (HISTIDINE_GROUPS, Site, build_sites, lambda_ids, ResidueGroup,
                       chain_offsets, build_groups)
from .protonation import (PROT_BELOW, DEPROT_ABOVE, calculate_fractions,
                          calculate_histidine_fractions, site_frame_counts, site_fraction,
                          site_timeseries, group_fractions)
from .stats import (mean_se, t_cdf, t_quantile, CHAIN_DIFF_MIN, GroupStats, fraction_stats,
                    group_stats, group_convergence, convergence_curves)
from .export import (replica_labels, sample_frames, timeseries_table, convergence_table,
                     fraction_tables, write_table, save_timeseries_npz, save_fraction_npz)
# The coordinate-based functions of 0.1, for old scripts (not in __all__)
from ._legacy import (get_replica_fractions, get_statistics, get_protonation_timeseries,
                      get_histidine_replica_fractions, get_histidine_statistics,
                      get_histidine_protonation_timeseries, resid2coordid)

__all__ = [
    "__version__",
    "load_xvg", "XVGData", "read_lambda_reference", "HISTIDINE_GROUPS", "BUFFER_GROUP",
    "Site", "build_sites", "lambda_ids", "ResidueGroup", "chain_offsets", "build_groups",
    "PROT_BELOW", "DEPROT_ABOVE", "calculate_fractions", "calculate_histidine_fractions",
    "site_frame_counts", "site_fraction", "site_timeseries", "group_fractions",
    "mean_se", "t_cdf", "t_quantile", "CHAIN_DIFF_MIN", "GroupStats", "fraction_stats",
    "group_stats", "group_convergence", "convergence_curves",
    "replica_labels", "sample_frames", "timeseries_table", "convergence_table",
    "fraction_tables", "write_table", "save_timeseries_npz", "save_fraction_npz",
]

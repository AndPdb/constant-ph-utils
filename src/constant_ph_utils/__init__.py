"""
constant-ph-utils: analysis and plotting for GROMACS constant-pH MD simulations.

The analysis API is importable from the package itself, e.g.
``from constant_ph_utils import XVGData, build_groups, group_stats``; the
figures are drawn by ``constant_ph_utils.plotting``, which needs matplotlib. The
command line is ``cph-analysis`` (``constant_ph_utils.cli``).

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

__version__ = "0.2.0"

from .analyses import (
    # Input
    load_xvg, XVGData, read_lambda_reference, HISTIDINE_GROUPS, BUFFER_GROUP,
    # Sites and chains
    Site, build_sites, lambda_ids, ResidueGroup, chain_offsets, build_groups,
    # Protonation states (Aho et al. 2022, eqs 18-19)
    PROT_BELOW, DEPROT_ABOVE, calculate_fractions, calculate_histidine_fractions,
    site_frame_counts, site_fraction, site_timeseries, group_fractions,
    # Statistics over replicas
    mean_se, t_cdf, t_quantile, CHAIN_DIFF_MIN, GroupStats, fraction_stats,
    group_stats, group_convergence,
    # Outputs
    replica_labels, fraction_tables,
)

__all__ = [
    "__version__",
    "load_xvg", "XVGData", "read_lambda_reference", "HISTIDINE_GROUPS", "BUFFER_GROUP",
    "Site", "build_sites", "lambda_ids", "ResidueGroup", "chain_offsets", "build_groups",
    "PROT_BELOW", "DEPROT_ABOVE", "calculate_fractions", "calculate_histidine_fractions",
    "site_frame_counts", "site_fraction", "site_timeseries", "group_fractions",
    "mean_se", "t_cdf", "t_quantile", "CHAIN_DIFF_MIN", "GroupStats", "fraction_stats",
    "group_stats", "group_convergence",
    "replica_labels", "fraction_tables",
]

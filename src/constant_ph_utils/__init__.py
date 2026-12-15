"""
constant-ph-utils: analysis and plotting for GROMACS constant-pH MD simulations.

The analysis API is importable from the package itself, e.g.
``from constant_ph_utils import XVGData, build_residues, residue_stats``. Its
modules, each depending only on those before it:

- ``inputs``: the XVG files and ``lambdareference.dat``;
- ``potentials``: the λ potentials of GROMACS that depend on a site's
  barrier (the double well and the pH term), as GROMACS computes them;
- ``residues``: titratable sites, and the residues reported (a site, or the same
  residue of several chains pooled);
- ``mdp``: the λ-dynamics settings of a GROMACS mdp file (pH, temperature,
  reference pKa, and the barrier of every site);
- ``neighbours``: the sites whose Cβ atoms lie close, from a ``.gro``
  structure and its index file;
- ``protonation``: the protonation state of each frame (eqs 18-19) and the
  protonated fraction of a site;
- ``sampling``: how each site is sampled inside one replica (changes of
  state, dwell times, autocorrelation time);
- ``stats``: statistics over replicas and convergence;
- ``barrier``: the barrier estimate: the reference site, the same residue
  alone in water, against which a site's time at fractional charge is judged;
- ``barrier_record``: the record of a barrier search across rounds, and the
  barrier of every site in the next round (used as a module:
  ``from constant_ph_utils import barrier_record``);
- ``export``: replica labels, the tables behind the figures, and the CSV
  and NPZ writers.

The figures are drawn by ``constant_ph_utils.plotting``, which needs
matplotlib; the command lines are ``cph-analysis`` (``constant_ph_utils.cli``)
and ``cph-barrier`` (``constant_ph_utils.barrier_cli``).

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

__version__ = "0.5.0"

from .inputs import (load_xvg, xvg_time_span, xvg_path, XVGData, read_lambda_reference,
                     BUFFER_GROUP)
from .potentials import (MOLAR_GAS_CONSTANT, DoubleWellParameters, double_well_parameters,
                         double_well, ph_term, site_energy)
from .residues import (HISTIDINE_GROUPS, Site, build_sites, site_ids, Residue,
                       chain_offsets, build_residues)
from .mdp import (DEFAULT_BARRIER, AtomSet, LambdaDynamicsSettings, read_mdp,
                  read_lambda_dynamics_settings, site_atom_sets, replace_barriers)
from .neighbours import (NEIGHBOUR_CUTOFF, GroStructure, read_gro, read_index, index_group,
                         beta_carbons, minimum_image_distance, neighbour_pairs, neighbour_map)
from .protonation import (PROTONATED_BELOW, DEPROTONATED_ABOVE, STRICT_CUTOFFS, calculate_fractions,
                          calculate_histidine_fractions, site_frame_counts, site_fraction,
                          site_running_avg, residue_fractions)
from .sampling import (SOKAL_WINDOW, RELIABLE_SPAN_TAU, SLOW_TAIL_RATIO, THINNED_SPACING_PS,
                       site_states, integrated_autocorrelation_time, ReplicaSampling,
                       replica_sampling, ResidueSampling, residue_sampling)
from .stats import (avg_se, t_cdf, t_quantile, CHAIN_DIFF_MIN, FEW_SAMPLES, UNASSIGNED_MAX,
                    SLOW_MODES_LEVEL, ResidueStats, fraction_stats,
                    residue_stats, residue_convergence, ConvergenceCurve, convergence_curves,
                    sampled_frames)
from .barrier import (REFERENCE_BARRIER, POPULATION_CLIP, ReferenceSite, ReweightedCurve,
                      reweight, reweight_site, site_clean_states, site_lambdas, FLOOR, CLEAR_LEVEL,
                      MIN_REPLICAS, MIN_REPLICA_NS, KISH_NEFF_MIN, MAX_SHARE_MARGIN, HEALTHY_LIMITS, allowance,
                      SiteExcess, site_excess, SiteCheck, check_site, is_healthy,
                      KCalibration, KCalibrationError, calibrate_k, allowance_curves,
                      BarrierPrediction, predict_barrier)
from .export import (replica_labels, check_output_names, running_avg_table,
                     convergence_table, fraction_tables, write_table, save_running_avg_npz,
                     save_fraction_npz)

__all__ = [
    "__version__",
    "load_xvg", "xvg_time_span", "xvg_path", "XVGData", "read_lambda_reference",
    "HISTIDINE_GROUPS", "BUFFER_GROUP",
    "MOLAR_GAS_CONSTANT", "DoubleWellParameters", "double_well_parameters", "double_well",
    "ph_term", "site_energy",
    "Site", "build_sites", "site_ids", "Residue", "chain_offsets", "build_residues",
    "DEFAULT_BARRIER", "AtomSet", "LambdaDynamicsSettings", "read_mdp",
    "read_lambda_dynamics_settings", "site_atom_sets", "replace_barriers",
    "NEIGHBOUR_CUTOFF", "GroStructure", "read_gro", "read_index", "index_group", "beta_carbons",
    "minimum_image_distance", "neighbour_pairs", "neighbour_map",
    "PROTONATED_BELOW", "DEPROTONATED_ABOVE", "STRICT_CUTOFFS", "calculate_fractions", "calculate_histidine_fractions",
    "site_frame_counts", "site_fraction", "site_running_avg", "residue_fractions",
    "SOKAL_WINDOW", "RELIABLE_SPAN_TAU", "SLOW_TAIL_RATIO", "THINNED_SPACING_PS",
    "site_states", "integrated_autocorrelation_time", "ReplicaSampling", "replica_sampling",
    "ResidueSampling", "residue_sampling",
    "avg_se", "t_cdf", "t_quantile", "CHAIN_DIFF_MIN", "FEW_SAMPLES", "UNASSIGNED_MAX",
    "SLOW_MODES_LEVEL", "ResidueStats", "fraction_stats",
    "residue_stats", "residue_convergence", "ConvergenceCurve", "convergence_curves",
    "REFERENCE_BARRIER", "POPULATION_CLIP", "ReferenceSite", "ReweightedCurve",
    "reweight", "reweight_site", "site_clean_states", "site_lambdas", "FLOOR", "CLEAR_LEVEL",
    "MIN_REPLICAS", "MIN_REPLICA_NS", "KISH_NEFF_MIN", "MAX_SHARE_MARGIN", "HEALTHY_LIMITS", "allowance",
    "SiteExcess", "site_excess", "SiteCheck", "check_site", "is_healthy",
    "KCalibration", "KCalibrationError", "calibrate_k", "allowance_curves", "BarrierPrediction",
    "predict_barrier",
    "replica_labels", "check_output_names", "sampled_frames", "running_avg_table",
    "convergence_table",
    "fraction_tables", "write_table", "save_running_avg_npz", "save_fraction_npz",
]


def __getattr__(name):
    """The names before 0.4 still work until 0.5: each use warns (FutureWarning)."""
    import warnings
    from . import export, protonation, residues, stats
    for module in (residues, protonation, stats, export):
        if name in module._RENAMED:
            new = module._RENAMED[name]
            warnings.warn(f"constant_ph_utils.{name} is deprecated and will be removed in 0.5; "
                          f"use constant_ph_utils.{new}.", FutureWarning, stacklevel=2)
            return getattr(module, new)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

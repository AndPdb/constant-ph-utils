<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

The Python application programming interface (API) is the set of functions
and classes that scripts can import from the package.

## `ResidueStats.ci95_bounded` and `ci95_clipped`

`ResidueStats.ci95` is still the raw interval, average ± t(0.975, n − 1) · SE,
but NaN ("not a number", an undefined value) when it is not estimable (see
below). Here SE is the standard error, n the number of replicas with a defined
fraction and t(0.975, n − 1) the 97.5th percentile of Student's t distribution
with n − 1 degrees of freedom. The new property `ci95_bounded` clips it to
[0, 1] (NaN stays NaN), and `ci95_clipped` is `True` when clipping changed it,
`False` when it did not and `None` when the interval is undefined (n < 2, or
not estimable). `fraction_tables` and `save_fraction_npz` write the clipped
interval and the flag.

## `check_output_names`

`export.check_output_names(labels, chains)` raises `ValueError` when a replica
label or a pooled chain would overwrite another column of the CSV
(comma-separated values) tables (see
[Bugs fixed](bugs-fixed.md)). `fraction_tables` calls it.

## Degrees of freedom are `dof`

`ResidueStats.dof` replaces `GroupStats.df`, and `t_quantile(q, dof)` names its
second parameter `dof`, so that degrees of freedom are not read as a pandas
DataFrame (a table of the pandas data library). Positional calls of
`t_quantile` are unaffected. `GroupStats.df` still works in 0.4 but warns (see
[Deprecated functionality](deprecated-functionality.md)).

## Clearer names

Names that could be misread are renamed, in step with the output files. The
old names still work in 0.4 but warn (see
[Deprecated functionality](deprecated-functionality.md)).

| Before 0.4 | From 0.4 |
|---|---|
| `PROT_BELOW`, `DEPROT_ABOVE` | `PROTONATED_BELOW`, `DEPROTONATED_ABOVE` |
| `site_timeseries`, `timeseries_table`, `save_timeseries_npz`, `plotting.plot_protonation_timeseries` | `site_running_avg`, `running_avg_table`, `save_running_avg_npz`, `plotting.plot_protonation_running_avg` |
| `mean_se` | `avg_se` |
| `sample_frames` | `sampled_frames` |
| `GroupStats.mean`, `.n`, `.chain_mean`, `.chain_n` | `ResidueStats.avg`, `.n_replicas`, `.chain_avg`, `.chain_n_replicas` |
| `Site.coords`, `XVGData(coordids=...)` | `Site.lambda_coords`, `XVGData(lambda_coords=...)` |
| `lambda_ids` | `site_ids`: it maps coordinate ids to site numbers |
| `ResidueGroup`, `build_groups` | `Residue`, `build_residues`: the results call it a residue, and "group" also names phbuilder's titratable groups (`GLUT`, `HSPT`) |
| `GroupStats`, `group_stats`, `group_convergence`, `group_fractions` | `ResidueStats`, `residue_stats`, `residue_convergence`, `residue_fractions` |
| the keywords `group=` and `groups=` of the functions that take residues | `residue=` and `residues=` |

The running-average NPZ files (`.npz`, the archives of arrays of
the numerical library NumPy) of `save_running_avg_npz` hold `time_ps` and
`res_proton_running_avg` (was `res_prot_ts`).

## Public constants are documented

The [Python API](../../../python-api.md) page now describes every constant the
package exports: `BUFFER_GROUP`, `HISTIDINE_GROUPS`, and the plotting
constants `ONE_LETTER`, `RESIDUE_OF_GROUP`, `PANEL_INCHES` and
`CHAIN_COLORS`. Their values are unchanged.

## `XVGData(begin_ps=...)` and the times of a replica

`XVGData` takes `begin_ps`, the time in picoseconds (ps) to discard at the
start of the replica, applied after `num_rows`, and records `t0`, the time of
the first frame read, and `begin_row`, the row of the XVG files (the text
format of the plot files that the molecular-dynamics program GROMACS writes) of
the first frame kept. `residue_convergence` counts the elapsed time from `t0`, so
the curves start at `begin_ps`; `running_avg_table` and `convergence_table`
give `frame` as the row of the XVG files. Without `begin_ps` every result is
unchanged.

Two functions of `inputs` are new: `xvg_time_span(filepath, max_rows=None)`
reads the times of the first and last data rows of an XVG file without
loading it, and `xvg_path(analysis_dir, coord_id, filenames=None)` gives the
file `XVGData` reads for a coordinate.

## The `sampling` module

`constant_ph_utils.sampling`, between `protonation` and `stats`, adds
`site_states`, `integrated_autocorrelation_time`, `replica_sampling` (a
`ReplicaSampling` per site and replica), `residue_sampling` (a `ResidueSampling`
per residue, replicas × chains) and the constants `SOKAL_WINDOW`,
`RELIABLE_SPAN_TAU`, `SLOW_TAIL_RATIO` and `THINNED_SPACING_PS`; all are
importable from `constant_ph_utils`. See the
[Python API](../../../python-api.md#sampling-sampling-inside-one-replica).

## Sampling checks on `ResidueStats`

`residue_stats` now also computes the sampling of the residue in each replica
(`sampling.residue_sampling`) and attaches it as `ResidueStats.sampling`;
`fraction_stats` takes it as `sampling=`, and both take `max_unassigned=`.
New properties use it: `ci95_estimable`, `n_eff_replicas`, `few_samples`,
`n_eff_tau_total`, `variance_ratio`, `slow_modes`, `never_left`,
`some_never_left`, `once_only`, `disagree_without_exchange`,
`exit_rate_max_per_ns`, `half_diff_max`, `unassigned_share_max`,
`high_unassigned` and `longest_dwell_share_max`, with the constants
`FEW_SAMPLES`, `UNASSIGNED_MAX` and `SLOW_MODES_LEVEL`. Without sampling they
are None or NaN. When no replica changed state (`never_left`), `ci95` is NaN
and `ci95_estimable` is False; `avg` and `se` are unchanged. See
[Sampling checks](../../../reference-manual/statistics.md#sampling-checks).

## Other cutoffs

`site_frame_counts`, `site_fraction` and `residue_fractions` take optional
cutoffs, `protonated_below` and `deprotonated_above` (0.2 and 0.8 by default;
`STRICT_CUTOFFS = (0.1, 0.9)` for the sensitivity check), and raise
`ValueError` unless 0 ≤ `protonated_below` < `deprotonated_above` ≤ 1.
`residue_stats` fills the new `ResidueStats.avg_cutoffs_01_09`, and the property
`cutoff_shift` gives the change of log₁₀ odds.

## Convergence curves keep each replica

`convergence_curves(group, replicas, per_chain=False, max_points=2000)` now
returns `ConvergenceCurve` objects. They unpack as the five values of 0.3,
`(chain, time, avg, se, n_replicas)`, so existing code works, and add
`points` and `replica_values`: each replica's running fraction at the points
drawn and exported. Only those points are kept, so the memory used does not
grow with the trajectories. `convergence_table` takes `labels=` to write them
as one column per replica. `sampled_frames` is now defined in `stats`; it is
still importable from `export` and from `constant_ph_utils`.

## Convergence plots: `convergence_spread`

`PlotOptions` takes `convergence_spread="replicas"` (the default: each
replica as a thin line under their average) or `"se"` (the ± SE band of 0.3),
and `single_residue_convergence` takes the same as `convergence_spread=`; any
other value raises `ValueError`. `plotting.MAX_REPLICA_LINES` (20) is the
number of replica lines above which a panel shades their range. The lines of
the convergence plots carry a gid, the group identifier of the plotting
library matplotlib (`average`, `replica:<name>`, with `:<chain>` per chain),
for scripts that read the figures. A grid figure is now
`PANEL_INCHES` per cell plus the title on top.

## Bar charts: `error_bars` and `ResidueStats.chain_ci95_bounded`

`plot_protonation_fraction` takes `error_bars="ci95"` (the default: the 95 %
confidence interval clipped to [0, 1], `ResidueStats.ci95_bounded`, none where it is
undefined or not estimable) or `"se"` (± 1 standard error, the bars of 0.3);
any other value raises `ValueError`, and `plotting.ERROR_BARS` lists the
values. With `per_chain=True` the bars use the new property
`ResidueStats.chain_ci95_bounded`: each chain's 95 % interval over replicas,
clipped to [0, 1], NaN where it is undefined or where that chain never changed
state.


<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

## The modules are the `constant_ph_utils` package

`analyses.py` and `plot.py` are replaced by the package `constant_ph_utils`, in
`src/constant_ph_utils/`, split by task: `inputs`, `residues`, `protonation`,
`stats` and `export` for the analysis, the `plotting` subpackage for the figures
and `cli` for the command line (see [Python API](../../../python-api.md#modules)).
Install it (`pip install .`, see the
[README](../../../../README.md#installation)), then import the analysis from the
package and the figures from `constant_ph_utils.plotting`:

| 0.1 | 0.2 |
|---|---|
| `from analyses import build_sites` | `from constant_ph_utils import build_sites` |
| `from plot import plot_protonation_fraction` | `from constant_ph_utils.plotting import plot_protonation_fraction` |

Scripts no longer need the repository folder on `sys.path`, and
`import constant_ph_utils` does not load matplotlib.

## Overview plots take sites and options, and return figures

`plot_lambda_hist(xvg_data, sites, opts)` and
`plot_protonation_timeseries(xvg_data, sites, opts)` show the sites of one
replica; `plot_protonation_convergence(replicas, groups, opts)`,
`plot_protonation_fraction(replicas, groups, ...)` and
`single_residue_convergence(group, replicas, single_letter, all_chains)` show
residue groups over replicas. They replace the versions that took an end time,
`coord2lambda_dict`, `lambda_ref`, a `chain_mapping` and separate layout
arguments; `replicas` holds one `XVGData` per replica. Layout and titles are
set once in a `PlotOptions(rows, cols, quality, single_letter, max_points)`.

The grid and single-residue functions return the `Figure` instead of the
`matplotlib.pyplot` module: save it with `fig.savefig(...)` and close it with
`plt.close(fig)`.

## Plotting functions only draw; files are written by `export`

The plotting functions write no files. The `npz_output` flags of
`plot_protonation_timeseries` and `plot_protonation_fraction`, which wrote NPZ
files into the input or the working directory, are replaced by
`save_timeseries_npz(xvg_data, sites, folder)` and
`save_fraction_npz(groups, stats, folder)`, which write to the folder given.
The numbers behind the figures are tables:
`timeseries_table(xvg_data, sites)`, `convergence_table(replicas, groups,
per_chain)` and `fraction_tables(groups, stats, labels)`, at the points drawn
(`sample_frames`), and `write_table(table, path)` writes one as CSV, as
`cph-analysis --csv-output` does. `convergence_curves(group, replicas,
per_chain)` computes the convergence curves once for both
`plot_protonation_convergence(..., curves=...)` and `convergence_table(...,
curves=...)`.

## Lambda-reference table and sites

`read_lambda_reference(path)` reads `lambdareference.dat` into a table with
one row per coordinate, and `build_sites(table)` groups the rows into `Site`s:
one per titratable residue, with its chain, residue number, name and the
coordinate ids of its states. `lambda_ids(sites)` maps each coordinate id to
its site number.

## Residue groups across chains

`build_groups(sites, chains)` returns the residues reported in the results, as
`ResidueGroup`s: every site on its own, or, with `chains`, the equivalent sites
of those chains paired by residue identity. `chain_offsets(sites, chains)`
gives the numbering offset it finds for each chain, and
`group_fractions(group, replicas)` the protonated fraction of a group in every
(replica, chain) sample. They replace the coordinate mapping between two
chains that `run_analysis.py` built by position.

Findings F09, F10, F11, F13, F14, F15

## Replica statistics

`group_stats(group, replicas)` and `fraction_stats(values)` return a
`GroupStats`: the values per replica and chain, each replica's value (the mean
of its chains), the mean, standard error, `n`, `df` and `ci95` over replicas,
each chain's mean and standard error, and the chain-difference test.
`group_convergence(group, replicas)` gives the running fraction over replicas
against elapsed time, with `n` at each time. `fraction_tables(groups, stats,
labels)` builds the wide and long fraction tables, and `t_quantile(q, df)` gives
Student's t without SciPy. `group_fractions` returns a (replicas, chains)
array. `plot_protonation_fraction` and the convergence plots accept these
statistics as `stats`. With `per_chain=True`, the fraction chart, the
convergence grid and `single_residue_convergence` draw each chain separately.

Finding F23

## Site-level statistics

`site_frame_counts`, `site_fraction` and `site_timeseries` give a site's
per-frame counts, its protonated fraction and its running fraction (with the
time in ps) in one replica, for single-site residues and histidines alike.
`mean_se` gives the mean, standard error and number of defined values over
replicas. The `get_*` functions remain, built on these, but are deprecated:
see [Deprecated functionality](deprecated-functionality.md).

## Undefined fractions are NaN

`calculate_fractions` returns `(nan, nan)` instead of `(0.0, 0.0)` when no
frame is protonated or deprotonated. `calculate_histidine_fractions` returns
`nan`, without a warning, when no state is ever on, and accepts any number of
states.

Finding F25

## XVG loading

`load_xvg(path, max_rows)` reads one XVG file. `XVGData` reads every frame by
default (`num_rows=None`), works with its default arguments, accepts numpy
integer coordinate ids, raises `FileNotFoundError` naming every missing file,
and raises `ValueError` when the coordinates of one directory do not share the
same time column.

Findings F02, F03, F04, F53

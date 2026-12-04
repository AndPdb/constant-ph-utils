<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

The Python application programming interface (API) is the set of functions
and classes that scripts can import from the package.

## The modules are the `constant_ph_utils` package

`analyses.py` and `plot.py` are replaced by the package `constant_ph_utils`, in
`src/constant_ph_utils/`, split by task: `inputs`, `residues`, `protonation`,
`stats` and `export` for the analysis, the `plotting` subpackage for the figures
and `cli` for the command line (see [Python API](../../../python-api.md#modules)).
Install it (`pip install .`, see the
[README](../../../../README.md#installation)), then import the analysis from the
package and the figures from `constant_ph_utils.plotting`:

| 0.2 | 0.3 |
|---|---|
| `from analyses import build_sites` | `from constant_ph_utils import build_sites` |
| `from plot import plot_protonation_fraction` | `from constant_ph_utils.plotting import plot_protonation_fraction` |

Scripts no longer need the repository folder on `sys.path`, and
`import constant_ph_utils` does not load matplotlib, the plotting library.

## Plotting functions only draw; files are written by `export`

The plotting functions write no files any more: `plot_protonation_timeseries`
loses `csv_path` and `npz_dir`, `plot_protonation_convergence` loses
`csv_path`, and `plot_protonation_fraction` loses `csv_output`, `npz_dir` and
`labels`. The module `export` writes them instead:

- `timeseries_table(xvg_data, sites)`, `convergence_table(replicas, groups,
  per_chain)` (moved from the plotting module) and `fraction_tables(groups,
  stats, labels)` give the numbers behind the figures, at the points drawn
  (`sample_frames`);
- `write_table(table, path)` writes a table as CSV (comma-separated values),
  as `cph-analysis --csv-output` does;
- `save_timeseries_npz(xvg_data, sites, folder)` and `save_fraction_npz(groups,
  stats, folder)` write the NPZ files (`.npz`, the archives of
  arrays of the numerical library NumPy).

`convergence_curves(group, replicas, per_chain)`, in `stats`, computes the
convergence curves once for both `plot_protonation_convergence(...,
curves=...)` and `convergence_table(..., curves=...)`.

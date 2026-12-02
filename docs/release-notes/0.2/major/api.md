<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

## Overview plots take sites and options, and return figures

`plot_lambda_hist(xvg_data, sites, opts)`,
`plot_protonation_timeseries(xvg_data, sites, opts, csv_path, npz_dir)` and
`plot_protonation_convergence(xvg_data_list, sites, opts, chain_mapping, csv_path)`
replace the versions that took an end time, `coord2lambda_dict`, `lambda_ref`
and separate layout arguments. Layout and titles are set once in a
`PlotOptions(rows, cols, quality, single_letter, max_points)`.

These functions, and `single_residue_convergence(site, xvg_data_list,
chain_mapping, single_letter)`, return the `Figure` instead of the
`matplotlib.pyplot` module: save it with `fig.savefig(...)` and close it with
`plt.close(fig)`. `plot_protonation_timeseries` writes its NPZ files to the
folder given as `npz_dir`; its former `npz_output` flag wrote them into the
input directory.

## Lambda-reference table and sites

`read_lambda_reference(path)` reads `lambdareference.dat` into a table with
one row per coordinate, and `build_sites(table)` groups the rows into `Site`s:
one per titratable residue, with its chain, residue number, name and the
coordinate ids of its states. `lambda_ids(sites)` maps each coordinate id to
its site number.

## Site-level statistics

`site_frame_counts`, `site_fraction` and `site_timeseries` give a site's
per-frame counts, its protonated fraction and its running fraction (with the
time in ps) in one replica, for single-site residues and histidines alike.
`mean_se` gives the mean, standard error and number of defined values over
replicas. The `get_*` functions remain, built on these.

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

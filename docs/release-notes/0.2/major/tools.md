<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the command line and its outputs

## `run_analysis.py` is now `cph-analysis`, or `run.py` in a checkout

The analysis is installed as the `cph-analysis` command (see
[New and improved features](features.md)), with the options of
`run_analysis.py`. Without installing, the script in the repository folder is
renamed `run.py`. Commands and job scripts that call `python run_analysis.py`
must call `cph-analysis` or `python run.py` instead.

## Panel titles name the chain and the histidine state

With `--plot-type Publication`, a residue is prefixed by its chain (`A:E20`)
when a figure holds residues of several chains, and the λ histograms of a
histidine are titled by state (`H30 state 1`, `state 2`, `state 3`; state 1 is
the doubly protonated form). With `--plot-type Debug`, the single time-series
or convergence panel of a histidine is titled with its coordinate range
(`coord_11-13-lambda_11`).

## Labels and file names identify chains

In the fraction bar charts and the convergence plots, a residue is labelled
with its chains (`A:E20`, `B:E20`) when the results hold residues of several
chains that are not pooled, or (`B:E70`) when a residue is missing from some
of the chains pooled with `--chains`. The NPZ files of such residues get the
same prefix, so that none overwrites another. With `--chains`, chains of the
table that are not listed also get their own λ-histogram and time-series
figures.

Finding C01

## `--res-ids` is checked before the data is loaded

An unknown residue number stops the run at the start, with a clear message,
instead of crashing after every other figure was written. A number that
matches residues of several chains is plotted for the first of them, with a
note.

## Convergence plots show the mean over the full runs

The convergence curves end at the end of the shortest replica, while the bar
charts use every replica in full, so the last point of a curve and its bar
could differ without explanation. The mean over the full runs is now drawn as
a dashed line in every convergence panel and in the `--res-ids` plots.

Finding F27

## Bar-chart dots are replicas

With `--chains`, the dots on the bars showed every replica and chain; they now
show one value per replica, the values the error bar is computed from. Each
chain's values are in the CSV files.

## Labelled time axes

Time-series and convergence panels carry a "Time (ns)" label under the lowest
panel of each column, and their ticks are chosen from the data.

## Grids have as many rows as their panels need

`--plot-rows` defaults to the rows the panels need (it was 21), so a small
system no longer gets a tall figure with empty rows. A given number of rows
still applies, and grows when the panels do not fit.

## Figure size follows the grid

Each cell of an overview grid is 3 × 2 inches, so the figures follow
`--plot-rows` and `--plot-cols`; they were always 15 × 40 inches. The default
5 × 21 grid gives 15 × 42 inches.

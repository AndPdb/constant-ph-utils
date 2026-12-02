<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to run_analysis.py and its outputs

## Panel titles name the chain and the histidine state

With `--plot-type Publication`, a residue is prefixed by its chain (`A:E20`)
when a figure holds residues of several chains, and the λ histograms of a
histidine are titled by state (`H30 state 1`, `state 2`, `state 3`; state 1 is
the doubly protonated form). With `--plot-type Debug`, the single time-series
or convergence panel of a histidine is titled with its coordinate range
(`coord_11-13-lambda_11`).

## Labelled time axes

Time-series and convergence panels carry a "Time (ns)" label under the lowest
panel of each column, and their ticks are chosen from the data.

## Figure size follows the grid

Each cell of an overview grid is 3 × 2 inches, so the figures follow
`--plot-rows` and `--plot-cols`; they were always 15 × 40 inches. The default
5 × 21 grid gives 15 × 42 inches.

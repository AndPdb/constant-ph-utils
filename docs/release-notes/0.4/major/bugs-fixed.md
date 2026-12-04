<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Bugs fixed

## Replica folders named like a column no longer overwrite it

`protonation_fractions.csv` has one column per replica, named after its
folder, and the columns `X_avg`, `X_se` and `X_diff` for every chain X pooled
with `--chains`. In 0.3, a name equal to another column replaced that column
without warning. A folder called `n` wrote its fraction over the number of
replicas, and its own column disappeared. A folder called `df` stopped the run
with an obscure error. A folder `A_avg` next to a pooled chain A lost its
values to the chain's mean, and a pooled chain called `prot` overwrote
`prot_avg` and `prot_se`.

Such names are now refused before any data is loaded, with a message naming
the folder or chain and the column (with the column names of 0.4: `n_replicas`,
`proton_avg`, a chain `proton`, …; see
[Changes to the command line](tools.md#clearer-names-in-the-output-files)). `fraction_tables` refuses them too. Runs
whose names did not collide are unaffected.

## Grids of one row no longer squash their panels

The λ histograms (λ is the coordinate of λ-dynamics, which moves between 0, the
protonated state, and 1, the deprotonated state), running averages and
convergence plots are grids of 3 × 2 inch panels. In 0.3 the title, and the
caption of the convergence grid, took their room from the panels, and
matplotlib, the plotting library, made room for the title a second time: a grid
of one row (five residues or fewer with the default five columns) drew panels a
few tenths of an inch high, hard to read. The title is now added on top of the
panels, so every grid figure is 0.4 inch taller (0.65 inch with a caption), and
a one-row grid keeps panels of full height. Only the layout changes.

## Bar-chart caption with a single replica

With one replica, the caption of the protonation-fraction bar charts said
"average ± SE over replicas" (SE: the standard error), although one replica
gives no standard error and no error bar was drawn. The caption now says that
the bars are the fractions in the one replica, without an interval.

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

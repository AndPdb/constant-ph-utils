<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Bugs fixed

## NPZ files stay in their folder

The residue names and chain identifiers of `lambdareference.dat` become part
of the NPZ file names (`--npz-output`). In 0.2, a name holding `/` or `..`,
such as `../../ASPT`, put its file outside `<dir-plot>`. Such a table is now
rejected when it is read, before any analysis, with an error naming the row;
`save_timeseries_npz` and `save_fraction_npz` also refuse such names, before
writing anything. phbuilder never writes them, so results do not change.

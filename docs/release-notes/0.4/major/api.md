<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

## `GroupStats.ci95_bounded` and `ci95_clipped`

`GroupStats.ci95` is unchanged: the raw interval, mean ± t(0.975, n − 1) · SE.
The new property `ci95_bounded` clips it to [0, 1] (NaN stays NaN), and
`ci95_clipped` is `True` when clipping changed it, `False` when it did not and
`None` when the interval is undefined (n < 2). `fraction_tables` and
`save_fraction_npz` write the clipped interval and the flag.

## `check_output_names`

`export.check_output_names(labels, chains)` raises `ValueError` when a replica
label or a pooled chain would overwrite another column of the CSV tables (see
[Bugs fixed](bugs-fixed.md)). `fraction_tables` calls it.

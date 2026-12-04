<!-- Note to developers: one "## <what was removed>" entry per removal, then
     what replaces it, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Removed functionality

## `parse_lambda_reference`

Replaced by `read_lambda_reference`, which reads `lambdareference.dat` once
into a table, and `build_sites`, which groups the table into titratable sites.
`lambda_ids(sites)` gives the coordinate-to-site map that
`parse_lambda_reference` returned.

Findings F06, F07 of the code review of December 2026

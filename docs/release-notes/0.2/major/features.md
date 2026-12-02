<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## CSV export of the plotted data

`--csv-output DIR` writes the numbers behind the figures to CSV files in `DIR`:

- `protonation_fractions.csv`: for each residue, the mean protonated fraction
  over replicas, its standard error and each replica's value;
- `protonation_convergence.csv`: for each residue, the mean and standard error
  over replicas of the running protonated fraction;
- `<replica>_protonation_timeseries.csv` (`<replica>_<chain>_…` with
  `--chains`): for each residue, the running protonated fraction in one
  replica.

Curves are exported at the points drawn, about 2000 per curve and always
including the last frame, with both the frame index and the time in ps. A
value that is undefined, such as a running fraction before the first frame in
a defined state, is an empty cell.

Commits be8020f and 2ca0b4b

## Charge-buffer rows in lambdareference.dat are skipped

When the total charge is kept constant with buffers, phbuilder 1.5 and later
list the charge-buffer coordinate (resname `BUF`) as the last row of
`lambdareference.dat`. It is not a titratable site: it is now recognised and
skipped, with a note.

<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## CSV export of the plotted data

`--csv-output DIR` writes the numbers behind the figures to CSV files in `DIR`:

- `protonation_fractions.csv`: for each residue, its chain(s), the mean
  protonated fraction over replicas, its standard error and each replica's
  value (each replica and chain with `--chains`);
- `protonation_convergence.csv`: for each residue, its chain(s), and the mean
  and standard error over replicas of the running protonated fraction;
- `<replica>_protonation_timeseries.csv` (`<replica>_<chain>_…` with
  `--chains`): for each residue, the running protonated fraction in one
  replica.

Curves are exported at the points drawn, about 2000 per curve and always
including the last frame, with both the frame index and the time in ps. A
value that is undefined, such as a running fraction before the first frame in
a defined state, is an empty cell. The `chain` column names the chains pooled
for a residue, e.g. `A+B` with `--chains A B`.

Commits be8020f and 2ca0b4b

## `--chains` pairs residues by identity, for any number of chains

`--chains` pools the equivalent residues of the chains listed, now matched by
residue name and number instead of by their position in `lambdareference.dat`.
Each chain may be numbered with a constant offset from the first chain listed
(e.g. 1010, 1020, … for a copy of 10, 20, …); the offset is found from the
residues that pair up, and results use the numbering of the first chain.

- Any number of chains can be listed, in any order.
- A residue missing from some chains is kept, averaged over the chains that
  have it, and listed in a warning.
- Chains of the table that are not listed are analysed on their own.

Findings F10, F13, F14, F15

## Charge-buffer rows in lambdareference.dat are skipped

When the total charge is kept constant with buffers, phbuilder 1.5 and later
list the charge-buffer coordinate (resname `BUF`) as the last row of
`lambdareference.dat`. It is not a titratable site: it is now recognised and
skipped, with a note.

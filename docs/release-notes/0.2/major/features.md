<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## An installable package with the `cph-analysis` command

`pip install .` in the repository folder installs constant-ph-utils with its
requirements and the `cph-analysis` command, which takes the options of
`run_analysis.py` and works from any folder; `python -m constant_ph_utils` does
the same. `python run_analysis.py` still runs the analysis from the repository
folder without installing the package. The optional `completion` extra
(`pip install ".[completion]"`) adds shell tab-completion of the options.

## CSV export of the plotted data

`--csv-output DIR` writes the numbers behind the figures to CSV files in `DIR`:

- `protonation_fractions.csv`: for each residue, its chain(s), the mean
  protonated fraction over replicas, its standard error, `n`, the degrees of
  freedom, the 95 % interval and one column per replica, named after the
  replica's folder (e.g. `MD1`); with `--chains`, also each chain's mean,
  standard error and difference from the other chains, and the chains that
  differ;
- `protonation_fractions_long.csv`: one row per residue, replica and chain;
- `protonation_convergence.csv`: for each residue, its chain(s), and the mean,
  standard error and `n` over replicas of the running protonated fraction;
  with `--chains`, `protonation_convergence_chains.csv` gives the same for
  each chain;
- `<replica>_protonation_timeseries.csv` (`<replica>_<chain>_…` with
  `--chains`): for each residue, the running protonated fraction in one
  replica.

Curves are exported at the points drawn, about 2000 per curve and always
including the last frame, with both the frame index and the time in ps. A
value that is undefined, such as a running fraction before the first frame in
a defined state, is an empty cell. The `chain` column names the chains pooled
for a residue, e.g. `A+B` with `--chains A B`.

Commits be8020f and 2ca0b4b; Finding F24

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

## Standard errors come with n, degrees of freedom and a t interval

Every standard error is reported with the number of replicas it rests on and
its degrees of freedom (n − 1), and the fractions table gives the 95 %
confidence interval, mean ± t(0.975, n − 1) · SE. With three replicas the SE
rests on 2 degrees of freedom, and t(0.975, 2) = 4.30, not 1.96. The run log,
the convergence plots and the bar charts say how the statistics are made:
replicas weighted equally, whatever their length, and with `--chains` the
chains averaged within each replica.

## Chains that differ are flagged

With `--chains`, each chain is compared with the mean of the other chains, replica
by replica. A chain is flagged when the difference is consistent across
replicas (paired t test, 95 %) and larger than 0.1 in protonated fraction, so
that trivial differences of well-converged residues are not flagged. Flagged
residues are listed in a warning and in the `chains_differ` column, next to
each chain's own mean and standard error: their mean over the chains hides a
real asymmetry.

## Averaged or per-chain plots of homomers

With `--chains`, `--chain-plots` chooses how the protonation fractions and the
convergence are drawn: averaged over the chains (`average`, the default), one
bar and one curve per chain (`separate`), or both. In the per-chain figures the
chains of a residue sit side by side in their own colours, each with its mean
± SE over replicas and one dot per replica, and the convergence panels hold
one curve per chain with its own full-run mean. These figures carry a
`_chains` suffix (e.g. `MD1-MD2-MD3_convergence_chains.png`). The CSV files
hold both views whatever the option.

## phbuilder 1.5 systems

The XVG file of each coordinate is the one named in the `coordinateFile` column
of `lambdareference.dat`, or else `cphmd-coord-N.xvg` or `lambda-coord-N.xvg`:
the files written by `gmx cphmd -o lambda.xvg -numplot 1`, as in phbuilder
1.5's instructions, are found. The `_` that phbuilder 1.5 writes for an empty
chain identifier is read as an empty chain. Residue numbers with insertion
codes, which phbuilder 1.5 keeps, are not supported: the run stops with an
error naming the row.

## Charge-buffer rows in lambdareference.dat are skipped

When the total charge is kept constant with buffers, phbuilder 1.5 and later
list the charge-buffer coordinate (resname `BUF`) as the last row of
`lambdareference.dat`. It is not a titratable site: it is now recognised and
skipped, with a note.

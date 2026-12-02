<!-- Note to developers: one "## <what changed>" entry per fixed bug that was
     present in the previous release, fixes that change results first; then
     what it means for users, then the reference line (Finding Fxx, a pull
     request or a commit). See ../../README.md#writing-release-notes. -->

# Bugs fixed

## Trajectories are no longer cut at 2 million frames

The XVG reader stopped at `--xvg-rows` rows (2,000,000 by default) without any
warning, and the README advised lowering the value to save memory. Doing so cut
every trajectory and biased the protonation fractions, by up to 0.4 on the
example data then bundled. Every frame is now read by default; `--xvg-rows` is
only a cap for quick tests, and prints a warning when it cuts a trajectory.

Finding F04

## Replicas without any assigned frame are left out of the statistics

A replica in which a residue is never protonated nor deprotonated (every frame
between λ = 0.2 and 0.8) has no defined fraction. Such a replica counted as 0
for single-site residues, and made the mean undefined for histidines. It is now
reported as undefined and left out of the mean and the standard error.

Finding F25

## Amber histidines are analysed as one residue

The three states of an Amber histidine (`HIPT`) were analysed as three
separate single-site residues: the fraction plots and the CSV showed three
wrong values instead of its protonated fraction. `HIPT` is now handled like
CHARMM's `HSPT`.

Finding F17

## `--chains` pairs the residues that are the same residue

The chains were paired by position, so the result was only right when every
chain listed had the same titratable residues in the same order:

- a residue missing from the middle of a chain shifted every later pair, so
  different residues were averaged together without notice;
- residues present only in the second chain were dropped;
- chains of different lengths, or a histidine present in one chain only,
  crashed the run;
- `--chains B A` crashed, and a third chain was ignored.

Residues are now paired by name and number, allowing for a constant numbering
offset per chain: see [New and improved features](features.md).

Findings F09, F10, F13, F14, F15

## Same-numbered residues of different chains are all analysed

Without `--chains`, a histidine of a later chain with the same residue number
as one of an earlier chain was left out of the protonation fractions, and the
residues of different chains could not be told apart in the outputs. Every
residue of every chain now gets its own result, labelled with its chain.

Findings F20, C01

## Time axes show simulated time

Time-series and convergence axes assumed one frame per ps: a 12 ns run written
every 2 ps was labelled as 6 ns. The axes now use the time column of each
replica's XVG files, in ns; convergence ends at the end of the shortest
replica.

Finding F28

## Runs of 5 ns or less are analysed

The tick computation of the time axes divided by zero for runs ending at or
before 5 ns.

Finding F29

## Histidines appear once in the time-series and convergence plots

A histidine has three λ coordinates but is one residue. Its running protonated
fraction was drawn three times, in one panel per coordinate; it now gets one
panel.

Finding F18

## `--res-ids` works for histidines

The single-residue convergence plot of a histidine showed the running fraction
of frames with its first λ coordinate below 0.2, roughly one minus its
protonated fraction. It now shows the histidine's protonated fraction, as in
the convergence grid.

Finding F19

## Overview grids keep every panel

When `--plot-rows` × `--plot-cols` was smaller than the number of panels, the
extra residues were left out of the λ-histogram, time-series and convergence
figures without notice, and a grid of a single row or column crashed. A grid
that is too small now gets the rows it needs, and grids of any shape work.

Findings F30, F31

## `--plot-type`, `--plot-cols` and `--no-single-letter` reach every grid

The λ-histogram and time-series figures ignored `--plot-type`, so their panels
always showed coordinate ids, and the time-series and convergence figures
ignored `--plot-cols`. All three figures now follow every layout and label
option.

Finding F34

## `--chains`: each chain's figures hold that chain's data

With `--chains`, a λ-histogram figure was made for every chain of
`lambdareference.dat`, not only for the chains listed. With a table holding
more chains than listed, figures were saved with another replica's or chain's
data and the run then crashed. The second chain's figures also kept empty
panels. Each listed chain now gets its own figures, with its own residues and
no empty panels.

Findings F12, F32

## Invalid `--chains` lists are rejected with a clear message

A single chain, an unknown chain or a repeated chain crashed with an
IndexError or a KeyError. They now stop the run before any data is loaded,
with a message naming the problem.

Finding F11

## Clear errors for unusable XVG files

A missing `cphmd-coord-N.xvg` file was skipped silently and surfaced later as
a KeyError, blank lines crashed the reader, and malformed lines raised errors
that did not name the file. Missing files are now all listed in one error,
with a hint about `gmx cphmd -numplot 1`; blank lines are skipped; and parse
errors name the file.

Findings F03, F05

## lambdareference.dat with trailing blank lines or numeric chain IDs

The table reader crashed on trailing blank lines, and on tables whose chain
column is numeric (e.g. `1`). Both now work.

Findings F06, F07

## XVGData works with its default arguments

`XVGData(path, coordids=...)` raised a TypeError unless `num_rows` and
`num_threads` were given, and indexing it with a numpy integer failed.

Findings F02, F53

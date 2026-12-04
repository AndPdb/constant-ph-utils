<!-- Note to developers: one "## <what changed>" entry per fixed bug that was
     present in the previous release, fixes that change results first; then
     what it means for users, then the reference line (Finding Fxx, a pull
     request or a commit). See ../../README.md#writing-release-notes. -->

# Bugs fixed

## Trajectories are no longer cut at 2 million frames

The XVG reader (XVG is the text format of the plot files that the
molecular-dynamics program GROMACS writes) stopped at `--xvg-rows` rows
(2,000,000 by default) without any warning, and the README advised lowering
the value to save memory. Doing so cut every trajectory and biased the
protonation fractions, by up to 0.4 on the example data then bundled. Every
frame is now read by default; `--xvg-rows` is only a cap for quick tests, and
prints a warning when it cuts a trajectory.

Finding F04 of the code review of December 2026

## Replicas without any assigned frame are left out of the statistics

A replica in which a residue is never protonated nor deprotonated (every frame
between λ = 0.2 and 0.8, where λ is the coordinate of λ-dynamics, 0 in the
protonated state and 1 in the deprotonated state) has no defined fraction.
Such a replica counted as 0 for single-site residues, and made the mean
undefined for histidines. It is now reported as undefined and left out of the
mean and the standard error.

Finding F25

## `--chains`: standard errors no longer treat chains as independent

Every chain of every replica counted as an independent sample, so a dimer
simulated three times gave a standard error over six values. The chains of one
simulation share its box, its charge constraint and its conformational history,
so they are not independent, and the standard error came out too small. The
replica is now the sample: the chains of each replica are averaged first, and
the mean and standard error are taken over the replicas. The mean is
unchanged; standard errors with `--chains` are larger. Single-chain results
are unchanged.

Finding F23

## Amber histidines are analysed as one residue

The three states of a histidine of the Amber force field (`HIPT`, the name
that phbuilder, the tool that sets up the simulations, gives it) were analysed
as three separate single-site residues: the fraction plots and the CSV
(comma-separated values) files showed three wrong values instead of its
protonated fraction. `HIPT` is now handled like `HSPT`, the histidine of the
CHARMM force field.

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

## Convergence of replicas written at different spacing

The convergence plots averaged the replicas frame by frame, so replicas written
every 1 ps and every 2 ps (picoseconds) were combined at different times.
Replicas are now aligned on the time elapsed since their start.

## Time axes show simulated time

Time-series and convergence axes assumed one frame per ps: a 12 ns run
(ns: nanoseconds) written every 2 ps was labelled as 6 ns. The axes now use
the time column of each replica's XVG files, in ns; convergence ends at the
end of the shortest replica.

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

## Bar charts with many residues of one type stay readable

When the rows of one residue type did not fit on a 170 mm (millimetre) page,
all of them were squeezed onto it. The rows now keep their height and
continue on the next page.

Finding C04

## A single replica gives a clear warning

In Publication mode with one replica, the standard errors are undefined: the
run drew no error bars and printed numpy warnings (numpy is the numerical
library) about degrees of freedom. It now says that the standard errors need
several replicas, without numpy warnings.

Finding F37

## NPZ files are written in the output folder

`--npz-output` wrote `npz_protfrac/`, its folder of NPZ files (`.npz`, the
archives of arrays of numpy), into the working directory. It is now
written inside `--dir-plot`.

Finding F36

## Invalid `--chains` lists are rejected with a clear message

A single chain, an unknown chain or a repeated chain crashed with an
IndexError or a KeyError. They now stop the run before any data is loaded,
with a message naming the problem.

Finding F11

## Replicas are named after their own folder

Output files were named after the folder above each replica folder: replica
folders given without a parent (`--paths-md MD1 MD2 MD3`) crashed the run, and
replicas in one folder (`pH7/MD1`, `pH7/MD2`) all got that folder's name and
overwrote each other's figures and CSV files. Each replica is now named after
its own folder, skipping a trailing `analysis` folder and the folders all
replicas share, with as much of the path as tells the replicas apart.

Finding F35

## A missing output folder is created

`--dir-plot` had to exist; a missing folder stopped the run when the first
figure was saved, after all the data had been loaded. It is now created, with
any missing parent folders.

Finding F38

## Bad arguments stop the run at once

A missing replica folder, a missing `lambdareference.dat`, an unknown residue
in `--res-ids` or a replica given twice were found only during or after the
loading of the data, some as crashes. Every argument is now checked first, and
the run stops with a message naming the problem.

## Clear errors for unusable XVG files

A missing `cphmd-coord-N.xvg` file (N is the number of the coordinate) was
skipped silently and surfaced later as a KeyError, blank lines crashed the
reader, and malformed lines raised errors that did not name the file. Missing
files are now all listed in one error, with a hint about
`gmx cphmd -numplot 1`; blank lines are skipped; and parse errors name the
file.

Findings F03, F05

## lambdareference.dat with trailing blank lines or numeric chain IDs

The table reader crashed on trailing blank lines, and on tables whose chain
column, the chain identifier (ID), is numeric (for example `1`). Both now
work.

Findings F06, F07

## XVGData works with its default arguments

`XVGData(path, coordids=...)` raised a TypeError unless `num_rows` and
`num_threads` were given, and indexing it with a numpy integer failed.

Findings F02, F53

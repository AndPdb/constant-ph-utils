# User guide

constant-ph-utils analyses constant-pH molecular dynamics (MD) simulations run
with GROMACS, the molecular-dynamics program, and set up with
[phbuilder](https://gitlab.com/gromacs-constantph/phbuilder). In such a
simulation the pH, the acidity of the solution (−log10 of the proton activity),
is held constant. The package reads the λ coordinates of every titratable
residue (a residue that can gain or lose a proton) in each replica, an
independent simulation of the same system: λ moves between 0 (the protonated
state) and 1 (the deprotonated state), and a histidine has one λ per state. It
computes how often each residue is protonated, and draws the figures you need to
judge sampling, convergence and the final protonation fractions.

## A typical analysis

1. **Simulate independent replicas** of the system at one pH: the standard
   errors rest on the number of replicas, so use at least three, and more when
   a conclusion rests on one residue near its pKa (the pH at which it is half
   protonated): Knapp et al. (2018) suggest five to ten as a rule of thumb for
   molecular dynamics (see
   [How many replicas](../reference-manual/statistics.md#how-many-replicas)).
2. **Write one XVG file per λ coordinate** in each replica with
   `gmx cphmd -numplot 1` ([Input files](input-files.md)). XVG is the text
   format of the plot files that GROMACS writes.
3. **Run `cph-analysis`** on all replicas at once
   ([Running the analysis](running.md)).
4. **Check sampling** in each replica's λ histograms and running averages: λ
   should spend most frames near 0 or 1, and a residue should switch state
   often enough for its running fraction to settle. If running fractions
   drift at the start of the replicas, discard that start with `--begin`
   ([Discarding the start](../reference-manual/statistics.md#discarding-the-start)).
5. **Check convergence** over replicas: each average should level off and meet
   the dashed average over the full runs, and the replicas should meet each
   other; a replica far from the others is worth a look.
6. **Report the protonation fractions**: the bar charts, or
   `protonation_fractions.csv`, a CSV table (comma-separated values) with each
   average, standard error, number of replicas and 95 % confidence interval
   ([Output files](output-files.md)). Read each
   residue's sampling checks first: the
   [uncertainty recipe](../reference-manual/statistics.md#in-short) says what
   the interval can and cannot show.

For homodimers and other homomers, `--chains` pools the copies of each residue
and flags chains that differ ([Homomers](multi-chain.md)).

## Pages

| Page | Contents |
|---|---|
| [Input files](input-files.md) | Folder layout, `lambdareference.dat`, the XVG files, phbuilder versions. |
| [Running the analysis](running.md) | How to run the analysis, run types, every option, checks and messages, examples, memory and run time, profiling, shell completion. |
| [Output files](output-files.md) | Replica names, the figures, every CSV column and the NPZ files (NumPy's archives of arrays). |
| [Homomers: several chains](multi-chain.md) | Pooling chains with `--chains`, their statistics, chain differences, averaged or per-chain plots. |

How the numbers are computed is described in the
[reference manual](../reference-manual/README.md).

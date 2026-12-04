<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## Discard the start of each replica with `--begin`

A site may need time to leave the configuration its replica started from, and
until it has, its running fraction drifts and pulls the replica's fraction
towards the starting state. `--begin T` discards the frames of the first T ns
(nanoseconds) of every replica, counted from its first frame, whatever its
time; every figure, table and statistic uses the rest. In the bundled system,
the glutamates Glu75 and Glu78 start deprotonated in every replica and are
protonated from the first nanosecond on: `--begin 1` gives them a fraction of
1 instead of 0.9997–0.9998.

Choose T from the running averages; the
[reference manual](../../../reference-manual/statistics.md#discarding-the-start)
explains why the tool does not choose it for you. A `--begin` beyond the end
of a replica stops the run before anything is loaded. Without `--begin`, or
with `--begin 0`, every result is unchanged.

## How each site is sampled inside one replica

The new module `constant_ph_utils.sampling` describes how a site moves
between its states in one replica: the state of each frame, the changes of
state (also counted at a common 100 picoseconds, since their number depends on
how often λ was written, λ being the coordinate of λ-dynamics that moves
between 0 when protonated and 1 when deprotonated; a histidine's tautomer
changes apart), the time in each state and the longest stay, the fraction in
each half of the replica, and the memory of the protonation state, its
integrated autocorrelation time τ (Geyer's estimator), with a flag when τ is
not reliable. These are diagnostics, not error bars: τ is a lower bound of
the true memory, because a replica cannot show processes slower than itself
(see
[Sampling inside one replica](../../../reference-manual/protonation-states.md#sampling-inside-one-replica)).
In the bundled system, Glu473 remembers its state for about 54 ns in replica
MD3, and τ is marked not reliable in 12 of the 92 replica series of sites that
change state.

`cph-analysis` writes them for each residue and replica in
`protonation_fractions_long.csv` and in the NPZ files (`.npz`, the
archives of arrays of the numerical library NumPy), and the Python application
programming interface (API) gives them with `replica_sampling`.

## Sampling checks for each residue

Three replicas give a standard error (SE), but cannot show everything that
limits it. Each residue is now checked from how it is sampled inside each
replica: whether no replica ever changed state, whether the replicas sit in
different states without exchanging, whether each replica changed state only
once (a drifting start), whether the replicas amount to few independent samples
(x̄(1 − x̄) / SE² of 20 or less, where x̄ is the average protonated
fraction over replicas), whether they differ more than their own sampling
explains (a chi-squared, χ², test of the variance against the replicas' τ),
and whether a replica spends more than 30 % of its frames unassigned. A
residue pooled over chains gets its worst chain. In the bundled system: 38
residues never changed state, Glu75 and Glu78 changed state once in every
replica, the aspartate Asp333 and Glu473 have few samples, Glu341, Glu445 and
Glu473 show slow modes, and Glu472 is unassigned in 44 % of a replica. See
[Sampling checks](../../../reference-manual/statistics.md#sampling-checks).
The checks never change a fraction or its standard error.

## Sensitivity of each fraction to the cutoffs

Each residue's average is also computed with the stricter cutoffs 0.1 and 0.9,
and the difference is given as a change of log₁₀ odds, the shift of the
apparent pKa at the simulation pH (pH is the acidity of the solution, and the
pKa the pH at which the site is half protonated). It shows, residue by
residue, how much the choice of cutoffs matters; it is not a correction. In
the bundled system, half of the shifts lie between 0.01 and 0.09 pK (units of
pKa). See
[Sensitivity to the cutoffs](../../../reference-manual/protonation-states.md#sensitivity-to-the-cutoffs).


<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## Discard the start of each replica with `--begin`

A site may need time to leave the configuration its replica started from, and
until it has, its running fraction drifts and pulls the replica's fraction
towards the starting state. `--begin T` discards the frames of the first T ns
of every replica, counted from its first frame, whatever its time; every
figure, table and statistic uses the rest. In the bundled system, Glu75 and
Glu78 start deprotonated in every replica and are protonated from the first
nanosecond on: `--begin 1` gives them a fraction of 1 instead of 0.9997–0.9998.

Choose T from the running averages; the
[reference manual](../../../reference-manual/statistics.md#discarding-the-start)
explains why the tool does not choose it for you. A `--begin` beyond the end
of a replica stops the run before anything is loaded. Without `--begin`, or
with `--begin 0`, every result is unchanged.

## How each site is sampled inside one replica

The new module `constant_ph_utils.sampling` describes how a site moves
between its states in one replica: the state of each frame, the changes of
state (also counted at a common 100 ps, since their number depends on how
often λ was written; a histidine's tautomer changes apart), the time in each
state and the longest stay, the fraction in each half of the replica, and
the memory of the protonation state, its integrated autocorrelation time τ
(Geyer's estimator), with a flag when τ is not reliable. These are
diagnostics, not error bars: τ is a lower bound of the true memory, because
a replica cannot show processes slower than itself (see
[Sampling inside one replica](../../../reference-manual/protonation-states.md#sampling-inside-one-replica)).
In the bundled system, Glu473 remembers its state for about 54 ns in replica
MD3, and τ is marked not reliable in 12 of the 92 replica series of sites that
change state.

`cph-analysis` does not write them yet: they are available from the Python
API.


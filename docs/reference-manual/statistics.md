# Statistics over replicas

Frames of one trajectory are correlated, so they are not independent samples
of a residue's protonation. Independent replicas are: as in the GROMACS
constant-pH papers (see the [references](README.md#references)), the
uncertainty of a protonated fraction is the standard error of its mean over
replicas.

## Mean, standard error and 95 % interval

For each residue, let x<sub>r</sub> be its protonated fraction in replica *r*
(see [Protonation states](protonation-states.md)). Replicas where x<sub>r</sub>
is undefined are left out, and *n* is the number of replicas left. Then

- mean: x̄ = (1/n) Σ<sub>r</sub> x<sub>r</sub>;
- standard error: SE = s / √n, with s the standard deviation of the
  x<sub>r</sub> computed with n − 1 in the denominator;
- degrees of freedom: n − 1;
- 95 % confidence interval: x̄ ± t(0.975, n − 1) · SE, with t the quantile of
  Student's t distribution, computed by SciPy (Virtanen et al., 2020; see the
  [references](README.md#references)).

With few replicas, t is much larger than the 1.96 of the normal
distribution:

| Replicas (n) | 2 | 3 | 4 | 5 | 10 | 30 |
|---|---|---|---|---|---|---|
| t(0.975, n − 1) | 12.71 | 4.30 | 3.18 | 2.78 | 2.26 | 2.05 |

**The interval is clipped to [0, 1]**, the range of a fraction. With few
replicas x̄ ± t · SE often reaches below 0 or above 1: with three replicas
0.948, 0.296 and 0.594 (Glu473 of the bundled system) it is [−0.20, 1.42].
Values outside [0, 1] are impossible, and cutting them off cannot exclude the
true fraction, which lies in [0, 1]: if it is inside the raw interval, it is
inside the clipped one. So the clipped interval keeps the 95 % coverage and
only drops impossible values. A clipped [0, 1] says plainly that the replicas
do not pin the fraction down. The tables flag every clipped interval
(`ci95_clipped`), and the raw one can be rebuilt as `proton_avg` ±
t(0.975, n − 1) · `proton_se`.

Grossfield et al. (2018, §7.2) note that intervals built from a coverage factor
can cross a physical limit, and suggest a bootstrap for such observables. With
3 to 5 replicas a percentile bootstrap is no remedy: with three replicas its
95 % interval is just the lowest to the highest replica value, which contains
the true mean only about three times in four.

With a single replica there are no degrees of freedom: the standard error and
the interval are undefined, and the run says so.

**Replicas are weighted equally**, whatever their length: each counts once,
and SE = s / √n is the standard error that matches these weights. When the
replicas differ in length the run prints a note; check in the convergence plots
that the shorter replicas have converged.

## Chains of a homomer

With `--chains`, a residue has a fraction x<sub>rc</sub> in every replica *r*
and chain *c*. The chains of one simulation share its box, its charge
constraint and its conformational history, so they are not independent, and
the replica stays the sample:

- x<sub>r</sub> is the mean of x<sub>rc</sub> over the chains of replica *r*
  where it is defined;
- the mean, standard error, *n* and interval are then computed over the
  replicas as above, so *n* counts replicas, not replicas × chains.

If the chains happen to be independent, this costs degrees of freedom but no
bias; if they are correlated, counting each chain as a sample would give a
standard error that is too small.

Each chain's own mean and standard error over replicas are computed in the
same way from x<sub>rc</sub>, and reported as `{X}_avg` and `{X}_se`.

### Chain-difference test

A chain *c* is compared with the mean of the other chains in each replica:

  d<sub>r</sub> = x<sub>rc</sub> − mean<sub>c′ ≠ c</sub> x<sub>rc′</sub>.

Over the *m* replicas where d<sub>r</sub> is defined, with mean d̄ and standard
error SE(d) = s<sub>d</sub> / √m, chain *c* is flagged when both

- |d̄| > t(0.975, m − 1) · SE(d), a paired t test at 95 %, and
- |d̄| > 0.1, so that differences too small to matter are not flagged.

d̄ is reported as `{X}_diff` and the flagged chains in `chains_differ`. With
two chains, d̄ of one chain is minus d̄ of the other, so both are flagged
together. With three replicas the test has 2 degrees of freedom and detects
only large, consistent differences.

## Convergence

The convergence curves show how the mean over replicas would have looked had
the simulations stopped earlier:

1. each replica's running protonated fraction (with `--chains`, the mean of
   its chains' running fractions) is taken against the time elapsed since the
   replica's first frame; with `--begin T` the running fraction starts at the
   first frame kept, and the time still counts from the replica's first
   frame, so the curves start at T;
2. the curves are compared at the elapsed times of the shortest replica: each
   replica contributes its value at its last frame at or before each time
   (none before its first frame kept), so replicas written at different
   spacing are aligned;
3. at each time, the mean and standard error are computed over the replicas
   whose running fraction is defined, *n* of them (the `n_replicas` column of the CSV
   file), with the standard error undefined where n < 2.

The dashed line is the average over the full runs, the value of the bar chart.
When the replicas have the same length, the curve ends on it; otherwise the
longer replicas are cut at the end of the shortest, and the gap shows how much
their later frames change the result.

The per-chain curves (`--chain-plots separate`) are computed in the same way
from each chain alone.

## Discarding the start

Each replica starts from one particular configuration, and a site may need
time to leave it: Zuckerman (2011) calls this time *t*<sub>init</sub> and notes
that it is specific to the initial configuration of each simulation. Until
then the running fraction drifts, and the frames of the drift pull the
replica's fraction towards its starting state. In the bundled system, Glu75
and Glu78 start deprotonated in every replica, become protonated within the
first nanosecond and never change again: their fractions are 0.9997–0.9998
with that start and 1 without it.

The usual remedy is to discard an initial part of each trajectory (Chodera,
2016). `--begin T` drops the frames of the first T ns of every replica,
counted from its first frame, and every figure, table and statistic uses the
rest. Times and frame numbers stay those of the XVG files. Discarding has a
cost: a longer T removes more of the drift but leaves fewer frames, so the
fractions get noisier, and when a run is too short to reach equilibrium no
choice of T removes the bias completely (Chodera, 2016).

**Choose T from the running averages** of each replica, as the time after
which they no longer drift, and use the same T for every replica. The tool
does not choose it. Automatic choices exist, such as reverse cumulative
averaging (Yang et al., 2004) or the time that keeps the most uncorrelated
frames (Chodera, 2016), but both read the trajectory's own fluctuations. A
site that changes state only a few times has none after its last change, so
such a rule can keep only the last state visited.

`--begin` removes a drift at the start of the replicas. It does not help with
a slow change in the middle of a run, which only more sampling, longer or
from more replicas, can resolve.

The [references](README.md#references) list the sources.


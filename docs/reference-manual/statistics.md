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

**The interval is not estimable for a residue that never changed state** in
any replica. Its fraction is then 0 or 1 in each replica, and three replicas
that agree give a standard error of 0. That does not mean the fraction is
known precisely: as Zuckerman (2011) puts it, "without transitions, most
algorithms have no information about relative populations". The standard
error is kept, but the interval is left empty (see
[Sampling checks](#sampling-checks)). 38 of the 77 residues of the bundled
system are in this case.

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

## Sampling checks

Three replicas give a standard error, but cannot show everything that limits
it. A set of checks, built from how each residue is sampled inside each
replica (see
[Sampling inside one replica](protonation-states.md#sampling-inside-one-replica)),
says when the standard error should not be trusted. They are the last
columns of `protonation_fractions.csv` (see
[Output files](../user-guide/output-files.md#sampling-checks)), and the run
names the flagged residues. None of them changes the average or the standard
error. For a residue pooled over chains, each check
is made for each chain on its own and the residue gets the worst. A residue
without a flag is not shown to be well sampled: the checks can only find
problems.

| Check | Rule | What it means |
|---|---|---|
| `never_left` | No replica (and no chain) changed state | The fraction says only where each replica sat; the interval is not estimable (see above). |
| `disagree_without_exchange` | `never_left`, and the replicas did not all start in the same state | The fraction is set by where each replica started. |
| `some_never_left` | Some replicas or chains, not all, never changed state | Those replicas contribute their starting state only. |
| `once_only` | Exactly one change of state in every replica | The site left its starting state once and never came back: discard the start with `--begin` (see [Discarding the start](#discarding-the-start)). |
| `few_samples` | `n_eff_replicas` = x̄(1 − x̄) / SE² ≤ 20 | Too few independent samples behind the average. |
| `slow_modes` | `variance_ratio` > χ²<sub>0.95</sub>(n − 1) / (n − 1) | The replicas differ more than their own sampling explains. |
| `high_unassigned` | More than 30 % of a replica's frames unassigned (`--unassigned-max`) | The site spends much time between its states. |

**Exit rate.** For a residue that never changed state, the data still bound
how often it could leave its state: with no exit in a total time T analysed
(over replicas and chains), the rate is below −ln(0.05) / T ≈ 3 / T at 95 %,
the "rule of three" (Hanley & Lippman-Hand, 1983). For the bundled system, T
is 1480 ns: fewer than one exit per 490 ns.

**Effective samples over replicas.** A fraction is the average of a 0/1
state, so N independent frames would give it a variance x̄(1 − x̄) / N.
Turning this around, `n_eff_replicas` = x̄(1 − x̄) / SE² counts how many
independent samples the scatter of the replicas corresponds to: the effective
sample size of Zhang, Bhatt & Zuckerman (2010, eq 3) for one run, times the n
replicas, and the "crude estimate of the number of independent samples" of
Grossfield & Zuckerman (2009). For 0.2, 0.4 and 0.6 it is 0.24 / (0.04 / 3) =
18. Grossfield & Zuckerman (2009) warn that with an effective sample size of
"∼20 or less, both the overall sampling quality and the sample-size estimate
itself must be considered suspect", hence the flag at 20. With three
replicas, the estimate is itself rough: 80 % of the time it lies between 0.4
and 9.5 times the true value, so a residue with 20 true samples is flagged
37 % of the time, and one with 10 passes 39 % of the time. It is a warning,
not a verdict. It is undefined when the replicas agree exactly.

**Slow modes.** Each replica's τ predicts how much its fraction should
scatter: f<sub>r</sub>(1 − f<sub>r</sub>) / N<sub>eff,r</sub>, with
N<sub>eff,r</sub> from τ. `variance_ratio` divides the observed variance s²
of the replica fractions by the average of these predictions: about 1 when
the replicas agree as well as their τ says, larger when something slower
than τ separates them, such as a conformational change that each replica
samples differently. `slow_modes` flags a ratio above
χ²<sub>0.95</sub>(n − 1) / (n − 1), the χ² test for a variance
(NIST/SEMATECH e-Handbook, §1.3.5.8): 3.00 for three replicas, 2.37 for
five, so that replicas that agree with their τ are flagged 5 % of the time.
With three replicas the test is weak: if the true ratio is ρ, it fires with
probability exp(−3 / ρ), 74 % for ρ = 10 (replicas scattering 3.2 times more,
in standard deviation, than τ predicts) and 35 % for ρ = 2.9 (1.7 times). Since τ
is itself a lower bound, the prediction is a lower bound too. The ratio is
undefined unless every replica has a τ.

**Other numbers** reported for each residue: `n_eff_tau_total`, the
independent samples the replicas' τ imply, summed (an upper bound, since τ is
a lower bound); `half_diff_max`, the largest difference between the
fractions of the first and second halves of a replica, given as it is,
without a test, because a drifting half inflates its own error and would
hide the drift; `unassigned_share_max`, the largest share of unassigned
frames; and `longest_dwell_share_max`, the largest share of a replica spent
in one stay. Harris & Shen (2019), who define unassigned ("mixed") frames
with the same 0.2 and 0.8, found their share below 10 % for most residues,
and none of their residues above 30 % "displayed converged protonation-state
sampling".

In the bundled system: 38 residues never changed state; Glu75 and Glu78
changed state once in every replica; Asp333 and Glu473 have few samples
(n_eff_replicas 14.6 and 6.7); Glu341, Glu445 and Glu473 show slow modes;
and Glu472 is unassigned in 44 % of the frames of replica MD2.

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

The convergence plots draw each replica's running fraction under the average,
and the convergence table gives it, one column per replica: with three
replicas, a band of ± 1 standard error covers only about 58 % of the cases,
and the replicas themselves show which one, if any, stands apart. Grossfield
et al. (2019) advise that "especially for a small number of independent
measurements (n < 10), authors should consider plotting all of the points
instead of an average with error bars". `--convergence-spread se` draws the
band of 0.3 instead.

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


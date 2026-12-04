# Statistics over replicas

Frames of one trajectory are correlated, so they are not independent samples
of a residue's protonation. Independent replicas are: the uncertainty of a
protonated fraction is the standard error (SE) of its average over replicas,
as reported by Aho et al. (2022) and Aho (2026) (see the
[references](README.md#references)). This page explains how constant-ph-utils
computes it, what it can and cannot tell you, and why.

## Symbols and abbreviations

| Symbol or abbreviation | Meaning |
|---|---|
| *r*, *c* | The index of a replica and of a chain; a replica is an independent simulation of the same system |
| x<sub>r</sub> | The protonated fraction of a residue in replica *r* |
| x<sub>rc</sub> | The protonated fraction of a residue in replica *r* and chain *c* (with `--chains`) |
| x | A protonated fraction in general |
| f<sub>r</sub> | A replica's fraction, the same as x<sub>r</sub> |
| *n* | The number of replicas with a defined fraction |
| Σ<sub>r</sub> | The sum over replicas |
| x̄ | The average of the x<sub>r</sub> over replicas |
| s, s² | The standard deviation of the x<sub>r</sub> (n − 1 in the denominator), and its square, the variance |
| SE | Standard error of the average over replicas, s / √n |
| SD | Standard deviation |
| 95 % interval | 95 % confidence interval: an interval built so that it contains the true average 95 % of the time |
| t(0.975, n − 1), t | The 97.5th percentile of Student's t distribution with n − 1 degrees of freedom, so that x̄ ± t · SE is a 95 % interval |
| *k* | A coverage factor, the number of standard errors on each side of an interval |
| χ²<sub>0.95</sub>(n − 1) | The 95th percentile of the chi-squared (χ²) distribution with n − 1 degrees of freedom |
| ρ | The true value of `variance_ratio` (the variance of the replica fractions divided by the variance that their τ predicts) |
| d<sub>r</sub>, d̄ | The difference of a chain from the mean of the other chains in replica *r*, and its average over replicas |
| *c*′ | Any chain other than *c* |
| *m* | The number of replicas where d<sub>r</sub> is defined |
| s<sub>d</sub>, SE(d) | The standard deviation of the d<sub>r</sub>, and the standard error of d̄, s<sub>d</sub> / √m |
| X | In column names such as `{X}_avg`: the name of a chain |
| λ (lambda) | The λ coordinate of λ-dynamics, which moves between 0 (the protonated state) and 1 (the deprotonated state) for a single-site residue; a histidine has one λ per state |
| N | A number of frames |
| τ | The integrated autocorrelation time ("memory time") of a site's protonation state in one replica |
| N<sub>eff,r</sub> | The effective number of independent samples of replica *r*, N / (2τ) |
| w | The share of time spent in conformation A (for a two-state process, in one of its two states) |
| f<sub>A</sub>, f<sub>B</sub> | The protonated fraction in conformations A and B |
| τ<sub>relax</sub> | The relaxation time of a two-state process |
| n<sub>changes</sub> | The number of changes of state of a two-state process |
| n<sub>c</sub> | The number of changes of conformation |
| n<sub>λ</sub> | The number of changes of protonation state in a replica |
| SE<sub>slow</sub> | The standard error that a slow change of conformation adds |
| T<sub>obs</sub> | The time over which a two-state process is observed |
| T<sub>total</sub> | The total time analysed, over replicas and chains (exit rate) |
| T | In `--begin T`: the time (in ns) discarded at the start of each replica |
| *t*<sub>init</sub> | The time that a site needs to leave the starting configuration (Zuckerman, 2011) |
| pH | The acidity of the solution (−log<sub>10</sub> of the proton activity) |
| pKa | The pH at which a site is half protonated (−log<sub>10</sub> of its acid dissociation constant) |
| pK | The unit of pKa values; one pK is a factor of 10 in the acid dissociation constant |
| Asp, Glu | Aspartate, glutamate; Glu473 is the glutamate with residue number 473 |
| MD1, MD2, MD3 | The three replicas of the bundled system, named after their folders |
| ns, ps | Nanoseconds, picoseconds |
| CSV | Comma-separated values (a text table) |
| XVG | The text format of the plot files that GROMACS writes (`.xvg`, the format of the Grace plotting program) |
| GROMACS | The molecular-dynamics program that runs the constant-pH simulations |
| SciPy | A library of scientific functions for Python |
| CHARMM36, Amber, OPLS-AA/M | Force fields, the parameter sets of a simulation |
| phbuilder | The program that prepares constant-pH simulations for GROMACS (1.5 is its version) |
| NIST/SEMATECH e-Handbook | The e-Handbook of Statistical Methods of the US National Institute of Standards and Technology (NIST) and SEMATECH, a consortium of semiconductor manufacturers |
| SI | Supporting Information (of a paper) |
| §, eq, Table | Section, equation and table of the cited paper |
| et al. | And co-authors |

## In short

1. **Run independent replicas** at the pH of interest: at least three, more
   when a conclusion rests on a residue near its pKa, the pH at which it is
   half protonated (see
   [How many replicas](#how-many-replicas)). Prepare each one as a
   simulation of its own, so that the replicas are independent samples.
2. **Look at the running fractions** of each replica (the convergence plots)
   and discard a start that drifts with `--begin` (see
   [Discarding the start](#discarding-the-start)).
3. **Take each replica's fraction and average the replicas, weighted
   equally**: the standard error is s / √n, with s the standard deviation of
   the fractions of the n replicas.
4. **Report the 95 % confidence interval from Student's t distribution**,
   clipped to [0, 1], not
   ± 1 standard error: with three replicas, ± 1 SE covers the true value only
   58 % of the time.
5. **Read the sampling checks** before trusting an interval: a residue that
   never changed state has no interval at all, and replicas that disagree more
   than their own sampling explains point to a slow process (see
   [Sampling checks](#sampling-checks)).
6. **Keep the systematic errors in mind**: the replicas share the force field,
   the reference values and the estimator, so their spread cannot show these
   (see [Precision and accuracy](#precision-and-accuracy)).

## Mean, standard error and 95 % interval

For each residue, let x<sub>r</sub> be its protonated fraction in replica *r*
(see [Protonation states](protonation-states.md)). Replicas where x<sub>r</sub>
is undefined are left out, and *n* is the number of replicas left. Then

- mean: x̄ = (1/n) Σ<sub>r</sub> x<sub>r</sub>, with Σ<sub>r</sub> the sum
  over replicas;
- standard error: SE = s / √n, with s the standard deviation of the
  x<sub>r</sub> computed with n − 1 in the denominator;
- degrees of freedom: n − 1;
- 95 % confidence interval: x̄ ± t(0.975, n − 1) · SE, with t(0.975, n − 1)
  the 97.5th percentile of Student's t distribution with n − 1 degrees of
  freedom, computed by the SciPy library (Virtanen et al., 2020).

With few replicas, t is much larger than the 1.96 of the normal
distribution:

| Replicas (n) | 2 | 3 | 4 | 5 | 10 | 30 |
|---|---|---|---|---|---|---|
| t(0.975, n − 1) | 12.71 | 4.30 | 3.18 | 2.78 | 2.26 | 2.05 |

This is the coverage factor *k*, the number of standard errors on each side of
the interval, that Grossfield et al. (2019, §7.2 and §7.5) prescribe for a
95 % interval; their Table 1 starts at n = 6 (k = 2.57), and
the same rule gives 4.30 at n = 3. The usual error bars cover the true average
much less often than their look suggests. For replica values drawn from a
normal distribution, the chance that each interval contains the true average
is:

| Interval | n = 3 | n = 5 | n = 10 |
|---|---|---|---|
| x̄ ± 1 SE | 58 % | 63 % | 66 % |
| x̄ ± 1 SD (s) | 77 % | 91 % | 99 % |
| x̄ ± 1.96 SE | 81 % | 88 % | 92 % |
| x̄ ± t(0.975, n − 1) SE | 95 % | 95 % | 95 % |

(the probability that Student's t with n − 1 degrees of freedom lies within
± k, with k = 1, √n, 1.96 and t(0.975, n − 1)). The bar charts therefore
draw the 95 % interval (`--fraction-error-bars ci95`, the default);
`--fraction-error-bars se` draws ± 1 SE, the bars of version 0.3.

**The interval is clipped to [0, 1]**, the range of a fraction. With few
replicas x̄ ± t · SE often reaches below 0 or above 1: with three replicas
0.948, 0.296 and 0.594 (Glu473, a glutamate of the bundled system) it is
[−0.20, 1.42].
Values outside [0, 1] are impossible, and cutting them off cannot exclude the
true fraction, which lies in [0, 1]: if it is inside the raw interval, it is
inside the clipped one. So the clipped interval keeps the 95 % coverage and
only drops impossible values. A clipped [0, 1] says plainly that the replicas
do not pin the fraction down. The tables flag every clipped interval
(`ci95_clipped`), and the raw one can be rebuilt as `proton_avg` ±
t(0.975, n − 1) · `proton_se` (the columns of x̄ and SE).

**The interval is not estimable for a residue that never changed state** in
any replica. Its fraction is then 0 or 1 in each replica, and three replicas
that agree give a standard error of 0. That does not mean the fraction is
known precisely: as Zuckerman (2011) puts it, "without transitions, most
algorithms have no information about relative populations". The standard
error is kept, but the interval is left empty, in the tables and in the bar
charts (see [Sampling checks](#sampling-checks)). 38 of the 77 residues of the
bundled system are in this case.

Grossfield et al. (2019, §7.2) note that intervals built from a coverage factor
can cross a physical limit, and suggest a bootstrap for such observables. With
3 to 5 replicas a percentile bootstrap is no remedy: with three replicas its
95 % interval is just the lowest to the highest replica value, which contains
the true mean only about three times in four.

With a single replica there are no degrees of freedom: the standard error and
the interval are undefined, and the run says so.

## Why replicas, and not frames

If the frames of a replica were independent, a fraction x from N frames would
have the binomial standard error √(x(1 − x) / N): 0.007 for x = 0.6 and
5000 frames. Glu473 (x̄ = 0.61, about 5000 frames per replica) has a standard
error over its three replicas of 0.188, 27 times more. The frames are not independent: a residue that is protonated now
is very likely still protonated 100 ps (picoseconds) later.

**Errors from inside one replica are lower bounds.** Each replica's memory
time τ, the integrated autocorrelation time of the site's protonation state
(see
[Sampling inside one replica](protonation-states.md#sampling-inside-one-replica)),
turns its N frames into about N / (2τ) independent samples, and so predicts how
much its fraction should scatter. The replicas scatter more than that: in the
bundled system, for the seven residues whose average lies between 0.1 and 0.9,
the variance of the replica fractions is 1.1 to 4.2 times what their τ
predicts (median 1.6; the `variance_ratio` column). The usual cause is a
process slower than τ that each replica samples only a few times, such as a
change of conformation that makes the residue easier or harder to protonate
(Shi, Wallace & Shen, 2012, give the theory of such coupled equilibria).

Picture a residue that is protonated 75 % of the time in conformation A and
25 % in conformation B. λ, the coordinate of λ-dynamics that moves between
0 (protonated) and 1 (deprotonated), flips quickly in both, so τ is short and
each replica looks well sampled. But the fraction is x = w f<sub>A</sub> +
(1 − w) f<sub>B</sub>, with f<sub>A</sub> and f<sub>B</sub> the fractions in
A and B and w the share of time spent in A; w is set by the rare changes of
conformation. An ideal two-state process that spends a share w of its time
in one state and changes state n<sub>changes</sub> times gives w a standard
error of about 2w(1 − w) / √n<sub>changes</sub> (with relaxation time
τ<sub>relax</sub>, its variance is 2τ<sub>relax</sub>w(1 − w) / T<sub>obs</sub> over a time
T<sub>obs</sub>, in which it changes state about
n<sub>changes</sub> = 2T<sub>obs</sub> w(1 − w) / τ<sub>relax</sub> times). Applied to the
conformations, this adds

  SE<sub>slow</sub> ≈ |f<sub>A</sub> − f<sub>B</sub>| · 2w(1 − w) / √n<sub>c</sub>,

with n<sub>c</sub> the number of changes of conformation: 0.125 for
w = 0.5 and four changes per replica, however often λ flips. Only the spread
between replicas shows this term, and only if the replicas visit both
conformations.

**Counts of changes of state are an even poorer guide.** The same two-state
result, applied to λ itself, gives 2x(1 − x) / √n<sub>λ</sub> from the n<sub>λ</sub>
changes of state of a replica; Donnini et al. (2011, SI §1.4) derive a
Bayesian error from the same counts. In the bundled system, written every
100 ps, the replicas of the same seven residues scatter 4 to 43 times more in
variance than these counts predict (median 13), and the counts themselves depend on how often λ
was written (see
[Sampling inside one replica](protonation-states.md#sampling-inside-one-replica)).
The tool therefore reports changes of state as counts only.

**Replicas are weighted equally**, whatever their length: each counts once,
and SE = s / √n is the standard error that matches these weights. The analysis
scripts of the constant-pH tutorial of the molecular-dynamics program GROMACS
(`analyze_titration.py`) and of
Buslaev et al. (2022, `get_s.py` in their Supporting Information) also average
the fractions of the replicas. Pooling the frames of all replicas instead
would weight each replica by its length: for Glu473 it gives 0.647 instead of
0.613, because the longest replica, MD1 (named after its folder), is mostly
protonated. When the
replicas differ in length the run prints a note; check in the convergence
plots that the shorter replicas have converged.

## How many replicas

The interval shrinks with more replicas in two ways: SE falls as 1 / √n, and
t falls too. For the same spread s of the replica values, the half-width
t · s / √n is 2.48 s with three replicas, 1.24 s with five and 0.72 s with ten:
going from three to five replicas halves the interval. More replicas also make
the sampling checks more reliable.

From 100 replicas of each of two systems, a peptide and a protein complex,
Knapp, Ospina & Deane (2018) conclude for molecular dynamics in general that
"a good rule of thumb is to perform a minimum of five to 10 replicas"; they
also found a "misleading" good agreement between short replicas that had not
yet sampled enough. Three replicas are a minimum (with two, t(0.975, 1) is
12.7); use more when a conclusion rests on one residue near its pKa.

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
same way from x<sub>rc</sub>, and reported as `{X}_avg` and `{X}_se` for
chain X; the
per-chain bar charts draw each chain's own 95 % interval.

### Chain-difference test

A chain *c* is compared with the mean of the other chains in each replica:

  d<sub>r</sub> = x<sub>rc</sub> − mean<sub>c′ ≠ c</sub> x<sub>rc′</sub>,

with *c*′ running over the other chains. Over the *m* replicas where
d<sub>r</sub> is defined, with mean d̄, standard deviation s<sub>d</sub> and
standard error SE(d) = s<sub>d</sub> / √m, chain *c* is flagged when both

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
how often it could leave its state: with no exit in a total time
T<sub>total</sub> analysed (over replicas and chains), the rate is below
−ln(0.05) / T<sub>total</sub> ≈ 3 / T<sub>total</sub> at 95 %, the "rule of
three" (Hanley & Lippman-Hand, 1983). For the bundled system, T<sub>total</sub>
is 1480 ns (nanoseconds): fewer than one exit per 490 ns.

**Effective samples over replicas.** A fraction is the average of a 0/1
state, so N independent frames would give it a variance x̄(1 − x̄) / N.
Turning this around, `n_eff_replicas` = x̄(1 − x̄) / SE² counts how many
independent samples the scatter of the replicas corresponds to: the effective
sample size of Zhang, Bhatt & Zuckerman (2010, eq 3) for one run, times the n
replicas, and the "separate (albeit crude) estimate of the number of
independent samples" of Grossfield & Zuckerman (2009, §2.4), there from the
squared ratio of the variance of all data to the variance of the means. For 0.2, 0.4 and 0.6 it is 0.24 / (0.04 / 3) =
18. Grossfield & Zuckerman (2009) warn that with an effective sample size of
"∼20 or less, both the overall sampling quality and the sample-size estimate
itself must be considered suspect", hence the flag at 20. With three
replicas, the estimate is itself rough: 80 % of the time it lies between 0.4
and 9.5 times the true value, so a residue with 20 true samples is flagged
37 % of the time, and one with 10 passes 39 % of the time. It is a warning,
not a verdict. It is undefined when the replicas agree exactly.

**Slow modes.** Each replica's τ predicts how much its fraction should
scatter: f<sub>r</sub>(1 − f<sub>r</sub>) / N<sub>eff,r</sub>, with
f<sub>r</sub> the fraction of replica *r* (x<sub>r</sub> above) and
N<sub>eff,r</sub> = N / (2τ) its number of independent samples from τ.
`variance_ratio` divides the observed variance s² of the replica fractions by the average of these predictions: about 1 when
the replicas agree as well as their τ says, larger when something slower
than τ separates them, such as a conformational change that each replica
samples differently (see [Why replicas, and not frames](#why-replicas-and-not-frames)).
`slow_modes` flags a ratio above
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
sampling". Even an ideal double well leaves some frames between 0.2 and 0.8:
see [What the cutoffs count](protonation-states.md#what-the-cutoffs-count).

In the bundled system: 38 residues never changed state; Glu75 and Glu78
changed state once in every replica; Asp333 and Glu473 have few samples
(n_eff_replicas 14.6 and 6.7); Glu341, Glu445 and Glu473 show slow modes;
and Glu472 is unassigned in 44 % of the frames of replica MD2.

## Convergence

The convergence curves show how the mean over replicas would have looked had
the simulations stopped earlier:

1. each replica's running protonated fraction (with `--chains`, the mean of
   its chains' running fractions) is taken against the time elapsed since the
   replica's first frame; with `--begin T`, which drops the first T ns of
   each replica (see [Discarding the start](#discarding-the-start)), the
   running fraction starts at the first frame kept, and the time still
   counts from the replica's first frame, so the curves start at T;
2. the curves are compared at the elapsed times of the shortest replica: each
   replica contributes its value at its last frame at or before each time
   (none before its first frame kept), so replicas written at different
   spacing are aligned;
3. at each time, the mean and standard error are computed over the replicas
   whose running fraction is defined, *n* of them (the `n_replicas` column of
   the CSV, comma-separated values, file), with the standard error undefined
   where n < 2.

The convergence plots draw each replica's running fraction under the average,
and the convergence table gives it, one column per replica: with three
replicas, a band of ± 1 standard error covers only about 58 % of the cases,
and the replicas themselves show which one, if any, stands apart. Grossfield
et al. (2019) advise that "especially for a small number of independent
measurements (n < 10), authors should consider plotting all of the points
instead of an average with error bars". `--convergence-spread se` draws the
band of version 0.3 instead.

The dashed line is the average over the full runs, the value of the bar chart.
When the replicas have the same length, the curve ends on it; otherwise the
longer replicas are cut at the end of the shortest, and the gap shows how much
their later frames change the result.

The per-chain curves (`--chain-plots separate` or `both`) are computed in the
same way from each chain alone.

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
rest. Times and frame numbers stay those of the XVG files, the text files that
GROMACS writes. Discarding has a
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

## Precision and accuracy

The 95 % interval says how precisely the replicas determine the fraction that
this model gives. Errors that are the same in every replica do not spread the
replicas, so no interval contains them:

| Source | How large | Where to look |
|---|---|---|
| The cutoffs 0.2 and 0.8, which count the frames of each well rather than the end states | In the bundled system, the cutoffs 0.1 and 0.9 change the log<sub>10</sub> odds of a fraction, in pK units, by 0.05 (median) and at most 0.30 | `cutoff_shift`; [Sensitivity to the cutoffs](protonation-states.md#sensitivity-to-the-cutoffs) |
| The correction potential calibrated on a reference compound | Simulated tripeptides reproduce their reference pKa within 0.08 pK with CHARMM36 (Aho et al., 2022, Table 1) and within 0.21 pK with the Amber and OPLS-AA/M parameters (Aho, 2026, Table 1) | the calibration of your force-field files |
| The force field and the model | Root-mean-square error against experimental pKa values of six proteins: 0.90 (CHARMM36) to 1.18 (OPLS-AA/M) pK (Aho, 2026) | — |
| The reference pKa values | Experimental values for model compounds, such as the histidine tautomers of Tanokura (1983) | your force-field files |
| The histidine tautomers of phbuilder 1.5's Amber files | None for a free histidine; up to 0.39 pK where the protein favours one tautomer | [Which tautomer is which](protonation-states.md#which-tautomer-is-which) |

Only a comparison with experiment, or with another model, can show these.

## From a fraction to a pKa

The tool reports protonated fractions at the simulated pH. A residue that
follows the Henderson–Hasselbalch equation with a Hill coefficient of 1 has
an apparent pKa of pH + log<sub>10</sub>(x / (1 − x)) at that pH. To turn the
interval into one for the pKa, transform its two ends, not the standard
error: the transformation is not linear. An end at 0 or 1 gives no bound on
that side, only a one-sided one. Coupled sites need not follow a Hill
coefficient of 1, and then a single pH cannot give their pKa. Computing this
in the tool, with the simulated pH as an input, is left to a later version.

## What the tool does not offer, and why

- **An error from the changes of state inside one replica**, such as the
  transition counts of Donnini et al. (2011, SI §1.4): far too small on real
  trajectories (median 13 times in variance in the bundled system), and
  dependent on how often λ was written (see
  [Why replicas, and not frames](#why-replicas-and-not-frames)). The counts
  are reported, as counts.
- **An error from τ inside one replica** as the uncertainty: a lower bound
  (median 1.6 times too small in variance in the bundled system), and fragile
  when a replica spans fewer than about 50 τ. τ is reported as a diagnostic,
  and feeds the `slow_modes` check.
- **A bootstrap over three to five replicas**: its 95 % interval is the range
  of the replica values, which covers the true mean about three times in four
  with three replicas.
- **The pKa at the simulated pH**: see
  [From a fraction to a pKa](#from-a-fraction-to-a-pka).

The [references](README.md#references) list the sources.

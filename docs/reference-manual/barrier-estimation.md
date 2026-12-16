# Barrier estimation

Every titratable site of a constant-pH run spends part of its time at
fractional charge, between its protonated and deprotonated states. Some of
that is normal. Too much means the site's double-well barrier is too low for
its environment. constant-ph-utils 0.5 judges each site against a
**reference site**, the same residue alone in water, and predicts the barrier
that would bring it back in line.

This page explains the theory: the potentials, the reference site
(`constant_ph_utils.barrier.ReferenceSite`), reweighting to other barriers
(`constant_ph_utils.barrier.reweight`), the verdict and predicted barrier of
each site (`check_site`, `calibrate_k`, `predict_barrier`), sites trapped
in one stretch, the search across rounds (`constant_ph_utils.barrier_record`)
and the limits of it all. The command `cph-barrier` runs them, round
after round ([user guide](../user-guide/barrier.md)). The sources are in the
[references](README.md#references).

## Symbols and abbreviations

| Symbol or abbreviation | Meaning |
|---|---|
| λ | The λ coordinate of λ-dynamics: 0 is the protonated state and 1 the deprotonated state of a single-λ site; a histidine has one λ per state |
| λ<sub>1</sub>, λ<sub>2</sub>, λ<sub>3</sub> | The three λ of a histidine, one per state |
| site, single-λ site | One titratable residue in one chain; a single-λ site (Asp, Glu, Lys, Arg) has one λ |
| clean state | The state of a frame when it is assigned: protonated (λ < 0.2) or deprotonated (λ > 0.8) for a single-λ site, state *k* on (λ<sub>*k*</sub> > 0.8) for a histidine |
| unassigned share | The share of frames with no clean state: the time the site spends at fractional charge |
| population | The share of one clean state among the assigned frames |
| B | The barrier of the double well, set per site in the mdp file (the run parameters of GROMACS) |
| V<sub>dw</sub>, V<sub>pH</sub> | The double-well potential and the pH term of a λ coordinate |
| E<sub>*k*</sub> | The energy of coordinate *k* of the reference site: V<sub>dw</sub> + V<sub>pH</sub> + its tilt |
| *t*, *t*<sub>*k*</sub> | The tilt of a λ coordinate: an energy *t* λ that rises in a straight line with λ |
| *a* | A width parameter of the double well, fitted by GROMACS for each barrier; the pH term steps at 2*a* or 1 − 2*a* |
| pKa | The pH at which a site is half protonated; the reference pKa of a coordinate is that of the residue alone in water |
| R, T, kT | The molar gas constant, the reference temperature (K, kelvin) and their product, 2.494 kJ/mol at 300 K |
| *h* | The spacing of the λ grid on which the shares are computed |
| B<sub>0</sub> | The barrier a replica was simulated with |
| *N*, *w* | The number of frames of a replica, and the weight of one frame when it is reweighted |
| ΔU | The change of a frame's double wells and pH terms from B<sub>0</sub> to another barrier |
| kish_neff | Kish's effective sample size divided by the number of frames, (Σ*w*)<sup>2</sup> / (*N* Σ*w*<sup>2</sup>): the fraction of frames that effectively remain after reweighting |
| CV | The coefficient of variation of the weights: their standard deviation over their mean |
| *r*, *n* | A replica, and the number of replicas |
| *f*<sub>*r*</sub>, A<sub>*r*</sub> | The unassigned share of replica *r*, and its allowance: the share it may show at its barrier |
| K | How much more time at fractional charge than its reference site an ordinary site may show |
| excess, SE | The mean over replicas of *f*<sub>*r*</sub> − A<sub>*r*</sub>, and its standard error |
| *t* | The one-sided 95 % point of Student's t with *n* − 1 degrees of freedom: 2.92 for three replicas |
| MAD | The median absolute deviation: the median distance of values from their median |
| B<sub>N</sub> | The data reach: the highest barrier at which every replica keeps a kish_neff of at least 10 % |
| round | One set of replicas, all simulated with the same barriers |
| B<sub>fail</sub>, B<sub>pass</sub> | The highest barrier at which a site failed, and the lowest at which it passed, among the results in use |
| Cβ, Å | The first carbon of a side chain; ångström, 0.1 nm |
| kJ/mol | Kilojoules per mole |
| ns | Nanoseconds |
| GROMACS | The molecular-dynamics program that runs the constant-pH simulations; 2021-beta1 is the version of its constant-pH code that constant-ph-utils follows |
| DLMF | The NIST Digital Library of Mathematical Functions (NIST: the US National Institute of Standards and Technology) |

## The question

A site at fractional charge is neither protonated nor deprotonated, so it
does not count towards either state (see
[Protonation states](protonation-states.md)). Every site passes through such
frames when it changes state, and a site changes state often when its two
states are close in free energy. How much time in between is normal depends
on three things:

- **the barrier**: a lower barrier is crossed more often, and the site
  spends more time on it;
- **the populations**: a site at 50/50 crosses more often than one at 99/1;
- **the distance between the pKa and the pH**, explained below.

So no single threshold can judge every site. A Glu at 50 % may spend 14 % of
its time in between at one pH and 4 % at another, with nothing wrong in
either case. The reference site gives each site its own yardstick.

## The two potentials that depend on the barrier

Each λ coordinate of a site feels the force field, a correction potential
fitted on the residue in water, and two potentials of its own, computed by
GROMACS 2021-beta1 (`constant_ph.cpp`) and by
`constant_ph_utils.potentials` (Aho et al., 2022, reference 1):

- the **double well** V<sub>dw</sub>(λ): two wells, at λ = 0 and 1, with the
  barrier B between them, and walls that keep λ near [0, 1];
- the **pH term** V<sub>pH</sub>(λ): a smooth step of height
  R T ln(10) (pKa − pH). It is 0 in the protonated well and adds that height
  in the deprotonated one, so it sets how much the pH favours one state.

Both depend on the barrier: the double well directly, and the pH term
through the position of its step, 2*a* inside the well the pH favours, with
*a* a width of the wells that GROMACS fits to the barrier. The correction
potential, the force field and the charge buffer do not depend on the
barrier.

![The double well and the pH term](figures/barrier-potentials.png)

*(a) The double well at 5, 7.5 and 10 kJ/mol: its wells sit at λ = 0 and 1,
and the barrier between them sets how high λ must climb. (b) A Glu (reference
pKa 4.25) at pH 6: the pH term (orange) steps down by 10 kJ/mol at
λ = 0.913, just inside the deprotonated well, and the sum (blue) makes the
deprotonated state 10 kJ/mol more stable. The grey band is the unassigned
region, between the cutoffs 0.2 and 0.8.*

constant-ph-utils computes both potentials as GROMACS does, in single
precision, and its tests compare them with the GROMACS code itself, compiled
from its source: they agree within 2 × 10<sup>−5</sup> kJ/mol.

## The reference site

The reference site is the same residue alone in water, at a reference
barrier of 7.5 kJ/mol, the default barrier of GROMACS and the one of
Buslaev et al. (2022, reference 2). In water the correction potential cancels
the force field of the residue, so each λ coordinate *k* feels only

  E<sub>*k*</sub>(λ) = V<sub>dw</sub>(λ) + V<sub>pH</sub>(λ) + *t*<sub>*k*</sub> λ.

The last term is the **tilt**: an energy that rises in a straight line with
λ. It stands for the protein. GROMACS changes a site's charges in a straight
line with λ, so the electrostatic energy of the site in a fixed environment
also changes in a straight line with λ: a tilt (reference 1). The tilt is fitted so that
the reference site has the same populations as the site in the protein.

![The reference site of a Glu at pH 6](figures/barrier-reference-site.png)

*(a) A Glu at pH 6 is 97 % deprotonated in water (dashed). A tilt of
9.68 λ kJ/mol (orange) brings it to 50/50 (blue). (b) The probability of
each λ for a Glu at 50 %, at pH 4.5 (orange) and pH 6 (blue), on a
logarithmic scale: the unassigned share is the area in the grey band.*

The probability of a value of λ is the Boltzmann factor
exp(−E/kT). Its integral over each region gives the share of protonated,
deprotonated and unassigned frames. The **reference unassigned share** is
what a site with those populations would show if its environment acted on it
as a fixed environment does. A site that shows much more is in an environment
that responds to its charge, for example by moving a nearby side chain or
water, and that response lowers its effective barrier. Raising the barrier is
the only setting GROMACS offers to compensate for it.

Why a response lowers the barrier: when the environment adjusts to the
charge, the free energy of charging is no longer a straight line in λ but
bends down, by an amount that grows with how strongly the surroundings
fluctuate (the linear-response picture of Levy, Belhadj and Kitchen, 1991,
reference 38). A downward bend is largest in the middle, at the top of the
barrier, so the site sees a lower barrier than the one set. Multisite
λ-dynamics corrects the same bend with quadratic biases fitted to each site
(Hayes et al., 2017, reference 10); GROMACS has only the barrier.

## Why the reference share depends on pKa − pH

The pH term is a **step**, but the tilt that compensates it is a **line**.
For the Glu at pH 6 the step lowers the deprotonated well by 10 kJ/mol. To
bring the two wells level, the tilt must raise λ = 1 by about as much, and
being a line it also raises the barrier top, at λ = 0.5, by half of it. The
barrier seen from the wells grows from 7.5 to about 12.5 kJ/mol (figure
above, panel a), and the site spends less time in between.

The farther the pKa from the pH, the bigger the step and the tilt, and the
smaller the reference unassigned share:

![The reference unassigned share](figures/barrier-reference-share.png)

*(a) A site at 50 %: the reference unassigned share against the distance
between the pH and the reference pKa, at three barriers. At pKa = pH the
pH term vanishes and only the double well is left: 30 %, 17 % and 8 % at 5,
7.5 and 10 kJ/mol. (b) A Glu at 7.5 kJ/mol against its protonated population,
at pH 4.5 and pH 6: the share is largest near 50 %, and much smaller at pH 6.*

A Glu at 50 % has a reference unassigned share of 13.8 % at pH 4.5 and 3.9 %
at pH 6. On a run at pH 6, most acids sit far from their reference pKa, so
their reference shares are small.

## Histidines

A histidine has three λ, one per state (state 1 doubly protonated, states 2
and 3 the two neutral tautomers), and GROMACS holds their sum at 1. Each λ
has its own double well and pH term, with the barrier of the site and the
reference pKa of its state. State *k* is on when λ<sub>*k*</sub> > 0.8, as
for the [protonated fraction](protonation-states.md); a frame with no state on
is unassigned.

The points where the three λ add up to 1 form a triangle, with one state at
each corner. Changing state moves along an edge: from state 1 to state 2, λ<sub>1</sub>
goes from 1 to 0 while λ<sub>2</sub> goes from 0 to 1. Both cross their
double well at once, so the histidine climbs **twice** the barrier, 15 kJ/mol
at 7.5, and spends much less time in between: its reference unassigned share
is about 2 % at pH 6, against 17 % for a single λ at 50 %.

![A histidine on the plane where its three λ add up to 1](figures/barrier-histidine.png)

*(a) The probability of a histidine at pH 6 over the triangle, on a
logarithmic scale: nearly all of it sits in the three corners (inside the
dashed lines, λ<sub>*k*</sub> > 0.8), and what is left lies along the edges,
where the site changes state. (b) The energy along the change from state 1 to
state 2 (blue) against that of a single λ (orange), at a barrier of
7.5 kJ/mol.*

Each λ of a histidine gets a tilt, but only two are needed. Adding the same
amount to all three tilts adds a constant to the energy, since the three λ
add up to 1, and changes no probability. The tilt of state 1 is therefore 0,
and the tilts of states 2 and 3 are fitted to the two ratios of populations.

[The reference histidine, line by line](barrier-estimation-histidines.md)
follows one histidine of the bundled run, His559, through the code that
computes its reference share, with the numbers at every step.

## How the shares are computed

The shares are integrals of exp(−E/kT) over λ, taken on a grid of λ from
−0.3 to 1.3 with a spacing *h* of 0.0005:

- **The trapezoid rule** (DLMF, eqs 3.5.2–3.5.3, reference 26) replaces the
  curve between two grid points by a straight line. A grid point on a cutoff
  counts half in each region. Its error falls as *h*<sup>2</sup>; without the
  half weight at the cutoffs, it would fall only as *h*:

  ![Error against the grid spacing](figures/barrier-grid-error.png)

  *The protonated share of a Glu at pH 6, against a grid ten times finer
  than the default. At the default spacing the error is about 10<sup>−7</sup>
  (relative).*

- **The plane of a histidine** is summed as a convolution of its three
  one-coordinate factors, read where their λ add up to 1. All its terms are
  positive, so the sum is accurate whatever the tilts. Only that one value
  of the last convolution is computed
  ([the reference histidine, line by line](barrier-estimation-histidines.md)).
- **Fits that cannot matter are skipped.** The largest share a reference
  site can reach, over all populations, is found once by a scan of its tilts
  refined by the Nelder-Mead method (references 36 and 3). When K times that
  share, times a margin of 1.1, stays below the floor, every allowance of the
  site is the floor and no fit is needed. For a histidine at pH 6 the largest
  share is 2.1 %, so this holds up to K = 2.1.
- **The tilt** of a single-λ site is found by Brent's method (reference 27),
  which keeps the answer inside an interval that it narrows at each step. The
  two tilts of a histidine are found by least squares (SciPy, reference 3).
  Both are checked: the fitted tilts give back the populations within
  10<sup>−8</sup>.

The tests compare the shares with two independent calculations: adaptive
quadrature for a single λ, within 10<sup>−5</sup>, and a plain sum over the
plane for a histidine, within 10<sup>−4</sup> (see
[tests/README.md](../../tests/README.md)).

## What the reference site assumes

- **Water.** The reference site has no protein around it, only the tilt. An
  environment that responds to the site's charge is exactly what it is meant
  to reveal, not to model.
- **Equilibrium.** The shares are those of a site that has sampled its two
  states long enough. A site trapped in one state shows few unassigned frames
  for a reason that has nothing to do with its barrier.
- **One site at a time.** Neighbouring sites that change state together are
  not modelled.
- **Conventions.** The reference barrier (7.5 kJ/mol) and the cutoffs (0.2
  and 0.8) are choices, not results. A population of 0 or 1 would need an
  infinite tilt, so populations are kept between 10<sup>−4</sup> and
  1 − 10<sup>−4</sup>.

## Reweighting to other barriers

A replica run at one barrier, B<sub>0</sub>, also tells what the site would do
at another barrier B, without a new simulation. Each frame gets a weight

  *w* = exp(−ΔU/kT),

where ΔU is how much the site's double wells and pH terms change, at that
frame's λ, from B<sub>0</sub> to B (Zwanzig, 1954, reference 28). A frame in
the middle, at fractional charge, sits near the top of the barrier, so a
higher barrier lowers its weight; a frame in a well keeps nearly all of it.
The reweighted unassigned share is the weight of the unassigned frames over
the total weight, and each population is the weight of its state over the
weight of all assigned frames.

The weights are exact in equilibrium, because nothing else in the simulation
depends on the barrier. Both terms are needed: the pH term moves its step
with the barrier (see above), and weights from the double well alone get the
populations wrong.

Far from B<sub>0</sub> a few frames carry most of the weight, and the others
count for little. **kish_neff** measures how many still count. It is Kish's
effective sample size, (Σ*w*)<sup>2</sup> / Σ*w*<sup>2</sup> (Kish, 1965 and
1992, references 29 and 30), divided by the number of frames *N*. The same
formula is the usual effective sample size of reweighted samples (Kong, Liu
and Wong, 1994, reference 31). It can also be written

  kish_neff = 1 / (1 + CV<sup>2</sup>).

With equal weights, at B<sub>0</sub>, CV = 0 and kish_neff = 1: every frame
counts. As the weights spread, it falls. With CV = 3, kish_neff = 0.1: the
replica counts like a tenth of its frames.

kish_neff looks at the weights only, not at the share being estimated, so it
is a rough guide and not an error bar (Elvira, Martino and Robert, 2022,
reference 32). Here it only marks how far the frames reach (see the predicted
barrier below).

![Reweighting to other barriers](figures/barrier-reweighting.png)

*Frames drawn from three reference sites at 7.5 kJ/mol (100 000 each),
reweighted to barriers from 5 to 20 kJ/mol. (a) The reweighted unassigned
share (points) follows the exact one (lines). (b) kish_neff falls away
from 7.5. It falls faster below 7.5, where the few frames in the middle must
carry the new, larger share, than above it.*

The tests draw such frames at random and reweight them to 10, 15 and
20 kJ/mol: the shares and populations agree with the reference site at those
barriers within four standard errors. Without the pH term they do not.

**Limits.**

- **One site at a time.** The weights change one site's barrier and keep
  everything else. Two neighbouring sites that change state together may need
  to be raised together, which this does not predict.
- **What the frames saw.** Reweighting cannot show states the replica never
  visited. A site trapped in one state predicts nothing about the other.
- **No kinetics.** A higher barrier slows the changes of state: their rate falls roughly as
  exp(−(B − B<sub>0</sub>)/kT). The weights give the shares at equilibrium, not
  how long a replica needs to reach it.

## The verdict of a site

**The allowance** is the unassigned share a replica may show at its
barrier. A site whose replicas show more, on average, has a barrier too low
for its environment. Each replica *r* may show

  A<sub>*r*</sub> = max(0.05, K × the reference unassigned share at its own populations).

One replica above its allowance does not fail the site on its own: the
verdict uses the mean over replicas (below).

Each replica is judged at its own populations, because a replica at 50/50
should cross more often than one at 95/5. The floor of 0.05 lets every site
spend 5 % of its time at fractional charge: at pH 6 the reference shares of
most acids are 1 to 4 %, too strict a yardstick on their own.

**The excess** is the mean over replicas of *f*<sub>*r*</sub> − A<sub>*r*</sub>,
each replica counting the same whatever its length: the replica is the
independent unit (see [Statistics over replicas](statistics.md)). The site
passes when the excess is at most 0, and fails otherwise.

**Its standard error** is *s*/√*n*, with *s* the standard deviation of the
replicas' excesses. It comes from the replicas only. An error computed from
the frames of each replica, with their autocorrelation time, would be too
small: that time misses the slow changes of the protein that make whole
replicas disagree (see
[Sampling inside one replica](protonation-states.md#sampling-inside-one-replica)).
constantph-barrier-setup took the larger of the two; on the bundled run that
changed no verdict and no predicted barrier, only made some intervals wider.

**Clear or borderline.** A verdict is clear when the excess is more than
*t* × SE from 0, and borderline otherwise. A clear verdict can overturn
earlier rounds, a borderline one cannot, so the level is 95 % (*t* = 2.92 for
three replicas). constantph-barrier-setup used 90 % (*t* = 1.89); the option
`--clear-level 0.90` will reproduce it.

## K, from the run's ordinary sites

K says how much more fractional charge than its reference site an ordinary
site of this protein shows. It is measured on the run itself, on its
**healthy** sites: single-λ sites with at least two replicas that agree
(their protonated shares within 0.10, their unassigned shares within 0.15),
between 2 % and 98 % protonated and below 50 % unassigned.

For each healthy site, *r* is its mean unassigned share over its mean
reference share. K is the point that 95 % of the healthy sites stay below,
computed robustly (references 33 and 34):

- on the logarithms of *r*, since ratios are skewed;
- with the median and the MAD instead of the mean and standard deviation, so
  that a failing site among the healthy ones does not move K. The MAD is
  scaled by 1.4826 to estimate a standard deviation, and K is
  exp(median + 1.645 × 1.4826 × MAD).

The range of K, from its 5 % to its 95 % point, comes from 2000 resamples of
the sites. K is not computed, and the run stops and asks for it, when:

- fewer than 10 sites are healthy, as in the bundled run at pH 6, which has
  two (Lys79 and Asp127);
- the median *r* lies outside 0.75–1.33: then the reference site does not
  describe the run's ordinary sites, and scaling it by K would hide that.

The tool never falls back to a K of its own: a K that was not measured
would decide verdicts without anyone noticing. When the run stops, give K
yourself (`--barrier-k`):

- **Best:** measure it on another run of the same system that has enough
  healthy sites, for example one at a pH nearer the pKa of its acids, and pass
  that value.
- **Otherwise,** choose it and say so wherever the results are reported. K = 1
  judges every site against its reference site itself, the strictest choice;
  a larger K tolerates more.
- **Check how much K matters.** Where K × the reference share is below
  0.05, the floor sets the allowance and K changes nothing. At a pH far from
  most pKa values this holds for most sites: in the bundled run, at K = 1.5,
  the floor sets the allowance of 74 of its 77 sites at the simulated
  barrier, and only three acids near 50 % depend on K.

## The predicted barrier

Each replica is reweighted to a grid of barriers. At each barrier the
allowance is computed again from the reweighted populations, and the excess
and its standard error follow as above.

- After a **FAIL**, the prediction is the lowest higher barrier at which the
  excess reaches 0.
- After a **PASS**, it is the lowest barrier from which every barrier up to
  the simulated one still passes: how far the barrier could come down.
- **The interval** is the same search on excess − *t* × SE and on
  excess + *t* × SE. It needs no slope and stays valid on a curved excess.
- **Each replica** also gets its own prediction. Replicas that disagree widely
  are a reason to look at the site, not only at the mean.
- **The data reach B<sub>N</sub>** is the highest barrier up to which every
  replica keeps a kish_neff of at least 10 %. The 10 % is a convention, as
  in constantph-barrier-setup, not a derived value. A replica without any clean
  frame reaches no further than the simulated barrier. A prediction above
  B<sub>N</sub> is flagged.

![The excess against the barrier for two failing sites](figures/barrier-prediction.png)

*Two sites of the bundled run (77 sites at pH 6, three replicas, the first
5 ns of each discarded). The run has two healthy sites, too few to measure K,
so K = 1.5 was chosen for illustration. It matters only for Glu364, near
50 %, whose allowance is 1.5 × 3.9 % ≈ 6 % instead of the 0.05 floor. (a) Glu364: the replicas agree, the
verdict is a clear FAIL and the interval is narrow. (b) Glu472: its replicas
predict 7.5, 14 and 9.5 kJ/mol and their mean 11.5, but the verdict
is borderline and the interval runs from 7.5 to 14.5.*

The prediction is the barrier at which the site *would* pass if only its
barrier changed. The next round checks it directly.

## Sites trapped in one stretch

The standard error of a site's excess does not grow with its unassigned
share. It grows when that share comes in **a few long stretches** instead of
many short visits. Two acids of the bundled run show the difference (after
the first 5 ns):

- **Glu364** crosses its barrier 250 to 450 times in each replica. Every
  crossing passes through fractional charge, so each replica collects many
  short visits, spread evenly over its length. The three shares agree, 21 %,
  20 % and 17 %, the standard error is 0.013, and the FAIL is clear: its
  barrier is too low for how often it crosses.
- **Glu472** never reaches its protonated state in any replica. Its
  unassigned share comes from one long stretch at intermediate λ: most of the
  first 230 ns of MD2, the first 100 ns of MD3, and none in MD1. Whether a
  replica caught such a stretch decides its share, 1 %, 43 % or 11 %, so the
  standard error is 0.128, ten times larger, and the FAIL is borderline.

![λ against time for Glu364 and Glu472](figures/barrier-trapped.png)

*λ of Glu364 (a) and Glu472 (b) in the three replicas of the bundled run, the
first 5 ns discarded; the grey band is the unassigned region. Glu364 goes
back and forth all the time; Glu472 sits in the band in one stretch at the
start of MD2 and MD3, and stays deprotonated after it.*

Three replicas that hold one or two such events cannot tell whether the
excess is real, and borderline is the right verdict. Its prediction is weak
too: reweighting tells how much a higher barrier would penalise the frames
in the band, not whether the stretch would happen again. Glu472's replicas
predict 7.5, 14 and 9.5 kJ/mol. The `no_transitions` column and the run's
messages flag such sites. Only the next round can settle them, and the record
below is built for that: a borderline result never overturns a clear one, a
borderline FAIL is raised only as far as its lowest replica asks (Glu472: one
grid step, to 8), and two borderline FAILs in a row at the same barrier count
as one clear FAIL.

## Rounds and the record

One round is not enough to set a barrier. A borderline verdict may be noise,
and a site raised from 7.5 to 12 kJ/mol may pass there while 10 would have
passed too. So the search runs in rounds, and every round is judged together
with the earlier ones. The rules are those of constantph-barrier-setup
(reference 37).

For every site the record keeps **B<sub>fail</sub>**, the highest barrier at
which it failed, and **B<sub>pass</sub>**, the lowest at which it passed. The
right barrier lies above B<sub>fail</sub> and at most at B<sub>pass</sub>. Not
every result is used:

- **(a)** A newer **clear** result wins: older results it contradicts (a FAIL
  at or above a PASS) are set aside.
- **(b)** A **borderline** result never overturns anything: if it contradicts
  a result in use, it is the one set aside.
- **(c)** A **borderline FAIL in the first round after the barrier was raised,
  or after the site was seeded**, is set aside: right after such a change the
  unassigned share is slightly too high.
- **(d)** **Two borderline FAILs in a row at the same barrier** count as one
  clear FAIL.

A site is **settled** when it passes at the lowest barrier of the grid, when
B<sub>pass</sub> is one grid step above B<sub>fail</sub>, or when it passed
and its downward prediction says one step lower would fail. Otherwise its
next barrier follows its latest prediction: down after a PASS, but above
B<sub>fail</sub>; up after a FAIL, but not beyond the data reach; and halfway
between B<sub>fail</sub> and B<sub>pass</sub> when the prediction contradicts
the record. The [user guide](../user-guide/barrier.md#how-the-next-barrier-is-chosen)
has the full table.

A failing site whose data reach no higher than its barrier cannot be
predicted. It goes up by a fixed step (5 kJ/mol), or by one grid step when a
**neighbour** changes barrier in the next round, since the change of the
neighbour may be what it needed. Two sites are neighbours when their Cβ atoms
lie within 7 Å. Cβ is close to the backbone, so this is approximate in both
directions: two long side chains (lysine, arginine) can meet with their Cβ
atoms further apart, and two sites within 7 Å can point away from each other.

Once every site has settled, or after four search rounds, the next round is
the **confirmation round**: every site runs at its B<sub>pass</sub> (or, if
it never passed, at its latest proposal), and its verdicts are final.

A **borderline FAIL** goes up less: to the lowest of its replicas' own
predictions, not to their average. Its replicas disagree, so the average can
overshoot because of one replica, and a higher barrier slows the crossings.
The next round checks the smaller raise. If it is not enough, the site fails
again and moves on. A clear FAIL moves to the average prediction, and so do
two borderline FAILs at one barrier, since they count as one clear FAIL.

On the bundled run as round 1, with K = 1.5 chosen for illustration, 70 sites
pass at 7.5 kJ/mol and are settled there. The five clear FAILs go to their
upward predictions: His559 to 9, Asp333 and Glu513 to 11, Glu364 to 11.5, and
Glu78 to 12.5 kJ/mol. The two borderline FAILs go to their lowest replica:
Glu363 to 8.5 (its replicas predict 8.5, 10 and 9), and Glu472 to 8, one grid
step, since its replica MD1 already passes at 7.5 (the others predict 14 and
9.5, and their average 11.5).

## Limits

- **The conventions decide much.** K, the floor of 0.05 and the reference
  barrier of 7.5 kJ/mol are choices, not results. On a run far from most pKa
  values the floor sets nearly every allowance (74 of 77 sites in the bundled
  run), so the verdicts there say "more than 5 % at fractional charge" more
  than they compare a site with its reference.
- **One site at a time.** A prediction changes one site's barrier and keeps
  its neighbours as they were. Two neighbouring sites that change state
  together may need to be raised together, which the prediction does not see;
  every round simulates all sites with their current barriers, so the direct
  check does.
- **Not an upper bound.** The prediction is the barrier at which the frames of
  this round would pass. A site that sampled little, or was trapped, may need
  more or less; the next round's direct check is what counts.
- **Slower crossings.** A higher barrier slows the changes of state, roughly as
  exp(−(B − B<sub>0</sub>)/kT): 2.5 kJ/mol more makes them about 2.7 times
  rarer at 300 K. Replicas at raised barriers need to be long enough to cross.
- **The validated range.** The published constant-pH studies with GROMACS used
  barriers of 5 to 7.5 kJ/mol: 5.0 for all-atom and 7.5 for coarse-grained
  simulations (Aho et al., 2022, reference 1), 7.5 for single-site and 5 for
  multisite groups (Buslaev et al., 2022, reference 2), and 5.0 in the
  force-field benchmark of Aho (2026, reference 19). Barriers above 7.5 kJ/mol
  have not been validated against experiment.

The figures on this page are computed with constant-ph-utils by
`figures/barrier_figures.py`; the record of the bundled run, by
`cph-barrier` with `--barrier-k 1.5`.

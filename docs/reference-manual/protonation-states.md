# Protonation states

Each frame of a λ trajectory, the time series of a residue's λ coordinate, is
classified as protonated, deprotonated or unassigned, as in Aho et al. (2022),
eqs 18–19 (see the [references](README.md#references)). constant-ph-utils
reports the **protonated** fraction, one minus the deprotonated fraction
S<sup>deprot</sup> of the paper.

## Symbols and abbreviations

| Symbol or abbreviation | Meaning |
|---|---|
| λ (lambda) | The λ coordinate of λ-dynamics, which moves between 0 (the protonated state) and 1 (the deprotonated state) for a single-site residue; a histidine has one λ per state |
| x | The protonated fraction of a residue in one replica; a replica is an independent simulation of the same system |
| f | A protonated fraction, as x |
| N<sub>prot</sub>, N<sub>deprot</sub> | The numbers of protonated and deprotonated frames |
| *k*, N<sub>k</sub> | A histidine state (1, 2 or 3), and the number of frames in which state *k* is on (N<sub>1</sub>, N<sub>2</sub>, N<sub>3</sub>) |
| S<sup>deprot</sup>, S<sup>deprot</sup><sub>macro</sub> | The deprotonated fraction of Aho et al. (2022), and the macroscopic deprotonated fraction of a histidine (their eq 19) |
| τ | The integrated autocorrelation time ("memory time") of a site's protonation state in one replica |
| ρ(t) | The autocorrelation of the protonation state between assigned frames *t* apart (the lag *t*) |
| Σ<sub>t≥1</sub> | The sum over the lags *t* = 1, 2, … |
| N | The number of assigned frames |
| N<sub>eff</sub> | The effective number of independent samples, N / (2τ) |
| pH | The acidity of the solution (−log<sub>10</sub> of the proton activity) |
| pKa | The pH at which a site is half protonated (−log<sub>10</sub> of its acid dissociation constant) |
| pK | The unit of pKa values; one pK is a factor of 10 in the acid dissociation constant |
| R, T | In RT ln(10): the gas constant and the absolute temperature |
| *a* | A width parameter of the GROMACS double-well potential of λ (Aho et al., 2022, SI Table S1) |
| kJ/mol | Kilojoules per mole |
| K | Kelvin (temperature) |
| ns, ps | Nanoseconds, picoseconds |
| Asp, Glu, Lys, Arg, Cys, Tyr | Aspartate, glutamate, lysine, arginine, cysteine, tyrosine; Asp333 is the aspartate with residue number 333 |
| HSP, HSE, HSD (CHARMM); HIP, HIE, HID (Amber) | The histidine forms: doubly protonated (HSP/HIP); neutral with the hydrogen on Nε (HSE/HIE); neutral with the hydrogen on Nδ (HSD/HID) |
| Nδ, Nε (Nδ1, Nε2) | The two nitrogen atoms of the imidazole ring of histidine |
| `HSPT`, `HIPT` | phbuilder's names of the titratable histidine, for CHARMM and for Amber |
| CHARMM, Amber | Force fields, the parameter sets of a simulation |
| phbuilder | The program that prepares constant-pH simulations for GROMACS (1.5 is its version) |
| GROMACS | The molecular-dynamics program that runs the constant-pH simulations |
| MD2, MD3 | Replicas of the bundled system, named after their folders |
| CSV | Comma-separated values (a text table) |
| NPZ | NumPy's archive of arrays (`.npz`); NumPy is the numerical library of Python |
| API | Application programming interface: here, the Python functions and classes of the package |
| FE | Free energy, in the quotation of Speranza et al. (2026) |
| S | The unprotonated fraction, in the quotation of Huang, Harris & Shen (2018) |
| SI | Supporting Information (of a paper) |
| eq, eqs, Fig., Table, § | Equation(s), figure, table and section of the cited paper |
| et al. | And co-authors |

## Single-site residues

A single-site residue (Asp, Glu, Lys, Arg, Cys, Tyr: aspartate, glutamate,
lysine, arginine, cysteine, tyrosine) has one λ coordinate,
with λ = 0 the protonated and λ = 1 the deprotonated state. In each frame it
is:

- **protonated** if λ < 0.2;
- **deprotonated** if λ > 0.8;
- **unassigned** otherwise. Unassigned frames are not counted.

The thresholds are strict: λ = 0.2 or 0.8 exactly is unassigned. λ can go
slightly beyond 0 and 1; such frames count as protonated or deprotonated.

The protonated fraction of the residue in one replica is

  x = N<sub>prot</sub> / (N<sub>prot</sub> + N<sub>deprot</sub>),

the share of protonated frames among the assigned ones, with
N<sub>prot</sub> and N<sub>deprot</sub> the numbers of protonated and
deprotonated frames.

## Histidines

A histidine has three λ coordinates, one per state, in the order of the
force-field files of phbuilder, the program that prepares constant-pH
simulations for GROMACS (`lambdagrouptypes.dat` for the CHARMM force field,
`amber14sb-lambdagrouptypes.dat` for Amber; phbuilder 1.5). State 1 is the
doubly protonated form in both; the two neutral tautomers come in opposite
orders (see [Which tautomer is which](#which-tautomer-is-which)). `HSPT` and
`HIPT` are phbuilder's names of the titratable histidine, and Nδ and Nε are
the two nitrogen atoms of its imidazole ring:

| State | CHARMM (`HSPT`) | Amber (`HIPT`) |
|---|---|---|
| 1 | HSP: doubly protonated, charged | HIP: doubly protonated, charged |
| 2 | HSE: neutral, proton on Nε | HID: neutral, proton on Nδ |
| 3 | HSD: neutral, proton on Nδ | HIE: neutral, proton on Nε |

A state is **on** in a frame when its λ > 0.8. With N<sub>k</sub> the number of
frames in which state *k* is on, the protonated fraction is

  x = N<sub>1</sub> / (N<sub>1</sub> + N<sub>2</sub> + N<sub>3</sub>),

one minus the macroscopic deprotonated fraction
S<sup>deprot</sup><sub>macro</sub> of eq 19. Frames with no state on are not
counted. The fraction depends only on state 1, the doubly protonated form:
which neutral tautomer is state 2 or 3 does not change it.

### Which tautomer is which

phbuilder 1.5's README and `ffield/README.md` give the order HSP/HIP,
HSE/HIE, HSD/HID for both force fields. The table above follows the
parameter files instead, where each state is defined only by its charges: in
`amber14sb-lambdagrouptypes.dat`, state 2 has the ring charges of HID (a
hydrogen on Nδ, none on Nε) and state 3 those of HIE. The ring charges of
every state equal those of the matching residue in the force field's own
residue library (`aminoacids.rtp` for Amber, `merged.rtp` for CHARMM); in the
Amber file the backbone keeps the charges of HIP in every state.
constant-ph-utils names the states by these charges, never by printed labels.

Both files give state 2 the reference pKa 6.53 and state 3 6.92 (a pKa is the
pH at which a site is half protonated). These are the
microscopic pKa values that Tanokura (1983) measured for
N<sup>α</sup>-acetyl-L-histidine methylamide: 6.53 for the tautomer with its
hydrogen on Nε2 and 6.92 for the one with its hydrogen on Nδ1, so that 71 % of
the neutral form carries the hydrogen on Nε2 and 29 % on Nδ1 (Nε2 and Nδ1
are the full names of Nε and Nδ). Therefore:

- in the CHARMM file, 6.53 goes with HSE, as Tanokura measured;
- in the Amber file, 6.53 goes with HID: the pairing is inverted, and the
  reference compound favours the tautomer with its hydrogen on Nδ, about
  71 : 29, if its correction potential was calibrated on these values.

Aho et al. (2022, Table 1 and Fig. 3) and Aho (2026, Table 1) print
"HSD 6.53" and "HSE 6.94" (Tanokura's value is 6.92), and the caption of the
2022 Fig. 3 defines HSD as the form with the proton on Nδ. Read as the
microscopic pKa of the proton on Nδ, whose loss leaves HSE, "HSD 6.53" agrees
with Tanokura; read as the name of the tautomer, it is swapped. The CHARMM
file of phbuilder pairs the values as Tanokura does.

**What this changes.** The protonated fraction depends only on state 1, so
the tool computes it the same way with either file. Tautomer populations
depend on the order: with Amber, count HID from state 2 and HIE from state 3.
The inverted pairing also changes what an Amber simulation samples. For a free
histidine both pairings give the same macroscopic pKa, but where the protein
favours one tautomer, the protonated fraction follows that tautomer's reference
value, which differs between the two pairings by up to 6.92 − 6.53 = 0.39 pK.
The inversion is reported to phbuilder as
[issue #51](https://gitlab.com/gromacs-constantph/phbuilder/-/work_items/51).

## What the cutoffs count

The cutoffs 0.2 and 0.8 count the frames in each well of λ, not only those at
the end states λ = 0 and 1. Aho et al. (2022, eqs 18–19) and Harris & Shen
(2019) use the same values; Donnini et al. (2011, SI §1.4) give 0.1 and 0.9 as
an example. Two features of the λ potentials of the molecular-dynamics
program GROMACS matter here:

- **The pH term is a smooth step inside a well.** It favours the state that
  the pH favours by RT ln(10) |pKa − pH| (R the gas constant, T the absolute
  temperature), with a step at a distance 2a from that state's end, where *a*
  is a width parameter of the double well (Aho et al., 2022, SI eq S7 and
  Table S1): at λ = 0.087 or 0.913 for a barrier of 7.5 kJ/mol (kilojoules
  per mole), 0.073 or 0.927 for 5.0 kJ/mol. The frames of the favoured well
  between the step and the cutoff are counted for the favoured state but carry
  the pH term of the other one, so the cutoffs count the less favoured state
  slightly more often than the pH term alone would: the counted fraction is
  pulled slightly towards one half. `cutoff_shift` shows how much the cutoffs
  matter for each residue (see below).
- **Even an ideal double well leaves frames between the cutoffs.** For a site
  at pH = pKa whose only λ potential is the double well (Aho et al., 2022, SI
  eq S1 with the parameters of Table S1), the Boltzmann distribution at 300 K
  (kelvin) puts 17 % of the frames between 0.2 and 0.8 for a barrier of
  7.5 kJ/mol and 30 % for 5.0 kJ/mol. Read `unassigned_share` against this
  baseline. In the bundled system (7.5 kJ/mol, 300 K), the acids that
  titrate near the simulated pH (Asp333, Glu364, Glu513) have 12–21 % of
  their frames unassigned, while Glu472 reaches 44 % in replica MD2. With a
  5.0 kJ/mol barrier, a site near its pKa may exceed the default
  `--unassigned-max` of 0.3 without anything being wrong: raise it for such
  runs.

## Sensitivity to the cutoffs

Since the cutoffs count the frames of each well and leave out those between
them, another pair of cutoffs would count somewhat different frames. Speranza
et al. (2026) note, for λ-dynamics free energies estimated from such counts,
that the cutoff "introduces a small bias into the histogram FE estimate" (FE:
free energy). To show how
much the choice matters for each residue, every fraction is also computed with
the stricter cutoffs 0.1 and 0.9 (`proton_avg_cutoffs_01_09`), and the
difference is given as a change of log<sub>10</sub> odds (`cutoff_shift`).
At a given pH, log<sub>10</sub>(f / (1 − f)), with f the protonated
fraction, is pKa − pH for a site that
follows the Henderson–Hasselbalch equation, so the shift reads as a change of
the apparent pKa in pK units.

This is a sensitivity, not a correction: neither pair of cutoffs is exact,
and the shift does not say which is closer to the truth. In the bundled
system, for the 38 residues whose fraction is neither 0 nor 1, half of the
shifts lie between 0.01 and 0.09 in absolute value (median 0.05); the largest,
0.30, is for lysines that are protonated in all but a few frames, whose odds
rest on those few frames.

## Undefined fractions

A replica in which a residue has no assigned frame (every frame between 0.2
and 0.8, or no histidine state ever on) has no defined fraction. It is
reported as undefined (an empty cell in the comma-separated values (CSV)
tables) and left out of the statistics over
replicas, which then rest on fewer replicas: see the `n_replicas` column of
`protonation_fractions.csv`.

## Running fraction

The running-average and convergence plots show the running protonated fraction:
at each frame, the fraction of the assigned frames from the start of the
replica up to that frame. It is undefined until the first assigned frame, and
its last value is the replica's protonated fraction.

## Sampling inside one replica

How a site moves between its states inside one replica says whether its
fraction can be trusted, but not how precise it is: the uncertainty is the
standard error over replicas ([Statistics](statistics.md)). For each residue
and replica, over the frames analysed (after `--begin`), the `cph-analysis`
command writes the following to `protonation_fractions_long.csv` and the NPZ
files, NumPy's archives of arrays (see
[Output files](../user-guide/output-files.md#protonation_fractions_longcsv);
`replica_sampling` in the
[Python API](../python-api.md#sampling-sampling-inside-one-replica)):

- **The state of each frame**: protonated, deprotonated or unassigned, as
  above; for a histidine, state 1 against states 2 and 3.
- **Changes of state** between consecutive assigned frames. Unassigned frames
  are skipped, so a site that leaves a state and returns without reaching
  the other is not counted. A histidine's changes between its two neutral
  states, which leave the protonated fraction unchanged, are counted apart.
  The number depends on how often λ was written: frequent output catches
  brief crossings that output every 100 ps (picoseconds) misses. The changes
  are therefore also counted over the frames at every 100 ps, so that
  replicas written at different intervals compare.
- **Time in each state and the longest stay**, keeping the last state through
  unassigned frames, and the **fraction in each half** of the replica.
- **The memory τ of the protonation state**, its integrated autocorrelation
  time (see below).

"The autocorrelation of λ" can mean two different things. λ fluctuates
inside its well and forgets that wiggle within picoseconds, which says
nothing about protonation: for a site that never changes state, it would
count every frame as an independent sample. What matters is how long the
site remembers whether it is protonated: here, the integrated autocorrelation
time τ of the state (1 protonated, 0 deprotonated) over the assigned frames,

τ = ½ + Σ<sub>t≥1</sub> ρ(t),  N<sub>eff</sub> = N / (2τ),

where ρ(t) is the autocorrelation of the state between assigned frames t
apart, so that the N assigned frames hold about N<sub>eff</sub> independent
samples (2τ is the statistical inefficiency of Chodera, 2016). τ is estimated
with Geyer's (1992) initial positive and initial monotone sequence
estimators, and converted to ns (nanoseconds) with the time per assigned
frame, so that unassigned frames do not shorten it. In the bundled system, for the sites that change state at
least ten times in a replica, half of the values lie between 0.09 and 4 ns;
Glu473 in replica MD3 reaches 54 ns.

**τ is a lower bound of the true memory.** It sees only what the replica
samples. A site that flips quickly but is mostly protonated in one
conformation and mostly deprotonated in another, between which the protein
moves rarely, has a fraction set by those rare moves, which no number of
flips can average out. As Hayes et al. (2017) put it, "fluctuations in
alchemical λ space cannot become statistically independent until barrier
crossing occurs, though slower dynamics in the environment may further limit
independence". Only replicas that differ in these slow processes reveal them.

τ is also fragile: it is biased low when the replica spans few τ (in
simulated two-state series, the median estimate is 0.56 of the true τ over
10 τ, 0.87 over 50 τ and 0.91 over 100 τ), and a slow tail of the
autocorrelation can be cut off. τ is therefore marked **not reliable** when the assigned frames span
fewer than 50 τ, or when Geyer's τ exceeds twice the value of Sokal's
automatic window (Sokal, 1997; Madras & Sokal, 1988), which cuts a slow tail
off. A site that never changes state has no τ: its series carries no
information on its memory. τ is not taken as the first zero of the
autocorrelation function either, a rule that, in the words of Huang, Harris &
Shen (2018), "worked well for most residues, but not so for residues that
have S values that are not converged" (S is their unprotonated fraction).

The [references](README.md#references) list the sources.


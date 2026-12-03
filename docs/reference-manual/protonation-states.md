# Protonation states

Each frame of a λ trajectory is classified as protonated, deprotonated or
unassigned, as in Aho et al. (2022), eqs 18–19 (see the
[references](README.md#references)). constant-ph-utils reports the
**protonated** fraction, one minus the deprotonated fraction S<sup>deprot</sup>
of the paper.

## Single-site residues

A single-site residue (Asp, Glu, Lys, Arg, Cys, Tyr) has one λ coordinate,
with λ = 0 the protonated and λ = 1 the deprotonated state. In each frame it
is:

- **protonated** if λ < 0.2;
- **deprotonated** if λ > 0.8;
- **unassigned** otherwise. Unassigned frames are not counted.

The thresholds are strict: λ = 0.2 or 0.8 exactly is unassigned. λ can go
slightly beyond 0 and 1; such frames count as protonated or deprotonated.

The protonated fraction of the residue in one replica is

  x = N<sub>prot</sub> / (N<sub>prot</sub> + N<sub>deprot</sub>),

the share of protonated frames among the assigned ones.

## Histidines

A histidine has three λ coordinates, one per state, in the order of
phbuilder's force-field files (`lambdagrouptypes.dat` for CHARMM,
`amber14sb-lambdagrouptypes.dat` for Amber; phbuilder 1.5). State 1 is the
doubly protonated form in both; the two neutral tautomers come in opposite
orders:

| State | CHARMM (`HSPT`) | Amber (`HIPT`) |
|---|---|---|
| 1 | HSP: doubly protonated, charged | HIP: doubly protonated, charged |
| 2 | HSE: neutral, proton on Nε | HID: neutral, proton on Nδ |
| 3 | HSD: neutral, proton on Nδ | HIE: neutral, proton on Nε |

A state is **on** in a frame when its λ > 0.8. With N<sub>k</sub> the number of
frames in which state *k* is on, the protonated fraction is

  x = N<sub>1</sub> / (N<sub>1</sub> + N<sub>2</sub> + N<sub>3</sub>),

one minus S<sup>deprot</sup><sub>macro</sub> of eq 19. Frames with no state on are not
counted. The fraction depends only on state 1, the doubly protonated form:
which neutral tautomer is state 2 or 3 does not change it.

### phbuilder's documentation of the Amber order

phbuilder 1.5's README and `ffield/README.md` give the order HSP/HIP,
HSE/HIE, HSD/HID for both force fields. The table above follows the
parameter files instead. Each state is defined there only by its charges, and
in `amber14sb-lambdagrouptypes.dat` state 2 has the charges of HID (a
hydrogen on Nδ, none on Nε) and state 3 those of HIE. The charges of every
state equal those of the matching residue in the force field's own residue
library (`aminoacids.rtp` for Amber, `merged.rtp` for CHARMM).

Both files also give state 2 the reference pKa 6.53 and state 3 6.92. So the
lower value goes with HSE in CHARMM but with HID in Amber, and the two force
fields favour opposite neutral tautomers. With Amber, count HID from state 2
and HIE from state 3 if you compute tautomer populations. The protonated
fraction is not affected.

## Undefined fractions

A replica in which a residue has no assigned frame (every frame between 0.2
and 0.8, or no histidine state ever on) has no defined fraction. It is
reported as undefined (an empty CSV cell) and left out of the statistics over
replicas, which then rest on fewer replicas: see the `n_replicas` column of
`protonation_fractions.csv`.

## Running fraction

The running-average and convergence plots show the running protonated fraction:
at each frame, the fraction of the assigned frames from the start of the
replica up to that frame. It is undefined until the first assigned frame, and
its last value is the replica's protonated fraction.

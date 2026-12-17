# Checking the barriers: `cph-barrier`

Every titratable site of a constant-pH run spends part of its time at
fractional charge, between its protonated and deprotonated states: its λ
coordinate sits between 0.2 and 0.8, and the frame is **unassigned**. Too
much of that means the site's double-well barrier is too low.
`cph-barrier` looks at one **round** of replicas (independent
simulations of the same system, all with the same barriers) and, for every
site:

- judges it at the barrier it was simulated with: **PASS** or **FAIL**,
  **clear** or **borderline**. Each replica may spend a share of its frames
  unassigned, its **allowance**; if the replicas show more, on average, the
  barrier is too low;
- predicts the barrier it would need, with an interval, and says how far the
  data reach;
- keeps the **record** of all rounds so far, and gives the barrier it should
  have in the next round.

How the verdict and the prediction work is in the reference manual,
[Barrier estimation](../reference-manual/barrier-estimation.md), which also
explains [sites trapped in one stretch](../reference-manual/barrier-estimation.md#sites-trapped-in-one-stretch),
[the rounds](../reference-manual/barrier-estimation.md#rounds-and-the-record)
and [the limits](../reference-manual/barrier-estimation.md#limits).

## Running it

From the repository folder, on the bundled reference system:

```bash
cph-barrier \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD2/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --mdp tests/reference_data/GTR1I_IF_cph6/MD.mdp \
  --barrier-k 1.5 \
  --out round1/
```

It takes about 15 seconds. The inputs are those of `cph-analysis`
([Input files](input-files.md)) plus the mdp file of the replicas, the
GROMACS run parameters (`MD.mdp`, or the `mdout.mdp` that grompp writes),
which gives the pH, the temperature, each site's barrier and the reference
pKa of each state. The pKa of a state is the pH at which it is half
protonated.

**K must usually be given.** K is how much more time at fractional charge
than its reference site (the same residue alone in water) a site may show.
By default the run measures K on its ordinary ("healthy") sites. It needs
at least 10 of them, and stops when it finds fewer, naming the ones it found.
The bundled run at pH 6 has two. Then give K with `--barrier-k`. The
reference manual explains
[how to choose it](../reference-manual/barrier-estimation.md#k-from-the-runs-ordinary-sites).

**The output folder must be new or empty.** Results are never overwritten:
if `--out` holds anything, the run stops before reading the data.

## Round after round

A search for the right barriers takes a few rounds:

1. Run round 1 at the barriers you start with, as above.
2. Run the replicas of round 2 with `round1/next_round.mdp`: the mdp file
   of round 1 with the new barriers, and nothing else changed. Check it
   before you run: only the barrier lines differ, and a comment on top says
   where the file comes from.
3. Check round 2, giving the folders of the earlier rounds with
   `--previous`:

   ```bash
   cph-barrier --lambdaref-path … --paths-md … --mdp round2/MD.mdp \
                     --barrier-k 1.5 --previous round1/ --out round2/
   ```

4. Go on the same way (`--previous round1/ round2/ --out round3/`, and so
   on) until the run says the next round is the **confirmation round**.
   Run it at the barriers it gives, and check it like the others: its
   verdicts are final.

The command counts the rounds: round 1 has no `--previous`, round 2 has one
folder, and so on. Give the folders in order. The earlier folders are only
read, never changed, and each keeps the record as it stood after its round.
Every round must use the same system and the same `--grid`. If a site was
simulated at another barrier than the one proposed, the run says so and uses
the barrier simulated.

### How the next barrier is chosen

For every site the record keeps two barriers:

- **B_fail**, the highest barrier at which it failed;
- **B_pass**, the lowest barrier at which it passed.

The right barrier lies above B_fail and at most at B_pass. Not every result
counts. Four rules decide, round by round:

- **(a)** A newer **clear** result wins: older results it contradicts are set
  aside. A contradiction is a FAIL at or above a PASS.
- **(b)** A **borderline** result never overturns anything: if it contradicts
  a result in use, it is the one set aside.
- **(c)** A **borderline FAIL in the first round after the barrier was raised,
  or after the site was seeded**, is set aside: right after such a change the
  share is slightly too high. Declare seeded sites with `--seeded`.
- **(d)** **Two borderline FAILs in a row at the same barrier** count as one
  clear FAIL.

A site is **settled**, and its search stops, when it passes at the lowest
barrier of the grid, when B_pass is one grid step above B_fail, or when it
passed and its prediction says one step lower would fail.

| This round | Next barrier |
|---|---|
| PASS | The downward prediction, but above B_fail. |
| FAIL, prediction below B_pass (or no B_pass yet) | The upward prediction, but not beyond the data reach. |
| Borderline FAIL | As a FAIL, but with the lowest of the replicas' own predictions instead of their average: the smallest raise that one replica says is enough, and at least one grid step. |
| FAIL, prediction at or above B_pass | Halfway between B_fail and B_pass, rounded down to the grid. |
| Borderline FAIL set aside by (c) | As the two rows above, but above the barrier just run. |
| Borderline result set aside by (b) | The same barrier again. |
| Settled | B_pass. |

A failing site whose data reach no higher than its barrier cannot be
predicted. It goes up by `--blind-raise` (5 kJ/mol), or by one grid step if
one of its neighbours changes barrier in the next round (see below). Barriers
stay on the grid, at most at its top (30 kJ/mol by default); a site that
fails there is reported as "never passed".

The next round is the **confirmation round** once every site has settled, or
after `--max-search-rounds` search rounds (4 by default, round 1 included).
In it every site runs at its B_pass, or, if it never passed, at its latest
proposal. Its verdicts are final: confirmed, confirmed (borderline), not
confirmed (borderline), not confirmed. No round follows it.

### Neighbours

Two sites are **neighbours** when their Cβ atoms (the first carbon of the
side chain) lie within 7 Å (ångström) of each other. To find them, give a
`.gro` structure of the system and its index file:

```bash
cph-barrier … --structure start.gro --index index.ndx
```

The mdp file names the index group of each site; the index file lists its
atoms; the structure gives their residue and its Cβ. The run stops, naming
the site, when a site's atoms are not all in one residue, when that residue
is not the site of `lambdareference.dat`, or when it has no Cβ or more than
one. Cβ atoms are close to the backbone, so the list is approximate: two
long side chains (lysine, arginine) can meet with their Cβ atoms further
apart. Without `--structure`, the run knows no neighbours.

## Options

| Option | Default | Meaning |
|---|---|---|
| `--lambdaref-path DIR` | required | The folder of `lambdareference.dat`. |
| `--paths-md DIR ...` | required | One folder of XVG files (the text plot files that GROMACS writes) per replica, at least two. Columns are named after the folders, as in `cph-analysis`. |
| `--mdp FILE ...` | required | The mdp file: one for all replicas, or one per replica, in the order of `--paths-md`. Every replica must have the same pH, temperature and barriers. |
| `--out DIR` | required | The output folder: new or empty. |
| `--previous DIR ...` | none | The `--out` folders of the earlier rounds, round 1 first. |
| `--seeded SITE ...` | none | The sites seeded at the start of this round, as `CHAIN:RESNAME:RESID` (for example `A:GLUT:472`), or `RESNAME:RESID` with a single chain. |
| `--structure GRO`, `--index NDX` | none | A `.gro` structure of the system and its index file, for the neighbours. Give both or neither. |
| `--neighbour-cutoff Å` | 7 | Two sites are neighbours when their Cβ atoms lie within this distance. |
| `--blind-raise B` | 5 | The raise (kJ/mol) of a failing site whose data reach no higher than its barrier, when no neighbour moves: 0 or a multiple of the grid step. |
| `--max-search-rounds N` | 4 | The most search rounds, round 1 included, before the confirmation round. |
| `--begin T` | 5 | Discard the first T ns (nanoseconds) of every replica. Each replica needs at least 10 ns after that. |
| `--barrier-k K` | `robust95` | K: `robust95` measures it on the run, or give a number. |
| `--floor SHARE` | 0.05 | Every replica may spend this share of its frames unassigned, whatever K says. |
| `--reference-barrier B` | 7.5 | The barrier of the reference site, in kJ/mol (kilojoules per mole). |
| `--grid START STOP STEP` | 7.5 30 0.5 | The barriers each replica is reweighted to (kJ/mol), and the barriers the record proposes. The simulated barrier is always added. |
| `--clear-level LEVEL` | 0.95 | The one-sided level at which a verdict is clear. 0.90 gives the verdicts of constantph-barrier-setup. |
| `--kish-neff FRACTION` | 0.10 | The data reach is the highest barrier up to which every replica keeps at least this kish_neff, the fraction of frames that still count after reweighting. |
| `--threads N` | 8 | Threads for loading the XVG files. |
| `--xvg-rows N` | all | Read at most N rows per XVG file: for quick tests only. |

## Output files

**`barrier_check.csv`**, a CSV table (comma-separated values) with one row
per site:

| Column | Meaning |
|---|---|
| `chain`, `resname`, `resid` | The site. |
| `barrier` | The barrier it was simulated with (kJ/mol). |
| `n_replicas` | The number of replicas. |
| `verdict` | `PASS` if its excess is 0 or less, otherwise `FAIL`. |
| `clear` | True when the excess is further from 0 than t × its standard error; otherwise the verdict is borderline. |
| `excess`, `excess_se` | The mean over replicas of (unassigned share − allowance), and its standard error. |
| `t` | Student's t at the clear level, with n − 1 degrees of freedom. |
| `predicted_barrier` | After a FAIL, the lowest higher barrier predicted to pass; after a PASS, the lowest barrier from which every barrier up to the simulated one passes. Empty if none on the grid. |
| `interval_low`, `interval_high` | The same search on excess − t × SE and on excess + t × SE (SE, the standard error). |
| `reach` | The data reach: the highest barrier up to which every replica keeps enough frames. |
| `beyond_reach` | True when the prediction lies above the reach, or no barrier of the grid passes after a FAIL. |
| `no_transitions` | True when the site never changed state in at least one replica. |
| `k` | K, as used. |
| `round`, `round_kind`, `seeded` | The round number, `search` or `confirmation`, and whether the site was declared seeded. |
| `unassigned_share_<replica>` | The replica's share of unassigned frames. |
| `reference_share_<replica>` | The share of its reference site, with the replica's populations. |
| `allowance_<replica>` | max(floor, K × the reference share). |
| `predicted_barrier_<replica>`, `reach_<replica>` | The replica's own prediction and reach. |
| `transitions_<replica>` | The replica's changes of state (protonation and, for a histidine, tautomer). |

**`barrier_curves.csv`**: one row per site, replica and barrier of the grid,
with the reweighted `unassigned_share`, the `allowance`, the `kish_neff`,
the populations of the clean states (`population_1`, `population_2`:
protonated and deprotonated for a single-λ site; states 1, 2 and 3 for a
histidine), and the site's `excess` and `excess_se` at that barrier.

**`barrier_k.json`**: K and where it came from (`given` or `calibrated`,
with its range and the healthy sites), and every setting of the run.

**`pass_fail_record.csv`**: one row per site and round, rebuilt from all
rounds every time, never edited: the barrier, whether it was `raised` or
`seeded`, the verdict, the upward or downward prediction, after a FAIL the
lowest of the replicas' own predictions (`lowest_replica_up`), the reach, the
`status` (in use, or set aside and by which rule, with a `note` on why),
B_fail and B_pass after that round (`b_fail_after`, `b_pass_after`), and
whether the site was settled (`state_after`). With neighbours,
`neighbour_barriers` gives their barriers in that round.

**`barriers_next.csv`**, after a search round: one row per site, with its
barrier now, `b_fail`, `b_pass`, its `state`, the `next_barrier` and the
`rule` that chose it in words. With neighbours, `neighbours_changing` names
those whose barrier changes.

**`barriers_next.mdp`**, after a search round: the line
`lambda-dynamics-atom-set<n>-barrier = …` of every site, to copy into the
mdp file of the next round. The buffer keeps its own.

**`next_round.mdp`**, after a search round: the mdp file given with `--mdp`,
with the barrier of every site set to its next barrier. Every other line is
kept as it was, the buffer, comments and spacing included; the first line
is a comment that says which round set the barriers. A site whose atom set
has no barrier line (GROMACS then uses 7.5) gets one. With one mdp file per
replica, each gets its own copy: `next_round_<replica>.mdp`, named after the
replica folders.

**`next_round.json`**: the number and kind of this round, the kind of the
next one (`search`, `confirmation`, or `none` after the confirmation round)
and why, the counts of settled and open sites, and the grid.

**`confirmation.csv`**, after the confirmation round: every site's barrier,
verdict and `final` verdict.

**`neighbours.csv`**, with `--structure`: one row per pair of neighbours,
with their Cβ distance in Å.

**`figures/barrier_<chain>_<resname>_<resid>.png`**, for every failing site:
each replica's unassigned share and allowance against the barrier, the
simulated and predicted barriers, the interval and the data reach; below,
each replica's kish_neff.

## Messages

The run says which round it is, how many sites pass and fail, and names the
failing ones. It notes the failing sites predicted beyond the data reach,
and the sites that never changed state in a replica: their shares come from
frames of one state. It then says how many sites have settled, what the
next round is, and which barriers change.

It stops before reading the data when an input is wrong: fewer than two
replicas, mdp files that disagree, an option out of range, an `--out` folder
that is not empty, earlier rounds out of order or of another system or grid,
a round after the confirmation round, an unknown `--seeded` site, or a
structure that does not match. It stops after reading the data when a
replica has less than 10 ns after `--begin`, or when K cannot be measured;
then it writes nothing.

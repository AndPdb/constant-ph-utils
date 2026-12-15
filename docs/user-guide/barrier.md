# Checking the barriers: `cph-barrier check`

Every titratable site of a constant-pH run spends part of its time at
fractional charge, between its protonated and deprotonated states: its λ
coordinate sits between 0.2 and 0.8, and the frame is **unassigned**. Too
much of that means the site's double-well barrier is too low.
`cph-barrier check` looks at one **round** of replicas (independent
simulations of the same system, all with the same barriers) and, for every
site:

- judges it at the barrier it was simulated with: **PASS** or **FAIL**,
  **clear** or **borderline**;
- predicts the barrier it would need, with an interval, and says how far the
  data reach.

How this works is in the reference manual,
[Barrier estimation](../reference-manual/barrier-estimation.md).

## Running it

From the repository folder, on the bundled reference system:

```bash
cph-barrier check \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD2/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --mdp tests/reference_data/GTR1I_IF_cph6/MD.mdp \
  --barrier-k 1.5 \
  --out barrier/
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

## Options

| Option | Default | Meaning |
|---|---|---|
| `--lambdaref-path DIR` | required | The folder of `lambdareference.dat`. |
| `--paths-md DIR ...` | required | One folder of XVG files (the text plot files that GROMACS writes) per replica, at least two. Columns are named after the folders, as in `cph-analysis`. |
| `--mdp FILE ...` | required | The mdp file: one for all replicas, or one per replica, in the order of `--paths-md`. Every replica must have the same pH, temperature and barriers. |
| `--out DIR` | required | The output folder, created if missing. |
| `--begin T` | 5 | Discard the first T ns (nanoseconds) of every replica. Each replica needs at least 10 ns after that. |
| `--barrier-k K` | `robust95` | K: `robust95` measures it on the run, or give a number. |
| `--floor SHARE` | 0.05 | Every replica may spend this share of its frames unassigned, whatever K says. |
| `--reference-barrier B` | 7.5 | The barrier of the reference site, in kJ/mol (kilojoules per mole). |
| `--grid START STOP STEP` | 7.5 30 0.5 | The barriers each replica is reweighted to (kJ/mol). The simulated barrier is always added. |
| `--clear-level LEVEL` | 0.95 | The one-sided level at which a verdict is clear. 0.90 gives the verdicts of constantph-barrier-setup. |
| `--kish-neff FRACTION` | 0.10 | The data reach is the highest barrier up to which every replica keeps at least this kish_neff, the fraction of frames that still count after reweighting. |
| `--round N` | none | The number of this round, written to the outputs. |
| `--round-kind KIND` | `search` | `search` or `confirmation`, written to the outputs. |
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
| `k`, `round`, `round_kind` | As used or given. |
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
with its range and the healthy sites), and every setting of the run. It is
also written when the run stops for lack of K, with the reason.

**`figures/barrier_<chain>_<resname>_<resid>.png`**, for every failing site:
each replica's unassigned share and allowance against the barrier, the
simulated and predicted barriers, the interval and the data reach; below,
each replica's kish_neff.

## Messages

The run says how many sites pass and fail, and names the failing ones. It
notes the failing sites predicted beyond the data reach, and the sites that
never changed state in a replica: their shares come from frames of one
state. It stops before reading the data when an input is wrong (fewer than
two replicas, mdp files that disagree, an option out of range), and after
reading it when a replica has less than 10 ns after `--begin` or K cannot
be measured.

# Output files

A run writes its figures to `--dir-plot`, the numbers behind them to
`--csv-output` if given, as CSV files (comma-separated values, a text table),
and each residue's statistics to NPZ files (NumPy's archives of
arrays) with `--npz-output`. Every folder is created if missing.

The results come from the λ coordinates of each replica (an independent
simulation of the same system), read from its XVG files, the text format of the
plot files that GROMACS, the molecular-dynamics program, writes. λ moves
between 0 (the protonated state) and 1 (the deprotonated state) of a titratable
residue; a histidine has one λ per state.

## Replica names

Each replica is named after its folder in `--paths-md`, and the names are used
in file names and in the CSV columns:

1. a trailing `analysis` folder is skipped;
2. trailing folders that every replica shares are skipped;
3. the shortest end of the path that tells the replicas apart is used, its
   folders joined by `-`.

| `--paths-md` | Names |
|---|---|
| `MD1/analysis MD2/analysis MD3/analysis` | `MD1`, `MD2`, `MD3` |
| `MD1 MD2 MD3` | `MD1`, `MD2`, `MD3` |
| `pH7/MD1 pH7/MD2` | `MD1`, `MD2` |
| `pH7/MD1 pH8/MD1` | `pH7`, `pH8` |
| `pH7/MD1 pH8/MD1 pH8/MD2` | `pH7-MD1`, `pH8-MD1`, `pH8-MD2` |

A name must not equal a column of `protonation_fractions.csv` (`chain`,
`resname`, `resid`, `proton_avg`, `proton_se`, `n_replicas`, `dof`, `ci95_low`, `ci95_high`,
`ci95_clipped`, `chains_differ`, a [sampling check](#sampling-checks), or `X_avg`, `X_se`, `X_diff` of a pooled
chain X), or of the convergence tables (`site_chain`, `frame`, `time_ps`): its
column would overwrite that one. With `--csv-output`, a
Publication run stops before loading and asks you to rename the folder. For
the same reason a chain called `proton` cannot be pooled with `--chains`.

Below, `{MD}` is a replica's name and `{prefix}` joins the names of all
replicas, for example `MD1-MD2-MD3`.

## Figures

| File | Made | Contents |
|---|---|---|
| `{MD}_histograms.png` | always | [λ histograms](#λ-histograms) of one replica |
| `{MD}_running_avg.png` | always | [Running average of the protonated fraction](#running-average-of-the-protonated-fraction) in one replica |
| `{prefix}_convergence.png` | `Publication` runs (not with `--chain-plots separate`) | [Convergence](#convergence) over replicas |
| `{prefix}_protonation_fraction.png`, or `_1.png`, `_2.png`, … for several pages | `Publication` runs (not with `--chain-plots separate`) | [Protonation fractions](#protonation-fractions) |
| `Res_{N}.png` | `Publication` runs with `--res-ids` (not with `--chain-plots separate`) | [Convergence of one residue](#convergence-of-one-residue) |
| `{prefix}_convergence_chains.png`, `{prefix}_protonation_fraction_chains….png`, `Res_{N}_chains.png` | with `--chains` and `--chain-plots separate` or `both` | The same, with one bar or curve per chain |

With `--chains`, the histograms and running averages are drawn per replica and
chain, as `{MD}_{chain}_histograms.png` and `{MD}_{chain}_running_avg.png`: the
chains listed first, then any other chain of the table. Without `--chains`, a
figure holds every chain.

### Residue labels

With `--plot-type Publication`, and always in the fraction charts and the
single-residue plots, residues are labelled by one-letter code and number
(`E75`; `Glu75` with `--no-single-letter`). Residues are named by amino acid,
not by the form in their group name: `HSPT` (CHARMM force field) and `HIPT`
(Amber force field) are `H` (`His`), and Amber's `ASHT` and `GLHT` are `D`
(`Asp`) and `E` (`Glu`). A chain prefix is added where the chain is not
obvious:

- `A:E20`, when a figure holds residues of several chains that are not pooled;
- `B:E70`, for a residue of `--chains A B` that only chain B has;
- `A+B:E20`, for a pooled residue when the results also hold chains that are
  not listed in `--chains`.

With `--plot-type Debug`, the panels of the grids are titled with the
coordinate and site numbers, for example `coord_14-lambda_12` (coordinate 14 is
the 12th site; the histidine before it has three coordinates), or
`coord_11-13-lambda_11` for that histidine's running average.

### λ histograms

The distribution of λ over the frames of one replica, one panel per λ
coordinate: a histidine has three panels, titled `state 1`, `state 2` and
`state 3` with `--plot-type Publication`. A well-sampled single-site group has
its frames near 0 (protonated) and 1 (deprotonated); frames between 0.2 and
0.8 are not counted in the fractions.

### Running average of the protonated fraction

The running average of the protonated fraction of each residue in one replica:
the fraction of the assigned frames (protonated or deprotonated) from the first
frame up to each time, against the simulated time of the XVG files in
nanoseconds (ns). With `--begin`, the curves start at the first frame kept. A
histidine has one panel. The last point of each curve is the replica's
protonated fraction.

### Convergence

One panel per residue, against the time elapsed since the start of each
replica, up to the end of the shortest (with `--begin T`, where T is the time
discarded at the start of each replica, the curves start at T): each replica's
running protonated fraction as a thin line, in the colours of the legend, and
their average as a thick dark line. The dashed line is the
average over the full runs, the value of the bar chart: a converged curve
levels off and meets it, and the replicas meet each other. The subtitle states
how the statistics are made. When a panel would hold more than 20 replica
lines, the range of the replicas is shaded instead; with one replica, its line
is the average.

With `--convergence-spread se`, each panel shows the average and its standard
error (SE) as a band instead, as in version 0.3. With three replicas that band
covers the true value only about 58 % of the time, and it hides which replica
stands apart.

With `--chain-plots separate` or `both`, each panel has one thick curve per
chain, in the chain's colour, over that chain's replicas as thin lines in the
same colour, each chain with its own dashed full-run average.

### Protonation fractions

Publication-ready bar charts of the protonated fraction of every residue:

- each bar is the average over replicas, with its value written above it;
- its error bar is the 95 % confidence interval of `protonation_fractions.csv`
  (`ci95_low` to `ci95_high`: Student's t distribution, clipped to [0, 1]); a
  residue that never changed state in any replica has no error bar, as its
  interval is not estimable, and the caption says so. With
  `--fraction-error-bars se`, the error bars are ± 1 standard error, as in
  version 0.3: with three replicas that
  covers the true value only 58 % of the time (see
  [Statistics](../reference-manual/statistics.md#mean-standard-error-and-95--interval));
  with a single replica there is no error bar in either case, and the caption
  says that one replica gives no standard error;
- each dot is one replica's value (hidden with `--no-replica-dots`); a replica
  with an undefined fraction has no dot;
- residues of one type share an axis, in the order of `lambdareference.dat`;
  an axis holds at most 25 residues (fewer with per-chain bars), and a type
  with more continues on the next axis;
- pages are 180 millimetres (mm) wide and at most 170 mm tall; a residue type
  with more rows than a page continues on the next page;
- a caption above each page states how the statistics are made.

With `--chain-plots separate` or `both`, the chains of each residue are drawn
side by side, in the chains' colours, each bar being that chain's average over
replicas with that chain's own 95 % interval (or ± SE with
`--fraction-error-bars se`); a chain that never changed state has no error
bar.

### Convergence of one residue

`Res_{N}.png` is the convergence panel of residue `N` as its own figure,
titled with the residue and the number of replicas, for example
`Convergence E75 (n = 3 replicas)`, with the replicas named in its legend.

## CSV files

With `--csv-output DIR`, the numbers behind the figures are written to `DIR`.
They are comma-separated, with a header row and full precision; an empty cell
is an undefined value. The `chain` column holds the chains of a residue,
joined by `+` when they are pooled (`A+B` with `--chains A B`), and is empty
when the table has no chain identifiers. With `--chains`, `resid` is in the
numbering of the first chain listed.

Curves are exported at the points drawn: 2000 to 4000 per curve, always
including the last frame (see [Memory and run time](running.md#memory-and-run-time)).

| File | Made | One row per |
|---|---|---|
| [`{MD}_protonation_running_avg.csv`](#md_protonation_running_avgcsv) | always | residue and plotted frame of one replica |
| [`protonation_convergence.csv`](#protonation_convergencecsv) | `Publication` runs | residue and plotted time |
| [`protonation_convergence_chains.csv`](#protonation_convergence_chainscsv) | `Publication` runs with `--chains` | residue, chain and plotted time |
| [`protonation_fractions.csv`](#protonation_fractionscsv) | `Publication` runs | residue |
| [`protonation_fractions_long.csv`](#protonation_fractions_longcsv) | `Publication` runs | residue, replica and chain |

With `--chains`, the running averages are written per replica and chain, as
`{MD}_{chain}_protonation_running_avg.csv`. The CSV files hold the averaged and
the per-chain values whatever `--chain-plots` is.

### `{MD}_protonation_running_avg.csv`

| Column | Contents |
|---|---|
| `chain`, `resname`, `resid` | The residue |
| `frame` | Row of the frame in the XVG files of the replica, from 0 (also with `--begin`) |
| `time_ps` | Simulated time of the frame in picoseconds (ps), as in the XVG files |
| `proton_running_avg` | Running average of the protonated fraction up to this frame; empty before the first assigned frame |

### `protonation_convergence.csv`

| Column | Contents |
|---|---|
| `chain`, `resname`, `resid` | The residue |
| `frame` | Row of the frame in the XVG files of the shortest replica, from 0 (also with `--begin`) |
| `time_ps` | Time elapsed since the start of the replicas (ps); from T with `--begin T` |
| `proton_avg` | Average over replicas of the running protonated fraction |
| `proton_se` | Its standard error; empty where fewer than two replicas are defined |
| `n_replicas` | Number of replicas defined at this time |
| one column per replica, for example `MD1` | That replica's running protonated fraction at this time (with `--chains`, the average of its chains), whose average over replicas is `proton_avg`; empty before its first frame or first assigned frame |

### `protonation_convergence_chains.csv`

The columns of `protonation_convergence.csv`, plus `site_chain` after
`chain`: the values are those of chain `site_chain` alone, over replicas.

### `protonation_fractions.csv`

| Column | Contents |
|---|---|
| `chain`, `resname`, `resid` | The residue |
| `proton_avg` | Average protonated fraction over replicas |
| `proton_se` | Standard error of the average, s / √n, where s is the standard deviation of the replica fractions with n − 1 in its denominator and n = `n_replicas`; empty for n < 2 |
| `n_replicas` | Number of replicas with a defined fraction |
| `dof` | Degrees of freedom of the standard error, n − 1 (called `df` before version 0.4) |
| `ci95_low`, `ci95_high` | 95 % confidence interval, average ± t(0.975, n − 1) · SE, clipped to [0, 1], where t(0.975, n − 1) is the 97.5th percentile of Student's t distribution with n − 1 degrees of freedom (see [Statistics](../reference-manual/statistics.md#mean-standard-error-and-95--interval)); empty for n < 2, and when no replica of the residue changed state: the interval is then not estimable (see [Statistics](../reference-manual/statistics.md#sampling-checks)) |
| `ci95_clipped` | `True` when clipping changed the interval (the raw one is `proton_avg` ± t · `proton_se`); empty where the interval is |
| one column per replica, for example `MD1` | That replica's protonated fraction (with `--chains`, the average of its chains); empty if undefined |
| `{X}_avg`, `{X}_se` | With `--chains`, for each chain `X`: its own average and standard error over replicas |
| `{X}_diff` | With `--chains`: the average over replicas of chain `X` minus the average of the other chains |
| `chains_differ` | With `--chains`: the chains flagged as different (`A`, or `A+B`), empty if none; see [Chain differences](multi-chain.md#chain-differences) |
| the sampling checks | See below |

How these are computed is described in
[Statistics over replicas](../reference-manual/statistics.md).

#### Sampling checks

The last columns say when the standard error should not be trusted (see
[Sampling checks](../reference-manual/statistics.md#sampling-checks)). With
`--chains`, each is computed for each chain and the residue gets the worst.
Flags are `True` or `False`, and empty, like numbers, where they do not apply.

| Column | Contents |
|---|---|
| `n_eff_replicas` | Effective number of independent samples that the scatter of the replicas corresponds to, x̄(1 − x̄) / SE², where x̄ is the average over replicas (`proton_avg`); empty when the replicas agree exactly |
| `few_samples` | `n_eff_replicas` is 20 or less |
| `n_eff_tau_total` | Effective number of independent samples that the replicas' autocorrelation times τ imply (τ is the integrated autocorrelation time of the protonation state, its "memory time"; see `tau_ns`), summed over replicas; empty unless every replica has one |
| `variance_ratio` | Variance of the replica fractions over the variance their autocorrelation times predict; empty unless every replica has one |
| `slow_modes` | `variance_ratio` above χ²<sub>0.95</sub>(n − 1) / (n − 1) (3.00 for three replicas), where χ²<sub>0.95</sub>(n − 1) is the 95th percentile of the chi-squared distribution with n − 1 degrees of freedom: the replicas differ more than their own sampling explains |
| `never_left` | No replica changed state: the interval is then empty |
| `some_never_left` | Some replicas (or chains), not all, never changed state |
| `once_only` | Exactly one change of state in every replica: use `--begin` |
| `disagree_without_exchange` | No replica changed state, and they did not all start in the same state |
| `exit_rate_max_per_ns` | With `never_left`: 3 / (total time analysed), the largest rate of leaving the state, per ns, that the data allow at 95 % |
| `unassigned_share_max`, `high_unassigned` | Largest share of unassigned frames in a replica, and whether it exceeds `--unassigned-max` (0.3) |
| `half_diff_max` | Largest difference between the fractions of the first and second halves of a replica |
| `longest_dwell_share_max` | Largest share of a replica spent in one stay |

The last two columns say how much the cutoffs matter (see
[Sensitivity to the cutoffs](../reference-manual/protonation-states.md#sensitivity-to-the-cutoffs)):

| Column | Contents |
|---|---|
| `proton_avg_cutoffs_01_09` | `proton_avg` computed in the same way, but with frames counted as protonated below 0.1 and deprotonated above 0.9 (a histidine state "on" above 0.9) |
| `cutoff_shift` | The change of log<sub>10</sub>(f / (1 − f)), where f is the protonated fraction, from `proton_avg` to `proton_avg_cutoffs_01_09`: the shift of the apparent pKa (the pH at which the residue is half protonated) at the simulated pH, in pK units (units of log<sub>10</sub>); empty when either is 0 or 1 |

### `protonation_fractions_long.csv`

Every fraction the statistics are made from, for your own analyses:

| Column | Contents |
|---|---|
| `chain`, `resname`, `resid` | The residue, as in `protonation_fractions.csv` |
| `replica` | The replica's name |
| `site_chain` | The chain of the site this value comes from |
| `proton_fraction` | The protonated fraction of the residue in this replica and chain; empty if undefined |
| `n_frames`, `n_assigned`, `unassigned_share` | Frames analysed, frames in a state, and the share of the others |
| `dt_ps`, `window_ns` | Output interval between frames (ps), and the time the frames cover (ns) |
| `start_state` | State of the first assigned frame: 1 protonated, 0 deprotonated |
| `transitions` | Changes of protonation state between consecutive assigned frames (a histidine: state 1 against states 2 and 3) |
| `transitions_100ps` | The same over the frames at every 100 ps; empty when λ was written less often |
| `tautomer_transitions` | A histidine's changes between its neutral states; empty for other residues |
| `time_protonated_ns`, `time_deprotonated_ns` | Time in each state, the last state kept through unassigned frames |
| `longest_dwell_share` | The longest stay in one state, as a share of the frames |
| `proton_first_half`, `proton_second_half` | Protonated fraction of each half of the frames |
| `tau_ns` | Integrated autocorrelation time τ of the state, in ns (Geyer's estimator), a lower bound of its memory; empty when the state never changes |
| `n_eff_tau` | Effective number of independent samples it implies, assigned frames / (2τ) |
| `tau_reliable` | `False` when the frames span fewer than 50 τ or the autocorrelation has a slow tail; empty without τ |

See [Sampling inside one replica](../reference-manual/protonation-states.md#sampling-inside-one-replica).

## NPZ files

With `--npz-output`, a `Publication` run saves each residue's statistics in
`<dir-plot>/npz_proton_fraction/{resname}_{resid}_protonation_fraction.npz`, with the
chain prefix of the [residue labels](#residue-labels) when there is one
(`A_GLUT_20_…`, `B_GLUT_70_…`). Each file holds:

| Key | Contents |
|---|---|
| `res_proton_avg`, `res_proton_se`, `n_replicas` | Average, standard error and number of replicas of the residue, as in `protonation_fractions.csv` |
| `ci95_low`, `ci95_high`, `ci95_clipped` | The 95 % interval clipped to [0, 1], and 1.0 when clipping changed it (0.0 otherwise); all NaN ("not a number", an undefined value) for n < 2 or when the interval is not estimable |
| `replica_values` | Each replica's fraction (the average of its chains) |
| `values` | The fraction of each replica (rows) and chain (columns) |
| `chains` | The chains of the columns of `values` |
| `n_eff_replicas`, `few_samples`, …, `longest_dwell_share_max` | The [sampling checks](#sampling-checks), as numbers; flags 1.0 or 0.0 |
| `n_frames`, `n_assigned`, …, `tau_reliable` | Each column of the long table for each replica (rows) and chain (columns), as in `values` |
| `res_proton_avg_cutoffs_01_09`, `cutoff_shift` | As `proton_avg_cutoffs_01_09` and `cutoff_shift` |

Every value is a float, NaN where it does not apply, so the files load with
`np.load(..., allow_pickle=False)`.

```python
import numpy as np

d = np.load("plots/npz_proton_fraction/GLUT_75_protonation_fraction.npz")
print(d["res_proton_avg"], d["res_proton_se"], d["n_replicas"])
```

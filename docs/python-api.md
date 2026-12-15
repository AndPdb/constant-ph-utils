# Python API

The `cph-analysis` command is built on the `constant_ph_utils` package, which you can use
in your own scripts once it is installed (see the
[README](../README.md#installation)). This page describes its application
programming interface (API), that is, its Python functions and classes. The analysis is imported from the
package itself, and the figures from `constant_ph_utils.plotting`:

```python
from constant_ph_utils import XVGData, build_residues, residue_stats
from constant_ph_utils.plotting import PlotOptions, plot_protonation_fraction
```

`import constant_ph_utils` does not load matplotlib, the plotting library; only
`constant_ph_utils.plotting` does.

## Symbols and abbreviations

| Symbol or abbreviation | Meaning |
|---|---|
| λ (lambda) | The λ coordinate of λ-dynamics, which moves between 0 (the protonated state) and 1 (the deprotonated state) for a single-site residue; a histidine has one λ per state. |
| k | The number of states of a site, one per λ coordinate: three for a histidine. |
| id | Identifier; a λ coordinate's id is its number, from 1. |
| XVG | The text format of the plot files that the molecular-dynamics program GROMACS writes (`.xvg`). |
| CSV | Comma-separated values, a text table. |
| NPZ | NumPy's archive of arrays (`.npz`); NumPy is the Python array library. |
| NaN | "Not a number", an undefined value. |
| ps, ns | Picoseconds, nanoseconds. |
| pKa | The pH at which a site is half protonated (−log<sub>10</sub> of its acid dissociation constant); a group type's reference pKa is that of its model compound, a short peptide in water. |
| n | In an (n, 2) array, the number of frames; in χ²<sub>0.95</sub>(n − 1), the number of replicas with a defined fraction (`n_replicas`). A replica is an independent simulation of the same system. |
| x̄ | The average of the replicas' protonated fractions (`avg`). |
| s, s² | The standard deviation of the replicas' fractions (n − 1 in the denominator), and its square, their variance. |
| SE | Standard error of the average over replicas (`se`). |
| 95 % interval | 95 % confidence interval of the average over replicas, from Student's t distribution. |
| χ²<sub>0.95</sub>(n − 1) | The 95th percentile of the chi-squared distribution with n − 1 degrees of freedom. |
| τ | The integrated autocorrelation time ("memory time") of a site's protonation state in one replica. |
| ρ(t), Σ | The autocorrelation of the state at lag t (in frames); in τ = ½ + Σ ρ(t), Σ is the sum over the lags t ≥ 1. |
| c | The window constant of Sokal's estimate of τ (`window`). |
| CHARMM, Amber | Two families of force fields, the models of the forces between atoms (CHARMM36 and Amber ff14SB below). |

## Modules

| Module | Contents |
|---|---|
| `constant_ph_utils.inputs` | Reading the XVG files and `lambdareference.dat`. |
| `constant_ph_utils.potentials` | The double well and the pH term of GROMACS, for any barrier. |
| `constant_ph_utils.residues` | Titratable sites, and the residues reported in the results: a site, or the same residue of several chains pooled. |
| `constant_ph_utils.mdp` | The λ-dynamics settings of a GROMACS mdp file: pH, temperature, reference pKa, and the barrier of every site. |
| `constant_ph_utils.neighbours` | The sites whose Cβ atoms (the first side-chain carbon) lie close, from a `.gro` structure and its index file. |
| `constant_ph_utils.protonation` | The protonation state of each frame, by equations 18–19 of Aho et al. (2022) (see the [reference manual](reference-manual/protonation-states.md)), and the protonated fraction of a site. |
| `constant_ph_utils.sampling` | How each site is sampled inside one replica: changes of state, dwell times, autocorrelation time. |
| `constant_ph_utils.stats` | Statistics over replicas, the chain-difference test, convergence. |
| `constant_ph_utils.barrier` | The barrier check of one round: the reference site, reweighting, the allowance, the verdict, K and the predicted barrier. |
| `constant_ph_utils.barrier_record` | The record of a barrier search across rounds, and the barrier of every site in the next round. |
| `constant_ph_utils.export` | Everything written to disk except figures: replica labels, the tables behind the figures, CSV and NPZ writers. |
| `constant_ph_utils.plotting` | The figures: `replica`, `convergence`, `bars` and `barrier`, with the shared `style`. |
| `constant_ph_utils.cli` | The command line, `cph-analysis`. |
| `constant_ph_utils.barrier_cli` | The command line of the barrier estimate, `cph-barrier`. |

Each module imports only the modules above it in this table, and only
`plotting`, `cli` and `barrier_cli` need matplotlib. How the numbers are computed is described
in the [reference manual](reference-manual/README.md).

## Example

The fractions of the bundled reference system, written as CSV, and the
convergence of its histidines:

```python
import matplotlib.pyplot as plt
from constant_ph_utils import (XVGData, read_lambda_reference, build_sites, build_residues,
                               residue_stats, fraction_tables, replica_labels, write_table)
from constant_ph_utils.plotting import PlotOptions, plot_protonation_convergence

if __name__ == "__main__":          # XVGData loads with worker processes
    system = "tests/reference_data/GTR1I_IF_cph6"
    paths = [f"{system}/{md}/analysis" for md in ("MD1", "MD2", "MD3")]

    table = read_lambda_reference(f"{system}/lambdareference.dat")
    sites = build_sites(table)
    residues = build_residues(sites)              # build_residues(sites, ["A", "B"]) pools chains
    files = dict(zip(table["coord"], table["coordinateFile"]))
    coords = [c for site in sites for c in site.lambda_coords]
    replicas = [XVGData(p, lambda_coords=coords, filenames=files, num_threads=4) for p in paths]

    stats = {residue: residue_stats(residue, replicas) for residue in residues}
    wide, long = fraction_tables(residues, stats, replica_labels(paths))
    write_table(wide, "csv/protonation_fractions.csv")
    print(wide[["resname", "resid", "proton_avg", "proton_se", "n_replicas", "ci95_low", "ci95_high"]].head())

    his = [residue for residue in residues if residue.multistate]
    fig = plot_protonation_convergence(replicas, his, PlotOptions(cols=2, quality="Publication"),
                                       stats=stats)
    fig.savefig("histidine_convergence.png", dpi=300)
    plt.close(fig)
```

`XVGData` reads the files with a pool of worker processes, so a script that
creates it must guard its main code with `if __name__ == "__main__":`.

## Data model

| Class | What it is |
|---|---|
| `XVGData(analysis_dir, lambda_coords, num_rows=None, num_threads=2, verbose=False, filenames=None, begin_ps=0.0)` | The λ trajectories of one replica, read in parallel when created and indexed by λ-coordinate id (`coordids=`, the name before version 0.4, still works but warns): for `replica = XVGData(...)`, `replica[c]` is an (n, 2) array of time (ps) and λ, one row per frame. `filenames` maps each coordinate id to its file name (the `coordinateFile` column); `cphmd-coord-N.xvg` and `lambda-coord-N.xvg`, with N the coordinate id, are tried next. Raises `FileNotFoundError` listing the missing files (the first ten, and how many more), and `ValueError` when a file cannot be parsed or the coordinates do not share the same time column. `num_rows` truncates every trajectory, with a warning. `begin_ps` then discards the start: the arrays begin at the first frame at least `begin_ps` after the first frame read (`ValueError` if none is, or if `begin_ps` is negative or not finite). `t0` is the time of the first frame read, the start of the replica, and `begin_row` the row of the XVG files (from 0) of the first frame kept. |
| `Site(index, chain, resid, resname, lambda_coords)` | One titratable residue of one chain: its position in the table (`index`, from 0) and the λ-coordinate ids of its states 1..k (`lambda_coords`, called `coords` before 0.4; three for a histidine). `multistate` tells a histidine. |
| `Residue(resname, resid, sites)` | One residue as reported in the results: a single `Site`, or the equivalent sites of the chains pooled with `--chains`, in the order of the chains listed. `resid` is in the numbering of the first chain; `chains` and `multistate` are properties. |
| `ResidueStats` | The statistics of one residue over replicas (see below). |

`ResidueStats` holds:

| Attribute | Contents |
|---|---|
| `values` | Protonated fraction of each replica (rows) and chain (columns); NaN where undefined |
| `replica_values` | Each replica's fraction, the average of its defined chains |
| `avg`, `se`, `n_replicas` | Average (x̄) and standard error (SE) over the `n_replicas` replicas with a defined value; `se` is NaN for fewer than 2 |
| `dof`, `ci95` | Degrees of freedom (`n_replicas` − 1) and the 95 % confidence interval (low, high) from Student's t distribution, unclipped; NaN when not estimable |
| `ci95_bounded`, `ci95_clipped` | The 95 % interval clipped to [0, 1], as written to the CSV and NPZ files, and whether clipping changed it (`None` when the interval is undefined) |
| `chain_avg`, `chain_se`, `chain_n_replicas` | The same for each chain on its own |
| `chain_ci95_bounded` | Each chain's 95 % interval over replicas, clipped to [0, 1]; NaN where undefined or where that chain never changed state |
| `chain_diff`, `chain_flag` | Each chain's average difference from the other chains, and whether it is flagged |
| `asymmetric` | Whether any chain is flagged |
| `sampling`, `max_unassigned` | The `ResidueSampling` of the replicas and chains (attached by `residue_stats`; None from `fraction_stats` without `sampling`), and the threshold of `high_unassigned` |
| `ci95_estimable` | False when no replica of the residue changed state (`ci95` is then NaN), None with fewer than 2 replicas |
| `avg_cutoffs_01_09`, `cutoff_shift` | The average with the cutoffs 0.1/0.9 (computed by `residue_stats`, NaN otherwise), and the change of log<sub>10</sub> odds from `avg` to it |
| `n_eff_replicas`, `few_samples` | x̄(1 − x̄) / SE², the effective number of samples behind the average, and whether it is at most `FEW_SAMPLES` (20) |
| `n_eff_tau_total` | The effective number of samples the replicas' τ (autocorrelation times) imply, summed over replicas |
| `variance_ratio`, `slow_modes` | s², the variance of the replica fractions, over the variance their τ predicts, and whether it exceeds χ²<sub>0.95</sub>(n − 1) / (n − 1), with n the number of replicas |
| `never_left`, `some_never_left`, `once_only`, `disagree_without_exchange` | No replica changed state; some did not; exactly one change in each; none changed but they sit in different states |
| `exit_rate_max_per_ns` | For `never_left`: 3 / (total time analysed), the largest exit rate the data allow at 95 % |
| `half_diff_max`, `unassigned_share_max`, `high_unassigned`, `longest_dwell_share_max` | Largest half-run difference, unassigned share (and whether it exceeds `max_unassigned`), and longest-stay share over replicas |

The sampling checks are computed for each chain and the residue gets the
worst; those that compare replicas are undefined with fewer than two. See
[Sampling checks](reference-manual/statistics.md#sampling-checks). The names
before 0.4 (`mean`, `n`, `df`, `chain_mean`, `chain_n`) still work but warn
(`FutureWarning`); they are removed in 0.5.

How these are computed is described in the
[reference manual](reference-manual/statistics.md).

## Analysis: `constant_ph_utils`

Everything below is importable from `constant_ph_utils` itself; the heading
names the module it is defined in.

### `inputs`: reading the files

| Function | Description |
|---|---|
| `read_lambda_reference(path)` | Reads `lambdareference.dat` into a table with one row per coordinate: `resname`, `state`, `resid`, `chain`, `coordinateFile` and `coord` (the coordinate id, from 1). Repairs rows with an empty chain, reads `_` as an empty chain, and drops the charge-buffer (`BUF`) rows. Raises `ValueError` on an invalid table, including a residue name or chain that contains `/`, `\` or `..`. |
| `load_xvg(filepath, max_rows=None)` | Reads the time and λ columns of one XVG file; returns the array and whether it was truncated. |
| `xvg_time_span(filepath, max_rows=None)` | The times (ps) of the first and last data rows of an XVG file (the `max_rows`-th with `max_rows`), reading only the start and the end of the file. `cph-analysis` uses it to check `--begin` before loading. |
| `xvg_path(analysis_dir, coord_id, filenames=None)` | The file of a coordinate in a replica folder, as `XVGData` finds it. |

`XVGData` is described in the [data model](#data-model). The constant
`BUFFER_GROUP = "BUF"` is the group name of the charge-buffer rows, which
`read_lambda_reference` drops.

### `residues`: sites and chains

| Function | Description |
|---|---|
| `build_sites(ref)` | Groups the rows into `Site`s, one per titratable residue; checks the states of histidines and that no residue appears twice. |
| `site_ids(sites)` | Maps each coordinate id to its site number from 1 (the `lambda_N` of Debug panel titles). |
| `build_residues(sites, chains=None)` | The residues reported in the results: every site on its own, or, with `chains`, the sites of those chains paired by name and number (see [Homomers](user-guide/multi-chain.md#pairing)). Raises `ValueError` for an invalid chain list. |
| `chain_offsets(sites, chains)` | The numbering offset of each chain relative to the first, found from the residues that pair up. |

The constant `HISTIDINE_GROUPS = ("HSPT", "HIPT")` holds the group names of
the three-state histidines written by phbuilder, the tool that sets up the
simulations: for the force fields CHARMM36 and Amber ff14SB.

### `mdp`: the λ-dynamics settings of a run

An mdp file holds the run parameters of GROMACS (`MD.mdp`, or `mdout.mdp`, the
complete copy that grompp writes). Its λ-dynamics part gives the simulation
pH, the group types (phbuilder's `ASPT`, `GLUT`, `HSPT`, …, with the reference
pKa of each state) and one atom set per titratable site, with its barrier and
initial λ. GROMACS numbers the λ coordinates by walking the atom sets in
order, three for a histidine and one for any other site, so each site of
`lambdareference.dat` belongs to one atom set.

| Function | Description |
|---|---|
| `read_lambda_dynamics_settings(path)` | A `LambdaDynamicsSettings`: `ph`, `temperature` (the first `ref-t`, in K, as the constant-pH code uses it) and `atom_sets`, one `AtomSet` per atom set in mdp order, the charge buffer included. Raises `ValueError` if λ-dynamics is off, or if the pH, `ref-t`, a group type's name or a titratable state's reference pKa is missing, an atom set names an unknown group type, or its number of initial λ differs from its number of states. |
| `site_atom_sets(settings, sites)` | The `AtomSet` of each site, in the order of `sites`. Raises `ValueError` when a site has no atom set with its λ coordinates, the two name different group types, or the numbers of titratable atom sets and sites differ. |
| `replace_barriers(text, barriers, header=None)` | The text of an mdp file with new barriers: `barriers` maps an atom set's number to its barrier (kJ/mol). Only the values of those atom sets' barrier lines change; an atom set without one gets one after its last line; `header` is put first as a comment. Raises `ValueError` for an atom set that is not in the file, or a barrier line given twice or without a value. |
| `read_mdp(path)` | Every `key = value` of an mdp file, keyed as GROMACS matches them: lower case, without `-` and `_`. Text after `;` is a comment. Raises `ValueError` for a key given twice. |

An `AtomSet` has `number` (the n of `lambda-dynamics-atom-set<n>-…`),
`group_type`, `barrier` (kJ/mol, kilojoules per mole), `initial_lambda`,
`is_buffer`, `lambda_coords` (the coordinate ids of its states),
`reference_pka` (one per state) and `index_group` (the index group of its
atoms). As in GROMACS, an atom set without a barrier has
`DEFAULT_BARRIER = 7.5`, a buffer has barrier 0 whatever is written, and an
atom set without an index group uses the group `index`.

### `neighbours`: the sites close to each other

| Name | What it does |
|---|---|
| `read_gro(path)` | The first frame of a `.gro` file, as GROMACS reads it: atom names, residues, positions and box (nm, nanometres). A new residue starts wherever the residue number or name changes. |
| `read_index(path)`, `index_group(groups, name)` | The groups of an index file; the first group with a name, ignoring case, as grompp finds it. |
| `beta_carbons(sites, atom_sets, structure, groups)` | The Cβ position of every site, through the index group of its atom set. Raises `ValueError`, naming the site, when its atoms span two residues, its residue is not the site, or it has no Cβ or more than one. |
| `minimum_image_distance(a, b, box)`, `neighbour_pairs(positions, box, cutoff)` | Distances under the minimum-image convention of the periodic box, and the pairs within a cutoff (`NEIGHBOUR_CUTOFF = 7` Å, ångström, in `cph-barrier`). |

### `protonation`: protonation states

| Function | Description |
|---|---|
| `calculate_fractions(array_xvg)` | Protonated and deprotonated fractions of one single-site coordinate's (n, 2) array; NaN when no frame is assigned. |
| `calculate_histidine_fractions(array_xvgs)` | Protonated fraction of a histidine from the arrays of its states 1..k; NaN when no state is ever on. |
| `site_frame_counts(site, xvg_data, protonated_below=0.2, deprotonated_above=0.8)` | Per-frame protonated and deprotonated counts of a site in one replica; other cutoffs, such as `STRICT_CUTOFFS`, are given as the last two arguments (a histidine uses only `deprotonated_above`, as its "on" threshold). |
| `site_fraction(site, xvg_data, protonated_below=0.2, deprotonated_above=0.8)` | Protonated fraction of a site in one replica; NaN when undefined. |
| `site_running_avg(site, xvg_data)` | Time (ps) and running average of the protonated fraction of a site in one replica. |
| `residue_fractions(residue, replicas, protonated_below=0.2, deprotonated_above=0.8)` | Protonated fraction of a residue in each replica and chain, as a (replicas, chains) array. |

The thresholds are the constants `PROTONATED_BELOW = 0.2` and
`DEPROTONATED_ABOVE = 0.8`; `STRICT_CUTOFFS = (0.1, 0.9)` are those of the
[sensitivity check](reference-manual/protonation-states.md#sensitivity-to-the-cutoffs).

### `sampling`: sampling inside one replica

Diagnostics of how each site moves between its states in one replica, over
the frames of an `XVGData` (after `begin_ps`); they are not error bars (see
[Sampling inside one replica](reference-manual/protonation-states.md#sampling-inside-one-replica)).

| Function | Description |
|---|---|
| `site_states(site, xvg_data)` | The state of each frame as an int8 array (8-bit integers): 1 protonated, 0 deprotonated, −1 unassigned (for a histidine, state 1 on, one of states 2..k on, or neither). |
| `integrated_autocorrelation_time(x, window=5.0)` | τ = ½ + Σ ρ(t) of a series, in frames, as a pair: Geyer's initial positive and monotone sequence estimate, and Sokal's automatic-window estimate with c = `window`. Both NaN for a constant series. |
| `replica_sampling(site, xvg_data)` | The `ReplicaSampling` of a site in one replica. |
| `residue_sampling(residue, replicas)` | The `ResidueSampling` of a residue: one `ReplicaSampling` per replica and chain. |

`ReplicaSampling` holds, for one site in one replica (None or NaN where a
value does not apply):

| Attribute | Contents |
|---|---|
| `n_frames`, `n_assigned`, `unassigned_share` | Frames analysed, frames assigned to a state, and the share of the others |
| `dt_ps`, `window_ns` | Output interval, and the time the frames cover (`n_frames` · `dt_ps`) |
| `start_state` | State of the first assigned frame (1 or 0) |
| `transitions` | Changes of protonation state between consecutive assigned frames (a histidine: state 1 against states 2..k) |
| `transitions_100ps` | The same over the frames at every 100 ps; None when λ was written less often |
| `tautomer_transitions` | A histidine's changes between neutral states; None for other residues |
| `time_protonated_ns`, `time_deprotonated_ns`, `longest_dwell_share` | Time in each state and the longest stay as a share of the frames, the last state kept through unassigned frames |
| `proton_first_half`, `proton_second_half` | Protonated fraction of each half of the frames |
| `tau_ns`, `n_eff_tau` | Geyer's τ of the state over the assigned frames, in ns with the time per assigned frame, and n_assigned / (2τ); NaN when the state never changes |
| `tau_reliable` | False when the assigned frames span fewer than `RELIABLE_SPAN_TAU` (50) τ or Geyer's τ is more than `SLOW_TAIL_RATIO` (2) times Sokal's; None without τ |

`ResidueSampling` has `chains`, `per_replica[r][c]` and `array(name)`, which
gives a field as a (replicas, chains) float array (None as NaN, flags as 1.0
or 0.0). The constants are `SOKAL_WINDOW = 5.0`, `RELIABLE_SPAN_TAU = 50`,
`SLOW_TAIL_RATIO = 2.0` and `THINNED_SPACING_PS = 100.0`.

### `stats`: statistics over replicas

| Function | Description |
|---|---|
| `residue_stats(residue, replicas, min_difference=0.1, max_unassigned=0.3)` | The `ResidueStats` of a residue, with its sampling in each replica and chain (`residue_sampling`) for the sampling checks. |
| `fraction_stats(values, min_difference=0.1, sampling=None, max_unassigned=0.3)` | The `ResidueStats` of a (replicas, chains) array of fractions; `sampling`, a `ResidueSampling` of the same shape, enables the sampling checks. |
| `residue_convergence(residue, replicas)` | Running fraction over replicas against the time elapsed since each replica's start (`XVGData.t0`, so the curves start at `begin_ps`), up to the end of the shortest: elapsed time (ps), average, standard error and number of replicas at each time. A replica is left out at the times before its first frame. |
| `convergence_curves(residue, replicas, per_chain=False, max_points=2000)` | The convergence curves of a residue as drawn and exported: a list of `ConvergenceCurve`, one for the residue (`chain` None) or one per chain. |
| `ConvergenceCurve` | Unpacks as `(chain, time, avg, se, n_replicas)`, as the tuples before 0.4, and adds `points`, the indices drawn and exported (`sampled_frames(len(time), max_points)`), and `replica_values`, each replica's running fraction at those points, a (replicas, points) array whose average is `avg[points]`. |
| `sampled_frames(n, max_points)` | The frames drawn and exported out of `n`: a regular stride of about `max_points`, always with the last frame. (Defined in `export` before 0.4.) |
| `avg_se(values)` | Average, standard error and number of defined values. |
| `t_quantile(q, dof)` | Quantile of Student's t distribution with `dof` degrees of freedom, computed by the SciPy library (`scipy.stats.t`). |
| `t_cdf(t, df)` | **Deprecated in 0.4, removed in 0.5.** Distribution function of Student's t; warns (`FutureWarning`) and names its replacement, `scipy.stats.t.cdf(t, df)`. |

The chain-difference threshold is the constant `CHAIN_DIFF_MIN = 0.1`; the
sampling checks use `FEW_SAMPLES = 20`, `UNASSIGNED_MAX = 0.3` and
`SLOW_MODES_LEVEL = 0.95`.

### `potentials`: the double well and the pH term

The two terms of the GROMACS λ-dynamics energy that change with the barrier,
as GROMACS 2021-beta1 constant-pH (commit 28807b1) computes them, in single
precision. Energies are in kJ/mol, temperatures in K (kelvin).

| Name | What it does |
|---|---|
| `double_well_parameters(barrier)` | The `DoubleWellParameters` of a barrier (`s`, `f`, `st`, `m`, `a`, `b`, `k`, `d`, `iterations`, `converged`), found as GROMACS finds them; cached. |
| `double_well(lambdas, barrier)` | The double-well energy at each λ. |
| `ph_term(lambdas, barrier, reference_pka, ph, temperature)` | The pH term at each λ, for a state with that reference pKa. |
| `site_energy(lambdas, barrier, reference_pka, ph, temperature)` | Both terms summed over a site's λ coordinates: `lambdas` has one column per state, `reference_pka` one value per state. |

`MOLAR_GAS_CONSTANT` is R in kJ/(mol K), as GROMACS defines it.

### `barrier`: the check of one round

What `cph-barrier check` computes for one site; see the
[reference manual](reference-manual/barrier-estimation.md). A *share* is a
fraction of frames; *unassigned* frames are those at fractional charge.

| Name | What it does |
|---|---|
| `ReferenceSite(reference_pka, ph, temperature, barrier=7.5, *, protonated_below, deprotonated_above)` | The reference site: the residue alone in water at the reference barrier. `probabilities(tilts)` gives its state probabilities and unassigned share for given tilts, `fit_tilts(populations)` the tilts that give those populations, `unassigned_share(populations)` its unassigned share at those populations, and `max_unassigned_share()` the largest share any populations give. |
| `site_lambdas(site, xvg_data)`, `site_clean_states(site, xvg_data)` | A site's λ in one replica, one column per state, and its clean state in each frame (−1 unassigned). A histidine keeps its two neutral states apart. |
| `reweight(lambdas, states, barrier, barriers, reference_pka, ph, temperature)` | A `ReweightedCurve`: what one replica, simulated at `barrier`, predicts at each of `barriers`: its unassigned share, its populations and `kish_neff`, the share of frames that effectively remain. `reweight_site(site, xvg_data, …)` does the same from a site. |
| `allowance(reference_share, k, floor=0.05)` | The allowance: the unassigned share a replica may show at its barrier, max(floor, K × the reference share). |
| `site_excess(unassigned_share, allowances)` | A `SiteExcess`: the mean over replicas of share − allowance, each replica's own, and the standard error s/√n. |
| `check_site(unassigned_share, allowances, level=0.95)` | A `SiteCheck`: the verdict, `"PASS"` or `"FAIL"`, and whether it is clear (beyond t × SE) or borderline. |
| `is_healthy(unassigned_share, protonated_share, reference_share)` | Whether a site is ordinary enough to calibrate K (`HEALTHY_LIMITS`). |
| `calibrate_k(ratios, *, quantile=0.95, min_sites=10)` | A `KCalibration` from the healthy sites' ratios of unassigned share to reference share; raises `KCalibrationError` with fewer than `min_sites` sites, or when their median ratio lies outside 0.75–1.33. |
| `allowance_curves(curves, reference, k, floor=0.05)` | Each replica's allowance at each barrier of its curve, from its reweighted populations. |
| `predict_barrier(curves, allowances, level=0.95, kish_neff_min=0.10)` | A `BarrierPrediction`: the verdict at the simulated barrier, the predicted barrier with its interval, each replica's own prediction, and the data reach. |

The constants are `REFERENCE_BARRIER = 7.5`, `FLOOR = 0.05`,
`CLEAR_LEVEL = 0.95`, `MIN_REPLICAS = 2`, `MIN_REPLICA_NS = 10` (ns after the
burn-in), `KISH_NEFF_MIN = 0.10`, `POPULATION_CLIP` and `MAX_SHARE_MARGIN`.

### `barrier_record`: the record across rounds

Not imported by the package itself: `from constant_ph_utils import barrier_record`.
It holds the rules of [Rounds and the record](reference-manual/barrier-estimation.md#rounds-and-the-record)
as plain functions.

| Name | What it does |
|---|---|
| `Grid(start, stop, step)` | The barriers a site may take (7.5 to 30 by 0.5 in `cph-barrier`). |
| `Result`, `State` | One round's result of a site, and what the record says after it: B_fail, the highest barrier that failed, and B_pass, the lowest that passed. |
| `replay(history, grid)`, `state_of(in_use, grid)` | Applies the rules to a site's results, oldest first; which results stay in use, and the state they give. |
| `next_barrier(history, state, grid, changes=None, blind_raise=0)` | The site's barrier in the next round, the rule that chose it and whether it is settled. |
| `next_kind(states, search_rounds, max_search_rounds)`, `confirmation_barrier(state, proposal)`, `confirmation_verdict(verdict, clear)` | Whether the next round searches or confirms, and the barrier and final word of a confirmation round. |
| `build_record(checks, grid, neighbours=None)`, `next_barriers(checks, grid, neighbours, blind_raise, max_search_rounds)` | From the `barrier_check.csv` tables of every round: `pass_fail_record.csv`, and the next barriers with a summary. |

The constants are `MAX_SEARCH_ROUNDS = 4` and `BLIND_RAISE = 5.0` (kJ/mol).

### `export`: output files

Everything written to disk except the figures. The tables hold the points the
figures draw, as in the [CSV files](user-guide/output-files.md#csv-files) of
`cph-analysis`.

| Function | Description |
|---|---|
| `replica_labels(paths)` | Short distinct names of replica folders, as used in output names (see [Replica names](user-guide/output-files.md#replica-names)). Raises `ValueError` when a folder is given twice. |
| `check_output_names(labels, chains=())` | Raises `ValueError` when a replica label or a pooled chain X (its `X_avg`, `X_se`, `X_diff` columns) would overwrite another column of the CSV tables. `fraction_tables` calls it; `cph-analysis` calls it before loading. |
| `running_avg_table(xvg_data, sites, max_points=2000)` | The running average of the protonated fraction of each site of one replica at the points drawn, as in `{MD}_protonation_running_avg.csv` (`{MD}` is the replica's name); `frame` is the row of the XVG files, also after `begin_ps`. |
| `convergence_table(replicas, residues, per_chain=False, max_points=2000, curves=None, labels=None)` | The points of the convergence curves, as in `protonation_convergence.csv` (or `protonation_convergence_chains.csv` with `per_chain=True`); with `labels`, one column per replica. `curves` from `convergence_curves` with the same `max_points` avoids computing them again. Raises `ValueError` when a label would overwrite another column or the curves were computed for other points. |
| `fraction_tables(residues, stats, labels)` | The `protonation_fractions.csv` and `protonation_fractions_long.csv` tables, with one column per replica named by `labels`; when the statistics carry their sampling (`residue_stats`), the sampling checks end the first table and the sampling fields the second (see [CSV files](user-guide/output-files.md#protonation_fractionscsv)). Raises `ValueError` when a name would overwrite another column (`check_output_names`). |
| `write_table(table, path)` | Writes a table as CSV, without its index, creating the folder. |
| `save_running_avg_npz(xvg_data, sites, folder)` | Saves each site's full running average in one replica as `[<chain>_]<resname>_<resid>_protonation_running_avg.npz` (`time_ps`, `res_proton_running_avg`). |
| `save_fraction_npz(residues, stats, folder)` | Saves each residue's statistics as `[<chains>_]<resname>_<resid>_protonation_fraction.npz`, with the sampling checks and fields when the statistics carry their sampling (see [NPZ files](user-guide/output-files.md#npz-files)). |

Both NPZ writers raise `ValueError`, before writing anything, when a residue
name or chain contains `/`, `\` or `..`, which would put a file outside
`folder`.

### Names renamed in 0.4

These names of 0.3 still work in 0.4 but warn (`FutureWarning`) and are
removed in 0.5: `PROT_BELOW`, `DEPROT_ABOVE` (now `PROTONATED_BELOW`,
`DEPROTONATED_ABOVE`), `site_timeseries` (`site_running_avg`), `mean_se`
(`avg_se`), `sample_frames` (`sampled_frames`), `timeseries_table`
(`running_avg_table`), `save_timeseries_npz` (`save_running_avg_npz`),
`plotting.plot_protonation_timeseries` (`plot_protonation_running_avg`),
`lambda_ids` (`site_ids`), `ResidueGroup` (`Residue`), `build_groups`
(`build_residues`), `group_fractions` (`residue_fractions`), `GroupStats`
(`ResidueStats`), `group_stats` (`residue_stats`), `group_convergence`
(`residue_convergence`), the `ResidueStats` and `Site` attributes above,
`XVGData(coordids=...)`, and the keyword `group=` (now `residue=`) or
`groups=` (now `residues=`) of the functions that take residues.

### Removed: the coordinate-based functions of 0.1

`get_replica_fractions`, `get_statistics`, `get_protonation_timeseries`,
`get_histidine_replica_fractions`, `get_histidine_statistics`,
`get_histidine_protonation_timeseries` and `resid2coordid`, deprecated in 0.2,
are removed in 0.3. Their replacements are listed in the
[release notes](release-notes/0.3/major/removed-functionality.md).

## Figures: `constant_ph_utils.plotting`

Everything below is importable from `constant_ph_utils.plotting`. `PlotOptions`
is defined in `plotting.style`, the λ histograms and running averages in
`plotting.replica`, the convergence plots in `plotting.convergence`, the
bar charts in `plotting.bars` and the barrier curves in `plotting.barrier`. Every function returns its figures and writes
nothing: save them with `fig.savefig(...)` and close them with
`plt.close(fig)`; the numbers behind them are written by
[`export`](#export-output-files).

| Function | Returns | Description |
|---|---|---|
| `PlotOptions(rows=None, cols=5, quality="Debug", single_letter=False, max_points=2000, convergence_spread="replicas")` | | Layout and titles of the three grids below: `rows=None` sizes a grid to its panels, and a grid too small gets the rows it needs; `convergence_spread` is `"replicas"` (each replica a thin line) or `"se"` (the ± SE band of version 0.3), as `--convergence-spread`; `quality` sets the panel titles (`"Debug"` or `"Publication"`, as `--plot-type`); `max_points` to twice as many points are drawn and exported per curve. `single_letter=False` labels residues `Glu75`; `cph-analysis` passes `True` (`E75`) unless `--no-single-letter`. |
| `plot_lambda_hist(xvg_data, sites, opts)` | `Figure` | λ histograms of one replica, one panel per coordinate. |
| `plot_protonation_running_avg(xvg_data, sites, opts)` | `Figure` | Running average of the protonated fraction of each site of one replica against simulated time (ns). |
| `plot_protonation_convergence(replicas, residues, opts, stats=None, per_chain=False, curves=None)` | `Figure` | The running fraction of each residue against elapsed time: each replica as a thin line (legend of the replicas) under their average, or the average ± SE band with `opts.convergence_spread="se"`, and the full-run average dashed; `per_chain=True` draws one curve per chain. Lines carry a gid (matplotlib's group identifier of a drawn element): `average`, `replica:<name>`, with `:<chain>` per chain. `curves` from `convergence_curves` avoids computing them again. |
| `plot_protonation_fraction(replicas, residues, stats=None, single_letter=False, max_bars_per_subplot=25, show_replicas=True, per_chain=False, error_bars="ci95")` | `list` of `Figure` | The protonation-fraction pages. `error_bars="ci95"`: each bar's 95 % interval, clipped to [0, 1] (`ci95_bounded`, or `chain_ci95_bounded` with `per_chain`), none where it is undefined or not estimable; `"se"`: ± 1 standard error, the bars of version 0.3. |
| `single_residue_convergence(residue, replicas, single_letter=True, all_chains=None, stats=None, max_points=2000, per_chain=False, convergence_spread="replicas")` | `Figure` | The convergence of one residue as its own figure. |
| `plot_barrier_curves(title, prediction, curves, labels, kish_neff_min)` | `Figure` | One site's curves against the barrier, as `cph-barrier check` draws them: each replica's unassigned share and allowance, the simulated and predicted barriers, the data reach, and each replica's `kish_neff` below. |

`stats` is a `{residue: ResidueStats}` dictionary (a single `ResidueStats` for
`single_residue_convergence`); it is computed when omitted.

The labels and layout use these constants, all available from
`constant_ph_utils.plotting`:

| Constant | Value |
|---|---|
| `ONE_LETTER` | One-letter code of each titratable residue type, by three-letter name: `{"Arg": "R", "Lys": "K", "Glu": "E", "Asp": "D", "His": "H", "Cys": "C", "Tyr": "Y"}`. |
| `RESIDUE_OF_GROUP` | The amino acid of the phbuilder groups named after one form of their residue, without the trailing `T`: `{"HSP": "HIS", "HIP": "HIS", "ASH": "ASP", "GLH": "GLU"}` (see [Residue labels](user-guide/output-files.md#residue-labels)). |
| `PANEL_INCHES` | Size of one grid cell in inches, `(3.0, 2.0)`; the title is added on top. |
| `MAX_REPLICA_LINES` | Above this many replica lines in a convergence panel (20), their range is shaded instead. |
| `ERROR_BARS` | What the error bars of `plot_protonation_fraction` can show: `("ci95", "se")`. |
| `CHAIN_COLORS` | Colours of the chains in per-chain plots, in the order the chains first appear; the first is also the colour of the averaged bars. |

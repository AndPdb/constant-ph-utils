<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the command line and its outputs

## 95 % intervals are clipped to [0, 1]

`ci95_low` and `ci95_high`, the ends of the 95 % confidence interval in
`protonation_fractions.csv`, are now clipped to
[0, 1], the range of a fraction, and a new column `ci95_clipped` says where
clipping changed them. The true fraction lies in [0, 1], so the clipped
interval keeps its 95 % coverage; only impossible values are removed. With
three replicas many intervals reached outside [0, 1]: 30 of the 77 residues of
the bundled system, for example glutamate Glu473's [−0.20, 1.42], now [0, 1].
The raw interval can be rebuilt as
`proton_avg` ± t(0.975, n − 1) · `proton_se`, where n is the number of replicas
with a defined fraction (`n_replicas`) and t(0.975, n − 1) the 97.5th
percentile of Student's t distribution with n − 1 degrees of freedom. The NPZ
files (`.npz`, the archives of arrays of the numerical library
NumPy) of `--npz-output` gain `ci95_low`, `ci95_high` and `ci95_clipped`, and
the `Statistics:` line of the run says that intervals are clipped. Every other
number is unchanged.

## The degrees-of-freedom column is now `dof`

The column `df` of `protonation_fractions.csv` is renamed `dof`, so that it is
not mistaken for a pandas DataFrame (a table of the pandas data library, `df`
by convention) in scripts that read the table. Its values are unchanged: the
degrees of freedom of the standard error, n − 1. Scripts that read `df` must
read `dof`.

## Clearer names in the output files

Names that could be misread are renamed. Scripts that read the outputs must use
the new names; the values are unchanged. In the file names, `{MD}` is a
replica's name and `{prefix}` joins the names of all replicas.

| Before 0.4 | From 0.4 | Why |
|---|---|---|
| `prot_avg`, `prot_se` | `proton_avg`, `proton_se` | "prot" reads as protein |
| `prot_mean` (convergence tables) | `proton_avg` | one word for the average everywhere |
| `prot_fraction` (long fraction table) | `proton_fraction` | as above |
| `prot_fraction` (running-average tables) | `proton_running_avg` | the value is a running average |
| `n` | `n_replicas` | `n` alone could be frames or samples |
| `sample_chain` | `site_chain` | the chain of the site the value comes from |
| `{MD}_protonation_timeseries.csv`, `{MD}_timeseries.png` | `{MD}_protonation_running_avg.csv`, `{MD}_running_avg.png` | they show the running average of the protonated fraction, not a series of states |
| NPZ keys `res_prot_avg`, `res_prot_se`, `n` | `res_proton_avg`, `res_proton_se`, `n_replicas` | as above |
| NPZ folder `npz_protfrac/` | `npz_proton_fraction/` | as above |
| `{prefix}_protonfraction….png` (bar charts) | `{prefix}_protonation_fraction….png` | the words of the CSV (comma-separated values) and NPZ files |

The progress line "Plotting protonation time series" now reads "Plotting
protonation running averages". The help of `--run-type` and `--plot-type`
explains that the two options are independent, although both take `Debug` or
`Publication`, and that their defaults are opposite.

## Figures and messages use the words of the tables

The y axis of the bar charts and of the `Res_{N}.png` plots (one for each
residue number N of `--res-ids`) now reads "Protonated fraction" (it read
"Protonation Fraction" and "Protonation fraction"), the quantity of the
`proton_*` columns. The captions, legends and run messages say "average"
where they said "mean", as the `proton_avg` column does: "average ± SE over
replicas" (SE: the standard error), "average over full runs", "running
average". With a single replica the `Statistics:` line says "over the 1
replica", not "1 replicas". The numbers are unchanged; only the text of the
bar-chart, convergence and `Res_{N}` figures differs from 0.3.

## `--begin` discards the start of each replica

The new option `--begin T` discards the first T ns (nanoseconds) of every
replica (see [New and improved features](features.md)). The run prints how many
frames of each replica were discarded, and warns when more than half of a
replica is. Times and frame numbers in the outputs stay those of the XVG files
(XVG is the text format of the plot files that the molecular-dynamics program
GROMACS writes): the `frame` column of the running-average CSV files is the row
of the XVG files, and that of the convergence tables the row of the shortest
replica, both counted from 0 before discarding; the convergence curves and
their `time_ps` start at T, the time elapsed since the start of the replicas.
The note on replicas of different lengths gives the lengths analysed.

The convergence curves now count the elapsed time from each replica's first
frame read, and leave a replica out at the times before its first frame. Without
`--begin` this is the same as before, and every output is unchanged.

## No interval for a residue that never changed state

When no replica of a residue changed state, its fraction is 0 or 1 in each
replica and the standard error is often 0: this means that no change was seen,
not that the fraction is known precisely. The 95 % interval of such a residue
is now left empty in `protonation_fractions.csv` (`ci95_low`, `ci95_high` and
`ci95_clipped`) and NaN ("not a number", an undefined value) in the NPZ files,
instead of the point [x̄, x̄], where x̄ is the average protonated fraction over
replicas; its average and standard error are unchanged. This is the case for 38
of the 77 residues of the bundled system. See
[Statistics](../../../reference-manual/statistics.md#mean-standard-error-and-95--interval).

## Sampling columns and messages

`protonation_fractions.csv` ends with the sampling checks of each residue
(`n_eff_replicas`, `few_samples`, `n_eff_tau_total`, `variance_ratio`,
`slow_modes`, `never_left`, `some_never_left`, `once_only`,
`disagree_without_exchange`, `exit_rate_max_per_ns`, `unassigned_share_max`,
`high_unassigned`, `half_diff_max`, `longest_dwell_share_max`), and
`protonation_fractions_long.csv` with the sampling of each residue in each
replica and chain (changes of state, time in each state, autocorrelation time
and more). The NPZ files hold the same, as numbers. Flags are `True`,
`False` or empty where they do not apply, never `False` for "not computed".
See [Output files](../../../user-guide/output-files.md#sampling-checks).

A Publication run names the residues that never changed state (with the bound
on their rate of leaving it), that changed state once in every replica, whose
intervals were clipped, that rest on few independent samples, whose replicas
differ more than their own sampling explains, that sit in different states
without exchanging, or that are unassigned in more than 30 % of a replica,
at most ten names per message. The new option `--unassigned-max` sets that
30 %. A replica folder can no longer be named like one of the new columns.
Every number of 0.3 is unchanged.

## Cutoff-sensitivity columns

`protonation_fractions.csv` ends with `proton_avg_cutoffs_01_09`, the
average with the cutoffs 0.1/0.9, and `cutoff_shift`, its change of log₁₀
odds from `proton_avg`; the NPZ files hold them as
`res_proton_avg_cutoffs_01_09` and `cutoff_shift`. See
[Output files](../../../user-guide/output-files.md#sampling-checks).

## Each replica in the convergence tables

`protonation_convergence.csv` and `protonation_convergence_chains.csv` gain
one column per replica, named after it: that replica's running protonated
fraction at each time (with `--chains`, the average of its chains, or the
chain of `site_chain`), whose average over replicas is `proton_avg`. With
three replicas the ± SE band is a 58 % interval; the replicas themselves
show which one stands apart. The other columns are unchanged.

## Convergence plots show each replica

The convergence grid and the `Res_{N}.png` plots draw each replica's running
protonated fraction as a thin line, named in a legend, under their average
as a thick line, instead of the average ± SE band. With three replicas that
band covers the true value only about 58 % of the time, and it hides which
replica stands apart; Grossfield et al. (2019) advise plotting all the points
when there are fewer than ten. Above 20 lines in a panel (many chains with
`--chain-plots separate`), the range of the replicas is shaded instead.
The new option `--convergence-spread se` draws the band of 0.3. The lines
are those of the replica columns of the convergence tables.

## Bar charts show the 95 % interval

The error bars of the protonation-fraction bar charts are now the 95 %
interval of `protonation_fractions.csv` (`ci95_low` to `ci95_high`: Student's
t, clipped to [0, 1]) instead of ± 1 standard error, which with three replicas
covers the true value only 58 % of the time. A residue that never changed
state in any replica has no error bar, since its interval is not estimable,
and the caption of its page says so. Per-chain bars (`--chain-plots separate`
or `both`) show each chain's own interval. The new option
`--fraction-error-bars se` draws the bars of 0.3, unchanged.

## Title of the running-average figures

With `--plot-type Publication`, the running-average figures are titled
"Running average of the protonated fraction", not "Protonation
time-series", in step with their file names.


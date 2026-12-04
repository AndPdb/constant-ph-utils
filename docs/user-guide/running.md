# Running the analysis

`cph-analysis` analyses all replicas of one system, that is, its independent
simulations, in a single run. Each replica is a folder of XVG files (the text
format of the plot files that GROMACS, the molecular-dynamics program, writes),
one per λ coordinate: λ moves between 0 (the protonated state) and 1 (the
deprotonated state) of a titratable residue, and a histidine has one λ per
state. From the repository folder, on the bundled reference system:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD2/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --csv-output csv/
```

The command is installed with the package (see the
[README](../../README.md#installation)) and works from any folder; relative
paths are relative to the folder you run it from. Two other ways to run the
same analysis take the same options:

- `python -m constant_ph_utils`, with the package installed;
- `python run.py` from the repository folder, or
  `python /path/to/constant-ph-utils/run.py` from anywhere, without
  installing the package (its requirements must be installed).

## Run types

| `--run-type` | What is made |
|---|---|
| `Publication` (default) | For each replica, the λ histograms and the running average of the protonated fraction; then, over all replicas, the statistics, the convergence plots and the protonation-fraction bar charts (and the `--res-ids` plots). |
| `Debug` | Only the λ histograms and running averages of each replica, and the path of every XVG file as it is loaded. Use it to check single replicas, or a single trajectory. |

The statistics need at least two replicas: with one replica a `Publication`
run warns that the standard errors are undefined and draws no error bars.

**`--run-type` and `--plot-type` are independent**, although both take
`Debug` or `Publication`. `--run-type` decides what is computed (above);
`--plot-type` only changes the panel titles of the grids (see
[Figures](#figures)). Their defaults are opposite: a run without either option
is a `Publication` run with `Debug` titles (coordinate and site numbers). For
figures with residue names, add `--plot-type Publication`; to skip the
statistics, add `--run-type Debug`. In the Python API (application programming
interface: the package's functions and classes) the panel titles are
`PlotOptions(quality=...)`.

## Options

### Input and output

| Option | Default | Description |
|---|---|---|
| `--lambdaref-path DIR` | *required* | Folder holding `lambdareference.dat`. |
| `--paths-md DIR [DIR ...]` | *required* | One folder per replica, holding its XVG files. Outputs are named after these folders: see [Replica names](output-files.md#replica-names). |
| `--dir-plot DIR` | *required* | Folder of the figures, created with its parents if missing. |
| `--csv-output DIR` | off | Also write the numbers behind the figures as CSV files (comma-separated values) in `DIR`, created if missing: see [CSV files](output-files.md#csv-files). |
| `--npz-output` | off | Also save each residue's statistics as an NPZ file (NumPy's archive of arrays) in `<dir-plot>/npz_proton_fraction/` (`Publication` runs): see [NPZ files](output-files.md#npz-files). |

### What to analyse

| Option | Default | Description |
|---|---|---|
| `--run-type {Debug,Publication}` | `Publication` | See [Run types](#run-types). |
| `--res-ids N [N ...]` | none | Residue numbers to plot on their own as a convergence figure, `Res_<N>.png` (`Publication` runs). With `--chains`, use the numbering of the first chain listed. A number that matches residues of several chains is plotted for the first of them, with a note. |
| `--chains C C [C ...]` | none | Chains of a homomer to pool: equivalent residues are paired by name and number, and reported once. See [Homomers](multi-chain.md). |
| `--chain-plots {average,separate,both}` | `average` | With `--chains`: draw the fractions and convergence averaged over the chains, one bar and curve per chain (files with a `_chains` suffix), or both. The CSV files hold both views in every case. |
| `--begin T` | `0` | Discard the first `T` nanoseconds (ns) of every replica, counted from its first frame (the time of its first XVG row): every figure, table and statistic uses the rest; times and frame numbers stay those of the XVG files. Choose `T` from the running averages: see [Discarding the start](../reference-manual/statistics.md#discarding-the-start). |
| `--unassigned-max SHARE` | `0.3` | Warn about residues unassigned (λ between 0.2 and 0.8) in more than this share of the frames of a replica: see [Sampling checks](../reference-manual/statistics.md#sampling-checks). |
| `--xvg-rows N` | all | Read at most `N` frames per XVG file. This truncates the trajectories and changes the results; a warning says so. Use it for quick tests only. |

### Figures

| Option | Default | Description |
|---|---|---|
| `--plot-type {Debug,Publication}` | `Debug` | Only the panel titles of the histogram, running-average and convergence grids (independent of `--run-type`): `Debug` gives coordinate and site numbers (`coord_4-lambda_4`), `Publication` gives residue names (`E75`: one-letter code and number). |
| `--plot-rows N` | as needed | Rows of the grids. By default each grid has the rows its panels need; a given number of rows grows when the panels do not fit. |
| `--plot-cols N` | `5` | Columns of the grids. Each cell is 3 × 2 inches, plus the title on top. |
| `--convergence-spread {replicas,se}` | `replicas` | How the convergence plots show the replicas: each one as a thin line under their average (their range shaded above 20 lines in a panel), or, with `se`, the band of the average ± its standard error (SE), as in version 0.3. See [Convergence](output-files.md#convergence). |
| `--fraction-error-bars {ci95,se}` | `ci95` | What the error bars of the protonation-fraction bar charts show: the 95 % confidence interval (`ci95`) over the replicas, as in the CSV files (Student's t distribution, clipped to [0, 1]; none for a residue that never changed state), or, with `se`, ± 1 standard error, the bars of version 0.3 (a 58 % interval with three replicas). See [Protonation fractions](output-files.md#protonation-fractions). |
| `--no-single-letter` | off | Label residues with three-letter codes (`Glu75`) instead of one-letter codes (`E75`). |
| `--no-replica-dots` | off | Leave out the dots that show each replica's value on the fraction bars. |

### Run

| Option | Default | Description |
|---|---|---|
| `--threads N` | `8` | Worker processes that read the XVG files. |
| `--profile` | off | Profile the run with cProfile, Python's profiler: see [Profiling](#profiling). |
| `--version` | | Print the version and exit. |
| `-h`, `--help` | | Print every option with its default and exit. |

## Checks before loading

Every argument is checked before any XVG file is read, so that a mistake stops
the run at once with a message naming it:

- `lambdareference.dat` is missing from `--lambdaref-path`, or one of its rows
  is not valid (see [Input files](input-files.md#lambdareferencedat));
- a replica folder does not exist (all missing folders are listed), or the
  same folder is given twice;
- `--chains` lists fewer than two chains, a chain twice, or a chain that is not
  in the table, or its chains cannot be paired (see
  [Homomers](multi-chain.md#checks));
- a `--res-ids` number is not a titratable residue;
- `--begin` is negative or not a number, or beyond the end of a replica (the
  times of one XVG file per replica are read, after `--xvg-rows`);
- `--unassigned-max` is not between 0 and 1;
- with `--csv-output` in a Publication run, a replica folder or pooled chain
  whose name would overwrite a column of the CSV tables (see
  [Replica names](output-files.md#replica-names));
- `--threads`, `--xvg-rows`, `--plot-rows` or `--plot-cols` is below 1.

Missing XVG files are found when each replica starts loading, before anything
is analysed: the error lists those of that replica (the first ten, and how many
more).

## Messages

Besides the progress lines, a run prints what you need to read its results
correctly. Lists of residues stop at ten names, followed by how many more. In
the messages below, N and M stand for numbers, T for the `--begin` time, and
`...` for text left out:

| Message | Meaning |
|---|---|
| `Statistics: ...` | How the numbers over replicas are made: each replica's protonated fraction (the average of its chains with `--chains`), then the average ± SE over replicas, weighted equally, with n − 1 degrees of freedom, n being the number of replicas with a defined fraction; 95 % intervals from Student's t distribution, clipped to [0, 1]. |
| `Note: N residue(s) never changed state in any replica ...` | A standard error of 0 means that no change was seen: their intervals are left empty, and the bound on their rate of leaving the state is given. See [Sampling checks](../reference-manual/statistics.md#sampling-checks). |
| `Note: N residue(s) changed state exactly once in every replica ...` | They left their starting state and never returned: discard the start with `--begin`. |
| `Note: N of the M estimable 95 % intervals ... are clipped ...` | Intervals cut to [0, 1] (`ci95_clipped`). |
| `Note: the autocorrelation time τ is not reliable in ...` | Replica series too short for their τ (the integrated autocorrelation time of the protonation state, its "memory time"), or with a slow tail (`tau_reliable` in the long table, `protonation_fractions_long.csv`). |
| `Warning: N residue(s) rest on few independent samples ...` | `few_samples`, with each residue's effective number of independent samples, `n_eff_replicas`. |
| `Warning: N residue(s) differ between replicas more than each replica's own sampling explains ...` | `slow_modes`, with each residue's `variance_ratio`. |
| `Warning: N residue(s) sit in different states in different replicas ...` | `disagree_without_exchange`. |
| `Warning: N residue(s) are unassigned ... in more than 30 % ...` | `high_unassigned`, with each residue's largest share; the limit is `--unassigned-max`. |
| `Warning: with a single replica (n = 1) ...` | The standard errors are undefined; run independent replicas to estimate the uncertainty. |
| `Note: the replicas differ in length ...` | Each replica still counts once in the fractions; the convergence plots end at the end of the shortest replica. With `--begin`, the lengths are those analysed. |
| `Warning: ... residue(s) differ between chains ...` | With `--chains`: chains whose fractions differ consistently. See [Chain differences](multi-chain.md#chain-differences). |
| `Warning: ... residue(s) are not in every chain ...` | With `--chains`: residues averaged over fewer chains than the others. |
| `Note: chain ... is not in --chains ...` | Chains of the table that are not listed are analysed on their own. |
| `Note: ignoring charge-buffer coordinate(s) ...` | The `BUF` row of `lambdareference.dat` is skipped. |
| `Note: --begin T ns: the frames before T ns of each replica are discarded ...` | How many frames of each replica `--begin` discarded, and their share. |
| `Warning: --begin T ns discards more than half of replica(s) ...` | The fractions of those replicas rest on less than half of their frames. |
| `Warning: --xvg-rows ... truncated ...` | The trajectories were cut; the results cover only the time given. |
| `Note: --res-ids plots are made in Publication runs only ...` | `--res-ids` in a `Debug` run draws nothing. |
| `Note: --res-ids N matches ... residues ...` | Residue N is in several chains that are not pooled; the first one is plotted. |
| `Note: --chain-plots ... needs chains pooled with --chains ...` | Without pooled chains there is one view: the averaged figures are drawn. |

## Examples

Check one replica quickly:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
  --dir-plot plots/ \
  --run-type Debug
```

Three replicas, residue names in every panel, single-residue convergence of
three residues, CSV and NPZ export:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD2/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --plot-type Publication \
  --res-ids 75 78 513 \
  --csv-output csv/ \
  --npz-output
```

The same, without the first 10 ns of every replica:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD2/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots_begin10/ \
  --plot-type Publication \
  --begin 10 \
  --csv-output csv_begin10/
```

Three-letter labels and a 4-column grid:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD2/analysis \
             tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --no-single-letter \
  --plot-cols 4
```

A homodimer, with the fractions and convergence both averaged over the chains
and per chain (the bundled reference system has a single chain, so this needs
your own data):

```bash
cph-analysis \
  --lambdaref-path dimer/ \
  --paths-md dimer/MD1/analysis dimer/MD2/analysis dimer/MD3/analysis \
  --dir-plot plots/ \
  --plot-type Publication \
  --chains A B \
  --chain-plots both \
  --csv-output csv/
```

## Memory and run time

All λ data is held in memory: about 16 bytes per frame, coordinate and
replica. Three replicas of 120 coordinates and 2 million frames each take about
11.5 GB (gigabytes). Do not use `--xvg-rows` to save memory: it cuts the
trajectories and changes the results. If the run is killed for lack of memory
while loading, lower `--threads`.

The running averages and convergence curves are drawn and exported at 2000 to 4000
points each: every *k*-th frame, *k* = ⌊frames / 2000⌋ (⌊ ⌋ rounds down), and
always the last frame. Fractions and statistics use every frame. The number of
points can be changed from Python with `PlotOptions(max_points=...)` (see the
[Python API](../python-api.md)).

On the bundled reference system (85 coordinates, three replicas of 4000 to
5600 frames), a complete `Publication` run takes about half a minute.

## Profiling

To find where a long run spends its time, add `--profile`:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
  --dir-plot plots/ \
  --run-type Debug \
  --profile
```

This writes `profile_results.prof` (for `snakeviz` or `pstats`) and
`profile_results.txt` (sorted by cumulative time) in the folder you run from.

## Shell completion

With the optional [argcomplete](https://pypi.org/project/argcomplete/)
package (`pip install ".[completion]"` installs it with the package), the
options of `cph-analysis` complete with Tab. Add to `~/.bashrc`:

```bash
eval "$(register-python-argcomplete cph-analysis)"
```

or enable it for every argcomplete-enabled command with
`activate-global-python-argcomplete`. After `source ~/.bashrc`, type
`cph-analysis --` and press Tab twice.

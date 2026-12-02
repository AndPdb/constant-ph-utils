# constant-ph-utils
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22145295.svg)](https://doi.org/10.5281/zenodo.22145295)

Analysis and plotting toolkit for **GROMACS constant-pH molecular dynamics** simulations.  
Reads λ-coordinate XVG files, computes protonation statistics across replicas, and generates publication-ready figures.

Copyright © 2026 Andrea Pasquadibisceglie. Released under GPL-3.0-or-later.

---

## Table of Contents

- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [Requirements](#requirements)
- [Installation](#installation)
  - [Shell Completion](#shell-completion)
- [Input Data](#input-data)
- [Usage](#usage)
  - [Quick Start](#quick-start)
  - [Full CLI Reference](#full-cli-reference)
  - [Examples](#examples)
- [Output Files](#output-files)
- [Module Reference](#module-reference)
  - [analyses.py](#analysespy)
  - [plot.py](#plotpy)
- [Notes on Histidine Handling](#notes-on-histidine-handling)
- [Multi-Chain (Homomeric) Systems](#multi-chain-homomeric-systems)
- [Profiling](#profiling)
- [Running the Tests](#running-the-tests)

---

## Overview

Constant-pH MD simulations in GROMACS produce per-residue λ-coordinate time series (`cphmd-coord-*.xvg`).
This toolkit loads those files in parallel, classifies frames as protonated (λ < 0.2) or deprotonated (λ > 0.8), and provides:

- **Lambda histograms** — distribution of λ values per residue.
- **Protonation time series** — cumulative protonation fraction over time.
- **Convergence plots** — mean ± SE across replicas as a function of simulation time, with the mean over the full runs for comparison.
- **Protonation fraction bar charts** — publication-ready panels grouped by residue type, with mean ± SE error bars and one dot per replica overlaid on each bar.
- **Single-residue convergence** — focused convergence view for residues of interest.

All plots support both a `Debug` mode (coordinate IDs in titles) and a `Publication` mode (residue names, clean styling).

What changed in each release is described in the [release notes](docs/release-notes/README.md).

---

## Repository Structure

```
constant-ph-utils/
├── docs/                        # Documentation (see docs/README.md)
│   └── release-notes/           # What changed in each release
├── tests/                       # Audit test suite (see tests/README.md)
│   └── reference_data/          # Reference systems for the examples and tests (see its README)
├── analyses.py                  # Data loading, statistics, time series
├── CITATION.cff
├── environment.yml              # Conda environment
├── LICENSE
├── plot.py                      # All plotting functions
├── pytest.ini                   # Test-suite configuration
├── README.md
├── requirements-dev.txt         # pip requirements for running the tests
├── requirements.txt             # pip installation file
└── run_analysis.py              # CLI entry point
```

---

## Requirements

- **Python ≥ 3.10**
- **NumPy**
- **pandas**
- **matplotlib ≥ 3.4** (uses `GridSpec.subgridspec` and `bar_label`)
- **argcomplete** (optional, for shell tab-completion of CLI flags)

All other imports (`dataclasses`, `concurrent.futures`, `argparse`, `cProfile`, etc.) are part of the Python standard library.

**Memory:**
- All λ data is held in RAM — roughly `16 × n_frames × n_coordinates × n_replicas`
bytes (e.g. ~3.8 GB per replica for 120 coordinates × 2M frames). Lower `--threads`
if you hit an OOM kill. Do not use `--xvg-rows` to save memory: it truncates the
trajectories and therefore changes the results (a warning is printed when it does).
- The convergence and time-series grids subsample to `plot_points = 2000` vertices per
panel before drawing (statistics are still computed at full resolution). Lower it in
`plot.py` if a figure still exhausts memory; raise it for finer curves.

---

## Installation

Clone the repo

```bash
git clone <repo-url> constant-ph-utils
```

Install the minimal requirements with pip
```bash
pip install -r requirements.txt
```
or create a conda environment
```bash
conda env create -f environment.yml 
```

Run it from the repo folder or from the workspace:

```bash
# from inside the repo
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/

# from anywhere, calling the script by its path
cd ~/my/md/project
python /path/to/constant-ph-utils/run_analysis.py \
  --lambdaref-path . \
  --paths-md MD1/analysis MD2/analysis MD3/analysis \
  --dir-plot plots/
```
---

### Shell Completion (it needs the argcomplete library)

To enable tab-completion of all `--flags` in your terminal, run the appropriate activation for your shell:

**Bash** (add to `~/.bashrc`):

```bash
eval "$(register-python-argcomplete run_analysis.py)"
```

**Global activation** (enables completion for all argcomplete-enabled scripts):

```bash
activate-global-python-argcomplete
```

After sourcing your shell config (`source ~/.bashrc`), you can type:

```bash
python run_analysis.py --<TAB><TAB>
```

and get a list of all available flags.

---

## Input Data

The toolkit expects the following directory layout, as in the bundled reference system
`tests/reference_data/GTR1I_IF_cph6/` (CpHMD of GTR1/NPF2.10 at pH 6 from [Zenodo](https://doi.org/10.5281/zenodo.17665569);
see [tests/reference_data/README.md](tests/reference_data/README.md) for every bundled system, its source and citation):

```
tests/reference_data/GTR1I_IF_cph6/
├── lambdareference.dat                # Lambda reference table
├── MD1/
│   └── analysis/
│       ├── cphmd-coord-1.xvg
│       ├── cphmd-coord-2.xvg
│       └── ...
├── MD2/
│   └── analysis/
│       └── ...
└── MD3/
    └── analysis/
        └── ...
```

**`lambdareference.dat`** — whitespace-separated table with at least these columns:

| Column           | Description                            |
|------------------|----------------------------------------|
| `resname`        | Residue name (e.g. `GLUT`, `HSPT`)    |
| `coord#` / `state#` | 2nd column: state number (1–3 for the three coordinates of a multistate histidine, 1 otherwise) |
| `resid`          | Residue number                         |
| `chain`          | Chain identifier                       |
| `coordinateFile` | The coordinate's XVG file (row *i* is coordinate *i*) |

**XVG files** — one per λ coordinate, written by `gmx cphmd -numplot 1`: GROMACS-style files with two columns, time (ps) and λ. Lines starting with `#` or `@` are skipped. The file of coordinate *N* is the one named in `coordinateFile`, or else `cphmd-coord-N.xvg` (the default of `gmx cphmd`) or `lambda-coord-N.xvg` (`gmx cphmd -o lambda.xvg`, as in phbuilder 1.5's instructions).

**phbuilder versions.** Tables of every phbuilder version are read: the `coord#` and `state#` headers, rows written with an empty chain (older versions) or with `_` for it (1.5), and the charge-buffer row (`BUF`) that phbuilder 1.5 adds when the total charge is kept constant, which is skipped. Residue numbers with insertion codes (e.g. `100A`, kept by phbuilder 1.5) are not supported: the run stops with an error naming the row.

---

## Usage

### Quick Start

Minimal invocation with three replicas:

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/
```

- This runs in `Publication` mode (the default), producing all plot types.
- In case of **single trajectory**, run in `Debug` mode.

### Full CLI Reference

```
usage: run_analysis.py [-h]
    --lambdaref-path LAMBDAREF_PATH
    --paths-md PATHS_MD [PATHS_MD ...]
    --dir-plot DIR_PLOT
    [--res-ids RES_IDS [RES_IDS ...]]
    [--run-type {Debug,Publication}]
    [--plot-type {Debug,Publication}]
    [--plot-rows PLOT_ROWS]
    [--plot-cols PLOT_COLS]
    [--no-single-letter]
    [--no-replica-dots]
    [--npz-output]
    [--threads THREADS]
    [--xvg-rows XVG_ROWS]
    [--chains CHAINS [CHAINS ...]]
    [--chain-plots {average,separate,both}]
    [--profile]
```

| Argument | Default | Description |
|---|---|---|
| `--lambdaref-path` | *required* | Directory containing `lambdareference.dat` |
| `--paths-md` | *required* | One folder per replica, holding its XVG files. Outputs are named after the folders (`MD1/analysis` → `MD1`; see [Output Files](#output-files)) |
| `--dir-plot` | *required* | Output folder for all generated plots, created if missing |
| `--res-ids` | `None` | Residue IDs for single-residue convergence plots |
| `--run-type` | `Publication` | `Debug` = single-replica plots only; `Publication` = adds convergence + fraction plots |
| `--plot-type` | `Debug` | Panel titles of the overview grids: `Debug` = coordinate and site IDs; `Publication` = residue names (prefixed by the chain when a figure holds several chains) |
| `--plot-rows` | as needed | Rows in the overview plot grids; by default as many as the panels need, and more are added when a given number does not fit |
| `--plot-cols` | `5` | Columns in the overview plot grids |
| `--no-single-letter` | *(off)* | Use three-letter amino acid codes (default is one-letter) |
| `--no-replica-dots` | *(off)* | Hide the per-replica dots on the protonation fraction bars |
| `--npz-output` | `False` | Save each residue's statistics as `.npz` files in `<dir-plot>/npz_protfrac/` |
| `--threads` | `8` | Parallel worker processes for XVG loading |
| `--xvg-rows` | `None` | Read at most this many rows per XVG file (truncates the trajectories; for quick tests only) |
| `--chains` | `None` | Chains of a homomer to pool (e.g. `A B`): equivalent residues are paired by name and number; see [Multi-Chain Systems](#multi-chain-homomeric-systems) |
| `--chain-plots` | `average` | With `--chains`: plot the fractions and convergence averaged over the chains (`average`), one bar / curve per chain (`separate`, files with a `_chains` suffix), or `both` |
| `--profile` | `False` | Enable cProfile profiling |
| `--version` | | Print version number |

### Examples

**Debug mode — single replica, quick check:**

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
  --dir-plot plots/ \
  --run-type Debug \
  --plot-type Debug
```

**Publication mode — three replicas, residue-level convergence, NPZ export:**

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --run-type Publication \
  --plot-type Publication \
  --res-ids 75 78 513 \
  --npz-output
```

**Three-letter labels and custom grid:**

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --no-single-letter \
  --plot-rows 15 --plot-cols 4
```

**Homomeric dimer (two chains)** — illustrative: the bundled reference system is a single chain (`A`), so this command needs your own multi-chain data:

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --chains A B
```

---

## Output Files

All figures are saved in the folder given by `--dir-plot`, which is created if missing. Every argument is checked before any data is loaded. File names start with the name of each replica, `{MD}`, taken from its folder: a trailing `analysis` folder, and trailing folders that every replica shares, are skipped, then the shortest tail of the path that tells the replicas apart is used (`MD1/analysis` → `MD1`; `pH7/MD1`, `pH7/MD2` → `MD1`, `MD2`; `pH7/MD1`, `pH8/MD1` → `pH7`, `pH8`).

| File pattern | Generated by | Mode |
|---|---|---|
| `<dir-plot>/{MD}_histograms.png` | `plot_lambda_hist` | Always |
| `<dir-plot>/{MD}_timeseries.png` | `plot_protonation_timeseries` | Always |
| `<dir-plot>/{prefix}_convergence.png` | `plot_protonation_convergence` | Publication |
| `<dir-plot>/{prefix}_protonfraction{_N}.png` | `plot_protonation_fraction` | Publication |
| `<dir-plot>/Res_{resid}.png` | `single_residue_convergence` | Publication + `--res-ids` |
| `<dir-plot>/{prefix}_convergence_chains.png`, `{prefix}_protonfraction_chains{_N}.png`, `Res_{resid}_chains.png` | the same, per chain | Publication + `--chains` + `--chain-plots separate` or `both` |
| `<dir-plot>/npz_protfrac/*.npz` | statistics export | Publication + `--npz-output` |

Where `{prefix}` joins the replica names (e.g. `MD1-MD2-MD3`).

---

## Module Reference

### analyses.py

**Data loading:**

| Class / Function | Description |
|---|---|
| `XVGData` | Dataclass that loads all `cphmd-coord-*.xvg` files from a directory in parallel using `ProcessPoolExecutor`. Indexed by coordinate ID; raises if a file is missing or if the coordinates do not share the same time column. |
| `load_xvg(path, max_rows)` | Reads the time + λ columns of one XVG file, skipping `#`/`@` and blank lines; returns the array and whether it was truncated. |

**Statistics:**

| Function | Description |
|---|---|
| `calculate_fractions(array_xvg)` | Classifies frames as protonated (λ < 0.2) or deprotonated (λ > 0.8) and returns both fractions of the assigned frames; NaN when no frame is assigned. |
| `site_frame_counts(site, xvg_data)` | Per-frame protonated / deprotonated counts of a site (single site: λ < 0.2 / λ > 0.8; histidine: state 1 on / states 2..k on). |
| `site_fraction(site, xvg_data)` | Protonated fraction of a site in one replica (NaN if undefined). |
| `site_timeseries(site, xvg_data)` | Time (ps) and running protonated fraction of a site in one replica. |
| `mean_se(values)` | Mean, SE (std ddof=1 / √n) and n over replicas, skipping undefined values. |
| `get_replica_fractions(coord_id, xvg_data_list)` | Per-replica protonation/deprotonation fractions for one coordinate — one value per replica. |
| `get_statistics(coord_id, xvg_data_list)` | Computes mean ± SE of protonation/deprotonation fractions across replicas. |
| `get_protonation_timeseries(coord_id, xvg_data)` | Cumulative protonation fraction as a function of frame index. |


**Histidine-specific** (three λ-coordinates per residue — HSP, HSD, HSE):

| Function | Description |
|---|---|
| `calculate_histidine_fractions(array_xvgs)` | Protonation fraction from the three-state model. |
| `get_histidine_replica_fractions(coord_ids, xvg_data_list)` | Per-replica protonation fraction for a histidine, one value per replica. |
| `get_histidine_statistics(coord_ids, xvg_data_list)` | Mean ± SE across replicas for histidines. |
| `get_histidine_protonation_timeseries(coord_ids, xvg_data)` | Cumulative protonation time series for histidines. |

**Utilities:**

| Function | Description |
|---|---|
| `read_lambda_reference(path)` | Reads `lambdareference.dat` once (row *i* = coordinate *i*); repairs rows written with an empty chain and drops trailing charge-buffer (`BUF`) rows. |
| `build_sites(lambda_ref)` | Groups the rows into titratable `Site`s (chain, resid, resname, coordinates of states 1..k); validates multistate groups. |
| `lambda_ids(sites)` | Maps each coordinate ID to its site number (the `lambda_N` of Debug panel titles). |
| `resid2coordid(resid, lambda_ref)` | Converts a residue number to its coordinate ID using the lambda reference DataFrame. |
| `ResidueGroup` | One residue as reported in the results: the equivalent `Site`s of the chains pooled together, or a single site; `resid` is in the numbering of the first chain listed. |
| `chain_offsets(sites, chains)` | Residue-number offset of each chain relative to the first, found from the residues that pair up. |
| `build_groups(sites, chains)` | The residues reported in the results: every site on its own, or, with `chains`, equivalent sites paired by residue identity (validates the chain list). |
| `group_fractions(group, replicas)` | Protonated fraction of a group per replica and chain, as a (replicas, chains) array. |
| `fraction_stats(values)` / `group_stats(group, replicas)` | `GroupStats` of a residue: chains averaged within each replica, then mean, SE, n and the 95 % interval (Student's t, n − 1 degrees of freedom) over the replicas, weighted equally; each chain's own mean ± SE; and the chain-difference test. |
| `group_convergence(group, replicas)` | Running fraction over replicas against the time elapsed since each replica's start, up to the end of the shortest: elapsed time, mean, SE and n. |
| `fraction_tables(groups, stats, labels)` | The protonation fractions as a wide table (one row per residue) and a long table (one row per residue, replica and chain). |
| `t_quantile(q, df)` | Quantile of Student's t (no SciPy needed). |

### plot.py

| Function | Returns | Description |
|---|---|---|
| `PlotOptions(rows, cols, quality, single_letter, max_points)` | — | Layout and titles shared by the three overview grids below. A grid too small for its panels gets the rows it needs; `rows=None` sizes it to the panels. |
| `plot_lambda_hist(xvg_data, sites, opts)` | `Figure` | Grid of λ-value histograms of one replica, one panel per λ coordinate (one per state for a histidine). |
| `plot_protonation_timeseries(xvg_data, sites, opts, csv_path, npz_dir)` | `Figure` | Grid of running protonated fractions of one replica against simulated time (ns), one panel per site. |
| `plot_protonation_convergence(replicas, groups, opts, stats, csv_path, per_chain)` | `Figure` | Grid of mean ± SE over replicas of the running fraction (`group_convergence`) against elapsed time (ns), with the mean over the full runs as a dashed line; one panel per residue group. `per_chain=True` draws one curve per chain in the chain's colour. |
| `convergence_table(replicas, groups, per_chain, max_points)` | `DataFrame` | The plotted points of the convergence curves (averaged, or per chain with a `sample_chain` column). |
| `plot_protonation_fraction(replicas, groups, stats, labels, npz_dir, ..., per_chain)` | `list[fig]` | Publication-ready bar charts with one axis per residue type, showing mean ± SE bars plus one dot per replica, and a caption stating the statistics; `per_chain=True` draws the chains of each residue side by side, in the chains' colours. Uses `GridSpec` bin-packing so that all bars have equal physical width and small groups share a row; splits across multiple figures when there are more panels than fit (a residue type with more rows than a page continues on the next page). To fit more rows on a page increase the `max_fig_height` constant. |
| `single_residue_convergence(group, replicas, single_letter, all_chains, stats, per_chain)` | `Figure` | Convergence plot of one residue group (single-site residue or histidine), as in the convergence grid. |

**Helper functions:**

| Function | Description |
|---|---|
| `_display_resname(resname, single_letter)` | Cleans residue names for labels (strips trailing `T`, converts `HSP`/`HIP` → `HIS`, optionally maps to one-letter codes, including `C` and `Y`). |
| `_group_name(group, single_letter, all_chains)` | Label of a residue group (`E20`, or `B:E70` when its chains are not all the chains of the results). |

---

## Notes on Histidine Handling

Histidine has three protonation micro-states in GROMACS constant-pH, each tracked by its own λ-coordinate:

1. **HSP** / **HIP** (doubly protonated, charged)
2. **HSE** / **HIE** (neutral, proton on Nε)
3. **HSD** / **HID** (neutral, proton on Nδ)

in this order for both CHARMM36m (`HSPT`) and Amber (`HIPT`), as written by phbuilder. The toolkit reads the states of each residue from the second column of `lambdareference.dat`, so a histidine is one residue with three coordinates. It is counted as **protonated** when its state-1 coordinate is > 0.8, and **deprotonated** when the coordinate of state 2 or 3 is > 0.8.

---

## Multi-Chain (Homomeric) Systems

For homomeric multimers (e.g. a homodimer), the same titratable residue appears in several chains, each with its own coordinate IDs. Use `--chains` to pool the equivalent residues of those chains:

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --chains A B
```

- **Pairing.** Residues are paired by name and number. Each chain may be numbered with a constant offset from the first chain listed (e.g. `10, 20, …` and `1010, 1020, …`); the offset is found from the residues that pair up. Results use the numbering of the first chain listed. Any number of chains can be listed, in any order.
- **Statistics.** The replica is the independent sample, because the chains of one simulation share its box and its history and are not independent. Each replica's value is the mean of its chains; mean ± SE are taken over the replicas (with 3 replicas: n = 3, 2 degrees of freedom), and replicas are weighted equally. The CSV also gives each chain's own mean ± SE.
- **Chain differences.** A chain is flagged when it differs from the mean of the other chains consistently across replicas (paired t test, 95 %) and by more than 0.1 in fraction. Flagged residues are listed in a warning and in the `chains_differ` column of `protonation_fractions.csv`: their mean over the chains hides a real asymmetry.
- **Residues missing from some chains** are kept, averaged over the chains that have them, with a warning.
- **Chains not listed** are analysed on their own.
- **Checks.** The run stops with an error if fewer than two chains are listed, a chain is listed twice or is not in `lambdareference.dat`, fewer than half of the residues pair up, or two different offsets pair equally well.
- **Outputs.** λ histograms and time series are written per replica and chain (`{MD}_{chain}_*.png`). In the convergence and fraction outputs, the `chain` column of the CSV files names the pooled chains (`A+B`), and the label of a residue missing from some chains is prefixed by the chains that have it (`B:E70`).
- **Averaged or per-chain plots.** `--chain-plots` chooses how the fractions and the convergence are drawn: averaged over the chains (`average`, the default), one bar and one curve per chain in the chain's colour (`separate`; each chain's mean ± SE over replicas, files with a `_chains` suffix), or `both`. The CSV files always hold both: per-chain columns and `protonation_fractions_long.csv` for the fractions, `protonation_convergence_chains.csv` for the convergence.

---

## Profiling

To identify performance bottlenecks (useful for large systems or long trajectories), enable cProfile:

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis \
  --dir-plot plots/ \
  --run-type Debug \
  --profile
```

This produces `profile_results.prof` (binary, loadable with `snakeviz` or `pstats`) and `profile_results.txt` (human-readable, sorted by cumulative time).

---

## Running the Tests

The [`tests/`](tests/) folder holds an audit test suite. It runs the command line
exactly as a user would, and compares every number it writes with an independent
re-implementation of the published analysis (Aho et al., JCTC 2022, eqs 18–19) and
with synthetic data whose protonation fractions are known exactly. A golden test also
runs on the bundled reference system [`tests/reference_data/GTR1I_IF_cph6/`](tests/reference_data/README.md).

```bash
pip install -r requirements-dev.txt      # the requirements above + pytest
pytest                                   # whole suite, about 2 minutes
pytest -m "not slow"                     # skip the two slowest end-to-end runs, about 1 minute
```

Run pytest from the repository root. All temporary files go to pytest's temporary
folders; nothing is written inside the repository.

Lines reported as `XFAIL` would be **known bugs**: a test that asserts the correct
behaviour, labelled with its finding ID (e.g. `F01`), and expected to fail until the
bug is fixed. Every bug found by the code review of December 2026 is fixed, and its
test stays as a regression test; a fix that makes such a test pass must also remove
its marker, otherwise the suite reports it as `XPASS(strict)`. See [`tests/README.md`](tests/README.md) for how the suite works and
how to add tests.

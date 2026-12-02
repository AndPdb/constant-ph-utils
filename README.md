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
- **Convergence plots** — mean ± SE across replicas as a function of simulation time.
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
mkdir -p plots                # output folder: it must exist
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/

# from anywhere, calling the script by its path
cd ~/my/md/project
mkdir -p plots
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
| `coordinateFile` | Corresponding `cphmd-coord-*.xvg` file |

**`cphmd-coord-*.xvg`** — GROMACS-style XVG files with two columns: time and λ value. Lines starting with `#` or `@` are skipped.

---

## Usage

### Quick Start

Minimal invocation with three replicas:

```bash
mkdir -p plots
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
    [--profile]
```

| Argument | Default | Description |
|---|---|---|
| `--lambdaref-path` | *required* | Directory containing `lambdareference.dat` |
| `--paths-md` | *required* | One or more paths to MD analysis directories |
| `--dir-plot` | *required* | Output directory for all generated plots |
| `--res-ids` | `None` | Residue IDs for single-residue convergence plots |
| `--run-type` | `Publication` | `Debug` = single-replica plots only; `Publication` = adds convergence + fraction plots |
| `--plot-type` | `Debug` | Panel titles of the overview grids: `Debug` = coordinate and site IDs; `Publication` = residue names (prefixed by the chain when a figure holds several chains) |
| `--plot-rows` | `21` | Rows in the overview plot grids; more are added when the panels do not fit |
| `--plot-cols` | `5` | Columns in the overview plot grids |
| `--no-single-letter` | *(off)* | Use three-letter amino acid codes (default is one-letter) |
| `--no-replica-dots` | *(off)* | Hide the per-replica dots on the protonation fraction bars |
| `--npz-output` | `False` | Save protonation data as `.npz` files |
| `--threads` | `8` | Parallel worker processes for XVG loading |
| `--xvg-rows` | `None` | Read at most this many rows per XVG file (truncates the trajectories; for quick tests only) |
| `--chains` | `None` | Chain identifiers for homomeric systems (e.g. `A B`) |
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

All figures are saved in the directory specified by `--dir-plot`. The directory must exist before running the script. File names are derived from the MD path names.

| File pattern | Generated by | Mode |
|---|---|---|
| `<dir-plot>/{MD}_histograms.png` | `plot_lambda_hist` | Always |
| `<dir-plot>/{MD}_timeseries.png` | `plot_protonation_timeseries` | Always |
| `<dir-plot>/{prefix}_convergence.png` | `plot_protonation_convergence` | Publication |
| `<dir-plot>/{prefix}_protonfraction{_N}.png` | `plot_protonation_fraction` | Publication |
| `<dir-plot>/Res_{resid}.png` | `single_residue_convergence` | Publication + `--res-ids` |
| `npz_protfrac/*.npz` | statistics export | `--npz-output` |

Where `{prefix}` is automatically derived by joining the parent directory names of `--paths-md` (e.g. `MD1-MD2-MD3`).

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

### plot.py

| Function | Returns | Description |
|---|---|---|
| `PlotOptions(rows, cols, quality, single_letter, max_points)` | — | Layout and titles shared by the three overview grids below. A grid too small for its panels gets the rows it needs; `rows=None` sizes it to the panels. |
| `plot_lambda_hist(xvg_data, sites, opts)` | `Figure` | Grid of λ-value histograms of one replica, one panel per λ coordinate (one per state for a histidine). |
| `plot_protonation_timeseries(xvg_data, sites, opts, csv_path, npz_dir)` | `Figure` | Grid of running protonated fractions of one replica against simulated time (ns), one panel per site. |
| `plot_protonation_convergence(xvg_data_list, sites, opts, chain_mapping, csv_path)` | `Figure` | Grid of mean ± SE over replicas of the running fraction against simulated time (ns), up to the end of the shortest replica; one panel per site. |
| `plot_protonation_fraction(...)` | `list[fig]` | Publication-ready bar charts with one axis per residue type, showing mean ± SE bars plus one dot per replica. Uses `GridSpec` bin-packing so that all bars have equal physical width and small groups share a row; splits across multiple figures when there are more panels than fit. To fit all panels in one figure increase the `max_fig_height` constant. |
| `single_residue_convergence(site, xvg_data_list, chain_mapping, single_letter)` | `Figure` | Convergence plot of one site (single-site residue or histidine), as in the convergence grid. |

**Helper functions:**

| Function | Description |
|---|---|
| `_display_resname(resname, single_letter)` | Cleans residue names for labels (strips trailing `T`, converts `HSP`/`HIP` → `HIS`, optionally maps to one-letter codes, including `C` and `Y`). |
| `_group_coordids_by_resname(coordids, lambda_ref)` | Groups coordinate IDs by residue type, preserving insertion order. |

---

## Notes on Histidine Handling

Histidine has three protonation micro-states in GROMACS constant-pH, each tracked by its own λ-coordinate:

1. **HSP** (doubly protonated, charged)
2. **HSD** (neutral, proton on Nδ)
3. **HSE** (neutral, proton on Nε)

The toolkit identifies histidines by checking for `resname == "HSPT"` in the lambda reference and always processes three consecutive coordinate IDs as a group. A histidine is counted as **protonated** when the HSP coordinate is > 0.8, and **deprotonated** when either HSD or HSE is > 0.8.

---

## Multi-Chain (Homomeric) Systems

For homomeric multimers (e.g. a homodimer), the same titratable residue appears in multiple chains with different coordinate IDs. Use `--chains` to enable multi-chain mode:

```bash
python run_analysis.py \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --chains A B
```

This groups coordinates by chain and builds an internal mapping so that statistics are computed correctly across both chains and replicas. The chain mapping logic may need to be adapted depending on the chain naming convention in your `lambdareference.dat`.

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
pytest                                   # whole suite, about 5 minutes
pytest -m "not slow"                     # skip the two slowest end-to-end runs, about 4 minutes
```

Run pytest from the repository root. All temporary files go to pytest's temporary
folders; nothing is written inside the repository.

Lines reported as `XFAIL` are **known bugs** found by the code review of December 2026.
Each is pinned by a test that asserts the correct behaviour and is labelled with its
finding ID (e.g. `F01`). These tests are expected to fail until the bug is fixed; a fix
that makes one pass must also remove its marker, otherwise the suite reports it as
`XPASS(strict)`. See [`tests/README.md`](tests/README.md) for how the suite works and
how to add tests.

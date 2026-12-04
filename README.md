# constant-ph-utils
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22145294.svg)](https://doi.org/10.5281/zenodo.22145294)
[![Tests](https://github.com/AndPdb/constant-ph-utils/actions/workflows/tests.yml/badge.svg)](https://github.com/AndPdb/constant-ph-utils/actions/workflows/tests.yml)

Analysis and plotting toolkit for **GROMACS constant-pH molecular dynamics** simulations.  
Reads λ-coordinate XVG files, computes protonation statistics across replicas, and generates publication-ready figures.

Copyright © 2026 Andrea Pasquadibisceglie. Released under GPL-3.0-or-later.

---

## Table of Contents

- [Overview](#overview)
- [Documentation](#documentation)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Repository Structure](#repository-structure)
- [Running the Tests](#running-the-tests)

---

## Overview

Constant-pH MD simulations in GROMACS, set up with [phbuilder](https://gitlab.com/gromacs-constantph/phbuilder), give each titratable residue a λ coordinate, which `gmx cphmd -numplot 1` writes to one XVG file per coordinate.
This toolkit reads those files for all replicas of a system, classifies every frame as protonated (λ < 0.2) or deprotonated (λ > 0.8), and provides:

- **Lambda histograms** — distribution of λ values per residue.
- **Running averages** — running average of the protonated fraction of each residue in each replica, against simulated time.
- **Convergence plots** — each replica's running protonated fraction and their average as a function of simulation time, with the average over the full runs for comparison (or the average ± SE band with `--convergence-spread se`).
- **Protonation fraction bar charts** — publication-ready panels grouped by residue type: the average over replicas with its 95 % interval (or ± SE with `--fraction-error-bars se`) and one dot per replica overlaid on each bar.
- **Single-residue convergence** — focused convergence view for residues of interest.
- **CSV export** — every number behind the figures, with the number of replicas, degrees of freedom and 95 % intervals.
- **Homomers** — `--chains` pools the copies of each residue across chains, and flags chains that differ.
- **Discarding the start** — `--begin` drops the first nanoseconds of every replica, where running fractions may still drift.

Histidines (CHARMM `HSPT`, Amber `HIPT`) are analysed as one residue with three states. Standard errors are taken over replicas, the independent samples.

---

## Documentation

| | |
|---|---|
| [User guide](docs/user-guide/README.md) | Input files, every option of `cph-analysis`, the figures and CSV columns, homomers. |
| [Reference manual](docs/reference-manual/README.md) | How the protonated fractions, their statistics over replicas and the convergence curves are computed. |
| [Python API](docs/python-api.md) | The `constant_ph_utils` package, for your own scripts. |
| [Release notes](docs/release-notes/README.md) | What changed in each release. |

---

## Requirements

- **Python ≥ 3.10**
- **NumPy ≥ 1.23**
- **pandas ≥ 1.3**
- **matplotlib ≥ 3.5**
- **SciPy ≥ 1.8**
- **argcomplete** (optional, for [shell tab-completion](docs/user-guide/running.md#shell-completion) of the options)

---

## Installation

Clone the repository and install the package. This installs the requirements
and the `cph-analysis` command:

```bash
git clone https://github.com/AndPdb/constant-ph-utils.git
cd constant-ph-utils
pip install .            # or: pip install -e .   to edit the code in place
```

With conda, create the environment first and install the package into it:

```bash
conda env create -f environment.yml
conda activate constant-ph-utils
pip install -e .
```

Without installing the package, `python run.py` runs the same analysis
from the repository folder, once the requirements are installed
(`pip install -r requirements.txt`).

---

## Quick Start

Analyse the three replicas of the bundled reference system
[`tests/reference_data/GTR1I_IF_cph6/`](tests/reference_data/README.md), from the repository folder:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/ \
  --csv-output csv/
```

or, on your own system:

```bash
cd ~/my/md/project
cph-analysis \
  --lambdaref-path . \
  --paths-md MD1/analysis MD2/analysis MD3/analysis \
  --dir-plot plots/
```

- `--lambdaref-path` is the folder of phbuilder's `lambdareference.dat`, and `--paths-md` gives one folder per replica, holding its XVG files: see [Input files](docs/user-guide/input-files.md).
- This runs in `Publication` mode (the default): λ histograms and running averages of each replica, then convergence plots and protonation-fraction bar charts over the replicas. In case of a **single trajectory**, add `--run-type Debug`.
- `python run.py` (from the repository folder, without installing) and `python -m constant_ph_utils` take the same options.
- Every option is described in [Running the analysis](docs/user-guide/running.md), and every figure and CSV column in [Output files](docs/user-guide/output-files.md). For homodimers and other homomers, see [Homomers](docs/user-guide/multi-chain.md).

---

## Repository Structure

```
constant-ph-utils/
├── docs/                        # Documentation (see docs/README.md)
│   ├── user-guide/              # How to run the analysis and read its outputs
│   ├── reference-manual/        # How the numbers are computed
│   ├── python-api.md            # The package, for your own scripts
│   └── release-notes/           # What changed in each release
├── src/constant_ph_utils/       # The package (see docs/python-api.md)
│   ├── inputs.py                # Reading the XVG files and lambdareference.dat
│   ├── residues.py              # Titratable sites, residues across chains
│   ├── protonation.py           # Protonation state of each frame, fractions
│   ├── stats.py                 # Statistics over replicas, convergence
│   ├── export.py                # Replica names, output tables
│   ├── plotting/                # The figures (replica, convergence, bars, style)
│   └── cli.py                   # The cph-analysis command
├── tests/                       # Audit test suite (see tests/README.md)
│   └── reference_data/          # Reference systems for the examples and tests (see its README)
├── CITATION.cff
├── environment.yml              # Conda environment
├── LICENSE
├── pyproject.toml               # Package metadata, requirements, test configuration
├── README.md
├── requirements-dev.txt         # Requirements of the tests, without installing the package
├── requirements.txt             # Requirements, without installing the package
└── run.py                       # Runs the analysis from a checkout, without installing
```

---

## Running the Tests

The [`tests/`](tests/) folder holds an audit test suite. It runs the command line
exactly as a user would, and compares every number it writes with an independent
re-implementation of the published analysis (Aho et al., JCTC 2022, eqs 18–19) and
with synthetic data whose protonation fractions are known exactly. A golden test also
runs on the bundled reference system [`tests/reference_data/GTR1I_IF_cph6/`](tests/reference_data/README.md).

```bash
pip install -e ".[test]"                 # the package and pytest (or: pip install -r requirements-dev.txt)
pytest                                   # whole suite, a few minutes
pytest -m "not slow"                     # skip the two slowest end-to-end runs
```

Run pytest from the repository root; it tests the code in `src/`, installed or not. All temporary files go to pytest's temporary
folders; no test output is written inside the repository. On GitHub, every pull request
runs the suite on Python 3.10 to 3.14, on the oldest supported numpy, pandas and
matplotlib, and on the package built and installed from its wheel; pyflakes
checks the code (`pip install pyflakes`, then `pyflakes src tests run.py`).

Lines reported as `XFAIL` would be **known bugs**: a test that asserts the correct
behaviour, labelled with its finding ID (e.g. `F01`), and expected to fail until the
bug is fixed. Every bug pinned by the code review of December 2026 is fixed, and its
test stays as a regression test; a fix that makes such a test pass must also remove
its marker, otherwise the suite reports it as `XPASS(strict)`. See [`tests/README.md`](tests/README.md) for how the suite works and
how to add tests.

---

## Security

To report a security vulnerability, please follow the [security policy](SECURITY.md)
instead of opening a public issue.

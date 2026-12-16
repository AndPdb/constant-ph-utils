# constant-ph-utils
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22145294.svg)](https://doi.org/10.5281/zenodo.22145294)
[![Tests](https://github.com/AndPdb/constant-ph-utils/actions/workflows/tests.yml/badge.svg)](https://github.com/AndPdb/constant-ph-utils/actions/workflows/tests.yml)

Analysis and plotting toolkit for **GROMACS constant-pH molecular dynamics (MD)** simulations.
Reads λ-coordinate XVG files, computes protonation statistics across replicas, and generates publication-ready figures.
Here λ is the coordinate of a titratable residue that moves between 0 (protonated) and 1 (deprotonated), with one λ per state for a histidine; XVG is the text format of the plot files that GROMACS writes, and a replica is an independent simulation of the same system.

Copyright © 2026 Andrea Pasquadibisceglie. Released under GPL-3.0-or-later (the GNU General Public License, version 3 or any later version).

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
- **Convergence plots** — each replica's running protonated fraction and their average as a function of simulation time, with the average over the full runs for comparison (or the average ± standard error (SE) band with `--convergence-spread se`).
- **Protonation fraction bar charts** — publication-ready panels grouped by residue type: the average over replicas with its 95 % confidence interval (or ± SE with `--fraction-error-bars se`) and one dot per replica overlaid on each bar.
- **Single-residue convergence** — focused convergence view for residues of interest.
- **CSV export** — every number behind the figures, in CSV (comma-separated values) tables, with the number of replicas, degrees of freedom and 95 % confidence intervals.
- **Homomers** — `--chains` pools the copies of each residue across chains, and flags chains that differ.
- **Discarding the start** — `--begin` drops the first nanoseconds of every replica, where running fractions may still drift.
- **Checking the barriers** — `cph-barrier` judges whether each site's double-well barrier is high enough, from the time its λ spends at fractional charge, predicts the barrier it would need, and gives every site's barrier for the next round of simulations.

Histidines (CHARMM `HSPT`, Amber `HIPT`) are analysed as one residue with three states. Standard errors are taken over replicas, the independent samples.

---

## Documentation

The documentation is online at
<https://constant-ph-utils.readthedocs.io/>, with one version per release.
The same pages are in the [docs](docs/) folder:

| | |
|---|---|
| [User guide](docs/user-guide/README.md) | Input files, every option of `cph-analysis`, the figures and CSV columns, homomers; checking the barriers with `cph-barrier`. |
| [Reference manual](docs/reference-manual/README.md) | How the protonated fractions, their statistics over replicas and the convergence curves are computed; how the barrier check works and where it stops. |
| [Python API](docs/python-api.md) | The application programming interface (API), that is, the Python functions and classes of the `constant_ph_utils` package, for your own scripts. |
| [Release notes](docs/release-notes/README.md) | What changed in each release. |

The website, with an API reference generated from the docstrings, is built
by Sphinx, the Python documentation generator. To build it yourself:

```bash
pip install -e ".[docs]"
python -m sphinx -W --keep-going -b html -c docs . docs/_build/html
```

and open `docs/_build/html/index.html`.

---

## Requirements

- **Python ≥ 3.10**
- **NumPy ≥ 1.23**
- **pandas ≥ 1.3**
- **matplotlib ≥ 3.5**
- **SciPy ≥ 1.10**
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

With the conda package manager, create the environment first and install the package into it:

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

To check the double-well barriers of the same replicas, add the mdp file
(the GROMACS run parameters) they were run with:

```bash
cph-barrier \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --mdp tests/reference_data/GTR1I_IF_cph6/MD.mdp \
  --barrier-k 1.5 \
  --out round1/
```

It writes, in `round1/`, the verdict and predicted barrier of every site and
the barriers for the next round: see [Checking the barriers](docs/user-guide/barrier.md).

---

## Repository Structure

```
constant-ph-utils/
├── docs/                        # Documentation (see docs/README.md)
│   ├── user-guide/              # How to run the analysis and read its outputs
│   ├── reference-manual/        # How the numbers are computed
│   ├── python-api.md            # The package, for your own scripts
│   ├── api-reference.md         # Every function and class, from the docstrings (Sphinx)
│   ├── index.md, conf.py        # The documentation website (Sphinx)
│   └── release-notes/           # What changed in each release
├── src/constant_ph_utils/       # The package (see docs/python-api.md)
│   ├── inputs.py                # Reading the XVG files and lambdareference.dat
│   ├── residues.py              # Titratable sites, residues across chains
│   ├── potentials.py            # The double well and pH term of GROMACS
│   ├── mdp.py                   # The λ-dynamics settings of an mdp file
│   ├── neighbours.py            # Sites whose Cβ atoms lie close
│   ├── protonation.py           # Protonation state of each frame, fractions
│   ├── sampling.py              # Sampling inside one replica
│   ├── stats.py                 # Statistics over replicas, convergence
│   ├── barrier.py               # The barrier check of one round
│   ├── barrier_record.py        # The record of the barrier search across rounds
│   ├── export.py                # Replica names, output tables
│   ├── plotting/                # The figures (replica, convergence, bars, barrier, style)
│   ├── cli.py                   # The cph-analysis command
│   └── barrier_cli.py           # The cph-barrier command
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
re-implementation of the published analysis (Aho et al., *Journal of Chemical Theory and
Computation*, 2022, equations 18–19) and
with synthetic data whose protonation fractions are known exactly. A golden test also
runs on the bundled reference system [`tests/reference_data/GTR1I_IF_cph6/`](tests/reference_data/README.md).

```bash
pip install -e ".[test]"                 # the package and pytest (or: pip install -r requirements-dev.txt)
pytest                                   # whole suite, a few minutes
pytest -m "not slow"                     # skip the two slowest end-to-end runs
```

Run pytest (the Python test runner) from the repository root; it tests the code in `src/`, installed or not. All temporary files go to pytest's temporary
folders; no test output is written inside the repository. On GitHub (the site that hosts the repository), every pull request
runs the suite on Python 3.10 to 3.14, on the oldest supported numpy, pandas and
matplotlib, and on the package built and installed from its wheel (the built package file); the code checker pyflakes
checks the code (`pip install pyflakes`, then `pyflakes src tests run.py`).

Lines reported as `XFAIL` (expected failure) would be **known bugs**: a test that asserts the correct
behaviour, labelled with its finding identifier (ID), for example `F01`, and expected to fail until the
bug is fixed. Every bug pinned by the code review of December 2026 is fixed, and its
test stays as a regression test; a fix that makes such a test pass must also remove
its marker, otherwise the suite reports it as `XPASS(strict)` (an unexpected pass). See [`tests/README.md`](tests/README.md) for how the suite works and
how to add tests.

---

## Security

To report a security vulnerability, please follow the [security policy](SECURITY.md)
instead of opening a public issue.

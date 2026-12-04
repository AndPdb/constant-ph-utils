<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Miscellaneous

## Automated test suite

`tests/` holds a pytest suite (pytest is a testing framework for Python):
install `requirements-dev.txt` and run `pytest`.
It checks every number the tool writes against an independent reference
implementation, on synthetic systems whose fractions are known exactly and on
the bundled reference system. Every known bug from the December 2026 code
review is recorded as a test. See [tests/README.md](../../../../tests/README.md).

[Pull request #1](https://github.com/AndPdb/constant-ph-utils/pull/1)

## New bundled reference data

The example data in `test/` (two replicas, 651 MB, that is megabytes) is
replaced by `tests/reference_data/GTR1I_IF_cph6/`: the plant transporter
GTR1/NPF2.10 at pH 6 (pH is the acidity of the solution), three replicas, every
100th frame of the published trajectories (30 MB), from the research archive
Zenodo ([10.5281/zenodo.17665569](https://doi.org/10.5281/zenodo.17665569),
CC-BY-4.0, the Creative Commons Attribution 4.0 licence). The README commands
use it. The `plots/` folder of example figures is removed.

[Pull request #1](https://github.com/AndPdb/constant-ph-utils/pull/1)

## Cysteine, tyrosine and Amber residue labels

One-letter labels now include `C` for cysteine and `Y` for tyrosine. The groups
of the Amber force field named after a protonated form are labelled by their
amino acid: `HIPT` as His (histidine, `H`), `ASHT` as Asp (aspartate, `D`) and
`GLHT` as Glu (glutamate, `E`); they were labelled `Hip`, `Ash` and `Glh`.

Finding C03 of the code review of December 2026

## User guide, reference manual and Python API in `docs/`

The documentation moved from the README into `docs/` and was extended, with a
page on the Python application programming interface (API):

- a [user guide](../../../user-guide/README.md): the input files, every option
  of `run_analysis.py` (including `--csv-output`), the checks and messages of a
  run, every figure, CSV (comma-separated values) column and NPZ key (NPZ
  files are the archives of arrays of the numerical library numpy),
  and homomers;
- a [reference manual](../../../reference-manual/README.md): how frames are
  classified, and how the statistics over replicas, the chain-difference test
  and the convergence curves are computed;
- the [Python API](../../../python-api.md), with an example script.

The README is now an overview, with the installation and a quick start.

## Continuous integration and a security policy

Every pull request and every change to `main` now runs the test suite on
GitHub, the service that hosts the repository, and is checked for vulnerable
dependencies and, by CodeQL, GitHub's code-analysis tool, for security problems
in the code. `SECURITY.md` explains how to report a
vulnerability privately.


<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Portability

## Installing with pip

The package is described by `pyproject.toml` and built with setuptools, which
pip fetches by itself. `pip install .` needs a pip that supports
`pyproject.toml` builds, and `pip install -e .` (editable) needs pip 21.3 or
later. Python 3.10 or later and the requirements are those of 0.2.
`python run.py` still runs from the repository folder without installing.

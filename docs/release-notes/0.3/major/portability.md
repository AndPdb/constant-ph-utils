<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Portability

## Installing with pip

The package is described by `pyproject.toml` and built with setuptools, a
Python build tool, which pip, the Python package installer, fetches by itself.
`pip install .` needs a pip that supports `pyproject.toml` builds, and
`pip install -e .` (editable) needs pip 21.3 or later. Python 3.10 or later and
the requirements are those of 0.2. `python run.py` still runs from the
repository folder without installing.

## The tests need pytest 9.0.3 or later

The test requirements (`pip install -e ".[test]"` or `requirements-dev.txt`)
now ask for version 9.0.3 or later of pytest, the testing framework, instead of
8 or later. Earlier versions create their temporary folders as
`/tmp/pytest-of-<user>` in a way that lets another user of a shared machine
disrupt the tests or possibly gain privileges (Common Vulnerabilities and
Exposures entry CVE-2025-71176). Running the tool is not affected.

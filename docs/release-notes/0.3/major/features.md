<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## An installable package with the `cph-analysis` command

`pip install .` in the repository folder installs constant-ph-utils with its
requirements and the `cph-analysis` command, which takes the options of
`run_analysis.py` and works from any folder; `python -m constant_ph_utils` does
the same. `python run.py` runs the analysis from the repository folder without
installing the package. The optional `completion` extra
(`pip install ".[completion]"`) adds shell tab-completion of the options.

<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the command line and its outputs

## `run_analysis.py` is now `cph-analysis`, or `run.py` in a checkout

The analysis is installed as the `cph-analysis` command (see
[New and improved features](features.md)), with the options of
`run_analysis.py`. Without installing, the script in the repository folder is
renamed `run.py`. Commands and job scripts that call `python run_analysis.py`
must call `cph-analysis` or `python run.py` instead. The outputs do not change.

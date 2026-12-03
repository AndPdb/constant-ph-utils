<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Miscellaneous

## The installed package is tested

On every pull request, GitHub now also builds the package (the source archive,
then the wheel from it), installs the wheel and runs the `cph-analysis`
command and the whole test suite against the installed copy, so a file
missing from the package fails the check. The other test jobs install the
package with pip, as the README describes, and pyflakes checks the code. A
test checks that `requirements.txt` and `environment.yml` list the same
requirements as `pyproject.toml`.

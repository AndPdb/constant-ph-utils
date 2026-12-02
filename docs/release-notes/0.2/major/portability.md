<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Portability

## numpy 1.23 or later

XVG files are read with `numpy.loadtxt`, whose row limit counts only data
lines from numpy 1.23 on. `requirements.txt` and `environment.yml` now require
it.

Finding F04

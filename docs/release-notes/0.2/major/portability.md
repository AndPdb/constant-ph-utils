<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Portability

## numpy 1.23 or later

XVG files (the text format of the plot files that the molecular-dynamics
program GROMACS writes) are read with `numpy.loadtxt`, whose row limit counts
only data lines from numpy 1.23 on (numpy is the numerical library for
Python). `requirements.txt` and `environment.yml` now require
it.

Finding F04 of the code review of December 2026

## matplotlib 3.5 or later, and tested minimum versions

matplotlib 3.4 (matplotlib is the plotting library), the minimum stated until
now, has no packages for Python 3.10, the oldest supported Python, so the
minimum is now matplotlib 3.5. With matplotlib older than 3.7, a run with a
single replica crashed while drawing the bar charts, whose error bars are then
all undefined; they are now drawn without error bars. The test suite runs on
every supported Python, 3.10 to 3.14, and on Python 3.10 with the oldest
supported numpy (1.23), pandas (1.3; the library of data tables) and matplotlib
(3.5).


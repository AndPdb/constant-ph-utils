<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Miscellaneous

## The theory of the barrier estimate

The new page [Barrier estimation](../../../reference-manual/barrier-estimation.md)
of the reference manual explains, with figures computed by the package, how
much time at fractional charge is normal for a site: the two λ potentials of
GROMACS that depend on the barrier, the reference site (the same residue alone
in water, with its populations set by a straight-line tilt), why its share of
unassigned frames depends on how far the pKa (the pH at which the site is half
protonated) is from the pH, why a histidine feels twice the barrier, how the
shares are computed, what the reference site assumes, and how a replica is
reweighted to other barriers, with its limits and how many frames still count
(kish_neff, Kish's effective sample size as a fraction of the frames), and how a site is judged, how
K is calibrated (and what to do when a run has too few ordinary sites to
measure it) and how the barrier is predicted. It also says what the
allowance means (the share of unassigned frames a replica may show at its
barrier), why the environment's response to a charge lowers the effective
barrier, how a site trapped in one stretch of one replica shows up (with a
figure of Glu364 and Glu472 of the bundled run), how the search runs across
rounds and keeps its record, and the limits of the method: its conventions,
one site at a time, and slower crossings at a higher barrier.

## The reference histidine, line by line

The new page [Barrier estimation: the reference histidine, line by line](../../../reference-manual/barrier-estimation-histidines.md)
follows one histidine of the bundled run, His559 in its first replica,
through the code that computes its reference share of unassigned frames.
Every step comes with its real numbers and four figures:
- how the code places λ on a grid;
- why "the three λ add up to 1" becomes "the grid positions add up to 3800";
- how the sum over that triangle gives each state's probability;
- how the tilts are fitted;
- where the time goes, and how a single short sum gives the same number.

## The barrier estimate in the package documentation and the README

The page on the Python application programming interface
([Python API](../../../python-api.md)) now describes the modules
`potentials` (the double well and the pH term of GROMACS), `barrier` (the
check of one round) and `barrier_record` (the record across rounds), and the
figure `plot_barrier_curves`. The README introduces `cph-barrier` with
an example on the bundled system. The docstrings of `allowance` and
`allowance_curves` say what the allowance means.

## The GROMACS tables are checked within the last bits of single precision

The test that compiles the GROMACS copy and compares its output with the
committed tables now allows 4 ULPs (units in the last place) of single
precision on the double-well parameters and 2e-5 kJ/mol on the energies,
instead of identical text. Two versions of the C library (glibc) can round
single-precision exp and erf differently in the last bit, which made the test
fail on GitHub's newer runners while every number was right.

## The documentation as a website, built with Sphinx

The documentation now also builds into a website with Sphinx, the Python
documentation generator, from the same Markdown files that GitHub shows: the
README, the user guide, the reference manual, the Python API page, the release
notes and the test suite's description. A new [API
reference](../../../api-reference.md) lists every function and class with its
full docstring. Install the tools with `pip install -e ".[docs]"` and run the
command given in the README. Every pull request builds the site with warnings
as errors, so a broken link or cross-reference fails the checks, and Read the
Docs publishes the site at <https://constant-ph-utils.readthedocs.io/>, one
version per release (`.readthedocs.yaml`); the package's Documentation link
points there. A few docstrings were reworded to read correctly there (for
example `abs(excess)` for |excess|), without any change to the code.

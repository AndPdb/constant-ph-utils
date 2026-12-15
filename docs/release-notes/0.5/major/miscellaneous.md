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
measure it) and how the barrier is predicted. The page grows with each
part of the barrier estimate of 0.5.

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

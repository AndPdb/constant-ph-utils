<!-- Note to developers: one bullet per major change, details on the other pages.
     See ../../README.md#writing-release-notes. -->

# Highlights

constant-ph-utils 0.4.0 has not been released yet. Here are its highlights,
with more detail on the pages linked from the
[release notes](../../README.md):

- **Discard the start of each replica.** `--begin T` drops the first T ns
  (nanoseconds) of every replica, where running fractions may still drift
  from the starting state; every figure, table and statistic uses the rest.
- **95 % confidence intervals stay within [0, 1].** The intervals are clipped to the
  range of a fraction, with a column that says where clipping changed them.
- **Sampling checks for each residue.** Each residue is checked for
  replicas that never changed state (its interval is then left empty, not
  [x̄, x̄], where x̄ is the average protonated fraction over replicas), a
  drifting start, few independent samples, replicas that differ more than
  their own sampling explains, and many unassigned frames; the run names the
  flagged residues, and the CSV files (comma-separated values) and NPZ files
  (`.npz`, the archives of arrays of the numerical library NumPy)
  hold the checks and the sampling of each replica (changes of state, dwell
  times, autocorrelation time).
- **Convergence plots show each replica**, as thin lines under their average,
  instead of a ± SE band (SE: the standard error) that covers the truth only
  58 % of the time with three replicas (`--convergence-spread se` keeps the
  band).
- **Bar charts show the 95 % interval** of the tables instead of ± SE, and
  none for a residue that never changed state (`--fraction-error-bars se`
  keeps the bars of version 0.3).
- **How to compute the uncertainty of a constant-pH run** (pH: the acidity of
  the solution). The reference manual now gives the recipe step by step: why
  replicas and not frames, why Student's t, how many replicas, what the
  sampling checks can and cannot show, the errors that replicas cannot show,
  and which histidine tautomer is which in the force fields of phbuilder, the
  tool that sets up the simulations.


<!-- Note to developers: one bullet per major change, details on the other pages.
     See ../../README.md#writing-release-notes. -->

# Highlights

constant-ph-utils 0.5.0 has not been released yet. Here are its highlights,
with more detail on the pages linked from the [release notes](../../README.md):

- **A new command checks the double-well barriers: `cph-barrier check`.**
  Every titratable site spends part of its time at fractional charge, its λ
  coordinate between 0.2 and 0.8. Too much of it means the site's barrier
  is too low. For one round of replicas (independent simulations, all with
  the same barriers), the command judges every site at its barrier, PASS or
  FAIL, clear or borderline, and predicts the barrier it would need, by
  reweighting its frames.
- **Round after round.** With `--previous`, the command keeps the record of
  all earlier rounds and gives each site its barrier for the next round,
  as a table and as lines for the mdp file (the GROMACS run parameters). It
  can take into account the sites whose Cβ atoms (the first side-chain
  carbon) lie close, from a structure and its index file.
- **The theory, checked.** The reference manual explains how much time at
  fractional charge is normal for a site, how the verdict and the
  prediction are made, and where the method stops.
- **The names renamed in 0.4 are removed.** They warned throughout 0.4; the
  [removed functionality](removed-functionality.md) page lists what replaces
  each one.

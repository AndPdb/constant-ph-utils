<!-- Note to developers: one bullet per major change, details on the other pages.
     See ../../README.md#writing-release-notes. -->

# Highlights

constant-ph-utils 0.2.0 was released on December 2nd, 2026 (tag `v0.2.0`).
Here are its highlights, with more detail on the pages linked from the
[release notes](../../README.md):

- **No silent limits on the data.** Every frame of every trajectory is read
  (trajectories were cut at 2 million frames), and a replica in which a residue
  never reaches a defined state is left out of the statistics instead of
  counting as 0.
- **Time axes in simulated time.** Time-series and convergence plots show
  nanoseconds (ns) of simulated time, whatever the output spacing and the
  length of the run.
- **Error bars you can trust.** The replica is the independent sample: with
  `--chains`, the chains of a replica are averaged first, and the standard
  error comes with its n (the number of replicas it rests on), its degrees of
  freedom and a 95 % confidence interval from Student's t. Chains that differ consistently
  are flagged, and `--chain-plots` draws the chains averaged, separately, or
  both.
- **CSV export.** Every number behind the figures can be written to CSV
  (comma-separated values) files with `--csv-output`.
- **Homomers with any number of chains.** `--chains` pairs the equivalent
  residues of the listed chains by name and number, keeps residues missing from
  some chains, and accepts the chains in any order.
- **Histidines are one residue everywhere**, CHARMM (`HSPT`) and Amber (`HIPT`)
  alike, and `--res-ids` works for histidines. `HSPT` and `HIPT` are the names
  of the titratable histidine in the CHARMM and Amber force fields of
  phbuilder, the tool that sets up the simulations.
- **A test suite** checks every number the tool writes against an independent
  implementation, on synthetic systems with known answers and on a bundled
  reference system.

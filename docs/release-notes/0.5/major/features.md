<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## Check the barrier of every site: `cph-barrier check`

The new command `cph-barrier check` reads one round of replicas, all
simulated with the same barriers, and judges every titratable site at the
barrier it was simulated with. A site may spend a share of its frames at
fractional charge (unassigned) of max(0.05, K × that of its reference site,
the same residue alone in water). The verdict is PASS or FAIL, clear or
borderline. Reweighting each replica to a grid of barriers then gives the
barrier the site would need, with an interval, each replica's own prediction
and how far the data reach.

It writes:
- `barrier_check.csv`, one row per site;
- `barrier_curves.csv`, every site, replica and barrier;
- `barrier_k.json`, K and the settings of the run;
- a figure for every failing site.

K is measured on the run's ordinary sites when there are at least 10 of
them. Otherwise the run stops, names the ones it found, and asks for
`--barrier-k`. The bundled run at pH 6 has two such sites.

The check of the bundled run takes about 15 seconds. With K = 1.5, seven
sites fail, with predicted barriers of 9 to 12.5 kJ/mol (kilojoules per
mole). The tests compare every number with an independent implementation.
See the [user guide](../../../user-guide/barrier.md).

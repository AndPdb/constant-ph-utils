<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# New and improved features

## Check the barrier of every site: `cph-barrier`

The new command `cph-barrier` reads one round of replicas, all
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

## The barrier search, round by round: `cph-barrier --previous`

`cph-barrier` now keeps the record of a barrier search across rounds.
Give it the output folders of the earlier rounds with `--previous`: it counts
the rounds, rebuilds the record of every site from all of them, and gives
every site's barrier for the next round, with the rule that chose it. The
rules are those of constantph-barrier-setup: a newer clear result wins, a
borderline one never overturns, a borderline FAIL right after a raise or a
seeding is set aside, and two borderline FAILs in a row at one barrier count
as a clear one. After a borderline FAIL, the next barrier is the lowest of
the replicas' own predictions rather than their average (at least one grid
step up): the replicas disagree, and the smaller raise is checked first. On
the bundled run this sends Glu363 to 8.5 instead of 9 and Glu472 to 8
instead of 11.5 kJ/mol. Once every site has settled, or after four search rounds
(`--max-search-rounds`), the next round is the confirmation round, whose
verdicts are final.

It also writes:
- `pass_fail_record.csv`, one row per site and round;
- `barriers_next.csv`, the next barrier of every site and why;
- `barriers_next.mdp`, the barrier lines to copy into the next mdp file;
- `next_round.mdp`, the mdp file of the round with the next barriers and
  every other line unchanged (one per replica, `next_round_<replica>.mdp`,
  when each replica has its own mdp file);
- `next_round.json`, the kind of the next round;
- `confirmation.csv`, the final verdicts after the confirmation round.

You declare seeded sites with `--seeded`; the tool gives no advice on how to
start replicas. With a `.gro` structure and its index file (`--structure`,
`--index`), sites whose Cβ atoms lie within 7 Å are neighbours: a failing
site that cannot be predicted then moves by one grid step when a neighbour
changes, else by 5 kJ/mol (`--blind-raise`). The output folder must be new or
empty: results are never overwritten.
See the [user guide](../../../user-guide/barrier.md#round-after-round).

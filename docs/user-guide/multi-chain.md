# Homomers: several chains

In a homodimer or any other homomer, each titratable residue appears once per
chain, each copy with its own λ coordinates. λ moves between 0 (the protonated
state) and 1 (the deprotonated state) of a residue; a histidine has one λ per
state. You can analyse every copy on its own, or pool the copies with
`--chains` to get one result per residue.

## Without `--chains`

Every residue of every chain is analysed on its own: one bar, one convergence
panel and one CSV (comma-separated values) row per residue and chain. Residues
are labelled with their chain (`A:E20`, `B:E20`), and the histograms and
running averages of each replica (an independent simulation of the same system)
hold every chain in one figure.

## Pooling chains with `--chains`

```bash
cph-analysis \
  --lambdaref-path dimer/ \
  --paths-md dimer/MD1/analysis dimer/MD2/analysis dimer/MD3/analysis \
  --dir-plot plots/ \
  --chains A B
```

### Pairing

The copies of a residue are paired by residue name and number. Each chain may
be numbered with a constant offset from the first chain listed: if chain A has
`GLUT 20`, `HSPT 30`, … (phbuilder's names of a glutamate and a histidine) and
chain B has `GLUT 1020`, `HSPT 1030`, …, the offset
of chain B is 1000. The offset of each chain is the shift that pairs the most
of its residues with residues of the first chain, so a few residues missing
from one chain do not matter.

- Results use the numbering of the first chain listed, also for `--res-ids`.
- Any number of chains can be listed, in any order.
- A residue missing from some chains is kept, averaged over the chains that
  have it, and listed in a warning. It is labelled with those chains
  (`B:E70`).
- Chains of the table that are not listed are analysed on their own, with a
  note.

### Checks

The run stops, before any data is loaded, with a message naming the problem
when:

- fewer than two chains are listed, a chain is listed twice, or a chain is not
  in `lambdareference.dat`;
- fewer than half of the residues of the smaller chain pair up with the first
  chain: the chains are not copies of one protein;
- two different offsets pair equally many residues, and neither is 0: the
  pairing is ambiguous.

### Statistics

The chains of one simulation share its box, its charge constraint and its
conformational history, so they are not independent samples. The replica is
the sample:

1. each replica's protonated fraction is the average of its chains;
2. the result is the average ± its standard error (SE) over the replicas, which
   are weighted equally;
3. `n_replicas` counts replicas, not replicas × chains, and the 95 % confidence
   interval uses Student's t distribution with n − 1 degrees of freedom, where
   n is `n_replicas`.

With three replicas of a dimer, the standard error rests on three values and
2 degrees of freedom. Each chain's own average ± SE over replicas is also
reported, in the `{X}_avg` and `{X}_se` columns of `protonation_fractions.csv`,
where X is the chain.
The details are in [Statistics over replicas](../reference-manual/statistics.md).

The [sampling checks](../reference-manual/statistics.md#sampling-checks) are
made for each chain on its own, and the residue gets the worst chain: few
effective samples or slow modes in one chain flag the residue. The interval is
not estimable only when no chain changed state in any replica; a chain that
never changed state while the others did is reported as `some_never_left`.

### Chain differences

The average over the chains hides a real difference between them, for example
a residue at an asymmetric interface. Each chain is therefore compared with the
average of the other chains, replica by replica, and flagged when:

- the difference is consistent across replicas: a paired t test (Student's t
  test on the differences within each replica) at 95 %, and
- it is larger than 0.1 in protonated fraction, so that trivial differences
  of well-converged residues are not flagged.

Flagged residues are listed in a warning with each chain's average, and in the
`chains_differ` column of `protonation_fractions.csv`; the `{X}_diff` columns
give each chain's average difference from the others. For a flagged residue,
report the chains separately rather than their average.

With three replicas, the paired test has 2 degrees of freedom: only large and
consistent differences are flagged, and a residue without a flag is not
proven symmetric. The per-chain plots below show the differences directly.

### Averaged or per-chain plots

`--chain-plots` chooses how the protonation fractions and the convergence are
drawn:

| `--chain-plots` | Figures |
|---|---|
| `average` (default) | One bar and one convergence curve per residue: the average over the chains. |
| `separate` | The chains of each residue side by side, one bar and one curve per chain in the chain's colour: each bar with its average over replicas, its 95 % interval (± SE with `--fraction-error-bars se`) and one dot per replica, each curve over that chain's replicas as thin lines. The files carry a `_chains` suffix. |
| `both` | Both sets of figures. |

The CSV files hold both views whatever the option: the per-chain columns of
`protonation_fractions.csv`, `protonation_fractions_long.csv`, and
`protonation_convergence_chains.csv`.

### Outputs

- The λ histograms and running averages are drawn per replica and chain, as
  `{MD}_{chain}_histograms.png` and `{MD}_{chain}_running_avg.png`, where
  `{MD}` is the replica's name, for the chains listed and then for any other
  chain.
- In the convergence and fraction outputs, the `chain` column of the CSV files
  names the pooled chains (`A+B`).

See [Output files](output-files.md) for every file and column.

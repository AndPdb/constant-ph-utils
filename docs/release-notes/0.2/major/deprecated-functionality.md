<!-- Note to developers: one "## <what is deprecated>" entry per deprecation,
     then what to use instead and when it will be removed, then the reference
     line (Finding Fxx, a pull request or a commit). See
     ../../README.md#writing-release-notes. -->

# Deprecated functionality

What is listed here still works in 0.2, but warns when used and will be
removed in 0.3.

## The coordinate-based functions of 0.1

`get_replica_fractions`, `get_statistics`, `get_protonation_timeseries`,
`get_histidine_replica_fractions`, `get_histidine_statistics`,
`get_histidine_protonation_timeseries` and `resid2coordid` work one λ
coordinate, or one histidine's coordinates, at a time (λ is the coordinate of
λ-dynamics, which moves between 0, the protonated state, and 1, the
deprotonated state, for a single-site residue; a histidine has one λ per
state). Every call now warns (`FutureWarning`, shown by default) and names its
replacement. Use the site and residue-group functions, which handle histidines
and chains themselves:

| 0.1 | Use instead |
|---|---|
| `get_replica_fractions`, `get_histidine_replica_fractions` | `site_fraction(site, replica)` for each replica, or `group_fractions(group, replicas)` |
| `get_statistics`, `get_histidine_statistics` | `group_stats(group, replicas)`: its `mean`, `se` (the standard error) and `n` (the number of replicas); the deprotonated fraction is one minus the protonated one |
| `get_protonation_timeseries`, `get_histidine_protonation_timeseries` | `site_timeseries(site, replica)` |
| `resid2coordid(resid, table)` | the `coords` of the site with that `resid` (and chain) in `build_sites(table)` |

Sites come from `build_sites(read_lambda_reference(path))` and residue groups
from `build_groups(sites, chains)`; see the
[Python API](../../../python-api.md), the page on the Python application
programming interface (API).

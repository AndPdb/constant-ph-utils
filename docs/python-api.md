# Python API

`run_analysis.py` is built on two modules that you can use in your own
scripts: `analyses.py` reads the data and computes the statistics, and
`plot.py` draws the figures. They are plain modules, not an installed
package: run your script from the repository folder, or add that folder to
`sys.path`.

## Example

The fractions of the bundled reference system, and the convergence of its
histidines:

```python
import sys
sys.path.insert(0, "/path/to/constant-ph-utils")      # the repository folder

import matplotlib.pyplot as plt
from analyses import (XVGData, read_lambda_reference, build_sites, build_groups,
                      group_stats, fraction_tables, replica_labels)
from plot import PlotOptions, plot_protonation_convergence

if __name__ == "__main__":          # XVGData loads with worker processes
    system = "tests/reference_data/GTR1I_IF_cph6"
    paths = [f"{system}/{md}/analysis" for md in ("MD1", "MD2", "MD3")]

    table = read_lambda_reference(f"{system}/lambdareference.dat")
    sites = build_sites(table)
    groups = build_groups(sites)                  # build_groups(sites, ["A", "B"]) pools chains
    files = dict(zip(table["coord"], table["coordinateFile"]))
    coords = [c for site in sites for c in site.coords]
    replicas = [XVGData(p, coordids=coords, filenames=files, num_threads=4) for p in paths]

    stats = {g: group_stats(g, replicas) for g in groups}
    wide, long = fraction_tables(groups, stats, replica_labels(paths))
    print(wide[["resname", "resid", "prot_avg", "prot_se", "n", "ci95_low", "ci95_high"]].head())

    his = [g for g in groups if g.multistate]
    fig = plot_protonation_convergence(replicas, his, PlotOptions(cols=2, quality="Publication"),
                                       stats=stats)
    fig.savefig("histidine_convergence.png", dpi=300)
    plt.close(fig)
```

`XVGData` reads the files with a pool of worker processes, so a script that
creates it must guard its main code with `if __name__ == "__main__":`.

## Data model

| Class | What it is |
|---|---|
| `XVGData(analysis_dir, coordids, num_rows=None, num_threads=2, verbose=False, filenames=None)` | The λ trajectories of one replica, read in parallel when created and indexed by coordinate id: `data[c]` is an (n, 2) array of time (ps) and λ. `filenames` maps each coordinate id to its file name (the `coordinateFile` column); `cphmd-coord-N.xvg` and `lambda-coord-N.xvg` are tried next. Raises `FileNotFoundError` listing every missing file, and `ValueError` when a file cannot be parsed or the coordinates do not share the same time column. `num_rows` truncates every trajectory, with a warning. |
| `Site(index, chain, resid, resname, coords)` | One titratable residue of one chain: its position in the table (`index`, from 0) and the coordinate ids of its states 1..k (`coords`; three for a histidine). `multistate` tells a histidine. |
| `ResidueGroup(resname, resid, sites)` | One residue as reported in the results: a single `Site`, or the equivalent sites of the chains pooled with `--chains`, in the order of the chains listed. `resid` is in the numbering of the first chain; `chains` and `multistate` are properties. |
| `GroupStats` | The statistics of one residue over replicas (see below). |

`GroupStats` holds:

| Attribute | Contents |
|---|---|
| `values` | Protonated fraction of each replica (rows) and chain (columns); NaN where undefined |
| `replica_values` | Each replica's fraction, the mean of its defined chains |
| `mean`, `se`, `n` | Mean and standard error over the `n` replicas with a defined value; `se` is NaN for n < 2 |
| `df`, `ci95` | Degrees of freedom (n − 1) and the 95 % interval (low, high) from Student's t |
| `chain_mean`, `chain_se`, `chain_n` | The same for each chain on its own |
| `chain_diff`, `chain_flag` | Each chain's mean difference from the other chains, and whether it is flagged |
| `asymmetric` | Whether any chain is flagged |

How these are computed is described in the
[reference manual](reference-manual/statistics.md).

## `analyses.py`

### Input

| Function | Description |
|---|---|
| `read_lambda_reference(path)` | Reads `lambdareference.dat` into a table with one row per coordinate: `resname`, `state`, `resid`, `chain`, `coordinateFile` and `coord` (the coordinate id, from 1). Repairs rows with an empty chain, reads `_` as an empty chain, and drops the charge-buffer (`BUF`) rows. Raises `ValueError` on an invalid table. |
| `build_sites(table)` | Groups the rows into `Site`s, one per titratable residue; checks the states of histidines and that no residue appears twice. |
| `lambda_ids(sites)` | Maps each coordinate id to its site number from 1 (the `lambda_N` of Debug panel titles). |
| `load_xvg(path, max_rows=None)` | Reads the time and λ columns of one XVG file; returns the array and whether it was truncated. |
| `replica_labels(paths)` | Short distinct names of replica folders, as used in output names (see [Replica names](user-guide/output-files.md#replica-names)). Raises `ValueError` when a folder is given twice. |

### Chains

| Function | Description |
|---|---|
| `build_groups(sites, chains=None)` | The residues reported in the results: every site on its own, or, with `chains`, the sites of those chains paired by name and number (see [Homomers](user-guide/multi-chain.md#pairing)). Raises `ValueError` for an invalid chain list. |
| `chain_offsets(sites, chains)` | The numbering offset of each chain relative to the first, found from the residues that pair up. |

### Fractions and statistics

| Function | Description |
|---|---|
| `site_frame_counts(site, xvg_data)` | Per-frame protonated and deprotonated counts of a site in one replica. |
| `site_fraction(site, xvg_data)` | Protonated fraction of a site in one replica; NaN when undefined. |
| `site_timeseries(site, xvg_data)` | Time (ps) and running protonated fraction of a site in one replica. |
| `group_fractions(group, replicas)` | Protonated fraction of a group in each replica and chain, as a (replicas, chains) array. |
| `group_stats(group, replicas, min_difference=0.1)` | The `GroupStats` of a group. |
| `fraction_stats(values, min_difference=0.1)` | The `GroupStats` of a (replicas, chains) array of fractions. |
| `group_convergence(group, replicas)` | Running fraction over replicas against the time elapsed since each replica's start, up to the end of the shortest: elapsed time (ps), mean, standard error and `n` at each time. |
| `fraction_tables(groups, stats, labels)` | The `protonation_fractions.csv` and `protonation_fractions_long.csv` tables, as DataFrames. |
| `mean_se(values)` | Mean, standard error and number of defined values. |
| `t_quantile(q, df)`, `t_cdf(t, df)` | Quantile and distribution function of Student's t (no SciPy needed). |
| `calculate_fractions(array)` | Protonated and deprotonated fractions of one single-site coordinate's (n, 2) array; NaN when no frame is assigned. |
| `calculate_histidine_fractions(arrays)` | Protonated fraction of a histidine from the arrays of its states 1..k; NaN when no state is ever on. |

The thresholds are the module constants `PROT_BELOW = 0.2` and
`DEPROT_ABOVE = 0.8`, and the chain-difference threshold is
`CHAIN_DIFF_MIN = 0.1`.

### Deprecated: the coordinate-based functions of 0.1

These functions work one λ coordinate (or one histidine's coordinates) at a
time. They still work in 0.2 but are deprecated: every call warns
(`FutureWarning`) and names its replacement, and they will be removed in 0.3.

| 0.1 | Use instead |
|---|---|
| `get_replica_fractions`, `get_histidine_replica_fractions` | `site_fraction(site, replica)` for each replica, or `group_fractions(group, replicas)` |
| `get_statistics`, `get_histidine_statistics` | `group_stats(group, replicas)`: its `mean`, `se` and `n` (the deprotonated fraction is one minus the protonated one) |
| `get_protonation_timeseries`, `get_histidine_protonation_timeseries` | `site_timeseries(site, replica)` |
| `resid2coordid(resid, table)` | the `coords` of the site with that `resid` (and chain) in `build_sites(table)` |

## `plot.py`

Every function returns its figures: save them with `fig.savefig(...)` and
close them with `plt.close(fig)`.

| Function | Returns | Description |
|---|---|---|
| `PlotOptions(rows=None, cols=5, quality="Debug", single_letter=False, max_points=2000)` | | Layout and titles of the three grids below: `rows=None` sizes a grid to its panels, and a grid too small gets the rows it needs; `quality` sets the panel titles (`"Debug"` or `"Publication"`); about `max_points` points are drawn and exported per curve. |
| `plot_lambda_hist(xvg_data, sites, opts)` | `Figure` | λ histograms of one replica, one panel per coordinate. |
| `plot_protonation_timeseries(xvg_data, sites, opts, csv_path=None, npz_dir=None)` | `Figure` | Running protonated fraction of each site of one replica against simulated time (ns). `csv_path` writes the plotted points; `npz_dir` saves each site's full series as `[<chain>_]<resname>_<resid>_protonation_timeseries.npz` (`time_ps`, `res_prot_ts`). |
| `plot_protonation_convergence(replicas, groups, opts, stats=None, csv_path=None, per_chain=False)` | `Figure` | Mean ± SE over replicas of the running fraction of each group against elapsed time, with the full-run mean dashed; `per_chain=True` draws one curve per chain. |
| `convergence_table(replicas, groups, per_chain=False, max_points=2000)` | `DataFrame` | The points of the convergence curves, as in `protonation_convergence.csv`. |
| `plot_protonation_fraction(replicas, groups, stats=None, labels=None, npz_dir=None, single_letter=False, max_bars_per_subplot=25, show_replicas=True, csv_output=None, per_chain=False)` | `list` of `Figure` | The protonation-fraction pages. `csv_output` writes the two fraction CSV files to that folder, with `labels` as the replica columns (default: the replicas' folders named by `replica_labels`, as in `run_analysis.py`); `npz_dir` saves the NPZ files. |
| `single_residue_convergence(group, replicas, single_letter=True, all_chains=None, stats=None, max_points=2000, per_chain=False)` | `Figure` | The convergence of one group as its own figure. |

`stats` is a `{group: GroupStats}` dictionary (a single `GroupStats` for
`single_residue_convergence`); it is computed when omitted.

<!-- Note to developers: one "## <what was removed>" entry per removal, then
     what replaces it, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Removed functionality

## The names renamed in 0.4

The names of 0.3 that 0.4 renamed, which warned (`FutureWarning`) in 0.4,
are gone. Using one now raises `AttributeError`, and the old keywords
`group=` and `groups=` raise `TypeError`. Use the new names, which work the
same way:

| Removed in 0.5 | Use instead |
|---|---|
| `PROT_BELOW`, `DEPROT_ABOVE` | `PROTONATED_BELOW`, `DEPROTONATED_ABOVE` |
| `site_timeseries`, `timeseries_table`, `save_timeseries_npz`, `plotting.plot_protonation_timeseries` | `site_running_avg`, `running_avg_table`, `save_running_avg_npz`, `plotting.plot_protonation_running_avg` |
| `mean_se` | `avg_se` |
| `sample_frames` | `sampled_frames` |
| `lambda_ids` | `site_ids` |
| `ResidueGroup`, `build_groups` | `Residue`, `build_residues` |
| `GroupStats`, `group_stats`, `group_convergence`, `group_fractions` | `ResidueStats`, `residue_stats`, `residue_convergence`, `residue_fractions` |
| `ResidueStats.df`, `.mean`, `.n`, `.chain_mean`, `.chain_n` | `ResidueStats.dof`, `.avg`, `.n_replicas`, `.chain_avg`, `.chain_n_replicas` |
| `Site.coords`, `XVGData(coordids=...)` | `Site.lambda_coords`, `XVGData(lambda_coords=...)` |
| the keywords `group=` and `groups=` | `residue=` and `residues=` |

Here `df` stands for the degrees of freedom, renamed `dof` because `df` reads
like a pandas DataFrame (a table of the pandas data library).

## `t_cdf`

`t_cdf(t, df)`, the distribution function of Student's t, deprecated in 0.4,
is gone: use `scipy.stats.t.cdf(t, df)` from SciPy, the scientific library
for Python, which is installed with the package.

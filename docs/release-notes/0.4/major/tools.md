<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the command line and its outputs

## 95 % intervals are clipped to [0, 1]

`ci95_low` and `ci95_high` in `protonation_fractions.csv` are now clipped to
[0, 1], the range of a fraction, and a new column `ci95_clipped` says where
clipping changed them. The true fraction lies in [0, 1], so the clipped
interval keeps its 95 % coverage; only impossible values are removed. With
three replicas many intervals reached outside [0, 1]: 30 of the 77 residues of
the bundled system, for example Glu473's [−0.20, 1.42], now [0, 1]. The raw
interval can be rebuilt as `prot_avg` ± t(0.975, n − 1) · `prot_se`. The NPZ
files of `--npz-output` gain `ci95_low`, `ci95_high` and `ci95_clipped`, and
the `Statistics:` line of the run says that intervals are clipped. Every
other number is unchanged.

## The degrees-of-freedom column is now `dof`

The column `df` of `protonation_fractions.csv` is renamed `dof`, so that it is
not mistaken for a pandas DataFrame (`df` by convention) in scripts that read
the table. Its values are unchanged: the degrees of freedom of the standard
error, n − 1. Scripts that read `df` must read `dof`.

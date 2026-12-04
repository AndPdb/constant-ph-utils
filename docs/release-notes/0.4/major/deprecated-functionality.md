<!-- Note to developers: one "## <what is deprecated>" entry per deprecation,
     then what to use instead and when it will be removed, then the reference
     line (Finding Fxx, a pull request or a commit). See
     ../../README.md#writing-release-notes. -->

# Deprecated functionality

What is listed here still works in 0.4, but warns when used and will be
removed in 0.5.

## `t_cdf`

`t_cdf(t, df)`, the distribution function of Student's t with `df` degrees of
freedom at `t`, was the building block of the package's own quantile search,
which 0.4 replaces with SciPy, the scientific library for Python (see
[Portability](portability.md)). Nothing in the package uses it any more. It
still returns the right value, but every call warns (`FutureWarning`, shown by
default) and names its replacement: use `scipy.stats.t.cdf(t, df)`, which is
installed with the package. `t_quantile` is not affected.

## `GroupStats.df`

`GroupStats.df`, the degrees of freedom of the standard error, is renamed
`dof`, because `df` reads like a pandas DataFrame (a table of the pandas data
library). The old name still returns the same number, but warns
(`FutureWarning`) and will be removed in 0.5: use `ResidueStats.dof`
(`GroupStats` is now `ResidueStats`, see below).

## The names renamed in 0.4

Every Python name in the table of
[Changes to the Python API](api.md#clearer-names) (API: application programming
interface) still works in 0.4, but using it warns (`FutureWarning`) and names
its replacement. They will be removed in 0.5.

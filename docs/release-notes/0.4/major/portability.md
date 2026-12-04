<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Portability

## SciPy 1.8 or later is required

constant-ph-utils now needs SciPy 1.8 or later (SciPy is the scientific
library for Python). `pip install .`, the environment of the conda package
manager and `requirements.txt` install it with the other requirements.
SciPy computes Student's t distribution (`t_quantile`) for the 95 %
confidence intervals and the chain-difference test, in place of the package's own
implementation; `t_cdf` is now deprecated (see
[Deprecated functionality](deprecated-functionality.md)). SciPy 1.8 is the
oldest SciPy that works with NumPy 1.23 (NumPy is the numerical library for
Python), the oldest NumPy supported.

The 95 % intervals in the CSV (comma-separated values) files change by at most
3 × 10⁻¹² of their value, because the previous code stopped at a relative
precision of 10⁻¹². Every other number, every figure and every NPZ file
(`.npz`, the archive of arrays of NumPy) is unchanged.

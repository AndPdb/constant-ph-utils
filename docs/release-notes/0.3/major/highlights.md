<!-- Note to developers: one bullet per major change, details on the other pages.
     See ../../README.md#writing-release-notes. -->

# Highlights

constant-ph-utils 0.3.0 was released on December 3rd, 2026 (tag `v0.3.0`).
It makes the toolkit an installable Python package and changes no result: every
CSV file (comma-separated values) and NPZ file (`.npz`, the archive
of arrays of the numerical library NumPy) and every figure is the same as with
0.2. Here are its highlights, with more detail on the pages linked from the
[release notes](../../README.md):

- **An installable package.** `pip install .` installs the `cph-analysis`
  command and the `constant_ph_utils` Python package. `python run_analysis.py`
  becomes `cph-analysis`, or `python run.py` without installing.
- **A package organised by task.** The analysis is split into `inputs`,
  `residues`, `protonation`, `stats` and `export`, each depending only on the
  ones before it, and imports without matplotlib, the plotting library; the
  figures are in `constant_ph_utils.plotting`.
- **Figures and files kept apart.** The plotting functions only draw; every
  CSV and NPZ file is written by `export`, which your own scripts can call.
- **The 0.1 coordinate-based functions are removed**, after warning in 0.2;
  the site and residue-group functions replace them.

# Release notes

These release notes record the changes made in every major and patch release
of constant-ph-utils. Major releases change functionality, outputs or the
Python application programming interface (API); patch releases only fix issues
found in the corresponding major release. While the version starts with 0,
every 0.N release is a major release (0.2, 0.3, …) and its patch releases are
0.N.1, 0.N.2, …

Entries that cite a finding (F28, C03, …) refer to the code review of December
2026. The test that pins each finding carries its identifier (ID): see
[tests/README.md](../../tests/README.md#known-bugs).

## constant-ph-utils 0.5 series

### Patch releases

None yet.

### Major release

0.5.0 has not been released yet.

- [Highlights](0.5/major/highlights.md)
- [New and improved features](0.5/major/features.md)
- [Changes to the Python API](0.5/major/api.md)
- [Removed functionality](0.5/major/removed-functionality.md)
- [Portability](0.5/major/portability.md)
- [Miscellaneous](0.5/major/miscellaneous.md)

## constant-ph-utils 0.4 series

### Patch releases

None yet.

### Major release

0.4.0 was released on December 4th, 2026 (tag `v0.4.0`).

- [Highlights](0.4/major/highlights.md)
- [New and improved features](0.4/major/features.md)
- [Changes to the Python API](0.4/major/api.md)
- [Changes to the command line and its outputs](0.4/major/tools.md)
- [Bugs fixed](0.4/major/bugs-fixed.md)
- [Deprecated functionality](0.4/major/deprecated-functionality.md)
- [Portability](0.4/major/portability.md)
- [Miscellaneous](0.4/major/miscellaneous.md)

## constant-ph-utils 0.3 series

### Patch releases

None yet.

### Major release

0.3.0 was released on December 3rd, 2026 (tag `v0.3.0`).

- [Highlights](0.3/major/highlights.md)
- [New and improved features](0.3/major/features.md)
- [Changes to the Python API](0.3/major/api.md)
- [Changes to the command line and its outputs](0.3/major/tools.md)
- [Bugs fixed](0.3/major/bugs-fixed.md)
- [Removed functionality](0.3/major/removed-functionality.md)
- [Portability](0.3/major/portability.md)
- [Miscellaneous](0.3/major/miscellaneous.md)

## constant-ph-utils 0.2 series

### Patch releases

None yet.

### Major release

0.2.0 was released on December 2nd, 2026 (tag `v0.2.0`).

- [Highlights](0.2/major/highlights.md)
- [New and improved features](0.2/major/features.md)
- [Performance improvements](0.2/major/performance.md)
- [Changes to the Python API](0.2/major/api.md)
- [Changes to run_analysis.py and its outputs](0.2/major/tools.md)
- [Bugs fixed](0.2/major/bugs-fixed.md)
- [Deprecated functionality](0.2/major/deprecated-functionality.md)
- [Removed functionality](0.2/major/removed-functionality.md)
- [Portability](0.2/major/portability.md)
- [Miscellaneous](0.2/major/miscellaneous.md)

## constant-ph-utils 0.1 series

### Major release

0.1.0, the first release, was released on August 28th, 2026 (tag `v0.1.0`).
No release notes were kept for it.

## Writing release notes

Every change that users can notice gets an entry, in the same commit that makes
it, on the page of the current major release where it fits:

| Page | What goes there |
|---|---|
| `highlights.md` | One bullet for each of the most important changes of the release. |
| `features.md` | New functionality. |
| `performance.md` | Faster or leaner runs. |
| `api.md` | Changes to the Python API, the `constant_ph_utils` package. |
| `tools.md` | Changes to the command line (`cph-analysis`): its options, figures and output files. |
| `bugs-fixed.md` | Bugs present in the previous release that are now fixed. |
| `deprecated-functionality.md` | Functionality that still works but will be removed, and what to use instead. |
| `removed-functionality.md` | Functionality that is gone, and what replaces it. |
| `portability.md` | Supported Python and library versions. |
| `miscellaneous.md` | Everything else: documentation, tests, bundled data. |

A page is created when it gets its first entry, and linked from this index in
the order of the table.

- **An entry** is a `##` title that says what changed, one or two short
  paragraphs on what it means for users (what was wrong or missing, what
  happens now, whether numbers change), and, when there is one, a last line
  with the reference: `Finding F28`, a pull request or a commit.
- **Compare with the previous release.** A bug introduced and fixed between two
  releases gets no entry. When a later commit changes the same behaviour again,
  edit the existing entry instead of adding a second one.
- **Patch releases** get one page each, `0.N/0.N.M.md`, where M is the patch
  number: the release date, then the fixes grouped under "Fixes where results
  could be incorrect", "Fixes for the command line and the plots", "Fixes that
  affect portability" and "Miscellaneous".
- **At release time**, replace the "has not been released yet" sentence of
  `highlights.md` with the release date, and add the same date as
  `date-released` in `CITATION.cff`. The version number (`__version__` in
  `src/constant_ph_utils/__init__.py`, `version` in `CITATION.cff`) is raised when work on a
  release starts.

<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Portability

## SciPy 1.10 or later is required

constant-ph-utils now needs SciPy 1.10 or later (SciPy is the scientific
library for Python), instead of 1.8. SciPy before 1.10 has a known
vulnerability, CVE-2023-25399 (PYSEC-2023-102 in the Python advisory
database): a memory leak in its `ndimage` module. constant-ph-utils never
uses that module, but a requirement that allows the affected versions is
reported by security scanners. SciPy 1.10 still works with the oldest
supported versions of Python (3.10) and NumPy (1.23, the numerical library
for Python), and nothing else changes.

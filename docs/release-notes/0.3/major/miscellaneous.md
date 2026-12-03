<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Miscellaneous

## The installed package is tested

On every pull request, GitHub now also builds the package (the source archive,
then the wheel from it), installs the wheel and runs the `cph-analysis`
command and the whole test suite against the installed copy, so a file
missing from the package fails the check. The other test jobs install the
package with pip, as the README describes, and pyflakes checks the code. A
test checks that `requirements.txt` and `environment.yml` list the same
requirements as `pyproject.toml`.

## Histidine states in the reference manual

The reference manual gave the same order of the neutral histidine tautomers
for both force fields. phbuilder's force-field files order them differently:
state 2 is HSE and state 3 HSD for CHARMM (`HSPT`), but state 2 is HID and
state 3 HIE for Amber (`HIPT`). The table now shows both, and a note
explains that phbuilder's own documentation gives the CHARMM order for Amber
too, and that the two force fields pair the reference pKa values with
opposite tautomers. Results do not change: the protonated fraction depends
only on state 1, the doubly protonated form.

## Citing every version with one DOI

The README badge, `CITATION.cff` (GitHub's "Cite this repository") and the
package metadata now give Zenodo's concept DOI,
[10.5281/zenodo.22145294](https://doi.org/10.5281/zenodo.22145294), which
always resolves to the latest version, instead of the DOI of 0.1.0. Each
release keeps its own DOI on Zenodo, e.g.
[10.5281/zenodo.24757514](https://doi.org/10.5281/zenodo.24757514) for 0.2.0.

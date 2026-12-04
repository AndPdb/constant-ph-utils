<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Miscellaneous

## How to compute the uncertainty of a constant-pH run

[Statistics over replicas](../../../reference-manual/statistics.md) now starts
with the recipe in six steps for a run at constant pH (the acidity of the
solution), and explains each one: why the replicas and not the frames are the
samples, with what the autocorrelation time and the counts of changes of state
miss on the bundled system; why the 95 % confidence interval uses Student's t, with the
coverage of ± 1 standard error (SE), ± 1 standard deviation (SD) and ± 1.96 SE;
how many replicas; the errors that the replicas cannot show (cutoffs,
calibration, force field, reference values, histidine tautomers), with their
size from the literature; how to turn a fraction into a pKa (the pH at which a
site is half protonated); and what the tool does not offer, and why.
[Protonation states](../../../reference-manual/protonation-states.md) explains
what the cutoffs 0.2 and 0.8 count, with the share of unassigned frames that
even an ideal double well gives: 17 % for a barrier of 7.5 kJ/mol (kilojoules
per mole) and 30 % for 5.0 kJ/mol, so a site near its pKa may exceed the
default `--unassigned-max` of 0.3 with the lower barrier. Five references are
added, with DOIs (digital object identifiers) checked.

## Which histidine tautomer is which

The note on the histidine states of phbuilder, the tool that sets up the
simulations, now pairs the reference pKa values with the tautomers that
Tanokura (1983) measured them for: 6.53 for the tautomer with its hydrogen on
Nε2, 6.92 for the one on Nδ1 (Nδ1 and Nε2, or Nδ and Nε, are the two nitrogen
atoms of the imidazole ring of histidine). phbuilder 1.5's file for the CHARMM
force field pairs them that way; its file for the Amber force field pairs 6.53
with HID, the tautomer with its hydrogen on Nδ, which inverts the tautomer
ratio of the reference compound and can move the protonated fraction of a
histidine whose protein favours one tautomer by up to 0.39 pK (units of pKa).
The protonated fraction that the tool computes is not affected, since it
depends only on state 1.

phbuilder [issue #51](https://gitlab.com/gromacs-constantph/phbuilder/-/work_items/51)

## Sources of the statistics

The reference manual credited the standard error over replicas to the
constant-pH papers of the molecular-dynamics program GROMACS in general; it
now cites Aho et al. (2022) and Aho (2026), who report it, and
Grossfield et al. (2019) for the t coverage factor (the number of standard
errors on each side of the interval, taken from Student's t). The test
suite's reference implementation and `tests/README.md` call these rules
published instead of a project convention. The reference manual's convergence
section now says that `--chain-plots both` also draws the per-chain curves,
the user guide recommends at least three replicas and five to ten as a rule of
thumb (Knapp et al., 2018), and the description of the bundled data no longer
says that thinning λ (the coordinate of λ-dynamics, which moves between 0,
the protonated state, and 1, the deprotonated state) to 100 ps (picoseconds)
is harmless because λ decorrelates within picoseconds: the protonation state
changes far more slowly than λ fluctuates.

## Every document explains its symbols and abbreviations

Each page of the documentation, the README files and the release notes now
explains every symbol and abbreviation where it is first used, or in a table
of symbols and abbreviations near its top (the reference manual, the Python
interface and the test guide), so that each page can be read on its own.
Latin abbreviations are written out (`e.g.` as "for example", `i.e.` as "that
is", `vs` as "against"). The meanings, numbers and links are
unchanged. A new test, `tests/test_docs_terms.py`, checks the common
abbreviations of every document, so that later edits keep to the rule.

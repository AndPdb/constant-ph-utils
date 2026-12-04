<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

The Python application programming interface (API) is the set of functions
and classes that scripts can import from the package.

## The λ-dynamics settings of an mdp file

The new module `constant_ph_utils.mdp` reads the λ-dynamics settings of a
GROMACS mdp file (the run parameters, `MD.mdp` or grompp's `mdout.mdp`) as the
constant-pH build of GROMACS reads them: `read_lambda_dynamics_settings(path)`
gives the simulation pH, the reference temperature (the first `ref-t`) and
every atom set, with its group type, barrier, initial λ, buffer flag,
reference pKa per state (the pH at which the group's model compound is half
protonated) and the λ coordinates GROMACS gives it.
`site_atom_sets(settings, sites)` gives the atom set of each site of
`lambdareference.dat`, and raises `ValueError` when the mdp file and the table
are not of the same system. GROMACS's defaults apply: an atom set without a
barrier has 7.5 kJ/mol (kilojoules per mole), and a buffer has 0. The pH and
the reference pKa of every titratable state are required. The barrier estimate
of 0.5 reads its inputs with it.

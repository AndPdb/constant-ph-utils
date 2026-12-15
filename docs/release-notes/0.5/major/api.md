<!-- Note to developers: one "## <what changed>" entry per change, then what it
     means for users, then the reference line (Finding Fxx, a pull request or a
     commit). See ../../README.md#writing-release-notes. -->

# Changes to the Python API

The Python application programming interface (API) is the set of functions
and classes that scripts can import from the package.

## The λ-dynamics settings of an mdp file

The new module `constant_ph_utils.mdp` reads the λ-dynamics settings of a
GROMACS mdp file (the run parameters, `MD.mdp` or grompp's `mdout.mdp`) as the
constant-pH build of GROMACS reads them (GROMACS 2021-beta1 with the
constant-pH code, commit `28807b1`): `read_lambda_dynamics_settings(path)`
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

## The λ potentials of GROMACS that depend on the barrier

The new module `constant_ph_utils.potentials` computes, as the constant-pH
build of GROMACS computes them, the two λ potentials that change with a site's
barrier: the double well, `double_well(lambdas, barrier)`, and the pH term,
`ph_term(lambdas, barrier, reference_pka, ph, temperature)`.
`site_energy(...)` adds both over the λ coordinates of one site (three for a
histidine). `double_well_parameters(barrier)` gives the parameters GROMACS
fits for a barrier. The module is a single-precision translation of the
code of GROMACS 2021-beta1 with the constant-pH code (`constant_ph.cpp` at
commit `28807b1` of <https://gitlab.com/gromacs-constantph/constantph>,
licensed under the GNU Lesser General Public License, LGPL); every equation
and potential form comes from that version. The tests compile that code and
check that both give the same
energies within 2e-5 kJ/mol (kilojoules per mole). The barrier estimate of 0.5
reweights the frames of a run with it.

## The reference site of the barrier estimate

The new module `constant_ph_utils.barrier` starts with `ReferenceSite`: a
titratable site alone in water, at the reference barrier of 7.5 kJ/mol, whose
λ coordinates feel only the GROMACS double well, the pH term and a
straight-line tilt fitted so that its clean-state populations equal given
ones. `ReferenceSite(reference_pka, ph, temperature).unassigned_share(populations)`
gives the share of frames such a site spends with no clean state, computed by
integrating over λ (over the plane where the three λ of a
histidine add up to 1). For a Glu at 50 % it is 13.8 % at pH 4.5 but 3.9 %
at pH 6: how much time at fractional charge is normal depends on how far the
pKa is from the pH. The barrier estimate of 0.5 judges each site against its
reference site.

## Reweighting a replica to other barriers

`constant_ph_utils.barrier.reweight_site(site, xvg_data, barrier, barriers,
reference_pka, ph, temperature)` tells what one replica of a site would show at
other barriers, without new simulations. It reweights each frame by the change
of the site's double wells and pH terms (Zwanzig 1954) and returns a
`ReweightedCurve`: at each barrier, the unassigned share, the populations of
the clean states and `kish_neff`, Kish's effective sample size as a fraction
of the frames: the fraction of frames that effectively remain. `site_clean_states(site, xvg_data)` gives the clean state of each
frame: for a histidine it keeps the two neutral tautomers apart, which the
reference site needs. The tests reweight frames drawn from the reference site
at 7.5 kJ/mol to 10, 15 and 20 kJ/mol and recover its exact shares there.

## The verdict and the predicted barrier of a site

`constant_ph_utils.barrier` now judges a site and predicts its barrier.
`check_site` gives PASS or FAIL, clear or borderline: each replica may show
an unassigned share of max(0.05, K × its reference site's share), the
replicas count equally, and a verdict is clear when the excess is beyond
t × its standard error at one-sided 95 % (2.92 for three replicas; 90 % as
in constantph-barrier-setup is an option). The standard error is the
replicas' spread, s/√n: an error from the autocorrelation time of each
replica's frames would be too small, so unlike constantph-barrier-setup it is
not used.
`calibrate_k` measures K on the run's ordinary sites, robustly (median and
median absolute deviation of the log ratios), with a bootstrap range; it
stops with `KCalibrationError` with fewer than 10 such sites or when they do
not look like their reference sites. `predict_barrier` reads the reweighted
curves of the replicas: the predicted barrier, its interval, each replica's
own prediction and the data reach (the highest barrier every replica's frames
still cover). On the bundled run at K = 1.5 the seven failing sites get
predictions of 9 to 12.5 kJ/mol.
`allowance_curves` skips the fits of a site whose allowance is the floor
whatever its populations: `ReferenceSite.max_unassigned_share()` gives the
largest share the reference site can reach, and when K × that share × 1.1
(`MAX_SHARE_MARGIN`) is below the floor, no fit is run. The allowances are
the same. `constant_ph_utils.plotting.plot_barrier_curves` draws a site's
curves, as `cph-barrier check` does for every failing site.

## The record of a barrier search, and the neighbours of every site

The new module `constant_ph_utils.barrier_record` holds the rules of a
barrier search across rounds, as pure functions adapted from
constantph-barrier-setup (`cph_barrier/rules.py`): `replay` decides which
results of a site are in use, `state_of` gives B_fail (the highest barrier
that failed), B_pass (the lowest that passed) and whether the site has
settled, `next_barrier` gives its next barrier with the rule in words, and
`next_kind`, `confirmation_barrier` and `confirmation_verdict` handle the
confirmation round. `build_record` and `next_barriers` apply them to the rows
of `barrier_check.csv` of every round. It is used as a module:
`from constant_ph_utils import barrier_record`.

The new module `constant_ph_utils.neighbours` reads a `.gro` structure
(`read_gro`) and an index file (`read_index`, `index_group`) as GROMACS reads
them, finds the Cβ atom of every site through the index group its atom set
names (`beta_carbons`), and gives the pairs within a cutoff under the
minimum-image convention of the periodic box (`neighbour_pairs`,
`minimum_image_distance`). `AtomSet` gains `index_group`, the
`lambda-dynamics-atom-set<n>-index-group-name` of the mdp file.

## Writing the mdp file of the next round

`constant_ph_utils.mdp.replace_barriers(text, barriers, header=None)` returns
an mdp file with new barriers for the atom sets given by number. Only the
values of their `lambda-dynamics-atom-set<n>-barrier` lines change: the key
as written, the spacing, comments and every other line stay. An atom set
without a barrier line gets one. `cph-barrier check` uses it to write
`next_round.mdp`.

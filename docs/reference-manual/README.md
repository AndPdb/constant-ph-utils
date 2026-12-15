# Reference manual

How constant-ph-utils turns λ trajectories into protonated fractions and their
uncertainties. λ is the coordinate of λ-dynamics, which moves between 0 (the protonated
state) and 1 (the deprotonated state) for a single-site residue; a histidine
has one λ per state. The pKa of a site is the pH at which it is half
protonated.

| Page | Contents |
|---|---|
| [Protonation states](protonation-states.md) | How each frame is classified, for single-site residues and histidines; which histidine tautomer is which; what the cutoffs count and how sensitive the fractions are to them; the protonated fraction of a replica and its running fraction; how a site is sampled inside one replica. |
| [Barrier estimation](barrier-estimation.md) | How much time at fractional charge is normal for a site: the λ potentials that depend on the barrier; the reference site, the same residue alone in water; why its share depends on how far the pKa is from the pH; histidines; how the shares are computed; what the reference site assumes; reweighting to other barriers and its limits; the allowance, the verdict, K and the predicted barrier; sites trapped in one stretch; the search across rounds and its record; the limits. |
| [Barrier estimation: the reference histidine, line by line](barrier-estimation-histidines.md) | One histidine of the bundled run, His559, followed through the code that computes its reference share: the grid, the weights, the sum over the triangle where the three λ add up to 1, the fit of the tilts; where the time goes, and a faster way to do the same sum. |
| [Statistics over replicas](statistics.md) | How to compute the uncertainty of a constant-pH run, in short; mean, standard error, degrees of freedom and 95 % confidence interval over replicas; why replicas and not frames; how many replicas; chains of a homomer; the chain-difference test; the sampling checks; the convergence curves; discarding the start of each replica; the errors that replicas cannot show; from a fraction to a pKa; what the tool does not offer. |

## References

The analysis follows the constant-pH implementation papers of the
molecular-dynamics program GROMACS:

1. N. Aho, P. Buslaev, A. Jansen, P. Bauer, G. Groenhof and B. Hess,
   "Scalable Constant pH Molecular Dynamics in GROMACS",
   *J. Chem. Theory Comput.* **18**, 6148–6160 (2022),
   [doi:10.1021/acs.jctc.2c00516](https://doi.org/10.1021/acs.jctc.2c00516).
2. P. Buslaev, N. Aho, A. Jansen, P. Bauer, B. Hess and G. Groenhof,
   "Best Practices in Constant pH MD Simulations: Accuracy and Sampling",
   *J. Chem. Theory Comput.* **18**, 6134–6147 (2022),
   [doi:10.1021/acs.jctc.2c00517](https://doi.org/10.1021/acs.jctc.2c00517).

Student's t distribution, for the 95 % confidence intervals and the
chain-difference test, and the quantile of the chi-squared (χ²) distribution
for the `slow_modes` check are computed by the SciPy library:

3. P. Virtanen, R. Gommers, T. E. Oliphant et al.,
   "SciPy 1.0: fundamental algorithms for scientific computing in Python",
   *Nat. Methods* **17**, 261–272 (2020),
   [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2).

Discarding the start of each replica (`--begin`) follows the practice
reviewed in:

4. J. D. Chodera,
   "A Simple Method for Automated Equilibration Detection in Molecular
   Simulations",
   *J. Chem. Theory Comput.* **12**, 1799–1805 (2016),
   [doi:10.1021/acs.jctc.5b00784](https://doi.org/10.1021/acs.jctc.5b00784).
5. D. M. Zuckerman,
   "Equilibrium Sampling in Biomolecular Simulations",
   *Annu. Rev. Biophys.* **40**, 41–62 (2011),
   [doi:10.1146/annurev-biophys-042910-155255](https://doi.org/10.1146/annurev-biophys-042910-155255).
6. W. Yang, R. Bitetti-Putzer and M. Karplus,
   "Free energy simulations: Use of reverse cumulative averaging to determine
   the equilibrated region and the time required for convergence",
   *J. Chem. Phys.* **120**, 2618–2628 (2004),
   [doi:10.1063/1.1638996](https://doi.org/10.1063/1.1638996).

The sampling of a site inside one replica (`constant_ph_utils.sampling`) uses
the autocorrelation-time estimators of:

7. C. J. Geyer,
   "Practical Markov Chain Monte Carlo",
   *Stat. Sci.* **7**, 473–483 (1992),
   [doi:10.1214/ss/1177011137](https://doi.org/10.1214/ss/1177011137).
8. A. D. Sokal,
   "Monte Carlo Methods in Statistical Mechanics: Foundations and New
   Algorithms", in *Functional Integration*, NATO ASI Series B **361**,
   131–192 (Springer, 1997),
   [doi:10.1007/978-1-4899-0319-8_6](https://doi.org/10.1007/978-1-4899-0319-8_6).
9. N. Madras and A. D. Sokal,
   "The pivot algorithm: A highly efficient Monte Carlo method for the
   self-avoiding walk",
   *J. Stat. Phys.* **50**, 109–186 (1988),
   [doi:10.1007/BF01022990](https://doi.org/10.1007/BF01022990).

and draws on the λ-dynamics literature for what it can and cannot show:

10. R. L. Hayes, K. A. Armacost, J. Z. Vilseck and C. L. Brooks III,
    "Adaptive Landscape Flattening Accelerates Sampling of Alchemical Space
    in Multisite λ Dynamics",
    *J. Phys. Chem. B* **121**, 3626–3635 (2017),
    [doi:10.1021/acs.jpcb.6b09656](https://doi.org/10.1021/acs.jpcb.6b09656).
11. Y. Huang, R. C. Harris and J. Shen,
    "Generalized Born Based Continuous Constant pH Molecular Dynamics in
    Amber: Implementation, Benchmarking and Analysis",
    *J. Chem. Inf. Model.* **58**, 1372–1383 (2018),
    [doi:10.1021/acs.jcim.8b00227](https://doi.org/10.1021/acs.jcim.8b00227).

The statistical inefficiency 2τ, with τ the integrated autocorrelation time of
a site's protonation state, is that of Chodera (2016), reference 4.

The sampling checks of each residue over replicas follow:

12. X. Zhang, D. Bhatt and D. M. Zuckerman,
    "Automated Sampling Assessment for Molecular Simulations Using the
    Effective Sample Size",
    *J. Chem. Theory Comput.* **6**, 3048–3057 (2010),
    [doi:10.1021/ct1002384](https://doi.org/10.1021/ct1002384).
13. A. Grossfield and D. M. Zuckerman,
    "Quantifying Uncertainty and Sampling Quality in Biomolecular
    Simulations",
    *Annu. Rep. Comput. Chem.* **5**, 23–48 (2009),
    [doi:10.1016/S1574-1400(09)00502-7](https://doi.org/10.1016/S1574-1400(09)00502-7).
14. J. A. Hanley and A. Lippman-Hand,
    "If Nothing Goes Wrong, Is Everything All Right? Interpreting Zero
    Numerators",
    *JAMA* **249**, 1743–1745 (1983),
    [doi:10.1001/jama.1983.03330370053031](https://doi.org/10.1001/jama.1983.03330370053031).
15. R. C. Harris and J. Shen,
    "GPU-Accelerated Implementation of Continuous Constant pH Molecular
    Dynamics in Amber: pKa Predictions with Single-pH Simulations",
    *J. Chem. Inf. Model.* **59**, 4821–4832 (2019),
    [doi:10.1021/acs.jcim.9b00754](https://doi.org/10.1021/acs.jcim.9b00754).
16. NIST/SEMATECH e-Handbook of Statistical Methods, §1.3.5.8, "Chi-Square
    Test for the Variance",
    <https://www.itl.nist.gov/div898/handbook/eda/section3/eda358.htm>.

and Zuckerman (2011), reference 5.

The sensitivity of the fractions to the cutoffs is discussed in:

17. M. Speranza, O. Dooley, A. Luong and R. L. Hayes,
    "Piecewise Constraints for Exact End Point Sampling with λ-Dynamics",
    *J. Chem. Theory Comput.* **22**, 8966–8975 (2026),
    [doi:10.1021/acs.jctc.6c00953](https://doi.org/10.1021/acs.jctc.6c00953).

The coverage factor of the 95 % confidence intervals, and the convergence
plots that show each replica, follow:

18. A. Grossfield, P. N. Patrone, D. R. Roe, A. J. Schultz, D. W. Siderius and
    D. M. Zuckerman,
    "Best Practices for Quantification of Uncertainty and Sampling Quality in
    Molecular Simulations",
    *Living J. Comput. Mol. Sci.* **1**, 5067 (2019),
    [doi:10.33011/livecoms.1.1.5067](https://doi.org/10.33011/livecoms.1.1.5067).

The uncertainty recipe of [Statistics over replicas](statistics.md) also
draws on:

19. N. Aho,
    "Protein Titration Benchmark of CHARMM36, Amber99sb-ildn, Amber14sb,
    OPLS-AA/M, and Martini 2 Force Fields for Constant pH Molecular Dynamics
    in GROMACS",
    *J. Chem. Theory Comput.* **22**, 9548–9556 (2026),
    [doi:10.1021/acs.jctc.6c00678](https://doi.org/10.1021/acs.jctc.6c00678).
20. B. Knapp, L. Ospina and C. M. Deane,
    "Avoiding False Positive Conclusions in Molecular Simulation: The
    Importance of Replicas",
    *J. Chem. Theory Comput.* **14**, 6127–6138 (2018),
    [doi:10.1021/acs.jctc.8b00391](https://doi.org/10.1021/acs.jctc.8b00391).
21. S. Donnini, F. Tegeler, G. Groenhof and H. Grubmüller,
    "Constant pH Molecular Dynamics in Explicit Solvent with λ-Dynamics",
    *J. Chem. Theory Comput.* **7**, 1962–1978 (2011),
    [doi:10.1021/ct200061r](https://doi.org/10.1021/ct200061r).
22. C. Shi, J. A. Wallace and J. K. Shen,
    "Thermodynamic Coupling of Protonation and Conformational Equilibria in
    Proteins: Theory and Simulation",
    *Biophys. J.* **102**, 1590–1597 (2012),
    [doi:10.1016/j.bpj.2012.02.021](https://doi.org/10.1016/j.bpj.2012.02.021).
23. The GROMACS constant-pH tutorials, `analyze_titration.py`,
    <https://gitlab.com/gromacs-constantph/tutorials>.

The equal weights of the replicas follow reference 23 and the `get_s.py`
script in the Supporting Information of Buslaev et al. (2022), reference 2.
The double-well and pH potentials of λ-dynamics (Supporting Information of
Aho et al., 2022, equations S1 and S7, Table S1) set what the cutoffs count.

The histidine tautomers are paired with their reference pKa values after:

24. M. Tanokura,
    "<sup>1</sup>H-NMR study on the tautomerism of the imidazole ring of
    histidine residues. I. Microscopic pK values and molar ratios of
    tautomers in histidine-containing peptides",
    *Biochim. Biophys. Acta* **742**, 576–585 (1983),
    [doi:10.1016/0167-4838(83)90276-5](https://doi.org/10.1016/0167-4838(83)90276-5).

and the inverted pairing in the Amber force-field parameters of phbuilder 1.5,
the program that prepares constant-pH simulations for GROMACS, is reported as
[phbuilder issue #51](https://gitlab.com/gromacs-constantph/phbuilder/-/work_items/51).

The module `constant_ph_utils.potentials` computes the double well and the pH
term as GROMACS computes them: it translates, in single precision, the
functions `dwpPotential`, `pHPotential` and `init_lambda_dwp` (lines 85-365 of
`src/gromacs/applied_forces/constant_ph/constant_ph.cpp`), and the module
`constant_ph_utils.mdp` reads the mdp file as `constant_ph.cpp` and
`read_params.cpp` read it. Every equation, potential form and translated
function is taken from this one version of GROMACS (licensed under the GNU
Lesser General Public License, LGPL, version 2.1 or later), the code that
reference 1 describes:

25. GROMACS 2021-beta1 with the constant-pH code (2021-beta1 is the version
    string of its `cmake/gmxVersionInfo.cmake`),
    <https://gitlab.com/gromacs-constantph/constantph>, commit `28807b1`
    (`28807b1162cacd9dc797520bc509d12edca13d1a`).

The reference site of the barrier estimate (`constant_ph_utils.barrier`), the
same residue alone in water at the reference barrier of 7.5 kJ/mol (kilojoules
per mole; reference 2), integrates over λ with the composite trapezoidal rule,
and finds the tilt that sets its populations with Brent's method (computed by
SciPy, reference 3):

26. NIST Digital Library of Mathematical Functions, §3.5(i), eqs 3.5.2-3.5.3,
    <https://dlmf.nist.gov/3.5>, release 1.2.8 of 2026-09-15;
    F. W. J. Olver, A. B. Olde Daalhuis, D. W. Lozier, B. I. Schneider,
    R. F. Boisvert, C. W. Clark, B. R. Miller, B. V. Saunders, H. S. Cohl and
    M. A. McClain, eds.
27. R. P. Brent,
    *Algorithms for Minimization without Derivatives*, chapter 4
    (Prentice-Hall, Englewood Cliffs, NJ, 1973).

The frames of a replica are reweighted from the barrier they were simulated
with to other barriers by free-energy perturbation (`barrier.reweight`), and
the fraction of frames that effectively remain, kish_neff, is Kish's
effective sample size over the number of frames, (Σw)² / (N Σw²) for weights
w of N frames, the inverse of his design effect of unequal weights. The same
formula is the usual effective sample size of importance sampling (Kong, Liu
and Wong); Elvira, Martino and Robert explain it and its limits:

28. R. W. Zwanzig,
    "High-temperature equation of state by a perturbation method. I.
    Nonpolar gases",
    *J. Chem. Phys.* **22**, 1420–1426 (1954),
    [doi:10.1063/1.1740409](https://doi.org/10.1063/1.1740409).
29. L. Kish,
    *Survey Sampling* (Wiley, New York, 1965).
30. L. Kish,
    "Weighting for unequal P<sub>i</sub>",
    *J. Off. Stat.* **8**, 183–200 (1992).
31. A. Kong, J. S. Liu and W. H. Wong,
    "Sequential imputations and Bayesian missing data problems",
    *J. Am. Stat. Assoc.* **89**, 278–288 (1994),
    [doi:10.1080/01621459.1994.10476469](https://doi.org/10.1080/01621459.1994.10476469).
32. V. Elvira, L. Martino and C. P. Robert,
    "Rethinking the effective sample size",
    *Int. Stat. Rev.* **90**, 525–550 (2022),
    [doi:10.1111/insr.12500](https://doi.org/10.1111/insr.12500).

The barrier estimate calibrates K, how much more time at fractional charge
than its reference site an ordinary site of the run may show, as a robust
95 % point of the sites' ratios: the median and the median absolute
deviation (MAD) of their logarithms, the MAD scaled by 1.4826 to estimate a
standard deviation. Its 5-95 % range comes from bootstrap resamples of the
sites:

33. P. J. Rousseeuw and C. Croux,
    "Alternatives to the median absolute deviation",
    *J. Am. Stat. Assoc.* **88**, 1273–1283 (1993),
    [doi:10.1080/01621459.1993.10476408](https://doi.org/10.1080/01621459.1993.10476408).
34. B. Efron,
    "Bootstrap methods: another look at the jackknife",
    *Ann. Stat.* **7**, 1–26 (1979),
    [doi:10.1214/aos/1176344552](https://doi.org/10.1214/aos/1176344552).

The weight of a histidine over the plane where its three λ add up to 1 is
summed with NumPy's convolution:

35. C. R. Harris, K. J. Millman, S. J. van der Walt, R. Gommers et al.,
    "Array programming with NumPy",
    *Nature* **585**, 357–362 (2020),
    [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2).

The largest share a reference site can reach, which lets the barrier estimate
skip fits that cannot change an allowance, is found by the simplex method of
Nelder and Mead (computed by SciPy, reference 3):

36. J. A. Nelder and R. Mead,
    "A simplex method for function minimization",
    *Comput. J.* **7**, 308–313 (1965),
    [doi:10.1093/comjnl/7.4.308](https://doi.org/10.1093/comjnl/7.4.308).

The record of a barrier search across rounds (`constant_ph_utils.barrier_record`:
which results are in use, when a site has settled, its next barrier, and the
confirmation round) follows the rules of constantph-barrier-setup, from which
its code and tests are adapted:

37. A. Pasquadibisceglie, constantph-barrier-setup, METHOD.md §6 and
    `cph_barrier/rules.py`,
    <https://github.com/AndPdb/constantph-barrier-setup>, commit `72f895c`.

A site whose environment responds to its charge sees a lower effective
barrier: the free energy of charging bends down in λ, in the linear-response
picture of:

38. R. M. Levy, M. Belhadj and D. B. Kitchen,
    "Gaussian fluctuation formula for electrostatic free-energy changes in
    solution",
    *J. Chem. Phys.* **95**, 3627–3633 (1991),
    [doi:10.1063/1.460813](https://doi.org/10.1063/1.460813).

The neighbours of every site (`constant_ph_utils.neighbours`) are found by
reading the `.gro` structure (`get_w_conf` in `src/gromacs/fileio/groio.cpp`)
and the index file (`init_index` in `src/gromacs/topology/index.cpp`) as
GROMACS does, finding an atom set's index group as grompp does
(`search_string` in `src/gromacs/gmxpreprocess/readir.cpp`), and reducing
distances to the nearest periodic image as `pbc_dx_aiuc` does
(`src/gromacs/pbcutil/pbc.cpp`), all of reference 25.

The [test suite](../../tests/README.md) checks every number the tool writes
against a separate implementation of these rules.

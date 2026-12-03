# Reference manual

How constant-ph-utils turns λ trajectories into protonated fractions and their
uncertainties.

| Page | Contents |
|---|---|
| [Protonation states](protonation-states.md) | How each frame is classified, for single-site residues and histidines; the protonated fraction of a replica and its running fraction. |
| [Statistics over replicas](statistics.md) | Mean, standard error, degrees of freedom and 95 % interval over replicas; chains of a homomer; the chain-difference test; the convergence curves; discarding the start of each replica. |

## References

The analysis follows the constant-pH implementation papers of GROMACS:

1. N. Aho, P. Buslaev, A. Jansen, P. Bauer, G. Groenhof and B. Hess,
   "Scalable Constant pH Molecular Dynamics in GROMACS",
   *J. Chem. Theory Comput.* **18**, 6148–6160 (2022),
   [doi:10.1021/acs.jctc.2c00516](https://doi.org/10.1021/acs.jctc.2c00516).
2. P. Buslaev, N. Aho, A. Jansen, P. Bauer, B. Hess and G. Groenhof,
   "Best Practices in Constant pH MD Simulations: Accuracy and Sampling",
   *J. Chem. Theory Comput.* **18**, 6134–6147 (2022),
   [doi:10.1021/acs.jctc.2c00517](https://doi.org/10.1021/acs.jctc.2c00517).

Student's t distribution, for the 95 % intervals and the chain-difference
test, is computed by SciPy:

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

The [test suite](../../tests/README.md) checks every number the tool writes
against a separate implementation of these rules.

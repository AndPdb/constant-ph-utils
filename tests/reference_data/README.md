# Reference data

Each subfolder of `tests/reference_data/` is one self-contained reference system: a
`lambdareference.dat` and one `analysis/` folder of `cphmd-coord-N.xvg` files
per replica (an independent simulation of the same system), in the layout
written by phbuilder (the tool that sets up simulations for the
molecular-dynamics program GROMACS) and `gmx cphmd -numplot 1`.
They are the input data of the examples in the main [README](../../README.md) and the
[user guide](../../docs/user-guide/README.md), and of the golden test (the check
of the tool's results on these data) of the [test suite](../README.md).

In the table, GTR1/NPF2.10 is a plant transporter and I3M is the ligand named
I3M in the dataset. The pH is the acidity of the solution (−log10 of the proton
activity), replica lengths are in nanoseconds (ns), the sites are the
titratable sites (those that can gain or lose a proton), and the source is the
DOI (digital object identifier) of the dataset on Zenodo, an open repository
for research data.

| Folder | System | pH | Replicas | Sites | Source |
|---|---|---|---|---|---|
| [`GTR1I_IF_cph6/`](#gtr1i_if_cph6) | GTR1/NPF2.10, inward-open, I3M-bound | 6.0 | 3 (≈ 564, 404, 512 ns) | 77 | [Zenodo 10.5281/zenodo.17665569](https://doi.org/10.5281/zenodo.17665569) |

Run the analysis on a reference system from the repository root, for example:

```bash
cph-analysis \
  --lambdaref-path tests/reference_data/GTR1I_IF_cph6/ \
  --paths-md tests/reference_data/GTR1I_IF_cph6/MD1/analysis tests/reference_data/GTR1I_IF_cph6/MD2/analysis tests/reference_data/GTR1I_IF_cph6/MD3/analysis \
  --dir-plot plots/
```

To add a reference system, create a new subfolder with the same layout and give
it a section below that covers its source, citation, contents and how the files were produced.

---

## GTR1I_IF_cph6

Constant-pH molecular dynamics (constant-pH MD, or CpHMD) output of the plant
transporter **GTR1/NPF2.10**. The method is λ-dynamics: each titratable site
has a coordinate λ that moves between 0 (the protonated state) and 1 (the
deprotonated state); a histidine has one λ per state.

| | |
|---|---|
| System | GTR1/NPF2.10, inward-open, bound to I3M (folder `GTR1I_IF_cph6` of the dataset) |
| Method | λ-dynamics CpHMD in GROMACS (constant-pH fork, `gmx cphmd 2021-beta1-dev`), the CHARMM36 force field (`charmm36-mar2019-cphmd.ff`) |
| pH | 6.0 |
| Replicas | 3: `MD1` ≈ 564 ns, `MD2` ≈ 404 ns, `MD3` ≈ 512 ns |
| Titratable sites | 77 in chain A (11 Asp, 16 Glu, 4 His, 25 Lys, 21 Arg: aspartates, glutamates, histidines, lysines, arginines), plus 1 charge buffer (buffer particles that keep the system neutral) |
| λ coordinates | 85 in `lambdareference.dat` (each histidine has 3) + the buffer = 86 files per replica |

### Source and citation

The files come from the following dataset, distributed under the
[CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) (Creative Commons
Attribution 4.0) licence:

> Pasquadibisceglie, A., & Delemotte, L. (2026). *Constant-pH MD and standard
> MD simulations of the plant transporter GTR1/NPF2.10* (v1) [Data set].
> Zenodo. https://doi.org/10.5281/zenodo.17665569

- **Version DOI** (v1, version 1 of 27 May 2026): [10.5281/zenodo.17665569](https://doi.org/10.5281/zenodo.17665569)
- **All-versions DOI** (always resolves to the latest version): [10.5281/zenodo.17665568](https://doi.org/10.5281/zenodo.17665568)
- **Related publication:** Yoon, G.-Y., Kim, U., Kanstrup, C., Pasquadibisceglie, A.,
  Steffen, J. H., de Prado Parralejo, V., Crocoll, C., Mirza, O., Delemotte, L.,
  Cho, H.-S., Nour-Eldin, H. H. & Gourdon, P. *Molecular basis of glucosinolate
  binding and translocation in plant GTR1/NPF2.10*. Preprint:
  [10.21203/rs.3.rs-8174075/v1](https://doi.org/10.21203/rs.3.rs-8174075/v1).

If you use these files, please cite the dataset. The complete simulations
(trajectories, topology, force field, starting structures) are on Zenodo, in
the archive `GTR1I_IF_cph6.tar.bz2`.

### Contents

```
tests/reference_data/GTR1I_IF_cph6/
├── lambdareference.dat          # one row per λ coordinate: resname, state#, resid, chain, file
├── MD.mdp                       # production parameters, incl. the λ-dynamics settings
├── MD1/analysis/                # replica 1
│   ├── cphmd-coord-1.xvg        # λ(t) of coordinate 1
│   ├── ...
│   └── cphmd-coord-86.xvg       # charge buffer (not listed in lambdareference.dat)
├── MD2/analysis/                # replica 2
└── MD3/analysis/                # replica 3
```

### How the files were produced

1. The λ coordinates of each replica were extracted from the production energy
   file with `gmx cphmd -s ../MD.tpr -e ../MD.edr -numplot 1`, as recorded in
   the header of each XVG file (the text format of the plot files that GROMACS
   writes). That gives one file per coordinate, with λ every
   1 ps, one picosecond (`lambda-dynamics-update-nst = 500` steps of
   `dt = 0.002` ps).
2. **To keep the repository small, only every 100th frame is included here**
   (times t = 0, 100, 200, … ps). The selected lines are copied verbatim, so the
   values are unchanged. The original headers are kept, and one comment line
   at the top of each file records the subsampling. This reduces the data from
   about 2.9 GB (gigabytes) to 30 MB (megabytes). The protonated fractions from the subsampled data
   are close to those from the full files, but not identical: every kept frame
   still samples the same trajectory, and the protonation state of a site
   changes far less often than λ fluctuates inside its well, which it forgets
   within a few ps. Changes of state that start and end between two kept
   frames are missed, so the subsampled data count fewer of them.
3. `lambdareference.dat` and `MD.mdp` are copied unchanged from the dataset.

Key λ-dynamics settings in `MD.mdp`:
- `lambda-dynamics-simulation-ph = 6.0`
- `lambda-dynamics-update-nst = 500`
- `lambda-dynamics-tau = 2.0`
- charge and multistate constraints on
- 78 atom collections: 77 sites + the buffer, in the group types ASPT, GLUT, HSPT, ARGT, LYST and BUF
  (phbuilder's names for the titratable aspartate, glutamate, histidine,
  arginine and lysine, and for the buffer)

### System preparation

Notes from the dataset, describing how the system was built:

1. Extracted a frame from the last CHARMM-GUI equilibration step (CHARMM-GUI:
   a web tool that builds simulation systems).
2. Removed the ions (and updated `topol.top`).
3. Added `TER` (end-of-chain) records between protein, membrane and water.
4. Renamed the solvent atoms:
   `sed -i -E -e 's/TIP3/SOL /' -e 's/H1  /HW1 /' -e 's/H2  /HW2 /' -e 's/OH2 /OW  /' input.pdb`
5. `phbuilder gentopol -f last_equi_noions.pdb -ph 6`. The protein termini were
   neutralized with the terminus types NH2 and CT2 (terminal atom OT2 deleted,
   atom OT1 renamed to O).
6. `phbuilder neutralize -f phprocessed.pdb -conc 0.15 -solname HOH`
7. `phbuilder genparams -f phneutral.pdb -ph 6`
8. Switched pressure coupling to semi-isotropic, duplicating `ref-p` and `compressibility`.

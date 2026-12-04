# Input files

constant-ph-utils reads two kinds of files written by a constant-pH simulation
(a simulation at a constant pH, the acidity of the solution) run with GROMACS,
the molecular-dynamics program, and set up with
[phbuilder](https://gitlab.com/gromacs-constantph/phbuilder). In such a
simulation each titratable residue has a λ coordinate, which moves between 0
(the protonated state) and 1 (the deprotonated state); a histidine has one λ
per state. The two kinds of files are:

- **`lambdareference.dat`**, the table of λ coordinates that phbuilder writes
  next to the topology;
- **one XVG file per λ coordinate and replica**, extracted from each replica's
  energy file with `gmx cphmd`. XVG is the text format of the plot files that
  GROMACS writes; a replica is an independent simulation of the same system.

## Folder layout

A system simulated in three replicas is usually laid out as below, as in the
bundled reference system `tests/reference_data/GTR1I_IF_cph6/`:

```
GTR1I_IF_cph6/
├── lambdareference.dat        # --lambdaref-path GTR1I_IF_cph6
├── MD1/
│   └── analysis/              # --paths-md GTR1I_IF_cph6/MD1/analysis ...
│       ├── cphmd-coord-1.xvg
│       ├── cphmd-coord-2.xvg
│       └── ...
├── MD2/
│   └── analysis/
└── MD3/
    └── analysis/
```

`--lambdaref-path` is the folder that holds `lambdareference.dat`, and
`--paths-md` lists one folder per replica, each holding the XVG files of every
coordinate. The `analysis/` sub-folders are a convention, not a requirement:
any folders work, and the outputs are named after them (see
[Output files](output-files.md#replica-names)).

## Writing the XVG files

`gmx cphmd` writes one file per λ coordinate only with `-numplot 1`. In each
replica's folder, for example:

```bash
cd MD1/analysis
gmx cphmd -s ../MD.tpr -e ../MD.edr -numplot 1                 # cphmd-coord-N.xvg
# or, as in phbuilder 1.5's instructions:
gmx cphmd -s ../MD.tpr -e ../MD.edr -o lambda.xvg -numplot 1   # lambda-coord-N.xvg
```

Each file has two columns, time in picoseconds (ps) and λ. Lines starting with
`#` or `@`, and blank lines, are skipped. The file of coordinate number *N* is
the one named in the `coordinateFile` column of `lambdareference.dat`; if it
does not exist,
`cphmd-coord-N.xvg` and then `lambda-coord-N.xvg` are used. Only the file name
is used, not any folder in `coordinateFile`.

- **Every coordinate of a replica must have the same frames** (the same time
  column), as `gmx cphmd` writes them; the run stops otherwise, naming both
  files.
- **Replicas may differ** in length, in output spacing and in their first
  time: fractions use every frame of each replica (after `--begin`), and the
  convergence plots align the replicas on the time elapsed since their start
  (see [Statistics](../reference-manual/statistics.md#convergence)).
- **The start of a replica** is the time of its first row. `--begin T` counts
  T, a time in nanoseconds (ns), from there, whatever that time is (0, or the
  end time of a previous run that was continued).
- **Missing files** stop the run before anything is analysed; the error lists
  those of the replica being loaded (the first ten, and how many more).

## `lambdareference.dat`

A whitespace-separated table with a header line and one row per λ coordinate:
row *i* is coordinate *i*.

| Column | Contents |
|---|---|
| `resname` | Name of the titratable group, for example `ASPT`, `GLUT`, `LYST`, `ARGT`, `HSPT` (phbuilder's aspartate, glutamate, lysine, arginine and histidine; see [Titratable groups](#titratable-groups)) |
| `coord#` or `state#` (2nd column) | State number: 1, 2, 3 for the three coordinates of a histidine, 1 for any other residue |
| `resid` | Residue number (an integer) |
| `chain` | Chain identifier |
| `coordinateFile` | The XVG file of the coordinate, ending in `-i.xvg` on row *i* |

Other columns are ignored. The table is checked before any XVG file is read;
the run stops with a message naming the row or the residue when:

- the `coordinateFile` of row *i* does not end in `-i.xvg`;
- the states of a histidine are not on consecutive rows numbered 1, 2, 3;
- a residue other than a histidine (`HSPT`, `HIPT`) has several states;
- the same residue (chain, number and name) appears twice, which happens when
  several chains were written without chain identifiers;
- a residue number is not an integer (see below);
- a residue name or chain identifier contains `/`, `\` or `..`: they become
  part of the [NPZ file](output-files.md#npz-files) names, which must stay in
  their folder (an NPZ file is NumPy's archive of arrays, `.npz`).
  phbuilder never writes such names.

### Titratable groups

Every single-site group is analysed with λ = 0 the protonated and λ = 1 the
deprotonated state, as in phbuilder's groups: `ASPT`, `GLUT`, `ARGT`, `LYST`,
`CYST` (aspartate, glutamate, arginine, lysine, cysteine) with the CHARMM force
field; `ASHT`, `GLHT`, `LYST`, `CYST`, `TYRT` (aspartate, glutamate, lysine,
cysteine, tyrosine) with the Amber force field. A histidine is one residue with
three coordinates, one per state, for both CHARMM (`HSPT`) and Amber (`HIPT`).
How each frame is classified is described in
[Protonation states](../reference-manual/protonation-states.md).

### phbuilder versions

Tables written by every phbuilder version are read:

- the second column is headed `coord#` or `state#`, depending on the version;
- older versions write nothing for an empty chain identifier, and phbuilder
  1.5 writes `_`: both are read as an empty chain;
- when the total charge is kept constant with buffers, phbuilder 1.5 and later
  list the charge-buffer coordinate (`BUF`) as the last row. It is not a
  titratable site and is skipped, with a note.

Residue numbers with insertion codes (for example `100A`), which phbuilder 1.5
keeps, are not supported: the run stops with an error naming the row.

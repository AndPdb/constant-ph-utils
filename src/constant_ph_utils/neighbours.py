"""
The neighbours of every site: the sites whose Cβ atom lies within a cutoff
(7 Å by default) of its own Cβ, in one structure of the system.

Three files give the Cβ of a site, with no guessing:

1. the mdp file names the index group of every atom set
   (``lambda-dynamics-atom-set<n>-index-group-name``);
2. the index file (``index.ndx``) lists the atom numbers of that group;
3. the structure file (``.gro``) gives, for each of those atoms, its residue,
   and that residue's ``CB`` atom gives the position.

Atom numbers are unique in the whole system, so two consecutive residues, or
two chains with the same residue numbers, are never confused. The files are
read as GROMACS reads them; every rule is taken from GROMACS 2021-beta1
constant-pH, commit 28807b1 (https://gitlab.com/gromacs-constantph/constantph),
and file names and line numbers are of that version:

- ``.gro`` (``get_w_conf`` in ``src/gromacs/fileio/groio.cpp``, lines 87-318):
  atom *n* is the *n*-th atom line, whatever number it prints (the printed
  numbers wrap after 99 999); a new residue starts wherever the residue
  number (columns 1-5) or the residue name (columns 6-10) changes from the
  line before; the atom name is columns 11-15; the coordinates (nm) start at
  column 21, each as wide as the distance between the first two decimal
  points; the last line is the box: its three diagonal elements, then
  optionally v1(y) v1(z) v2(x) v2(z) v3(x) v3(y).
- ``.ndx`` (``init_index`` in ``src/gromacs/topology/index.cpp``, lines
  737-805): a group starts at a line ``[ name ]``; the numbers below it are
  its atoms, counted from 1. An atom set's group is the first whose name
  matches, ignoring case (``search_string`` in
  ``src/gromacs/gmxpreprocess/readir.cpp``, lines 2796-2814, as used by
  ``setAtomIndices`` in ``applied_forces/constant_ph/read_params.cpp``, line
  322).
- Distances follow the minimum-image convention of the periodic box: the
  difference vector is reduced along the box vectors c, b, a in turn, as
  ``pbc_dx_aiuc`` (``src/gromacs/pbcutil/pbc.cpp``, line 794 on) does for a
  triclinic box, and the shortest of the 27 neighbouring images is kept, so
  that the result holds for any box shape.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

import numpy as np

from .mdp import AtomSet
from .residues import Site

__all__ = ["NEIGHBOUR_CUTOFF", "GroStructure", "read_gro", "read_index", "index_group",
           "beta_carbons", "minimum_image_distance", "neighbour_pairs", "neighbour_map"]

#: The default cutoff between two Cβ atoms (Å).
NEIGHBOUR_CUTOFF = 7.0

#: The .gro format prints residue and atom numbers in 5 columns: they wrap after this.
_GRO_WRAP = 100000


@dataclass(frozen=True)
class GroStructure:
    """
    The first frame of a ``.gro`` file.

    Attributes:
        path: the file read.
        atom_names: the name of every atom, in file order (atom n is entry n − 1).
        residue_of_atom: for every atom, the index of its residue in ``residues``.
        residues: (number, name) of every residue, in file order; the number as
            printed (it wraps after 99 999).
        positions: (atoms, 3) coordinates (nm).
        box: (3, 3) box vectors as rows (nm); zero if the file has none.
    """
    path: str
    atom_names: Tuple[str, ...]
    residue_of_atom: np.ndarray
    residues: Tuple[Tuple[int, str], ...]
    positions: np.ndarray
    box: np.ndarray


def read_gro(path: str) -> GroStructure:
    """
    The atoms, residues, coordinates and box of the first frame of a ``.gro`` file.

    Raises:
        ValueError: if the file is shorter than its atom count says, a line is
            too short, or the coordinates or box cannot be read.
    """
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    try:
        n_atoms = int(lines[1].strip())
    except (IndexError, ValueError):
        raise ValueError(f"{path}: the second line must be the number of atoms.") from None
    if len(lines) < n_atoms + 3:
        raise ValueError(f"{path}: {n_atoms} atoms announced, but the file ends before the box line.")
    atom_lines = lines[2:2 + n_atoms]
    first = atom_lines[0] if atom_lines else ""
    p1 = first.find(".", 20)
    p2 = first.find(".", p1 + 1) if p1 >= 0 else -1
    if p1 < 0 or p2 < 0:
        raise ValueError(f"{path}: the coordinates of the first atom have no decimal points.")
    width = p2 - p1
    names, residue_of_atom, residues, positions = [], [], [], []
    previous = None
    for i, line in enumerate(atom_lines):
        if len(line) < 20 + 3 * width - 1:
            raise ValueError(f"{path}, line {i + 3}: too short for an atom line.")
        try:
            number = int(line[0:5])
            xyz = [float(line[20 + k * width:20 + (k + 1) * width]) for k in range(3)]
        except ValueError:
            raise ValueError(f"{path}, line {i + 3}: cannot read the residue number or "
                             f"the coordinates.") from None
        resname = line[5:10].strip()
        if (number, resname) != previous:
            residues.append((number, resname))
            previous = (number, resname)
        residue_of_atom.append(len(residues) - 1)
        names.append(line[10:15].strip())
        positions.append(xyz)
    try:
        values = [float(x) for x in lines[2 + n_atoms].split()]
    except ValueError:
        raise ValueError(f"{path}: cannot read the box line.") from None
    if len(values) not in (3, 9):
        raise ValueError(f"{path}: the box line must have 3 or 9 numbers; it has {len(values)}.")
    box = np.diag(values[:3])
    if len(values) == 9:
        box[0, 1], box[0, 2], box[1, 0], box[1, 2], box[2, 0], box[2, 1] = values[3:]
    return GroStructure(path, tuple(names), np.array(residue_of_atom, dtype=int), tuple(residues),
                        np.array(positions, dtype=float).reshape(-1, 3), box)


def read_index(path: str) -> List[Tuple[str, List[int]]]:
    """
    The groups of a GROMACS index file, in file order: (name, atom numbers
    counted from 1). A name may appear twice; ``index_group`` takes the first.

    Raises:
        ValueError: if numbers come before the first group, or are not integers.
    """
    groups: List[Tuple[str, List[int]]] = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line_no, line in enumerate(fh, 1):
            text = line.strip()
            if not text:
                continue
            if text.startswith("["):
                name = text.strip("[]").split()
                groups.append((name[0] if name else "", []))
                continue
            if not groups:
                raise ValueError(f"{path}, line {line_no}: atom numbers before the first [ group ].")
            try:
                groups[-1][1].extend(int(x) for x in text.split())
            except ValueError:
                raise ValueError(f"{path}, line {line_no}: atom numbers must be integers.") from None
    return groups


def index_group(groups: Sequence[Tuple[str, List[int]]], name: str, path: str = "the index file") -> List[int]:
    """The atoms of the first group called ``name``, ignoring case, as grompp finds it."""
    for group_name, atoms in groups:
        if group_name.lower() == name.lower():
            return atoms
    raise ValueError(f"{path}: no index group '{name}'.")


def beta_carbons(sites: Sequence[Site], atom_sets: Sequence[AtomSet], structure: GroStructure,
                 groups: Sequence[Tuple[str, List[int]]], index_path: str = "the index file") -> np.ndarray:
    """
    The Cβ position (nm) of every site, in the order of ``sites``.

    The atoms of a site's index group must all belong to one residue of the
    structure, with the site's residue name and number (the number as the
    ``.gro`` prints it, which wraps after 99 999), and that residue must have
    exactly one atom named ``CB``.

    Raises:
        ValueError: naming the site and its atom set, if any of this fails.
    """
    out = []
    n_atoms = len(structure.atom_names)
    for site, atom_set in zip(sites, atom_sets):
        what = (f"atom set {atom_set.number} ({site.resname} {site.resid}, chain '{site.chain}', "
                f"index group {atom_set.index_group})")
        atoms = index_group(groups, atom_set.index_group, index_path)
        if not atoms:
            raise ValueError(f"{what}: the index group is empty.")
        outside = [a for a in atoms if not 1 <= a <= n_atoms]
        if outside:
            raise ValueError(f"{what}: atom {outside[0]} is not in {structure.path} "
                             f"({n_atoms} atoms): is the index file of this structure?")
        blocks = sorted({int(structure.residue_of_atom[a - 1]) for a in atoms})
        if len(blocks) != 1:
            found = ", ".join(f"{structure.residues[b][1]} {structure.residues[b][0]}" for b in blocks)
            raise ValueError(f"{what}: its atoms belong to {len(blocks)} residues of "
                             f"{structure.path} ({found}); they must belong to one.")
        number, name = structure.residues[blocks[0]]
        if name != site.resname[:5] or number != site.resid % _GRO_WRAP:
            raise ValueError(f"{what}: its atoms belong to {name} {number} in {structure.path}: "
                             f"is the index file of this structure, and of the system of "
                             f"lambdareference.dat?")
        cb = [i for i in np.flatnonzero(structure.residue_of_atom == blocks[0])
              if structure.atom_names[i] == "CB"]
        if len(cb) != 1:
            raise ValueError(f"{what}: its residue has {len(cb)} CB atoms in {structure.path}; "
                             f"it needs exactly one.")
        out.append(structure.positions[cb[0]])
    return np.array(out, dtype=float).reshape(-1, 3)


def minimum_image_distance(a, b, box) -> np.ndarray:
    """
    The distance between positions ``a`` and ``b`` (..., 3) under the
    minimum-image convention of ``box`` (rows: box vectors; zero: no box).
    """
    box = np.asarray(box, dtype=float)
    d = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    for k in (2, 1, 0):
        if box[k, k] > 0:
            d = d - np.round(d[..., k] / box[k, k])[..., None] * box[k]
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
                      dtype=float) @ box
    return np.sqrt(((d[..., None, :] + shifts) ** 2).sum(-1)).min(-1)


def neighbour_pairs(positions, box, cutoff: float) -> List[Tuple[int, int, float]]:
    """
    Every pair (i, j, distance), i < j, of positions within ``cutoff`` of each
    other (same unit as the positions), under the minimum-image convention.
    """
    positions = np.asarray(positions, dtype=float)
    distances = minimum_image_distance(positions[:, None, :], positions[None, :, :], box)
    i, j = np.triu_indices(len(positions), k=1)
    near = distances[i, j] <= cutoff
    return [(int(a), int(b), float(d)) for a, b, d in zip(i[near], j[near], distances[i, j][near])]


def neighbour_map(pairs: Sequence[Tuple[int, int, float]]) -> Dict[int, List[int]]:
    """{site position: [positions of its neighbours]} from ``neighbour_pairs``."""
    out: Dict[int, List[int]] = {}
    for i, j, _ in pairs:
        out.setdefault(i, []).append(j)
        out.setdefault(j, []).append(i)
    return {k: sorted(v) for k, v in out.items()}

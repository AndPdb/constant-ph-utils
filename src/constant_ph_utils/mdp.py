"""
The λ-dynamics settings of a GROMACS mdp file (the run parameters), read as
the constant-pH build of GROMACS reads them.

The constant-pH build takes, from the mdp file, the simulation pH, the group
types (phbuilder's ASPT, GLUT, HSPT, ...: the reference pKa of each of their
states) and one atom set per titratable site, with its barrier and initial λ.
It numbers the λ coordinates by walking the atom sets in order: an atom set
whose group type has n > 1 states (a histidine) gets n coordinates, one per
state, and every other atom set gets one (``createCoordinates`` in
``src/gromacs/applied_forces/constant_ph/constant_ph.cpp``, lines 485-575).
Every rule here is taken from one version of GROMACS: GROMACS 2021-beta1 with
the constant-pH code (the version string of its ``cmake/gmxVersionInfo.cmake``),
commit 28807b1162cacd9dc797520bc509d12edca13d1a of
https://gitlab.com/gromacs-constantph/constantph; file names and line numbers
are of that version. ``lambdareference.dat`` (phbuilder) lists the
same coordinates, the charge buffer excluded, so every site of
``residues.build_sites`` belongs to exactly one atom set.

Defaults are those of GROMACS (``read_params.cpp`` of the same source): an atom
set without a barrier has 7.5 kJ/mol (lines 271-272), a buffer atom set has
barrier 0 whatever is written (lines 285-290), and a group type without a
number of states has 1. Keys match as GROMACS matches them, ignoring case and
treating '-' and '_' alike (``gmx_strcasecmp_min``). Unlike GROMACS, which
takes pH 0 and reference pKa 0 when they are missing, this module requires the
pH and the reference pKa of every titratable state: an mdp file without them
is not a constant-pH run. A ``mdout.mdp`` written by grompp holds every key.
"""

import re
from dataclasses import dataclass
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

from .residues import Site

__all__ = ["DEFAULT_BARRIER", "AtomSet", "LambdaDynamicsSettings", "read_mdp",
           "read_lambda_dynamics_settings", "site_atom_sets", "replace_barriers"]

#: Barrier (kJ/mol) of an atom set whose mdp entry gives none (GROMACS
#: read_params.cpp, lines 271-272).
DEFAULT_BARRIER = 7.5

_YES = ("yes", "true", "on")


@dataclass(frozen=True)
class AtomSet:
    """
    One λ-dynamics atom set: one titratable site, or the charge buffer.

    Attributes:
        number: n of the mdp keys ``lambda-dynamics-atom-set<n>-...`` (1-based).
        group_type: the name of its group type (``ASPT``, ``GLUT``, ``HSPT``, ``BUF``, ...).
        barrier: height of its double-well barrier (kJ/mol); 0 for a buffer.
        initial_lambda: initial λ of each of its states.
        is_buffer: whether it is a charge buffer (no double well, no pH term).
        lambda_coords: the coordinate ids GROMACS gives its states, 1-based,
            the numbers of the ``cphmd-coord-<id>.xvg`` files.
        reference_pka: the reference pKa of each of its states.
        index_group: the index group of its atoms
            (``lambda-dynamics-atom-set<n>-index-group-name``; GROMACS's default
            is ``index``, read_params.cpp lines 278-279).
    """
    number: int
    group_type: str
    barrier: float
    initial_lambda: Tuple[float, ...]
    is_buffer: bool
    lambda_coords: Tuple[int, ...]
    reference_pka: Tuple[float, ...]
    index_group: str = "index"


@dataclass(frozen=True)
class LambdaDynamicsSettings:
    """
    The λ-dynamics settings of one mdp file.

    Attributes:
        path: the file read.
        ph: the simulation pH (``lambda-dynamics-simulation-ph``).
        temperature: the reference temperature (K): the first value of
            ``ref-t``, which the constant-pH code uses in its pH term
            (constant_ph.cpp, line 1263).
        atom_sets: every atom set, in mdp order, the buffer included.
    """
    path: str
    ph: float
    temperature: float
    atom_sets: Tuple[AtomSet, ...]


def _key(name: str) -> str:
    """An mdp key as GROMACS compares it: case-insensitive, '-' and '_' ignored."""
    return re.sub(r"[-_]", "", name.strip().lower())


def read_mdp(path: str) -> Dict[str, str]:
    """
    Every ``key = value`` of an mdp file, keyed as GROMACS matches them
    (lower case, without '-' and '_'). Text after ';' is a comment.

    Raises:
        ValueError: if a key is given twice.
    """
    out: Dict[str, str] = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line_no, line in enumerate(fh, 1):
            line = line.split(";", 1)[0].strip()
            if "=" not in line:
                continue
            name, value = line.split("=", 1)
            key = _key(name)
            if key in out:
                raise ValueError(f"{path}, line {line_no}: '{name.strip()}' is given twice.")
            out[key] = value.strip()
    return out


def _floats(text: str, path: str, name: str) -> Tuple[float, ...]:
    try:
        return tuple(float(x) for x in text.split())
    except ValueError:
        raise ValueError(f"{path}: '{name}' must be numbers, not '{text}'.") from None


def read_lambda_dynamics_settings(path: str) -> LambdaDynamicsSettings:
    """
    The λ-dynamics settings of an mdp file (``MD.mdp`` or grompp's ``mdout.mdp``).

    Raises:
        ValueError: if λ-dynamics is off; if the pH, the reference temperature,
            a group type's name or a titratable state's reference pKa is
            missing; if an atom set names an unknown group type, or gives a
            number of initial λ different from its number of states.
    """
    mdp = read_mdp(path)

    def get(name, default=None, required=True):
        value = mdp.get(_key(name))
        if value is None or value == "":
            if required:
                raise ValueError(f"{path}: '{name}' is missing.")
            return default
        return value

    if get("lambda-dynamics", "no", required=False).lower() not in _YES:
        raise ValueError(f"{path}: 'lambda-dynamics' is not 'yes': not a constant-pH run.")
    ph = _floats(get("lambda-dynamics-simulation-ph"), path, "lambda-dynamics-simulation-ph")[0]
    temperature = _floats(get("ref-t"), path, "ref-t")[0]

    group_types = {}
    for n in range(1, int(get("lambda-dynamics-number-lambda-group-types")) + 1):
        prefix = f"lambda-dynamics-group-type{n}-"
        name = get(prefix + "name")
        n_states = int(get(prefix + "n-states", "1", required=False))
        if name in group_types:
            raise ValueError(f"{path}: group types {group_types[name]['number']} and {n} are both "
                             f"named '{name}'; GROMACS would use the first for every atom set.")
        group_types[name] = dict(n_states=n_states, prefix=prefix, number=n)

    atom_sets: List[AtomSet] = []
    coord = 0
    for n in range(1, int(get("lambda-dynamics-number-atom-collections")) + 1):
        prefix = f"lambda-dynamics-atom-set{n}-"
        name = get(prefix + "name")
        if name not in group_types:
            raise ValueError(f"{path}: atom set {n} names the group type '{name}', "
                             f"which no 'lambda-dynamics-group-type<n>-name' defines.")
        n_states = group_types[name]["n_states"]
        is_buffer = get(prefix + "buffer-residue", "no", required=False).lower() in _YES
        barrier = 0.0 if is_buffer else _floats(
            get(prefix + "barrier", str(DEFAULT_BARRIER), required=False), path, prefix + "barrier")[0]
        initial = _floats(get(prefix + "initial-lambda"), path, prefix + "initial-lambda")
        if len(initial) != n_states:
            raise ValueError(f"{path}: atom set {n} ({name}) gives {len(initial)} initial λ "
                             f"for {n_states} state(s).")
        type_prefix = group_types[name]["prefix"]
        pka = tuple(_floats(get(f"{type_prefix}state-{s}-reference-pka", "nan", required=not is_buffer),
                            path, f"{type_prefix}state-{s}-reference-pka")[0]
                    for s in range(1, n_states + 1))
        coords = tuple(range(coord + 1, coord + n_states + 1))
        coord += n_states
        atom_sets.append(AtomSet(number=n, group_type=name, barrier=barrier,
                                 initial_lambda=initial, is_buffer=is_buffer,
                                 lambda_coords=coords, reference_pka=pka,
                                 index_group=get(prefix + "index-group-name", "index", required=False)))
    return LambdaDynamicsSettings(path=path, ph=ph, temperature=temperature,
                                  atom_sets=tuple(atom_sets))


def site_atom_sets(settings: LambdaDynamicsSettings, sites: Sequence[Site]) -> List[AtomSet]:
    """
    The atom set of each site, in the order of ``sites``.

    A site belongs to the atom set whose coordinate ids are its λ coordinates
    (``Site.lambda_coords``, from ``lambdareference.dat``); the two must name
    the same group type.

    Raises:
        ValueError: if a site has no atom set, an atom set and its site name
            different group types, or the numbers of titratable atom sets and
            sites differ (the mdp file and ``lambdareference.dat`` are not of
            the same system).
    """
    by_coords = {a.lambda_coords: a for a in settings.atom_sets if not a.is_buffer}
    out = []
    for site in sites:
        atom_set = by_coords.get(tuple(site.lambda_coords))
        if atom_set is None:
            raise ValueError(
                f"{settings.path}: no atom set has the λ coordinates "
                f"{', '.join(map(str, site.lambda_coords))} of {site.resname} {site.resid} "
                f"(chain '{site.chain}'): is this the mdp file of the same system as "
                f"lambdareference.dat?")
        if atom_set.group_type != site.resname:
            raise ValueError(
                f"{settings.path}: atom set {atom_set.number} is {atom_set.group_type}, but its "
                f"λ coordinates belong to {site.resname} {site.resid} (chain '{site.chain}') in "
                f"lambdareference.dat.")
        out.append(atom_set)
    if len(by_coords) != len(sites):
        raise ValueError(
            f"{settings.path}: {len(by_coords)} titratable atom sets, but {len(sites)} sites in "
            f"lambdareference.dat.")
    return out


_ATOM_SET_KEY = re.compile(r"lambdadynamicsatomset(\d+)(.*)")


def replace_barriers(text: str, barriers: Mapping[int, float], header: Optional[str] = None) -> str:
    """
    An mdp file with new barriers, everything else kept as it was.

    For each atom set number n in ``barriers``, the value of its
    ``lambda-dynamics-atom-set<n>-barrier`` line is replaced; the key as
    written, the spaces around '=' and any comment after ';' stay. An atom
    set without a barrier line (GROMACS's 7.5) gets one, after its last line.
    Every other line, the atom sets not in ``barriers`` included, is copied
    unchanged. Keys match as GROMACS matches them (``read_mdp``).

    Args:
        text: the mdp file, as read.
        barriers: the new barrier (kJ/mol) of each atom set, by number.
        header: a comment line put first (without its ';'), or None.

    Raises:
        ValueError: if a number of ``barriers`` has no atom set in the file,
            or a barrier line is given twice or has no value.
    """
    lines = text.splitlines(keepends=True)
    newline = "\r\n" if lines and lines[0].endswith("\r\n") else "\n"
    if lines and not lines[-1].endswith(("\n", "\r")):
        lines[-1] += newline
    last_line: Dict[int, int] = {}
    replaced: Dict[int, int] = {}
    for i, line in enumerate(lines):
        body = line.split(";", 1)[0]
        if "=" not in body:
            continue
        name, value = body.split("=", 1)
        match = _ATOM_SET_KEY.fullmatch(_key(name))
        if not match:
            continue
        n = int(match.group(1))
        last_line[n] = i
        if match.group(2) != "barrier" or n not in barriers:
            continue
        if n in replaced:
            raise ValueError(f"line {i + 1}: the barrier of atom set {n} is given twice.")
        if not value.strip():
            raise ValueError(f"line {i + 1}: the barrier of atom set {n} has no value.")
        start = len(name) + 1 + (len(value) - len(value.lstrip()))
        end = len(name) + 1 + len(value.rstrip())
        lines[i] = line[:start] + f"{barriers[n]:g}" + line[end:]
        replaced[n] = i
    missing = sorted(set(barriers) - set(last_line))
    if missing:
        raise ValueError(f"no atom set {', '.join(map(str, missing))} in the mdp file.")
    for n in sorted(set(barriers) - set(replaced), key=lambda n: -last_line[n]):
        lines.insert(last_line[n] + 1, f"lambda-dynamics-atom-set{n}-barrier = {barriers[n]:g}{newline}")
    if header is not None:
        lines.insert(0, f"; {header}{newline}")
    return "".join(lines)

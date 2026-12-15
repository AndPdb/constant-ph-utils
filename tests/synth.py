"""
Synthetic constant-pH data with exactly known protonation fractions.

``generate`` builds everything in memory: the table rows, the lambda arrays of
every coordinate and replica, and the exact truth. ``write`` dumps a generated
system to disk in the layout written by phbuilder and ``gmx cphmd -numplot 1``
(``lambdareference.dat`` + one directory of ``cphmd-coord-N.xvg`` per
replica); files are only needed for tests that drive the CLI or the file
parsers. ``make_fixture`` = ``write(generate(...))``.

Every frame of a site is assigned, in shuffled order, to one of three blocks:

- protonated: lambda near 0 (single site) or state 1 "on" (histidine);
- deprotonated: lambda near 1 (single site) or state 2 or 3 "on" (histidine);
- unassigned: lambda = 0.5 (single site) or all states at 1/k (histidine).

Noise is clipped far from the 0.2 / 0.8 thresholds, so the protonated
fraction n_prot / (n_prot + n_deprot) of every (site, chain, replica) is known
exactly by construction. Some protonated and deprotonated frames are pushed to
lambda ~ -0.08 / 1.08, as in real lambda-dynamics, so values outside [0, 1]
are covered. The three histidine coordinates always sum to 1.

Optionally, every site starts with a block of frames all in one state (an
"equilibration prefix", for --begin), and each replica starts at its own time.
The truth is the fraction of the frames after the prefix.

With ``markov_tau``, the states are not shuffled but follow a two-state Markov
chain with that integrated autocorrelation time (in frames), as a site that
remembers its state; the truth is then the fraction of the states drawn.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

# (resname, resid, chain, number of states)
Row = Tuple[str, int, str, int]

MAX_NOISE = 0.05            # |noise| never exceeds this: far from 0.2 / 0.8


def basic_rows(chain: str = "A", offset: int = 0, his: str = "HSPT") -> List[Row]:
    """Two acids, a multistate histidine and two bases (5 sites, 7 coordinates)."""
    return [("ASPT", 10 + offset, chain, 1), ("GLUT", 20 + offset, chain, 1),
            (his, 30 + offset, chain, 3), ("LYST", 40 + offset, chain, 1),
            ("ARGT", 50 + offset, chain, 1)]


@dataclass
class SynthData:
    """An in-memory synthetic system."""
    rows: List[Row]
    replicas: List[str]
    time: Dict[str, np.ndarray]                     # replica -> time (ps)
    lam: Dict[str, Dict[int, np.ndarray]]           # replica -> coordinate id -> lambda
    #: exact protonated fraction per (site index, chain, replica label);
    #: NaN when the site has no assigned frame in that replica.
    truth: Dict[Tuple[int, str, str], float]

    def site_index(self, resname: str, resid: int, chain: str) -> int:
        for i, (rn, ri, ch, _) in enumerate(self.rows):
            if (rn, ri, ch) == (resname, resid, chain):
                return i
        raise KeyError((resname, resid, chain))

    def true_fraction(self, resname: str, resid: int, chain: str, replica: str) -> float:
        return self.truth[(self.site_index(resname, resid, chain), chain, replica)]


@dataclass
class Fixture(SynthData):
    """A synthetic system written to disk."""
    root: Path = None
    replica_dirs: Dict[str, Path] = field(default_factory=dict)

    @property
    def table(self) -> Path:
        return self.root / "lambdareference.dat"


def table_rows(rows: Sequence[Row]) -> List[dict]:
    """The rows of lambdareference.dat (row i = coordinate i), in memory."""
    out, coord = [], 0
    for resname, resid, chain, k in rows:
        for state in range(1, k + 1):
            coord += 1
            out.append(dict(resname=resname, state=state, resid=resid, chain=chain, coord=coord))
    return out


def generate(rows: Sequence[Row], replicas: Sequence[str] = ("MD1", "MD2", "MD3"),
             n_frames: int = 6000, lengths: Optional[Sequence[int]] = None,
             dt: float = 1.0,
             frac: Optional[Callable[[int, str, int], Optional[float]]] = None,
             unassigned: float = 0.1, seed: int = 0,
             t_start: Optional[Sequence[float]] = None, prefix_frames: int = 0,
             prefix_state: str = "deprotonated",
             markov_tau: Optional[float] = None) -> SynthData:
    """
    Build a synthetic system in memory.

    Args:
        rows: one (resname, resid, chain, nstates) per site, in table order.
        replicas: replica labels. Tests always use three replicas (the default).
        n_frames / lengths: frames per replica (``lengths`` overrides per replica).
        dt: time between frames in ps.
        frac: frac(site_index, chain, replica_index) -> protonated fraction, or
            None for "no assigned frame at all". Default: pseudo-random.
        unassigned: share of frames at the intermediate lambda.
        t_start: time (ps) of each replica's first frame; default 0.
        prefix_frames: frames added before the others, all in ``prefix_state``
            ('protonated' or 'deprotonated') for every site; not in the truth.
            0 (the default) generates exactly the data of earlier versions.
        markov_tau: if given, the protonated and deprotonated frames follow a
            two-state Markov chain with stationary fraction p and integrated
            autocorrelation time ``markov_tau`` frames (lag-1 correlation
            r = (2τ - 1) / (2τ + 1)), and ``n_un`` frames at random positions
            are unassigned; default: shuffled blocks, as in earlier versions.
    """
    rng = np.random.default_rng(seed)
    data = SynthData(rows=list(rows), replicas=list(replicas), time={}, lam={}, truth={})
    for r, rep in enumerate(replicas):
        nf = lengths[r] if lengths is not None else n_frames
        start = t_start[r] if t_start is not None else 0.0
        data.time[rep] = start + np.arange(prefix_frames + nf) * dt
        data.lam[rep] = {}
        coord = 0
        for s, (resname, resid, chain, k) in enumerate(rows):
            p = frac(s, chain, r) if frac is not None else float(rng.uniform(0.05, 0.95))
            n_un = nf if p is None else int(round(unassigned * nf))
            n_as = nf - n_un
            if markov_tau is None or p is None:
                n_p = 0 if p is None else int(round(p * n_as))
                block = np.array([1] * n_p + [2] * (n_as - n_p) + [0] * n_un)  # 1 prot, 2 deprot, 0 unassigned
                rng.shuffle(block)
            else:
                block = _markov_block(rng, nf, p, n_un, markov_tau)
            n_p, n_d = int(np.sum(block == 1)), int(np.sum(block == 2))
            data.truth[(s, chain, rep)] = n_p / (n_p + n_d) if n_p + n_d else float("nan")

            lams = _lambdas(block, k, rng)
            if prefix_frames:            # drawn after the rest: the default data are unchanged
                state = {"protonated": 1, "deprotonated": 2}[prefix_state]
                head = _lambdas(np.full(prefix_frames, state), k, rng)
                lams = [np.concatenate([h, lam]) for h, lam in zip(head, lams)]
            for lam in lams:
                coord += 1
                # 4 decimals like gmx cphmd (%8.4f): memory and files agree to ~1 ulp
                data.lam[rep][coord] = np.round(lam, 4)
    return data


def write(data: SynthData, root, header: str = "coord#", blank_chain: bool = False,
          layout: str = "analysis", table_tail: str = "", file_prefix: str = "cphmd") -> Fixture:
    """
    Write a generated system to ``root``.

    Args:
        header: name of the 2nd table column ('coord#' or 'state#').
        blank_chain: write rows without a chain identifier (old phbuilder).
        layout: 'analysis' -> <root>/<rep>/analysis/, 'flat' -> <root>/<rep>/.
        table_tail: text appended verbatim to the table (e.g. blank lines).
        file_prefix: XVG files are '<file_prefix>-coord-N.xvg', in the table and
            on disk ('cphmd': gmx cphmd's default; 'lambda': phbuilder 1.5).
    """
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    lines = [f"resname {header} resid chain coordinateFile"]
    for row in table_rows(data.rows):
        chain_field = "" if blank_chain else f" {row['chain']}"
        lines.append(f"{row['resname']} {row['state']} {row['resid']}{chain_field} "
                     f"{file_prefix}-coord-{row['coord']}.xvg")
    (root / "lambdareference.dat").write_text("\n".join(lines) + "\n" + table_tail)

    names = {row["coord"]: row["resname"] for row in table_rows(data.rows)}
    fx = Fixture(rows=data.rows, replicas=data.replicas, time=data.time, lam=data.lam,
                 truth=data.truth, root=root, replica_dirs={})
    for rep in data.replicas:
        d = root / rep / "analysis" if layout == "analysis" else root / rep
        d.mkdir(parents=True, exist_ok=True)
        fx.replica_dirs[rep] = d
        for coord, lam in data.lam[rep].items():
            _write_xvg(d / f"{file_prefix}-coord-{coord}.xvg", data.time[rep], lam,
                       names[coord], coord)
    return fx


def make_fixture(root, rows: Sequence[Row], header: str = "coord#", blank_chain: bool = False,
                 layout: str = "analysis", table_tail: str = "", file_prefix: str = "cphmd",
                 **gen) -> Fixture:
    """``write(generate(rows, **gen), root, ...)``."""
    return write(generate(rows, **gen), root, header=header, blank_chain=blank_chain,
                 layout=layout, table_tail=table_tail, file_prefix=file_prefix)


def _markov_block(rng, nf: int, p: float, n_un: int, tau: float) -> np.ndarray:
    """
    States 1 (protonated) / 2 (deprotonated) of a two-state Markov chain with
    stationary fraction p and τ = (1 + r) / (2 (1 - r)) frames, r = 1 - a - b
    (a = P(1 -> 2), b = P(2 -> 1)); then n_un frames at random set to 0.
    """
    r = (2.0 * tau - 1.0) / (2.0 * tau + 1.0)
    leave = {1: (1.0 - r) * (1.0 - p), 2: (1.0 - r) * p}
    u = rng.random(nf)
    state = 1 if rng.random() < p else 2
    block = np.empty(nf, dtype=int)
    for i in range(nf):
        block[i] = state
        if u[i] < leave[state]:
            state = 3 - state
    block[rng.choice(nf, n_un, replace=False)] = 0
    return block


def _noise(rng, shape, scale=0.02):
    return np.clip(rng.normal(0.0, scale, shape), -MAX_NOISE, MAX_NOISE)


def _lambdas(block: np.ndarray, k: int, rng) -> List[np.ndarray]:
    nf = len(block)
    if k == 1:
        lam = np.where(block == 1, 0.0, np.where(block == 2, 1.0, 0.5))
        # push ~20 % of the physical frames beyond [0, 1], as real lambda does
        excursion = rng.random(nf) < 0.2
        lam = lam + np.where(excursion & (block == 1), -0.08, 0.0) \
                  + np.where(excursion & (block == 2), +0.08, 0.0)
        return [lam + _noise(rng, nf)]
    # multistate histidine: one-hot on state 1 (protonated) or on a random
    # neutral tautomer 2..k (deprotonated); 1/k each when unassigned.
    one_hot = np.zeros((k, nf))
    one_hot[0, block == 1] = 1.0
    deprot = np.where(block == 2)[0]
    one_hot[rng.integers(1, k, deprot.size), deprot] = 1.0
    one_hot[:, block == 0] = 1.0 / k
    eps = np.clip(rng.normal(0.0, 0.01, (k, nf)), -0.025, 0.025)
    eps -= eps.mean(axis=0)                      # keep sum_k lambda_k = 1
    return list(one_hot + eps)


def _write_xvg(path: Path, time: np.ndarray, lam: np.ndarray, resname: str, coord: int) -> None:
    with open(path, "w") as f:
        f.write("# synthetic cphmd output (tests/synth.py)\n"
                f'@    title "Constant pH Lambda Coordinate for Lambda {coord}"\n'
                '@    xaxis  label "Time (ps)"\n'
                f'@ s0 legend "Atom Collection {resname} {resname}, index ({coord})"\n')
        np.savetxt(f, np.column_stack([time, lam]), fmt="%10.4f")


#: Reference pKa of each state of phbuilder's CHARMM36 group types, as in the
#: bundled MD.mdp (the histidine: HSP, HSE, HSD).
REFERENCE_PKA = {"ASPT": (3.65,), "GLUT": (4.25,), "HSPT": (6.0, 6.53, 6.92), "HIPT": (6.0, 6.53, 6.92),
                 "LYST": (10.4,), "ARGT": (13.8,)}


def mdp_text(rows: Sequence[Row], ph: float = 6.0, temperature: float = 300.0,
             barrier: Callable[[int, Row], float] = lambda i, row: 7.5, buffer: bool = True) -> str:
    """
    The λ-dynamics part of an mdp file for ``rows``, as phbuilder writes it: one
    group type per residue name (plus BUF), one atom set per row in table order,
    the buffer last. ``barrier(i, row)`` gives the barrier of row i (0-based).
    Atom set n uses the index group LAMBDA<n>, as phbuilder names them.
    """
    types = list(dict.fromkeys(row[0] for row in rows)) + (["BUF"] if buffer else [])
    lines = ["lambda-dynamics = yes", f"lambda-dynamics-simulation-ph = {ph}", f"ref-t = {temperature}",
             f"lambda-dynamics-number-lambda-group-types = {len(types)}",
             f"lambda-dynamics-number-atom-collections = {len(rows) + int(buffer)}"]
    for n, name in enumerate(types, 1):
        k = 1 if name == "BUF" else next(row[3] for row in rows if row[0] == name)
        lines += [f"lambda-dynamics-group-type{n}-name = {name}", f"lambda-dynamics-group-type{n}-n-states = {k}"]
        pka = (0.0,) if name == "BUF" else REFERENCE_PKA[name]
        lines += [f"lambda-dynamics-group-type{n}-state-{s}-reference-pka = {p}" for s, p in enumerate(pka, 1)]
    for n, row in enumerate(rows, 1):
        initial = " ".join(["1.0"] + ["0.0"] * (row[3] - 1)) if row[3] > 1 else "1.0"
        lines += [f"lambda-dynamics-atom-set{n}-name = {row[0]}",
                  f"lambda-dynamics-atom-set{n}-initial-lambda = {initial}",
                  f"lambda-dynamics-atom-set{n}-barrier = {barrier(n - 1, row)}",
                  f"lambda-dynamics-atom-set{n}-index-group-name = LAMBDA{n}"]
    if buffer:
        n = len(rows) + 1
        lines += [f"lambda-dynamics-atom-set{n}-name = BUF", f"lambda-dynamics-atom-set{n}-initial-lambda = 0.5",
                  f"lambda-dynamics-atom-set{n}-barrier = 0.0", f"lambda-dynamics-atom-set{n}-buffer-residue = yes"]
    return "\n".join(lines) + "\n"


def structure_text(rows: Sequence[Row], beta, box=(6.0, 6.0, 6.0)) -> Tuple[str, str]:
    """
    A ``.gro`` structure and its index file for ``rows``, in the layout that
    ``mdp_text`` names: residue i (table order) has the atoms N, CA, CB, CG
    (CB at ``beta[i]``, nm; the others 0.15 nm apart along x), and its index
    group LAMBDA<i+1> holds its CG. ``box``: 3 numbers, or 9 for a triclinic box.
    Returns (gro text, ndx text).
    """
    atoms, groups = [], []
    for i, row in enumerate(rows):
        x, y, z = (float(v) for v in beta[i])
        for k, name in enumerate(("N", "CA", "CB", "CG")):
            atoms.append((row[1], row[0], name, x + 0.15 * (k - 2), y, z))
        groups.append(len(atoms))
    lines = ["synthetic system", f"{len(atoms):5d}"]
    lines += [f"{resid % 100000:5d}{resname:<5s}{name:>5s}{(n + 1) % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
              for n, (resid, resname, name, x, y, z) in enumerate(atoms)]
    lines.append(" ".join(f"{v:.5f}" for v in box))
    ndx = "".join(f"[ LAMBDA{i + 1} ]\n{atom}\n" for i, atom in enumerate(groups))
    return "\n".join(lines) + "\n", ndx

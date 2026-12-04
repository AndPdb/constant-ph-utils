"""
The titratable sites of ``lambdareference.dat``, and the residues reported in
the results: every site on its own, or the equivalent sites of the chains
pooled with ``--chains``, paired by residue identity.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import warnings
from collections import Counter
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd

__all__ = ["HISTIDINE_GROUPS", "Site", "build_sites", "site_ids", "Residue", "chain_offsets", "build_residues"]


#: Multistate (three-coordinate) histidine group names written by phbuilder:
#: CHARMM36 (HSPT) and Amber ff14SB (HIPT).
HISTIDINE_GROUPS = ("HSPT", "HIPT")


@dataclass(frozen=True)
class Site:
    """
    One titratable site: a residue and its lambda coordinate(s).

    Attributes:
        index: 0-based position of the site in the table.
        chain, resid, resname: identity of the residue.
        lambda_coords: lambda-coordinate ids of states 1..k, in state order. Single-site
            groups have one coordinate (lambda = 0 protonated, 1 deprotonated);
            a multistate histidine has three, one per state, and state 1 is
            the doubly protonated form.
    """
    index: int
    chain: str
    resid: int
    resname: str
    lambda_coords: Tuple[int, ...]

    @property
    def multistate(self) -> bool:
        return len(self.lambda_coords) > 1

    @property
    def coords(self) -> Tuple[int, ...]:
        """Deprecated in 0.4, removed in 0.5: use lambda_coords. Warns (FutureWarning)."""
        warnings.warn("Site.coords is deprecated and will be removed in 0.5; "
                      "use Site.lambda_coords.", FutureWarning, stacklevel=2)
        return self.lambda_coords


def build_sites(ref: pd.DataFrame) -> List[Site]:
    """
    Group the rows of a lambda-reference table into titratable sites.

    A site starts at every row with state 1; the following rows with states
    2..k of the same residue (same chain, resid and resname) are its other
    multistate coordinates.

    Raises:
        ValueError: if states are not consecutive 1..k rows of one residue, if a
            multistate group is not a histidine (HSPT/HIPT), or if the same
            residue appears twice (e.g. several chains written with an empty
            chain identifier).
    """
    residues = []          # [(chain, resid, resname), [coords]]
    for row in ref.itertuples(index=False):
        key = (row.chain, int(row.resid), row.resname)
        if row.state == 1:
            residues.append((key, [int(row.coord)]))
        elif residues and residues[-1][0] == key and row.state == len(residues[-1][1]) + 1:
            residues[-1][1].append(int(row.coord))
        else:
            raise ValueError(
                f"lambdareference.dat row {row.coord}: {row.resname} {row.resid} "
                f"(chain {row.chain!r}) has state {row.state}, which does not "
                f"continue the preceding residue. The states of a multistate "
                f"residue must be consecutive rows numbered 1..k.")

    sites, seen = [], {}
    for index, ((chain, resid, resname), coords) in enumerate(residues):
        if len(coords) > 1 and resname not in HISTIDINE_GROUPS:
            raise ValueError(
                f"{resname} {resid} (chain {chain!r}) has {len(coords)} states; "
                f"only histidine ({'/'.join(HISTIDINE_GROUPS)}) multistate groups "
                f"are supported.")
        if (chain, resid, resname) in seen:
            raise ValueError(
                f"{resname} {resid} (chain {chain!r}) appears twice in the "
                f"lambda-reference table (coordinates {seen[(chain, resid, resname)]} "
                f"and {coords[0]}). If the system has several chains, the table "
                f"needs distinct chain identifiers.")
        seen[(chain, resid, resname)] = coords[0]
        sites.append(Site(index, chain, resid, resname, tuple(coords)))
    return sites


def site_ids(sites: List[Site]) -> Dict[int, int]:
    """Map each coordinate id to its 1-based site ('lambda') number."""
    return {coord: site.index + 1 for site in sites for coord in site.lambda_coords}


@dataclass(frozen=True)
class Residue:
    """
    One residue as reported in the results: the equivalent sites of the chains
    pooled together (with --chains), or a single site.

    Attributes:
        resname: group name (e.g. 'GLUT', 'HSPT').
        resid: residue number in the numbering of the reference chain (the
            first chain listed in --chains), or the site's own number.
        sites: the equivalent sites, one per chain that holds the residue, in
            the order of --chains.
    """
    resname: str
    resid: int
    sites: Tuple[Site, ...]

    @property
    def chains(self) -> Tuple[str, ...]:
        return tuple(site.chain for site in self.sites)

    @property
    def multistate(self) -> bool:
        return self.sites[0].multistate


def chain_offsets(sites: List[Site], chains: Sequence[str]) -> Dict[str, int]:
    """
    Residue-number offset of each chain relative to the first one.

    The offset of a chain is the shift d that pairs the most of its residues
    (resname, resid) with residues (resname, resid - d) of the first chain:
    0 for chains numbered alike, 1000 for a copy numbered 1010, 1020, ...

    Raises:
        ValueError: if fewer than half of the residues of the smaller chain
            pair up (the chains are not copies of one protein), or if several
            offsets pair equally many residues and 0 is not one of them.
    """
    by_chain = {ch: [s for s in sites if s.chain == ch] for ch in chains}
    ref = chains[0]
    ref_resids = {}
    for site in by_chain[ref]:
        ref_resids.setdefault(site.resname, []).append(site.resid)

    offsets = {ref: 0}
    for ch in chains[1:]:
        pairs = Counter(site.resid - r for site in by_chain[ch]
                        for r in ref_resids.get(site.resname, ()))
        best = max(pairs.values(), default=0)
        tied = sorted(d for d, n in pairs.items() if n == best)
        smaller = min(len(by_chain[ref]), len(by_chain[ch]))
        if best == 0 or best < 0.5 * smaller:
            raise ValueError(
                f"--chains: chains {ref} and {ch} do not look like copies of one "
                f"protein: at best {best} of the {smaller} titratable residues of "
                f"the smaller chain pair up (same name, residue numbers shifted "
                f"by a constant).")
        if len(tied) > 1 and 0 not in tied:
            raise ValueError(
                f"--chains: cannot tell which residues of chain {ch} pair with "
                f"those of chain {ref}: shifting the residue numbers by any of "
                f"{tied} pairs {best} residues.")
        offsets[ch] = 0 if 0 in tied else tied[0]
    return offsets


def build_residues(sites: List[Site], chains: Optional[Sequence[str]] = None) -> List[Residue]:
    """
    The residues reported in the results, in the order of the table.

    Without ``chains``, every site is its own residue. With ``chains`` (at least
    two chains of the table), the sites of those chains are paired by residue
    identity: the same group name and the same residue number once each
    chain's numbering offset (chain_offsets) is removed. A residue missing from
    some of the chains is grouped over the chains that have it, with a warning.
    Sites of chains not listed stay residues of their own.

    Raises:
        ValueError: for fewer than two chains, a chain listed twice or not in
            the table, or chains that cannot be paired (see chain_offsets).
    """
    if chains is None:
        return [Residue(s.resname, s.resid, (s,)) for s in sites]

    chains = [str(c) for c in chains]
    present = list(dict.fromkeys(s.chain for s in sites))
    if len(chains) < 2:
        raise ValueError(
            f"--chains needs at least two chains to pool (got: "
            f"{' '.join(chains) or 'none'}). To analyse every chain on its own, "
            f"leave --chains out.")
    repeated = sorted({c for c in chains if chains.count(c) > 1})
    if repeated:
        raise ValueError(f"--chains lists chain {', '.join(repeated)} more than once.")
    unknown = [c for c in chains if c not in present]
    if unknown:
        raise ValueError(
            f"--chains: chain {', '.join(unknown)} is not in lambdareference.dat "
            f"(its chains are {', '.join(repr(c) for c in present)}).")

    offsets = chain_offsets(sites, chains)
    rank = {c: i for i, c in enumerate(chains)}
    members, order = {}, []          # pooled residues by key; keys and lone sites in table order
    for site in sites:
        if site.chain in rank:
            key = (site.resname, site.resid - offsets[site.chain])
            if key not in members:
                members[key] = []
                order.append(key)
            members[key].append(site)
        else:
            order.append(site)

    residues = []
    for item in order:
        if isinstance(item, Site):
            residues.append(Residue(item.resname, item.resid, (item,)))
        else:
            group_sites = tuple(sorted(members[item], key=lambda s: rank[s.chain]))
            residues.append(Residue(item[0], item[1], group_sites))

    partial = [g for g in residues if set(g.chains) < set(chains)]
    if partial:
        shown = ", ".join(f"{g.resname} {g.resid} (chain {'+'.join(g.chains)})"
                          for g in partial[:10])
        more = f" and {len(partial) - 10} more" if len(partial) > 10 else ""
        print(f"Warning: {len(partial)} residue(s) are not in every chain of "
              f"--chains {' '.join(chains)}: {shown}{more}. Each is averaged over "
              f"the chains that have it, on fewer samples than the other residues.",
              flush=True)
    unlisted = [c for c in present if c not in rank]
    if unlisted:
        print(f"Note: chain {', '.join(unlisted)} is not in --chains; its residues "
              f"are analysed on their own.", flush=True)
    return residues


#: Names before 0.4, kept until 0.5 (each use warns).
_RENAMED = {"lambda_ids": "site_ids", "ResidueGroup": "Residue", "build_groups": "build_residues"}


def __getattr__(name):
    if name in _RENAMED:
        warnings.warn(f"{__name__}.{name} is deprecated and will be removed in 0.5; "
                      f"use {_RENAMED[name]}.", FutureWarning, stacklevel=2)
        return globals()[_RENAMED[name]]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

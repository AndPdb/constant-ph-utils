"""
Output names and tables: the replica labels used in file names and CSV
columns, and the protonation-fraction tables.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
import pandas as pd

from .residues import ResidueGroup
from .stats import GroupStats

__all__ = ["replica_labels", "fraction_tables"]


def replica_labels(paths: Sequence[str]) -> List[str]:
    """
    Short, distinct names of replica folders, used in output file names and
    CSV columns.

    A trailing 'analysis' folder (the layout <replica>/analysis/) and trailing
    folders shared by every replica name nothing and are skipped; then the
    shortest tail of the path that tells the replicas apart is used, joined by
    '-': MD1/analysis -> MD1; pH7/MD1, pH7/MD2 -> MD1, MD2; pH7/MD1/analysis,
    pH8/MD1/analysis -> pH7, pH8; pH7/MD1, pH8/MD1, pH8/MD2 -> pH7-MD1, ...

    Raises:
        ValueError: if the same folder is given twice.
    """
    resolved = [Path(p).resolve() for p in paths]
    seen = {}
    for path, given in zip(resolved, paths):
        if path in seen:
            raise ValueError(f"--paths-md lists the same replica twice: "
                             f"{seen[path]} and {given}.")
        seen[path] = given
    parts = [list(p.parts[1:]) or [p.anchor] for p in resolved]     # without the root
    for comp in parts:
        if len(comp) > 1 and comp[-1] == "analysis":
            comp.pop()
    while (len(parts) > 1 and all(len(c) > 1 for c in parts)
           and len({c[-1] for c in parts}) == 1):
        for comp in parts:
            comp.pop()
    k = 1
    while (k < max(len(c) for c in parts)
           and len({tuple(c[-k:]) for c in parts}) < len(parts)):
        k += 1
    return _unique_labels(["-".join(c[-k:]) for c in parts])


def _unique_labels(labels: Sequence[str]) -> List[str]:
    """Replica labels made unique ('pH7', 'pH7#2', ...)."""
    seen, out = {}, []
    for label in labels:
        seen[label] = seen.get(label, 0) + 1
        out.append(label if seen[label] == 1 else f"{label}#{seen[label]}")
    return out


def fraction_tables(groups: Sequence[ResidueGroup], stats: Dict[ResidueGroup, GroupStats],
                    labels: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    The protonation fractions as tables.

    Returns:
        wide: one row per residue group: chain (the chains of the group, e.g.
            'A+B'), resname, resid, prot_avg, prot_se, n, df, ci95_low,
            ci95_high, one column per replica label (that replica's fraction,
            averaged over its chains) and, when chains are pooled, for every
            pooled chain X: X_avg, X_se (over replicas) and X_diff (X minus the
            other chains), plus chains_differ (the flagged chains).
        long: one row per residue group, replica and chain: chain, resname,
            resid, replica, sample_chain, prot_fraction.
    """
    labels = _unique_labels(labels)
    pooled_chains = list(dict.fromkeys(ch for g in groups if len(g.sites) > 1 for ch in g.chains))
    wide, long = [], []
    for g in groups:
        s = stats[g]
        low, high = s.ci95
        row = {"chain": "+".join(g.chains), "resname": g.resname, "resid": g.resid,
               "prot_avg": s.mean, "prot_se": s.se, "n": s.n,
               "df": s.df if s.n > 0 else pd.NA, "ci95_low": low, "ci95_high": high}
        row.update(zip(labels, s.replica_values))
        if pooled_chains:
            by_chain = {ch: k for k, ch in enumerate(g.chains)}
            for ch in pooled_chains:
                k = by_chain.get(ch)
                row[f"{ch}_avg"] = s.chain_mean[k] if k is not None else np.nan
                row[f"{ch}_se"] = s.chain_se[k] if k is not None else np.nan
                row[f"{ch}_diff"] = s.chain_diff[k] if k is not None else np.nan
            row["chains_differ"] = "+".join(ch for ch, f in zip(g.chains, s.chain_flag) if f)
        wide.append(row)
        for r, label in enumerate(labels):
            for k, ch in enumerate(g.chains):
                long.append({"chain": "+".join(g.chains), "resname": g.resname,
                             "resid": g.resid, "replica": label, "sample_chain": ch,
                             "prot_fraction": s.values[r, k]})
    wide = pd.DataFrame(wide)
    if len(wide):
        wide["df"] = wide["df"].astype("Int64")
    return wide, pd.DataFrame(long)

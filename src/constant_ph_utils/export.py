"""
Output files: the replica labels used in file names and CSV columns, the
tables behind the figures (exported at the points drawn), and the CSV and NPZ
writers. The plotting functions only draw; everything written to disk except
figures is written here.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import os
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ._deprecation import renamed_parameters
from .inputs import XVGData, _leaves_folder
from .protonation import site_running_avg
from .residues import Residue, Site
from .sampling import FIELDS as SAMPLING_FIELDS
from .stats import ResidueStats, _elapsed, _shortest, convergence_curves, sampled_frames

__all__ = ["replica_labels", "check_output_names", "running_avg_table",
           "convergence_table", "fraction_tables", "write_table", "save_running_avg_npz",
           "save_fraction_npz"]

#: The sampling checks of each residue (ResidueStats properties), the last
#: columns of protonation_fractions.csv and scalars of the NPZ files.
CHECK_COLUMNS = ("n_eff_replicas", "few_samples", "n_eff_tau_total", "variance_ratio",
                 "slow_modes", "never_left", "some_never_left", "once_only",
                 "disagree_without_exchange", "exit_rate_max_per_ns", "unassigned_share_max",
                 "high_unassigned", "half_diff_max", "longest_dwell_share_max")

#: The sensitivity of each average to the cutoffs, after the checks.
CUTOFF_COLUMNS = ("proton_avg_cutoffs_01_09", "cutoff_shift")

#: Fixed columns of the CSV tables that also have one column per replica, named
#: after its folder (protonation_fractions.csv; the convergence tables use the
#: same names). A replica label, or a pooled chain's columns X_avg, X_se and
#: X_diff, must not take one of these names.
FIXED_COLUMNS = ("chain", "resname", "resid", "proton_avg", "proton_se", "n_replicas", "dof",
                 "ci95_low", "ci95_high", "ci95_clipped", "chains_differ",
                 "site_chain", "frame", "time_ps") + CHECK_COLUMNS + CUTOFF_COLUMNS

#: Flags among CHECK_COLUMNS (written True, False or empty when undefined).
_CHECK_FLAGS = ("few_samples", "slow_modes", "never_left", "some_never_left", "once_only",
                "disagree_without_exchange", "high_unassigned")
#: Whole-number and flag fields of ReplicaSampling (nullable in the long table).
_SAMPLING_INTEGERS = ("n_frames", "n_assigned", "start_state", "transitions",
                      "transitions_100ps", "tautomer_transitions")
_SAMPLING_FLAGS = ("tau_reliable",)

#: Columns written for every pooled chain X: X_avg, X_se, X_diff.
CHAIN_SUFFIXES = ("_avg", "_se", "_diff")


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


def check_output_names(labels: Sequence[str], chains: Sequence[str] = ()) -> None:
    """
    Check that the replica labels and the pooled chains can name CSV columns.

    protonation_fractions.csv has one column per replica, named by its label,
    and the columns X_avg, X_se and X_diff for every pooled chain X. A name that
    equals another column would overwrite it: a replica folder called 'n_replicas' or
    'chain', a folder called 'A_avg' next to a pooled chain A, or a pooled chain
    called 'proton' (proton_avg, proton_se).

    Args:
        labels: replica labels (replica_labels).
        chains: the chains pooled with --chains; none without pooling.

    Raises:
        ValueError: naming the replica folder or chain and the column it would
            overwrite.
    """
    for chain in chains:
        for suffix in CHAIN_SUFFIXES:
            if f"{chain}{suffix}" in FIXED_COLUMNS:
                raise ValueError(
                    f"chain {chain!r} cannot be pooled: its column '{chain}{suffix}' would "
                    f"overwrite the column of the same name in protonation_fractions.csv. "
                    f"Rename the chain in lambdareference.dat.")
    chain_columns = {f"{ch}{suffix}": ch for ch in chains for suffix in CHAIN_SUFFIXES}
    for label in labels:
        if label in FIXED_COLUMNS:
            raise ValueError(
                f"replica folder {label!r}: its column in protonation_fractions.csv would "
                f"overwrite the column {label!r}. Rename the folder.")
        if label in chain_columns:
            raise ValueError(
                f"replica folder {label!r}: its column in protonation_fractions.csv would "
                f"overwrite the column {label!r} of chain {chain_columns[label]}. "
                f"Rename the folder.")


def running_avg_table(xvg_data: XVGData, sites: Sequence[Site], max_points: int = 2000) -> pd.DataFrame:
    """
    The running protonated fraction of each site of one replica at the frames
    drawn by plot_protonation_running_avg: columns chain, resname, resid, frame
    (the row of the XVG files, from 0, also with begin_ps), time_ps,
    proton_running_avg.
    """
    first_row = getattr(xvg_data, "begin_row", 0)
    frames = []
    for site in sites:
        time, frac = site_running_avg(site, xvg_data)
        idx = sampled_frames(len(frac), max_points)
        frames.append(pd.DataFrame({
            "chain": site.chain, "resname": site.resname, "resid": site.resid,
            "frame": first_row + idx, "time_ps": time[idx], "proton_running_avg": frac[idx]}))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _curves_frames(residue: Residue, curves, max_points: int,
                   first_row: int = 0, labels: Sequence[str] = ()) -> List[pd.DataFrame]:
    """The plotted points of a residue's convergence curves, as CSV blocks."""
    frames = []
    for curve in curves:
        chain, time, mean, se, n = curve
        idx = sampled_frames(len(mean), max_points)
        block = {"chain": "+".join(residue.chains)}
        if chain is not None:
            block["site_chain"] = chain
        block.update(resname=residue.resname, resid=residue.resid, frame=first_row + idx,
                     time_ps=time[idx],
                     proton_avg=mean[idx], proton_se=se[idx], n_replicas=n[idx])
        if labels:
            points = getattr(curve, "points", None)
            if points is None or not np.array_equal(points, idx):
                raise ValueError("the curves hold each replica's values at other points: compute "
                                 "them with convergence_curves(..., max_points) of this table.")
            block.update(zip(labels, curve.replica_values))
        frames.append(pd.DataFrame(block))
    return frames


@renamed_parameters(groups="residues")
def convergence_table(replicas: Sequence[XVGData], residues: Sequence[Residue],
                      per_chain: bool = False, max_points: int = 2000,
                      curves=None, labels: Optional[Sequence[str]] = None) -> pd.DataFrame:
    """
    The points of the convergence curves (as plotted) as one table: columns
    chain, [site_chain,] resname, resid, frame (the row of the XVG files of
    the shortest replica, from 0), time_ps (elapsed since the start of the
    replicas), proton_avg, proton_se, n_replicas, and with ``labels`` one
    column per replica, named by its label: that replica's running fraction
    (of the site_chain alone with ``per_chain``), whose average is proton_avg.
    ``per_chain`` gives one curve per chain of each residue (site_chain).
    ``curves`` ({residue: convergence_curves(residue, replicas, per_chain,
    max_points)}) is computed if omitted.

    Raises:
        ValueError: if a label would overwrite another column
            (check_output_names), or the curves were computed with another
            max_points.
    """
    if labels is not None:
        labels = _unique_labels(labels)
        check_output_names(labels)
    if curves is None:
        curves = {g: convergence_curves(g, replicas, per_chain, max_points) for g in residues}
    first_row = 0
    if residues and replicas:              # the grid is the shortest replica's (residue_convergence)
        coord = residues[0].sites[0].lambda_coords[0]
        grid = _shortest([_elapsed(rep, rep[coord][:, 0]) for rep in replicas])
        first_row = getattr(replicas[grid], "begin_row", 0)
    frames = [f for g in residues for f in _curves_frames(g, curves[g], max_points, first_row,
                                                           labels or ())]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


@renamed_parameters(groups="residues")
def fraction_tables(residues: Sequence[Residue], stats: Dict[Residue, ResidueStats],
                    labels: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    The protonation fractions as tables.

    Returns:
        wide: one row per residue: chain (the chains of the residue, e.g.
            'A+B'), resname, resid, proton_avg, proton_se, n_replicas, dof (degrees of freedom),
            ci95_low and
            ci95_high (the 95 % interval clipped to [0, 1]), ci95_clipped
            (whether clipping changed it), one column per replica label (that replica's fraction,
            averaged over its chains) and, when chains are pooled, for every
            pooled chain X: X_avg, X_se (over replicas) and X_diff (X minus the
            other chains), plus chains_differ (the flagged chains); then,
            when the statistics carry their sampling (residue_stats), the
            sampling checks CHECK_COLUMNS (ResidueStats properties; flags
            nullable, empty when undefined) and CUTOFF_COLUMNS, the average
            with the cutoffs 0.1/0.9 and the shift of log10 odds.
        long: one row per residue, replica and chain: chain, resname,
            resid, replica, site_chain, proton_fraction; then, with sampling,
            every field of that site's sampling.ReplicaSampling in that
            replica.

    Raises:
        ValueError: if a replica label or pooled chain would overwrite another
            column (check_output_names).
    """
    labels = _unique_labels(labels)
    pooled_chains = list(dict.fromkeys(ch for g in residues if len(g.sites) > 1 for ch in g.chains))
    check_output_names(labels, pooled_chains)
    with_sampling = any(stats[g].sampling is not None for g in residues)
    wide, long = [], []
    for g in residues:
        s = stats[g]
        low, high = s.ci95_bounded
        row = {"chain": "+".join(g.chains), "resname": g.resname, "resid": g.resid,
               "proton_avg": s.avg, "proton_se": s.se, "n_replicas": s.n_replicas,
               "dof": s.dof if s.n_replicas > 0 else pd.NA, "ci95_low": low, "ci95_high": high,
               "ci95_clipped": s.ci95_clipped}
        row.update(zip(labels, s.replica_values))
        if pooled_chains:
            by_chain = {ch: k for k, ch in enumerate(g.chains)}
            for ch in pooled_chains:
                k = by_chain.get(ch)
                row[f"{ch}_avg"] = s.chain_avg[k] if k is not None else np.nan
                row[f"{ch}_se"] = s.chain_se[k] if k is not None else np.nan
                row[f"{ch}_diff"] = s.chain_diff[k] if k is not None else np.nan
            row["chains_differ"] = "+".join(ch for ch, f in zip(g.chains, s.chain_flag) if f)
        if with_sampling:
            row.update((name, getattr(s, name)) for name in CHECK_COLUMNS)
            row.update(proton_avg_cutoffs_01_09=s.avg_cutoffs_01_09, cutoff_shift=s.cutoff_shift)
        wide.append(row)
        for r, label in enumerate(labels):
            for k, ch in enumerate(g.chains):
                cell = {"chain": "+".join(g.chains), "resname": g.resname,
                        "resid": g.resid, "replica": label, "site_chain": ch,
                        "proton_fraction": s.values[r, k]}
                if with_sampling:
                    sampled = s.sampling.per_replica[r][k] if s.sampling is not None else None
                    cell.update((name, getattr(sampled, name) if sampled else None)
                                for name in SAMPLING_FIELDS)
                long.append(cell)
    wide, long = pd.DataFrame(wide), pd.DataFrame(long)
    if len(wide):
        wide["dof"] = wide["dof"].astype("Int64")
        wide["ci95_clipped"] = wide["ci95_clipped"].astype("boolean")    # empty when undefined
        if with_sampling:
            for name in _CHECK_FLAGS:
                wide[name] = wide[name].astype("boolean")
            for name in (set(CHECK_COLUMNS) - set(_CHECK_FLAGS)) | set(CUTOFF_COLUMNS):
                wide[name] = wide[name].astype(float)
    if len(long) and with_sampling:
        for name in SAMPLING_FIELDS:
            kind = ("Int64" if name in _SAMPLING_INTEGERS
                    else "boolean" if name in _SAMPLING_FLAGS else float)
            long[name] = long[name].astype(kind)
    return wide, long


def write_table(table: pd.DataFrame, path) -> None:
    """Write a table as CSV without its index, creating the folder (a table
    without columns, i.e. with nothing to export, writes nothing)."""
    if table.columns.empty:
        return
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    table.to_csv(path, index=False)


def _file_stems(stems: List[str]) -> List[str]:
    """
    The stems of a writer's file names, checked before anything is written: a
    residue name or chain holding '/', '\\' or '..' would lead its file out of
    the folder (read_lambda_reference rejects such tables; this also covers
    sites built by a script).
    """
    bad = [stem for stem in stems if _leaves_folder(stem)]
    if bad:
        raise ValueError(f"residue names and chains must not contain '/', '\\' or '..', "
                         f"which would lead output files out of their folder: {bad[:5]}")
    return stems


def save_running_avg_npz(xvg_data: XVGData, sites: Sequence[Site], folder) -> None:
    """
    Save each site's full running protonated fraction in one replica as
    ``[<chain>_]<resname>_<resid>_protonation_running_avg.npz`` in ``folder``,
    with arrays time_ps and res_proton_running_avg.
    """
    stems = _file_stems([f"{site.chain}_{site.resname}_{site.resid}" if site.chain
                         else f"{site.resname}_{site.resid}" for site in sites])
    os.makedirs(folder, exist_ok=True)
    for site, stem in zip(sites, stems):
        time, frac = site_running_avg(site, xvg_data)
        np.savez(os.path.join(folder, f"{stem}_protonation_running_avg.npz"),
                 time_ps=time, res_proton_running_avg=frac)


@renamed_parameters(groups="residues")
def save_fraction_npz(residues: Sequence[Residue], stats: Dict[Residue, ResidueStats],
                      folder) -> None:
    """
    Save each residue's statistics as
    ``[<chains>_]<resname>_<resid>_protonation_fraction.npz`` in ``folder``, with
    res_proton_avg, res_proton_se, n_replicas, ci95_low and ci95_high (the 95 % interval
    clipped to [0, 1]), ci95_clipped (1.0 or 0.0; NaN when the interval is
    undefined), replica_values, values (replicas x chains) and chains. The chains prefix the name when they are not all the chains of
    the results, as in the figure labels. With sampling (residue_stats), also
    the sampling checks CHECK_COLUMNS as scalars, every ReplicaSampling
    field as a (replicas, chains) array, res_proton_avg_cutoffs_01_09 and
    cutoff_shift; floats, flags 1.0 or 0.0, NaN when undefined.
    """
    all_chains = {ch for g in residues for ch in g.chains}
    stems = _file_stems([f"{'+'.join(g.chains)}_{g.resname}_{g.resid}"
                         if set(g.chains) != all_chains and any(g.chains)
                         else f"{g.resname}_{g.resid}" for g in residues])
    os.makedirs(folder, exist_ok=True)
    for residue, stem in zip(residues, stems):
        s = stats[residue]
        low, high = s.ci95_bounded
        clipped = s.ci95_clipped
        extra = {}
        if s.sampling is not None:
            extra.update((name, _as_float(getattr(s, name))) for name in CHECK_COLUMNS)
            extra.update((name, s.sampling.array(name)) for name in SAMPLING_FIELDS)
            extra.update(res_proton_avg_cutoffs_01_09=float(s.avg_cutoffs_01_09),
                         cutoff_shift=float(s.cutoff_shift))
        np.savez(os.path.join(folder, f"{stem}_protonation_fraction.npz"),
                 res_proton_avg=s.avg, res_proton_se=s.se, n_replicas=s.n_replicas,
                 ci95_low=low, ci95_high=high,
                 ci95_clipped=np.nan if clipped is None else float(clipped),
                 replica_values=s.replica_values, values=s.values,
                 chains=np.array(residue.chains), **extra)


def _as_float(value) -> float:
    """A check as a float: None is NaN, a flag 1.0 or 0.0."""
    return np.nan if value is None else float(value)


# Names before 0.4: still importable until 0.5, with a FutureWarning on use.
_RENAMED = {"sample_frames": "sampled_frames", "timeseries_table": "running_avg_table",
            "save_timeseries_npz": "save_running_avg_npz"}


def __getattr__(name):
    if name in _RENAMED:
        warnings.warn(f"{__name__}.{name} is deprecated and will be removed in 0.5; "
                      f"use {_RENAMED[name]}.", FutureWarning, stacklevel=2)
        return globals()[_RENAMED[name]]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

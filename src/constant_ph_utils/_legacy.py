"""
The coordinate-based functions of constant-ph-utils 0.1, deprecated since
0.2: every call warns (FutureWarning) and names its replacement. New code
should use the site and group functions.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import functools
import warnings
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from .inputs import XVGData
from .protonation import calculate_fractions, site_fraction, site_timeseries
from .stats import mean_se

__all__ = ["get_replica_fractions", "get_statistics", "get_protonation_timeseries", "get_histidine_replica_fractions", "get_histidine_statistics", "get_histidine_protonation_timeseries", "resid2coordid"]


#: Release that removes the deprecated functions of 0.1 below.
REMOVED_IN = "0.3"


_deprecated_depth = 0          # calls of deprecated functions in progress


def _deprecated(replacement: str):
    """
    Mark a function of constant-ph-utils 0.1 as deprecated: every call warns
    (FutureWarning, shown by default) and names its replacement. A deprecated
    function called by another one does not warn again.
    """
    def decorate(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            global _deprecated_depth
            if _deprecated_depth == 0:
                warnings.warn(f"{fn.__name__} is deprecated since constant-ph-utils 0.2 and "
                              f"will be removed in {REMOVED_IN}; use {replacement} instead.",
                              FutureWarning, stacklevel=2)
            _deprecated_depth += 1
            try:
                return fn(*args, **kwargs)
            finally:
                _deprecated_depth -= 1
        wrapper.__doc__ = (f"Deprecated since 0.2, removed in {REMOVED_IN}: use {replacement}.\n"
                           + (fn.__doc__ or ""))
        return wrapper
    return decorate


def _lookup(coord_id: int, xvg_data: XVGData, chain_mapping) -> Optional[np.ndarray]:
    """The coordinate's data in this XVGData, else its chain-mapped equivalent, else None."""
    try:
        return xvg_data[coord_id]
    except KeyError:
        try:
            return xvg_data[chain_mapping[coord_id]]
        except KeyError:
            return None


@_deprecated("site_fraction(site, replica) for each replica, or group_fractions(group, replicas)")
def get_replica_fractions(coord_id: int, xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[List[float], List[float]]:
    """
    Per-replica protonated/deprotonated fractions of a single-site coordinate:
    one value per XVGData holding it (or its chain-mapped equivalent); NaN
    for a replica without any assigned frame.
    """
    prot_fractions, deprot_fractions = [], []
    for xvg_data in xvg_data_list:
        array_xvg = _lookup(coord_id, xvg_data, chain_mapping)
        if array_xvg is None or array_xvg.size == 0:
            continue
        prot_frac, deprot_frac = calculate_fractions(array_xvg)
        prot_fractions.append(prot_frac)
        deprot_fractions.append(deprot_frac)
    return prot_fractions, deprot_fractions


@_deprecated("group_stats(group, replicas)")
def get_statistics(coord_id: int, xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float, float, float]:
    """
    Mean and standard error over replicas of a single-site coordinate's
    protonated and deprotonated fractions (undefined replicas are skipped).

    Returns:
        (prot_avg, deprot_avg, prot_se, deprot_se)
    """
    prot_fractions, deprot_fractions = get_replica_fractions(
        coord_id, xvg_data_list, chain_mapping)
    prot_avg, prot_se, _ = mean_se(prot_fractions)
    deprot_avg, deprot_se, _ = mean_se(deprot_fractions)
    return prot_avg, deprot_avg, prot_se, deprot_se


@_deprecated("site_timeseries(site, replica)")
def get_protonation_timeseries(coord_id: int, xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """
    Running protonated fraction of a single-site coordinate in one replica.
    Empty when neither the coordinate nor a chain-mapped equivalent is present
    (residue present in one chain only).
    """
    array_xvg = _lookup(coord_id, xvg_data, chain_mapping)
    if array_xvg is None:
        return np.array([])
    return site_timeseries((coord_id,), {coord_id: array_xvg})[1]


def _histidine_arrays(coord_ids: List[int], xvg_data: XVGData, chain_mapping) -> Dict[int, np.ndarray]:
    """
    The histidine's state arrays keyed by the requested coordinate ids, taken
    from this XVGData or, for another chain, through the chain mapping.
    """
    try:
        return {cid: xvg_data[cid] for cid in coord_ids}
    except KeyError:
        return {cid: xvg_data[chain_mapping[cid]] for cid in coord_ids}


@_deprecated("site_fraction(site, replica) for each replica, or group_fractions(group, replicas)")
def get_histidine_replica_fractions(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> List[float]:
    """Per-replica protonated fraction of a multistate histidine (NaN if undefined)."""
    return [site_fraction(coord_ids, _histidine_arrays(coord_ids, xvg_data, chain_mapping))
            for xvg_data in xvg_data_list]


@_deprecated("group_stats(group, replicas)")
def get_histidine_statistics(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float]:
    """Mean and standard error over replicas of a histidine's protonated fraction."""
    prot_avg, prot_se, _ = mean_se(
        get_histidine_replica_fractions(coord_ids, xvg_data_list, chain_mapping))
    return prot_avg, prot_se


@_deprecated("site_timeseries(site, replica)")
def get_histidine_protonation_timeseries(coord_ids: List[int], xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """Running protonated fraction of a multistate histidine in one replica."""
    return site_timeseries(coord_ids, _histidine_arrays(coord_ids, xvg_data, chain_mapping))[1]


@_deprecated("the coords of the site from build_sites(table)")
def resid2coordid(resid: int, lambda_ref: pd.DataFrame) -> int:
    """
    Converts a residue ID to a coordinate ID using the lambda reference DataFrame.
    """

    # Extract the row where 'resid' is 75
    row = lambda_ref[lambda_ref['resid'] == resid]

    # Get the 'coordinateFile' value from the row
    coordinate_file = row['coordinateFile'].values[0]

    # Split the filename to extract the desired part
    file_parts = coordinate_file.split('-')
    coordinate_id = file_parts[-1].split('.xvg')[0]

    return int(coordinate_id)

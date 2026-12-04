"""
The protonation state of each frame and the protonated fraction of a site
(Aho et al., JCTC 2022, eqs 18-19), in one replica and as a running fraction.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import warnings
from typing import List, Sequence, Tuple

import numpy as np

from ._deprecation import renamed_parameters
from .inputs import XVGData
from .residues import Residue

__all__ = ["PROTONATED_BELOW", "DEPROTONATED_ABOVE", "STRICT_CUTOFFS", "calculate_fractions", "calculate_histidine_fractions", "site_frame_counts", "site_fraction", "site_running_avg", "residue_fractions"]


#: Single-site groups: lambda below this is protonated (Aho et al. 2022, eq 18).
PROTONATED_BELOW = 0.2


#: Single-site groups: lambda above this is deprotonated; for a multistate
#: group, a state is "on" when its lambda is above this (eq 19).
DEPROTONATED_ABOVE = 0.8

#: Stricter cutoffs (protonated below, deprotonated above) of the sensitivity
#: check: the same estimator counting only frames nearer the end states. The
#: values of the example of Donnini et al. (JCTC 2011, SI section 1.4); see
#: protonation-states.md, "Sensitivity to the cutoffs".
STRICT_CUTOFFS = (0.1, 0.9)


def _check_cutoffs(protonated_below: float, deprotonated_above: float) -> None:
    if not 0.0 <= protonated_below < deprotonated_above <= 1.0:
        raise ValueError(f"cutoffs need 0 <= protonated_below < deprotonated_above <= 1 "
                         f"(got {protonated_below}, {deprotonated_above}).")


def calculate_fractions(array_xvg: np.ndarray) -> Tuple[float, float]:
    """
    Protonated and deprotonated fractions of a single-site lambda coordinate
    (Aho et al., JCTC 2022, eq 18).

    A frame is protonated if lambda < 0.2 and deprotonated if lambda > 0.8;
    frames in between are not counted.

    Args:
        array_xvg: (n, 2) array of (time, lambda).

    Returns:
        (protonated, deprotonated) fractions of the assigned frames; both NaN
        when no frame is assigned (the fraction is then undefined).
    """
    prot = array_xvg[:, 1] < PROTONATED_BELOW
    deprot = array_xvg[:, 1] > DEPROTONATED_ABOVE
    total = prot.sum() + deprot.sum()
    if total == 0:
        return float("nan"), float("nan")
    return prot.sum() / total, deprot.sum() / total


def calculate_histidine_fractions(array_xvgs: List[np.ndarray]) -> float:
    """
    Protonated fraction of a multistate histidine, N1 / (N1 + N2 + ... + Nk),
    where Nk counts the frames with lambda_k > 0.8 (complement of Aho et al.,
    JCTC 2022, eq 19).

    Args:
        array_xvgs: (time, lambda) arrays of states 1..k, in state order.
            State 1 is the doubly protonated form (HSP/HIP); states 2..k are
            the neutral tautomers, in an order that depends on the force
            field (phbuilder: HSE then HSD for CHARMM, HID then HIE for Amber).

    Returns:
        The protonated fraction, or NaN when no state is ever "on".
    """
    npr = np.sum(array_xvgs[0][:, 1] > DEPROTONATED_ABOVE)
    nde = sum(np.sum(a[:, 1] > DEPROTONATED_ABOVE) for a in array_xvgs[1:])
    if npr + nde == 0:
        return float("nan")
    return npr / (nde + npr)


def _site_lambda_coords(site) -> Tuple[int, ...]:
    """Coordinate ids of states 1..k of a Site (or of a sequence of ids)."""
    return tuple(getattr(site, "lambda_coords", site))


def site_frame_counts(site, xvg_data, protonated_below: float = PROTONATED_BELOW,
                      deprotonated_above: float = DEPROTONATED_ABOVE) -> Tuple[np.ndarray, np.ndarray]:
    """
    Per-frame (protonated, deprotonated) counts of a site in one replica.

    Single-site groups: lambda < 0.2 / lambda > 0.8 (eq 18). Multistate
    groups: state 1 "on" / number of states 2..k "on" (eq 19), "on" meaning
    lambda > 0.8. Fractions and running averages both derive from these
    counts, so the last point of a running average always equals the
    fraction.

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData, or any mapping coord id -> (n, 2) array.
        protonated_below, deprotonated_above: other cutoffs, e.g.
            STRICT_CUTOFFS for the sensitivity check; a multistate group uses
            only deprotonated_above, as its "on" threshold.
    """
    _check_cutoffs(protonated_below, deprotonated_above)
    coords = _site_lambda_coords(site)
    if len(coords) == 1:
        lam = xvg_data[coords[0]][:, 1]
        return (lam < protonated_below).astype(np.int64), (lam > deprotonated_above).astype(np.int64)
    prot = (xvg_data[coords[0]][:, 1] > deprotonated_above).astype(np.int64)
    deprot = sum((xvg_data[c][:, 1] > deprotonated_above).astype(np.int64) for c in coords[1:])
    return prot, deprot


def site_fraction(site, xvg_data, protonated_below: float = PROTONATED_BELOW,
                  deprotonated_above: float = DEPROTONATED_ABOVE) -> float:
    """
    Protonated fraction of a site in one replica (NaN if no frame is
    assigned); other cutoffs as in site_frame_counts.
    """
    coords = _site_lambda_coords(site)
    if (protonated_below, deprotonated_above) != (PROTONATED_BELOW, DEPROTONATED_ABOVE):
        prot, deprot = site_frame_counts(coords, xvg_data, protonated_below, deprotonated_above)
        total = prot.sum() + deprot.sum()
        return float(prot.sum() / total) if total else float("nan")
    if len(coords) == 1:
        return calculate_fractions(xvg_data[coords[0]])[0]
    return calculate_histidine_fractions([xvg_data[c] for c in coords])


def site_running_avg(site, xvg_data) -> Tuple[np.ndarray, np.ndarray]:
    """
    Running average of the protonated fraction of a site in one replica.

    Returns:
        (time in ps, fraction of the assigned frames up to each frame); the
        fraction is NaN until the first assigned frame.
    """
    coords = _site_lambda_coords(site)
    prot, deprot = site_frame_counts(coords, xvg_data)
    p, d = np.cumsum(prot), np.cumsum(deprot)
    total = p + d
    frac = np.divide(p, total, out=np.full(total.shape, np.nan), where=total > 0)
    return xvg_data[coords[0]][:, 0], frac


@renamed_parameters(group="residue")
def residue_fractions(residue: Residue, replicas: Sequence[XVGData],
                      protonated_below: float = PROTONATED_BELOW,
                      deprotonated_above: float = DEPROTONATED_ABOVE) -> np.ndarray:
    """
    Protonated fraction of a residue in each replica and chain: a (replicas,
    chains) array, chains in the residue's order, NaN where undefined; other cutoffs
    as in site_frame_counts.
    """
    return np.array([[site_fraction(site, rep, protonated_below, deprotonated_above)
                      for site in residue.sites] for rep in replicas],
                    dtype=float).reshape(len(replicas), len(residue.sites))


# Names before 0.4: still importable until 0.5, with a FutureWarning on use.
_RENAMED = {"PROT_BELOW": "PROTONATED_BELOW", "DEPROT_ABOVE": "DEPROTONATED_ABOVE",
            "site_timeseries": "site_running_avg", "group_fractions": "residue_fractions"}


def __getattr__(name):
    if name in _RENAMED:
        warnings.warn(f"{__name__}.{name} is deprecated and will be removed in 0.5; "
                      f"use {_RENAMED[name]}.", FutureWarning, stacklevel=2)
        return globals()[_RENAMED[name]]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

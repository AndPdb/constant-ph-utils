"""
The figure of the barrier estimate for one site: each replica's unassigned
share and allowance at every barrier, the predicted barrier with its interval
and the data reach, and below, the fraction of frames that still count
(kish_neff).

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from typing import Sequence

import matplotlib.pyplot as plt
import numpy as np

from ..barrier import BarrierPrediction, ReweightedCurve
from .style import _replica_colors

__all__ = ["plot_barrier_curves"]


def plot_barrier_curves(title: str, prediction: BarrierPrediction, curves: Sequence[ReweightedCurve],
                        labels: Sequence[str], kish_neff_min: float):
    """
    One site's curves against the barrier (``cph-barrier check``).

    Top: each replica's unassigned share (solid) and allowance (dashed), in
    the replica's colour (one grey line when the allowances are the same);
    the simulated barrier (grey), the predicted barrier (black) with its
    interval (shaded) and the data reach (dotted). Bottom:
    each replica's kish_neff, with the ``kish_neff_min`` that sets the reach.

    Returns:
        The figure.
    """
    colors = _replica_colors(labels)
    barriers = prediction.barriers
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(6.4, 5.2), sharex=True,
                                      gridspec_kw=dict(height_ratios=[3, 1.3]))
    shared = bool(np.all(prediction.allowances == prediction.allowances[0]))
    for curve, allowed, label in zip(curves, prediction.allowances, labels):
        top.plot(barriers, curve.unassigned_share, color=colors[label], lw=1.6, label=label)
        if not shared:
            top.plot(barriers, allowed, color=colors[label], lw=1.0, ls="--")
        bottom.plot(barriers, curve.kish_neff, color=colors[label], lw=1.4)
    if shared:            # one line for all replicas (the floor, typically)
        top.plot(barriers, prediction.allowances[0], color="0.4", lw=1.0, ls="--", label="allowance")
    else:
        top.plot([], [], color="0.4", lw=1.0, ls="--", label="allowance")
    low, high = prediction.interval
    if np.isfinite(low) or np.isfinite(high):
        top.axvspan(low if np.isfinite(low) else barriers[0],
                    high if np.isfinite(high) else barriers[-1],
                    color="0.85", zorder=0, label="interval")
    top.axvline(prediction.simulated, color="0.6", lw=1.0, label=f"simulated, {prediction.simulated:g}")
    if np.isfinite(prediction.predicted):
        top.axvline(prediction.predicted, color="0.1", lw=1.4,
                    label=f"predicted, {prediction.predicted:g}")
    for ax in (top, bottom):
        ax.axvline(prediction.reach, color="0.3", lw=1.0, ls=":")
    top.plot([], [], color="0.3", lw=1.0, ls=":", label=f"data reach, {prediction.reach:g}")
    top.set_ylabel("unassigned share")
    top.set_ylim(bottom=0)
    top.set_title(title, loc="left", fontsize=11)
    top.legend(fontsize=8, frameon=False, loc="upper right")
    bottom.axhline(kish_neff_min, color="0.5", lw=0.8)
    bottom.set_ylim(0, 1.05)
    bottom.set_ylabel("kish_neff")
    bottom.set_xlabel("barrier (kJ/mol)")
    for ax in (top, bottom):
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig

# PYTHON_ARGCOMPLETE_OK
"""
Command line of the barrier estimate: ``cph-barrier``.

``cph-barrier check`` reads one round of replicas, all simulated with the same
barriers, and judges every site at its simulated barrier: its unassigned
share against its allowance, the verdict (PASS or FAIL, clear or borderline),
the barrier its replicas predict, with its interval and the data reach. See
docs/user-guide/barrier.md and docs/reference-manual/barrier-estimation.md.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import argparse
import json
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import __version__
from .barrier import (CLEAR_LEVEL, FLOOR, KISH_NEFF_MIN, MIN_REPLICA_NS, MIN_REPLICAS,
                      REFERENCE_BARRIER, BarrierPrediction, KCalibration, KCalibrationError,
                      ReferenceSite, ReweightedCurve, SiteCheck, allowance_curves,
                      calibrate_k, check_site, is_healthy, predict_barrier, reweight,
                      site_clean_states, site_lambdas)
from .cli import _name_list, check_begin, report_begin
from .export import replica_labels, write_table
from .inputs import XVGData, read_lambda_reference
from .mdp import AtomSet, read_lambda_dynamics_settings, site_atom_sets
from .plotting.barrier import plot_barrier_curves
from .residues import Site, build_sites
from .sampling import replica_sampling
try:
    import argcomplete
except ImportError:          # optional: only needed for shell tab-completion
    argcomplete = None

#: The default grid of barriers (kJ/mol): start, stop, step.
DEFAULT_GRID = (7.5, 30.0, 0.5)
#: The default burn-in (ns), as in constantph-barrier-setup.
DEFAULT_BEGIN = 5.0


# ----------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------
def barrier_grid(start: float, stop: float, step: float) -> np.ndarray:
    """The barriers start, start + step, ..., up to stop (kJ/mol)."""
    if not (math.isfinite(start) and math.isfinite(stop) and math.isfinite(step)):
        raise ValueError("--grid needs three finite numbers: START STOP STEP.")
    if not (start >= 0 and step > 0 and stop >= start):
        raise ValueError(f"--grid needs 0 <= START <= STOP and STEP > 0; got {start:g} {stop:g} {step:g}.")
    n = int(math.floor((stop - start) / step + 1e-9)) + 1
    return np.round(start + step * np.arange(n), 9)


def parse_k(text: str):
    """--barrier-k: 'robust95' (calibrate K on the run) or a positive number."""
    if text == "robust95":
        return text
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"'{text}' is neither 'robust95' nor a number.") from None
    if not (math.isfinite(value) and value > 0):
        raise argparse.ArgumentTypeError(f"K must be a positive number; got {text}.")
    return value


def check_inputs(args) -> Tuple[str, List[str]]:
    """
    Check the command line before any data is read (ValueError or
    FileNotFoundError, with a clear message).

    Returns:
        The path of lambdareference.dat and the replica labels.
    """
    table = os.path.join(args.lambdaref_path, "lambdareference.dat")
    if not os.path.isfile(table):
        raise FileNotFoundError(f"--lambdaref-path {args.lambdaref_path}: no lambdareference.dat "
                                f"in this folder (phbuilder writes it next to the topology).")
    missing = [p for p in args.paths_md if not os.path.isdir(p)]
    if missing:
        raise FileNotFoundError("--paths-md: replica folder(s) not found: " + ", ".join(missing))
    if len(args.paths_md) < MIN_REPLICAS:
        raise ValueError(f"cph-barrier check needs at least {MIN_REPLICAS} replicas: the verdict "
                         f"and its standard error come from the spread between replicas.")
    if len(args.mdp) not in (1, len(args.paths_md)):
        raise ValueError(f"--mdp: give one mdp file for every replica, or one for all; got "
                         f"{len(args.mdp)} for {len(args.paths_md)} replicas.")
    missing = [p for p in args.mdp if not os.path.isfile(p)]
    if missing:
        raise FileNotFoundError("--mdp: file(s) not found: " + ", ".join(missing))
    if not (math.isfinite(args.begin) and args.begin >= 0):
        raise ValueError(f"--begin must be a time of at least 0 ns (got {args.begin:g}).")
    for name, value in (("--threads", args.threads), ("--xvg-rows", args.xvg_rows)):
        if value is not None and value < 1:
            raise ValueError(f"{name} must be at least 1 (got {value}).")
    if not 0 <= args.floor < 1:
        raise ValueError(f"--floor must be a share between 0 and 1 (got {args.floor:g}).")
    if not 0.5 < args.clear_level < 1:
        raise ValueError(f"--clear-level must lie between 0.5 and 1 (got {args.clear_level:g}).")
    if not 0 < args.kish_neff <= 1:
        raise ValueError(f"--kish-neff must be a fraction above 0 and at most 1 (got {args.kish_neff:g}).")
    if not (math.isfinite(args.reference_barrier) and args.reference_barrier > 0):
        raise ValueError(f"--reference-barrier must be positive (got {args.reference_barrier:g}).")
    if args.round is not None and args.round < 1:
        raise ValueError(f"--round must be at least 1 (got {args.round}).")
    barrier_grid(*args.grid)
    return table, replica_labels(args.paths_md)


def read_settings(paths: List[str], sites: List[Site]):
    """
    The pH, temperature and atom set of every site, from one mdp file per
    replica (or one for all). Every replica must have the same pH,
    temperature, barriers and reference pKa: a ladder of barriers across
    replicas is not supported.
    """
    settings = [read_lambda_dynamics_settings(p) for p in paths]
    atom_sets = [site_atom_sets(s, sites) for s in settings]
    first = settings[0]
    for s, sets in zip(settings[1:], atom_sets[1:]):
        if (s.ph, s.temperature) != (first.ph, first.temperature):
            raise ValueError(f"--mdp: {s.path} has pH {s.ph:g} and {s.temperature:g} K, but "
                             f"{first.path} has pH {first.ph:g} and {first.temperature:g} K: every "
                             f"replica of a round must share them.")
        for site, a, b in zip(sites, atom_sets[0], sets):
            if (a.barrier, a.reference_pka) != (b.barrier, b.reference_pka):
                raise ValueError(
                    f"--mdp: {site.resname} {site.resid} (chain '{site.chain}') has barrier "
                    f"{b.barrier:g} in {s.path} but {a.barrier:g} in {first.path}: every replica of "
                    f"a round must have the same barriers (a ladder of barriers is not supported).")
    return first.ph, first.temperature, atom_sets[0]


# ----------------------------------------------------------------------------
# The analysis of one round
# ----------------------------------------------------------------------------
@dataclass
class SiteRound:
    """Everything ``cph-barrier check`` finds for one site."""
    site: Site
    name: str
    atom_set: AtomSet
    curves: List[ReweightedCurve]
    at_simulated: int
    reference_share: np.ndarray
    transitions: List[int]
    check: Optional[SiteCheck] = None
    prediction: Optional[BarrierPrediction] = None

    @property
    def shares(self) -> np.ndarray:
        return np.array([c.unassigned_share[self.at_simulated] for c in self.curves])

    @property
    def populations(self) -> np.ndarray:
        return np.array([c.populations[self.at_simulated] for c in self.curves])


def _equal_if_empty(populations: np.ndarray) -> np.ndarray:
    """Populations, or equal ones when a replica has no clean frame (as allowance_curves)."""
    return populations if np.all(np.isfinite(populations)) else np.full(populations.size, 1 / populations.size)


def site_names(sites: List[Site]) -> Dict[int, str]:
    """'GLUT 78', or 'A:GLUT 78' when the table has several chains."""
    several = len({s.chain for s in sites}) > 1
    return {s.index: (f"{s.chain}:" if several else "") + f"{s.resname} {s.resid}" for s in sites}


def analyse_site(site, name, atom_set, replicas, grid, references, ph, temperature) -> SiteRound:
    """The curves, the reference shares at the simulated barrier and the transitions of one site."""
    barriers = np.union1d(grid, [atom_set.barrier])
    at = int(np.flatnonzero(np.isclose(barriers, atom_set.barrier, rtol=0, atol=1e-9))[0])
    reference = references[atom_set.reference_pka]
    curves, shares, transitions = [], [], []
    for data in replicas:
        curve = reweight(site_lambdas(site, data), site_clean_states(site, data), atom_set.barrier,
                         barriers, atom_set.reference_pka, ph, temperature)
        curves.append(curve)
        shares.append(reference.unassigned_share(_equal_if_empty(curve.populations[at])))
        sampled = replica_sampling(site, data)
        transitions.append(int(sampled.transitions) + int(sampled.tautomer_transitions or 0))
    return SiteRound(site, name, atom_set, curves, at, np.array(shares), transitions)


def calibrate(rounds: List[SiteRound]) -> Tuple[KCalibration, List[Tuple[str, float]]]:
    """
    K from the healthy single-λ sites (``is_healthy``): their ratios of the
    mean unassigned share to the mean reference share, at the simulated
    barrier. Raises KCalibrationError, with the healthy sites attached as
    ``healthy``, when K cannot be calibrated.
    """
    healthy = []
    for r in rounds:
        protonated = np.array([_equal_if_empty(p)[0] for p in r.populations])
        if is_healthy(r.shares, protonated, r.reference_share, multistate=len(r.site.lambda_coords) > 1):
            healthy.append((r.name, float(r.shares.mean() / r.reference_share.mean())))
    try:
        return calibrate_k([ratio for _, ratio in healthy]), healthy
    except KCalibrationError as error:
        error.healthy = healthy
        raise


# ----------------------------------------------------------------------------
# Outputs
# ----------------------------------------------------------------------------
def check_table(rounds: List[SiteRound], labels: List[str], k: float, round_number, round_kind) -> pd.DataFrame:
    """barrier_check.csv: one row per site (see docs/user-guide/barrier.md)."""
    rows = []
    for r in rounds:
        c, p = r.check, r.prediction
        row = dict(chain=r.site.chain, resname=r.site.resname, resid=r.site.resid,
                   barrier=r.atom_set.barrier, n_replicas=len(r.curves),
                   verdict=c.verdict, clear=c.clear, excess=c.excess.excess,
                   excess_se=c.excess.standard_error, t=c.t, predicted_barrier=p.predicted,
                   interval_low=p.interval[0], interval_high=p.interval[1], reach=p.reach,
                   beyond_reach=p.beyond_reach, no_transitions=min(r.transitions) == 0, k=k,
                   round=round_number, round_kind=round_kind)
        allowed = p.allowances[:, r.at_simulated]
        for i, label in enumerate(labels):
            row.update({f"unassigned_share_{label}": r.shares[i],
                        f"reference_share_{label}": r.reference_share[i],
                        f"allowance_{label}": allowed[i],
                        f"predicted_barrier_{label}": p.by_replica[i],
                        f"reach_{label}": p.reach_by_replica[i],
                        f"transitions_{label}": r.transitions[i]})
        rows.append(row)
    return pd.DataFrame(rows)


def curves_table(rounds: List[SiteRound], labels: List[str]) -> pd.DataFrame:
    """barrier_curves.csv: one row per site, replica and barrier."""
    parts = []
    for r in rounds:
        p = r.prediction
        for i, (curve, label) in enumerate(zip(r.curves, labels)):
            part = pd.DataFrame(dict(chain=r.site.chain, resname=r.site.resname, resid=r.site.resid,
                                     replica=label, barrier=curve.barriers,
                                     unassigned_share=curve.unassigned_share,
                                     allowance=p.allowances[i], kish_neff=curve.kish_neff))
            for state in range(curve.populations.shape[1]):
                part[f"population_{state + 1}"] = curve.populations[:, state]
            part["excess"] = p.excess.excess
            part["excess_se"] = p.excess.standard_error
            parts.append(part)
    table = pd.concat(parts, ignore_index=True)
    states = [c for c in table.columns if c.startswith("population_")]
    return table[[c for c in table.columns if c not in states + ["excess", "excess_se"]]
                 + sorted(states) + ["excess", "excess_se"]]


def k_record(args, k, calibration: Optional[KCalibration], healthy, error: Optional[str]) -> dict:
    """barrier_k.json: K, how it was found, and the settings of the check."""
    return dict(
        k=k, source="given" if isinstance(args.barrier_k, float) else "calibrated", error=error,
        calibration=None if calibration is None else dict(
            quantile=calibration.quantile, low=calibration.low, high=calibration.high,
            n_sites=calibration.n_sites, median_ratio=calibration.median_ratio,
            log_spread=calibration.log_spread),
        healthy_sites=[dict(site=name, ratio=ratio) for name, ratio in healthy],
        floor=args.floor, reference_barrier=args.reference_barrier, clear_level=args.clear_level,
        kish_neff=args.kish_neff, begin_ns=args.begin, grid=list(args.grid),
        round=args.round, round_kind=args.round_kind, version=__version__)


def _write_json(record: dict, path: str) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(record, fh, indent=2, allow_nan=True)
        fh.write("\n")


def report(rounds: List[SiteRound]) -> None:
    """Counts and names of the verdicts, and what to watch out for."""
    fails = [r for r in rounds if r.check.verdict == "FAIL"]
    clear = sum(r.check.clear for r in fails)
    print(f"Verdicts at the simulated barrier: {len(rounds) - len(fails)} PASS, {len(fails)} FAIL "
          f"({clear} clear, {len(fails) - clear} borderline)"
          + (f": {_name_list([r.name for r in fails])}." if fails else "."), flush=True)
    beyond = [r.name for r in fails if r.prediction.beyond_reach]
    if beyond:
        print(f"Note: {len(beyond)} failing site(s) are predicted beyond the data reach, or no "
              f"barrier of the grid is predicted to pass: {_name_list(beyond)}. Their next barrier "
              f"rests on the next round's direct check.", flush=True)
    still = [r.name for r in rounds if min(r.transitions) == 0]
    if still:
        print(f"Note: {len(still)} site(s) never changed state in at least one replica: "
              f"{_name_list(still)}. Their shares come from frames of one state.", flush=True)


# ----------------------------------------------------------------------------
# The command
# ----------------------------------------------------------------------------
def run_check(args) -> None:
    """``cph-barrier check`` for parsed arguments (see build_parser)."""
    table_path, labels = check_inputs(args)
    grid = barrier_grid(*args.grid)
    lambda_ref = read_lambda_reference(table_path)
    sites = build_sites(lambda_ref)
    ph, temperature, atom_sets = read_settings(args.mdp, sites)
    xvg_files = dict(zip(lambda_ref["coord"].astype(int), lambda_ref["coordinateFile"]))
    if args.begin > 0:
        check_begin(args.paths_md, labels, sites[0].lambda_coords[0], xvg_files, args.begin,
                    args.xvg_rows)
    os.makedirs(args.out, exist_ok=True)

    print("Loading XVG data", flush=True)
    replicas = [XVGData(path, lambda_coords=[c for s in sites for c in s.lambda_coords],
                        num_rows=args.xvg_rows, num_threads=args.threads, filenames=xvg_files,
                        begin_ps=args.begin * 1000) for path in args.paths_md]
    if args.begin > 0:
        report_begin(replicas, labels, args.begin)
    spans = []
    for data in replicas:
        t = data[sites[0].lambda_coords[0]][:, 0]
        spans.append((t[-1] - t[0]) / 1000 if len(t) else 0.0)
    short = [f"{label} ({span:.3g} ns)" for label, span in zip(labels, spans) if span < MIN_REPLICA_NS]
    if short:
        raise ValueError(f"replica(s) {', '.join(short)} have less than {MIN_REPLICA_NS:g} ns after "
                         f"--begin: every replica of a round needs at least that much for a verdict. "
                         f"Leave them out of --paths-md, or run them longer.")

    names = site_names(sites)
    references: Dict[tuple, ReferenceSite] = {}
    for a in atom_sets:
        if a.reference_pka not in references:
            references[a.reference_pka] = ReferenceSite(a.reference_pka, ph, temperature,
                                                        args.reference_barrier)
    print(f"Reweighting {len(sites)} sites to {grid.size} barriers", flush=True)
    rounds = [analyse_site(s, names[s.index], a, replicas, grid, references, ph, temperature)
              for s, a in zip(sites, atom_sets)]

    calibration, healthy = None, []
    if isinstance(args.barrier_k, float):
        k = args.barrier_k
        print(f"K = {k:g} (--barrier-k)", flush=True)
    else:
        try:
            calibration, healthy = calibrate(rounds)
        except KCalibrationError as error:
            healthy = error.healthy
            message = (f"K cannot be calibrated on this run: {error} Healthy site(s): "
                       f"{_name_list([name for name, _ in healthy]) if healthy else 'none'}. "
                       f"Give K with --barrier-k VALUE (see the reference manual, "
                       f"barrier-estimation.md).")
            _write_json(k_record(args, None, None, healthy, message), os.path.join(args.out, "barrier_k.json"))
            raise KCalibrationError(message) from None
        k = calibration.k
        print(f"K = {k:.3g}, calibrated on {calibration.n_sites} healthy sites (5-95 % range "
              f"{calibration.low:.3g} to {calibration.high:.3g})", flush=True)

    print("Judging every site", flush=True)
    for r in rounds:
        allowed = allowance_curves(r.curves, references[r.atom_set.reference_pka], k, args.floor)
        r.check = check_site(r.shares, allowed[:, r.at_simulated], args.clear_level)
        r.prediction = predict_barrier(r.curves, allowed, args.clear_level, args.kish_neff)
    report(rounds)

    write_table(check_table(rounds, labels, k, args.round, args.round_kind),
                os.path.join(args.out, "barrier_check.csv"))
    write_table(curves_table(rounds, labels), os.path.join(args.out, "barrier_curves.csv"))
    _write_json(k_record(args, k, calibration, healthy, None), os.path.join(args.out, "barrier_k.json"))
    figures = os.path.join(args.out, "figures")
    for r in rounds:
        if r.check.verdict != "FAIL":
            continue
        os.makedirs(figures, exist_ok=True)
        verdict = f"FAIL ({'clear' if r.check.clear else 'borderline'})"
        fig = plot_barrier_curves(f"{r.name}: {verdict} at {r.atom_set.barrier:g} kJ/mol",
                                  r.prediction, r.curves, labels, args.kish_neff)
        fig.savefig(os.path.join(figures, f"barrier_{r.site.chain}_{r.site.resname}_{r.site.resid}.png"),
                    dpi=150)
        plt.close(fig)
    print("Done", flush=True)


def build_parser() -> argparse.ArgumentParser:
    """The command-line options of cph-barrier."""
    parser = argparse.ArgumentParser(
        prog="cph-barrier",
        description="Estimate the λ double-well barrier of every titratable site.")
    parser.add_argument('--version', action='version', version=f"constant-ph-utils {__version__}")
    commands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")
    check = commands.add_parser(
        "check", formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        help="judge every site of one round of replicas at its simulated barrier",
        description="Judge every site of one round of replicas at its simulated barrier, "
                    "and predict the barrier it needs.")
    check.add_argument('--lambdaref-path', required=True,
                       help="Directory containing lambdareference.dat")
    check.add_argument('--paths-md', nargs='+', required=True,
                       help="One folder per replica, holding its XVG files; columns are "
                            "named after the folders (MD1/analysis -> MD1)")
    check.add_argument('--mdp', nargs='+', required=True, metavar='FILE',
                       help="The mdp file of the replicas (MD.mdp or mdout.mdp): one for all, "
                            "or one per replica in the order of --paths-md")
    check.add_argument('--out', required=True, help="Output folder (created if missing)")
    check.add_argument('--begin', type=float, default=DEFAULT_BEGIN, metavar='T',
                       help="Discard the first T ns of every replica")
    check.add_argument('--barrier-k', type=parse_k, default="robust95", metavar='K',
                       help="K, how much more time at fractional charge than its reference "
                            "site a site may show: 'robust95' calibrates it on the run's "
                            "ordinary sites (the run stops if it cannot), or give a number")
    check.add_argument('--floor', type=float, default=FLOOR, metavar='SHARE',
                       help="Every replica may spend this share of its frames unassigned")
    check.add_argument('--reference-barrier', type=float, default=REFERENCE_BARRIER, metavar='B',
                       help="The barrier of the reference site (kJ/mol)")
    check.add_argument('--grid', type=float, nargs=3, default=list(DEFAULT_GRID),
                       metavar=('START', 'STOP', 'STEP'),
                       help="The barriers the replicas are reweighted to (kJ/mol); the "
                            "simulated barrier is always added")
    check.add_argument('--clear-level', type=float, default=CLEAR_LEVEL, metavar='LEVEL',
                       help="One-sided level at which a verdict is clear (0.90 as "
                            "constantph-barrier-setup)")
    check.add_argument('--kish-neff', type=float, default=KISH_NEFF_MIN, metavar='FRACTION',
                       help="The data reach is the highest barrier at which every replica keeps "
                            "at least this kish_neff")
    check.add_argument('--round', type=int, default=None, metavar='N',
                       help="The number of this round, written to the outputs")
    check.add_argument('--round-kind', choices=['search', 'confirmation'], default='search',
                       help="The kind of this round, written to the outputs")
    check.add_argument('--threads', type=int, default=8, help="Threads for loading the XVG files")
    check.add_argument('--xvg-rows', type=int, default=None,
                       help="Read at most this many rows per XVG file (quick tests only)")
    return parser


def main(argv=None):
    """Entry point of ``cph-barrier``: parse ``argv`` (default: the command line) and run."""
    parser = build_parser()
    if argcomplete is not None:
        argcomplete.autocomplete(parser)
    args = parser.parse_args(argv)
    if args.command == "check":
        run_check(args)

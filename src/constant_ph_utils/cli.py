# PYTHON_ARGCOMPLETE_OK
"""
Command line of constant-ph-utils: ``cph-analysis``, ``python -m
constant_ph_utils`` or ``python run.py`` from a checkout.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import argparse
import cProfile
import math
import os
import pstats

import matplotlib.pyplot as plt
import numpy as np

from . import __version__
from .export import (check_output_names, convergence_table, fraction_tables, replica_labels,
                     save_fraction_npz, running_avg_table, write_table)
from .inputs import XVGData, read_lambda_reference, xvg_path, xvg_time_span
from .plotting import (PlotOptions, plot_lambda_hist, plot_protonation_convergence,
                       plot_protonation_fraction, plot_protonation_running_avg,
                       single_residue_convergence)
from .protonation import DEPROTONATED_ABOVE, PROTONATED_BELOW
from .residues import build_residues, build_sites
from .sampling import RELIABLE_SPAN_TAU
from .stats import CHAIN_DIFF_MIN, FEW_SAMPLES, UNASSIGNED_MAX, convergence_curves, residue_stats
try:
    import argcomplete
except ImportError:          # optional: only needed for shell tab-completion
    argcomplete = None


def report_statistics(residues, stats, replicas, labels):
    """Say how the replica statistics are made, and what to watch out for."""
    n_rep = len(replicas)
    pooled = any(len(g.sites) > 1 for g in residues)
    print("Statistics: protonated fraction of each replica"
          + (" (the average of its chains)" if pooled else "")
          + f"; average ± SE over the {n_rep} replica{'' if n_rep == 1 else 's'}, "
          f"weighted equally, with n - 1 "
          f"degrees of freedom; 95 % intervals use Student's t, clipped to [0, 1].", flush=True)
    if n_rep < 2:
        print("Warning: with a single replica (n = 1) the standard errors are "
              "undefined: error bars and convergence bands are left out. Run "
              "independent replicas to estimate the uncertainty.", flush=True)

    # Replicas of different lengths: equal weights, convergence to the shortest.
    # The spans analysed (after --begin); the convergence time counts from the
    # start of each replica (XVGData.t0)
    spans, ends = [], []
    for rep in replicas:
        t = rep[next(iter(rep.data))][:, 0] if rep.data else np.zeros(1)
        spans.append(float(t[-1] - t[0]) if len(t) else 0.0)
        start = rep.t0 if np.isfinite(rep.t0) else t[0]
        ends.append(float(t[-1] - start) if len(t) else 0.0)
    if n_rep > 1 and max(spans) - min(spans) > 1e-6 * max(max(spans), 1.0):
        lengths = ", ".join(f"{label} {span / 1000:g} ns" for label, span in zip(labels, spans))
        analysed = " analysed" if any(rep.begin_ps > 0 for rep in replicas) else ""
        print(f"Note: the replicas differ in length ({lengths}{analysed}). Each replica "
              f"counts once in the fractions, whatever its length; the "
              f"convergence plots end at {min(ends) / 1000:g} ns, the end of the "
              f"shortest.", flush=True)

    # Chains that differ: paired test over replicas plus a practical threshold
    flagged = [g for g in residues if stats[g].asymmetric]
    if flagged:
        details = "; ".join(
            f"{g.resname} {g.resid}: " + ", ".join(
                f"{ch} {m:.2f}" for ch, m in zip(g.chains, stats[g].chain_avg))
            for g in flagged[:10])
        more = f"; and {len(flagged) - 10} more" if len(flagged) > 10 else ""
        print(f"Warning: {len(flagged)} residue(s) differ between chains (paired "
              f"t test over replicas, and a difference above {CHAIN_DIFF_MIN} in "
              f"fraction): {details}{more}. Their average over the chains hides this; "
              f"see the per-chain columns of protonation_fractions.csv.", flush=True)


#: At most this many residues are named in one run message.
MAX_NAMES = 10


def _name_list(items) -> str:
    """The first MAX_NAMES items, and how many more."""
    shown = ", ".join(items[:MAX_NAMES])
    return shown + (f", and {len(items) - MAX_NAMES} more" if len(items) > MAX_NAMES else "")


def report_sampling(residues, stats):
    """
    Say which residues the sampling checks flag (ResidueStats; see the
    reference manual): counts and names only, never how to prepare replicas.
    """
    show_chain = len({"+".join(g.chains) for g in residues}) > 1

    def name(g):
        return (f"{'+'.join(g.chains)}:" if show_chain else "") + f"{g.resname} {g.resid}"

    def flagged(prop):
        return [g for g in residues if getattr(stats[g], prop)]

    stuck = flagged("never_left")
    if stuck:
        rates = sorted({float(f"{stats[g].exit_rate_max_per_ns:.2g}") for g in stuck
                        if np.isfinite(stats[g].exit_rate_max_per_ns)})
        bound = (f"{rates[0]:g}" if len(rates) == 1 else f"{rates[0]:g} to {rates[-1]:g}")
        meaning = ("A standard error of 0 means that no change was seen, not that the "
                   "fraction is precise" if any(stats[g].n_replicas >= 2 for g in stuck)
                   else "Without a change of state the data say nothing about the populations")
        print(f"Note: {len(stuck)} residue(s) never changed state in any replica: "
              f"{_name_list([name(g) for g in stuck])}. {meaning}: their 95 % intervals "
              f"are left empty, and the data only bound their rate of leaving that state "
              f"below {bound} per ns.", flush=True)
    once = flagged("once_only")
    if once:
        print(f"Note: {len(once)} residue(s) changed state exactly once in every replica: "
              f"{_name_list([name(g) for g in once])}. They left their starting state and "
              f"never returned; --begin discards that start.", flush=True)
    defined = [g for g in residues if stats[g].ci95_clipped is not None]
    clipped = [g for g in defined if stats[g].ci95_clipped]
    if clipped:
        print(f"Note: {len(clipped)} of the {len(defined)} estimable 95 % intervals reach "
              f"beyond [0, 1] and are clipped to it.", flush=True)
    series = [stats[g].sampling.array("tau_reliable") for g in residues
              if stats[g].sampling is not None]
    with_tau = sum(int(np.isfinite(a).sum()) for a in series)
    unreliable = sum(int((a == 0).sum()) for a in series)
    if unreliable:
        print(f"Note: the autocorrelation time τ is not reliable in {unreliable} of the "
              f"{with_tau} replica series that change state (shorter than "
              f"{RELIABLE_SPAN_TAU} τ, or a slow tail); it is a lower bound of the memory "
              f"there.", flush=True)

    few = flagged("few_samples")
    if few:
        print(f"Warning: {len(few)} residue(s) rest on few independent samples "
              f"(x̄(1 - x̄) / SE² of {FEW_SAMPLES} or less): "
              + _name_list([f"{name(g)} {stats[g].n_eff_replicas:.3g}" for g in few])
              + ". Both their sampling and their standard errors are uncertain.", flush=True)
    slow = flagged("slow_modes")
    if slow:
        print(f"Warning: {len(slow)} residue(s) differ between replicas more than each "
              f"replica's own sampling explains (variance ratio above the 95 % χ² limit): "
              + _name_list([f"{name(g)} {stats[g].variance_ratio:.3g}" for g in slow])
              + ". A process slower than their autocorrelation time sets the spread.",
              flush=True)
    apart = flagged("disagree_without_exchange")
    if apart:
        print(f"Warning: {len(apart)} residue(s) sit in different states in different "
              f"replicas and never changed state: {_name_list([name(g) for g in apart])}. "
              f"Their fractions say where each replica started.", flush=True)
    high = flagged("high_unassigned")
    if high:
        limit = stats[high[0]].max_unassigned
        print(f"Warning: {len(high)} residue(s) are unassigned (λ between "
              f"{PROTONATED_BELOW:g} and {DEPROTONATED_ABOVE:g}) in "
              f"more than {100 * limit:g} % of the frames of a replica: "
              + _name_list([f"{name(g)} {stats[g].unassigned_share_max:.2f}" for g in high])
              + ".", flush=True)


def check_begin(paths, labels, coord, filenames, begin_ns, max_rows=None):
    """
    Stop the run before loading when --begin would leave a replica without
    frames: its first and last times are read from one XVG file per replica
    (a missing file is left to the loader, which lists every missing file).
    """
    short = []
    for path, label in zip(paths, labels):
        xvg = xvg_path(path, coord, filenames)
        if not os.path.exists(xvg):
            continue
        first, last = xvg_time_span(xvg, max_rows)
        if last - first < begin_ns * 1000 - 1e-6:
            short.append(f"{label} ({(last - first) / 1000:g} ns)")
    if short:
        raise ValueError(
            f"--begin {begin_ns:g} ns is beyond the end of replica(s) {', '.join(short)}"
            + (f", read with --xvg-rows {max_rows}" if max_rows else "")
            + ": no frame would be left. Give a time shorter than every replica.")


def report_begin(replicas, labels, begin_ns):
    """Say how much of each replica --begin discarded."""
    shares = []
    for rep in replicas:
        kept = len(rep[next(iter(rep.data))]) if rep.data else 0
        total = rep.begin_row + kept
        shares.append((rep.begin_row, total, rep.begin_row / total if total else 0.0))
    details = "; ".join(f"{label} {row} of {total} frames, {100 * share:.1f} %"
                        for label, (row, total, share) in zip(labels, shares))
    print(f"Note: --begin {begin_ns:g} ns: the frames before {begin_ns:g} ns of each replica are "
          f"discarded ({details}). Every figure, table and statistic uses the rest; times "
          f"and frame numbers stay those of the XVG files.", flush=True)
    # a project choice of when to warn (running.md, "Messages")
    most = [f"{label} ({100 * share:.0f} %)" for label, (_, _, share) in zip(labels, shares)
            if share > 0.5]
    if most:
        print(f"Warning: --begin {begin_ns:g} ns discards more than half of replica(s) "
              f"{', '.join(most)}: their fractions rest on the frames that are left.",
              flush=True)


def check_inputs(args):
    """
    Check the command line before any data is read, so that a bad argument
    stops the run at once with a clear message (ValueError or
    FileNotFoundError) instead of after minutes of loading.

    Returns:
        The path of lambdareference.dat and the replica labels.
    """
    table = os.path.join(args.lambdaref_path, "lambdareference.dat")
    if not os.path.isfile(table):
        raise FileNotFoundError(
            f"--lambdaref-path {args.lambdaref_path}: no lambdareference.dat in "
            f"this folder (phbuilder writes it next to the topology).")
    missing = [p for p in args.paths_md if not os.path.isdir(p)]
    if missing:
        raise FileNotFoundError(
            "--paths-md: replica folder(s) not found: " + ", ".join(missing))
    for name, value in (("--threads", args.threads), ("--xvg-rows", args.xvg_rows),
                        ("--plot-rows", args.plot_rows), ("--plot-cols", args.plot_cols)):
        if value is not None and value < 1:
            raise ValueError(f"{name} must be at least 1 (got {value}).")
    if not (math.isfinite(args.begin) and args.begin >= 0):
        raise ValueError(f"--begin must be a time of at least 0 ns (got {args.begin:g}).")
    if not 0.0 <= args.unassigned_max <= 1.0:
        raise ValueError(f"--unassigned-max must be a share between 0 and 1 "
                         f"(got {args.unassigned_max:g}).")
    if args.res_ids and args.run_type != "Publication":
        print("Note: --res-ids plots are made in Publication runs only "
              "(--run-type Publication).", flush=True)
    return table, replica_labels(args.paths_md)


def run(args):
    """Run the analysis for parsed command-line arguments (see build_parser)."""
    # Unpack arguments into local variables
    RUN_TYPE = args.run_type
    PLOT_TYPE = args.plot_type
    OUTPUT_DIR_PLOT = args.dir_plot
    RES_IDS = args.res_ids
    SINGLE_LETTER = args.single_letter
    SHOW_REPLICAS = args.show_replicas
    PLOT_ROWS = args.plot_rows
    PLOT_COLS = args.plot_cols
    NPZ_OUTPUT = args.npz_output
    CSV_OUTPUT = args.csv_output
    THREADS = args.threads
    XVG_ROWS = args.xvg_rows
    BEGIN = args.begin
    CHAINS = args.chains
    CHAIN_PLOTS = args.chain_plots
    PATHS_MD = args.paths_md

    VERBOSE = (RUN_TYPE == "Debug")

    # Check the arguments; name each replica after its folder
    table_path, labels = check_inputs(args)

    # Layout and titles of the overview grids (histograms, running averages, convergence)
    opts = PlotOptions(rows=PLOT_ROWS, cols=PLOT_COLS, quality=PLOT_TYPE,
                       single_letter=SINGLE_LETTER, convergence_spread=args.convergence_spread)

    # Prefix of the figures that combine replicas
    CONVERG_PREFIX = "-".join(labels)
    # Load the lambda reference table once and group its rows into sites
    lambda_ref = read_lambda_reference(table_path)
    sites = build_sites(lambda_ref)
    # XVG file of each coordinate, as named in the table
    xvg_files = dict(zip(lambda_ref["coord"].astype(int), lambda_ref["coordinateFile"]))

    # The residues reported in the results: with --chains, the equivalent
    # sites of those chains are paired by residue identity and pooled
    residues = build_residues(sites, CHAINS)
    all_chains = list(dict.fromkeys(s.chain for s in sites))
    # A replica folder or pooled chain named like a column of the fraction
    # table would overwrite that column: stop before loading
    if RUN_TYPE == "Publication" and CSV_OUTPUT:
        check_output_names(labels, list(dict.fromkeys(
            ch for g in residues if len(g.sites) > 1 for ch in g.chains)))

    # --begin: no replica may be left without frames
    if BEGIN > 0:
        check_begin(PATHS_MD, labels, sites[0].lambda_coords[0], xvg_files, BEGIN, XVG_ROWS)

    # --res-ids: find each residue before any data is loaded
    res_residues = []
    for res_id in (RES_IDS or []):
        matches = [g for g in residues if g.resid == res_id]
        if not matches:
            raise ValueError(
                f"--res-ids {res_id}: no titratable residue numbered {res_id} in "
                f"lambdareference.dat" + (f" (with --chains, use the numbering of "
                                          f"chain {CHAINS[0]})" if CHAINS else "") + ".")
        if len(matches) > 1:
            print(f"Note: --res-ids {res_id} matches {len(matches)} residues ("
                  + ", ".join(f"chain {'+'.join(g.chains)}" for g in matches)
                  + f"); plotting chain {'+'.join(matches[0].chains)}.", flush=True)
        res_residues.append((res_id, matches[0]))

    # Figures per replica: all sites, or one figure per chain with --chains
    # (the listed chains first, then any other chain of the table)
    if CHAINS is None:
        panels = [(None, sites)]
    else:
        order = [str(c) for c in CHAINS]
        order += [c for c in all_chains if c not in order]
        panels = [(c, [s for s in sites if s.chain == c]) for c in order]

    # Every input checked: create the output folders (with their parents)
    os.makedirs(OUTPUT_DIR_PLOT, exist_ok=True)
    if CSV_OUTPUT:
        os.makedirs(CSV_OUTPUT, exist_ok=True)

    # Load the XVG data of each replica once, with every site; one figure
    # entry per (replica, chain), with its output label, its data and its sites
    print("Loading XVG data", flush=True)

    replicas, runs = [], []
    for path, title in zip(PATHS_MD, labels):
        data = XVGData(path, lambda_coords=[c for s in sites for c in s.lambda_coords],
                       num_rows=XVG_ROWS, num_threads=THREADS, verbose=VERBOSE,
                       filenames=xvg_files, begin_ps=BEGIN * 1000)
        replicas.append(data)
        for chain, panel_sites in panels:
            label = title if chain is None else f"{title}_{chain}"
            runs.append((label, data, panel_sites))
    if BEGIN > 0:
        report_begin(replicas, labels, BEGIN)

    # Overview lambda distributions
    print("Plotting lambda distributions", flush=True)

    for label, data, run_sites in runs:
        fig = plot_lambda_hist(data, run_sites, opts)
        fig.savefig(os.path.join(OUTPUT_DIR_PLOT, f"{label}_histograms.png"))
        plt.close(fig)

    # Running average of the protonated fraction
    print("Plotting protonation running averages", flush=True)

    for label, data, run_sites in runs:
        fig = plot_protonation_running_avg(data, run_sites, opts)
        fig.savefig(os.path.join(OUTPUT_DIR_PLOT, f"{label}_running_avg.png"))
        plt.close(fig)
        if CSV_OUTPUT:
            write_table(running_avg_table(data, run_sites, opts.max_points),
                        os.path.join(CSV_OUTPUT, f"{label}_protonation_running_avg.csv"))

    if RUN_TYPE == "Publication":     # In case we have replicas

        # ## Statistics over replicas: the replica is the independent sample
        stats = {g: residue_stats(g, replicas, max_unassigned=args.unassigned_max) for g in residues}
        report_statistics(residues, stats, replicas, labels)
        report_sampling(residues, stats)

        # ## Averaged and/or per-chain figures (--chain-plots); the per-chain
        # ones carry a _chains suffix. Without pooled chains there is only one view.
        pooled = any(len(g.sites) > 1 for g in residues)
        if CHAIN_PLOTS != "average" and not pooled:
            print(f"Note: --chain-plots {CHAIN_PLOTS} needs chains pooled with "
                  f"--chains; plotting the averaged figures only.", flush=True)
        views = ({"average": [False], "separate": [True], "both": [False, True]}[CHAIN_PLOTS]
                 if pooled else [False])

        # ## Protonation convergence: one panel per residue
        print("Plotting protonation convergence", flush=True)

        # The CSV files hold the averaged and, with pooled chains, the per-chain
        # curves whatever --chain-plots draws; each view's curves are computed once
        csv_views = ([False, True] if pooled else [False]) if CSV_OUTPUT else []
        for per_chain in dict.fromkeys(views + csv_views):
            suffix = "_chains" if per_chain else ""
            curves = {g: convergence_curves(g, replicas, per_chain, opts.max_points) for g in residues}
            if per_chain in views:
                fig = plot_protonation_convergence(replicas, residues, opts, stats=stats,
                                                   per_chain=per_chain, curves=curves)
                fig.savefig(os.path.join(
                    OUTPUT_DIR_PLOT, f"{CONVERG_PREFIX}_convergence{suffix}.png"), dpi=300)
                plt.close(fig)
            if per_chain in csv_views:
                write_table(convergence_table(replicas, residues, per_chain, opts.max_points,
                                              curves=curves, labels=labels),
                            os.path.join(CSV_OUTPUT, f"protonation_convergence{suffix}.csv"))

        # ## Protonation fraction
        print("Plotting protonation fractions", flush=True)

        if CSV_OUTPUT:
            wide, long = fraction_tables(residues, stats, labels)
            write_table(wide, os.path.join(CSV_OUTPUT, "protonation_fractions.csv"))
            write_table(long, os.path.join(CSV_OUTPUT, "protonation_fractions_long.csv"))
        if NPZ_OUTPUT:
            save_fraction_npz(residues, stats, os.path.join(OUTPUT_DIR_PLOT, "npz_proton_fraction"))
        for per_chain in views:
            figures = plot_protonation_fraction(
                replicas, residues, stats=stats, per_chain=per_chain,
                single_letter=SINGLE_LETTER, show_replicas=SHOW_REPLICAS,
                error_bars=args.fraction_error_bars)
            for i, fig in enumerate(figures):
                suffix = ("_chains" if per_chain else "") + (f"_{i+1}" if len(figures) > 1 else "")
                fig.savefig(os.path.join(OUTPUT_DIR_PLOT,
                                         f"{CONVERG_PREFIX}_protonation_fraction{suffix}.png"),
                            bbox_inches='tight', dpi=300)
                plt.close(fig)

        # ## Single-residue convergence
        if RES_IDS:
            print("Plotting single-residue convergence", flush=True)

            for res_id, residue in res_residues:
                for per_chain in views:
                    fig = single_residue_convergence(
                        residue, replicas, single_letter=SINGLE_LETTER, all_chains=all_chains,
                        stats=stats[residue], per_chain=per_chain,
                        convergence_spread=args.convergence_spread)
                    suffix = "_chains" if per_chain else ""
                    fig.savefig(os.path.join(
                        OUTPUT_DIR_PLOT, f"Res_{res_id}{suffix}.png"), dpi=300)
                    plt.close(fig)

    print("Done", flush=True)


def build_parser() -> argparse.ArgumentParser:
    """The command-line options of the analysis."""
    parser = argparse.ArgumentParser(
        description="Run constant-pH MD analysis and generate plots.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    # --- Paths (required) ---
    parser.add_argument('--lambdaref-path', type=str, required=True,
                        help="Directory containing lambdareference.dat")
    parser.add_argument('--paths-md', type=str, nargs='+', required=True,
                        help="One folder per replica, holding its XVG files; "
                             "outputs are named after the folders (MD1/analysis "
                             "-> MD1)")
    parser.add_argument('--dir-plot', type=str, required=True,
                        help="Output folder for plots (created if missing)")
    # --- Single-residue convergence ---
    parser.add_argument('--res-ids', nargs='+', type=int, default=None,
                        help="Residue IDs for single-residue convergence plots")
    # --- Part of each replica analysed ---
    parser.add_argument('--begin', type=float, default=0.0, metavar='T',
                        help="Discard the first T ns of every replica, counted from "
                             "its first frame; every figure, table and statistic "
                             "uses the rest. Choose T from the running averages. "
                             "Default: keep every frame")
    parser.add_argument('--unassigned-max', type=float, default=UNASSIGNED_MAX, metavar='SHARE',
                        help="Warn about residues unassigned (lambda between 0.2 and "
                             "0.8) in more than this share of the frames of a replica")

    # --- Run / plot mode ---
    parser.add_argument('--run-type', choices=['Debug', 'Publication'],
                        default='Publication',
                        help="What is computed. Publication (default): everything, "
                             "including the statistics over replicas, convergence "
                             "and fraction plots and tables. Debug: only the plots "
                             "of each replica, no statistics. Independent of "
                             "--plot-type")
    parser.add_argument('--plot-type', choices=['Debug', 'Publication'],
                        default='Debug',
                        help="Only the panel titles. Debug (default): coordinate and "
                             "site numbers; Publication: residue names. Independent "
                             "of --run-type: a default run is a Publication run with "
                             "Debug titles")

    # --- Grid dimensions ---
    parser.add_argument('--plot-rows', type=int, default=None,
                        help="Number of rows in the overview plot grids; more "
                             "are added when the panels do not fit. Default: "
                             "as many as the panels need")
    parser.add_argument('--plot-cols', type=int, default=5,
                        help="Number of columns in the overview plot grids")
    parser.add_argument('--convergence-spread', choices=['replicas', 'se'], default='replicas',
                        help="How the convergence plots show the replicas: each one "
                             "as a thin line under their average (replicas; their "
                             "range above 20 lines in a panel), or the average +- SE "
                             "band of 0.3 (se)")
    parser.add_argument('--fraction-error-bars', choices=['ci95', 'se'], default='ci95',
                        help="What the error bars of the protonation-fraction bar "
                             "charts show: the 95 %% interval over the replicas, as "
                             "in the CSV (ci95: Student's t, clipped to [0, 1]; "
                             "none for residues that never changed state), or +- 1 "
                             "standard error, the bars of 0.3 (se; a 58 %% "
                             "interval with three replicas)")

    # --- Labels ---
    parser.add_argument('--no-single-letter', dest='single_letter',
                        action='store_false',
                        help="Use three-letter amino acid codes instead of one-letter")
    parser.set_defaults(single_letter=True)

    # --- Output options ---
    parser.add_argument('--no-replica-dots', dest='show_replicas',
                        action='store_false',
                        help="Hide the per-replica dots on the protonation "
                             "fraction bars")
    parser.set_defaults(show_replicas=True)

    parser.add_argument('--npz-output', action='store_true', default=False,
                        help="Save each residue's protonation-fraction statistics "
                             "as .npz files in <dir-plot>/npz_proton_fraction")
    parser.add_argument('--csv-output', type=str, default=None,
                        help="Directory for the CSV tables: running averages, "
                             "convergence curves and protonation fractions "
                             "(omit to skip)")

    # --- Performance ---
    parser.add_argument('--threads', type=int, default=8,
                        help="Number of threads for parallel XVG loading")
    parser.add_argument('--xvg-rows', type=int, default=None,
                        help="Read at most this many data rows per XVG file. "
                             "This truncates the trajectories (a warning is "
                             "printed); use it only for quick tests. "
                             "Default: read everything")

    # --- Multi-chain ---
    parser.add_argument('--chain-plots', choices=['average', 'separate', 'both'],
                        default='average',
                        help="With --chains: plot the protonation fractions and "
                             "convergence averaged over the chains, separately for "
                             "each chain (files with a _chains suffix), or both")
    parser.add_argument('--chains', nargs='+', default=None,
                        help="Chains of a homomer to pool (e.g. A B): residues "
                             "are paired by name and number, allowing for a "
                             "constant numbering offset per chain")

    # --- Profiling ---
    parser.add_argument('--profile', action='store_true',
                        help="Enable profiling with cProfile")

    # --- Version ---
    parser.add_argument('--version', action='version',
                        version=f"constant-ph-utils {__version__}")

    return parser


def main(argv=None):
    """
    Entry point of ``cph-analysis``: parse ``argv`` (default: the command
    line) and run the analysis, under cProfile with --profile.
    """
    parser = build_parser()
    if argcomplete is not None:
        argcomplete.autocomplete(parser)
    args = parser.parse_args(argv)

    if args.profile:
        profiler = cProfile.Profile()
        profiler.enable()
        run(args)
        profiler.disable()
        profiler.dump_stats('profile_results.prof')

        # Optionally, print the profiling results to a text file
        with open('profile_results.txt', 'w') as f:
            stats = pstats.Stats(profiler, stream=f)
            stats.sort_stats('cumulative')
            stats.print_stats()
    else:
        run(args)

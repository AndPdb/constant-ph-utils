# PYTHON_ARGCOMPLETE_OK
"""
Command-line entry point for constant-ph-utils.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

from plot import *
from analyses import *
from analyses import __version__ 
import cProfile
import pstats
import argparse
try:
    import argcomplete
except ImportError:          # optional: only needed for shell tab-completion
    argcomplete = None
import pandas as pd
import os


def main(args):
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
    CHAINS = args.chains
    LAMBDAREF_PATH = args.lambdaref_path
    PATHS_MD = args.paths_md

    VERBOSE = (RUN_TYPE == "Debug")

    # Layout and titles of the overview grids (histograms, time series, convergence)
    opts = PlotOptions(rows=PLOT_ROWS, cols=PLOT_COLS, quality=PLOT_TYPE,
                       single_letter=SINGLE_LETTER)

    # Derive convergence prefix from MD paths
    CONVERG_PREFIX = "-".join([x.rstrip("/").split("/")[-2] for x in PATHS_MD])
    # Load the lambda reference table once and group its rows into sites
    lambda_ref = read_lambda_reference(
        os.path.join(LAMBDAREF_PATH, 'lambdareference.dat'))
    sites = build_sites(lambda_ref)

    # In case of multiple homomeric chains
    if CHAINS is not None:
        lambda_ref_chains = lambda_ref.groupby('chain')
        # This should be adapted case by case, depending on the chain names in the lambda reference and the desired mapping
        coords_ref = lambda_ref_chains.groups[CHAINS[0]]+1
        coords_map = lambda_ref_chains.groups[CHAINS[1]]+1
        mapping = dict(zip(coords_ref, coords_map))

        # Cheap sanity check on the pairing above: zip() aligns the two chains
        # by position, which is only meaningful if paired rows describe the
        # same residue. Fail here rather than silently averaging different
        # residues together, or crashing later inside the plotting routines.
        resid_offset = None
        for cid_ref, cid_map in mapping.items():
            row_ref = lambda_ref.iloc[cid_ref-1]
            row_map = lambda_ref.iloc[cid_map-1]

            if row_ref['resname'] != row_map['resname']:
                raise ValueError(
                    f"Chain mapping mismatch: coord {cid_ref} is "
                    f"{row_ref['resname']}{row_ref['resid']} (chain {row_ref['chain']}) "
                    f"but is paired with coord {cid_map}, "
                    f"{row_map['resname']}{row_map['resid']} (chain {row_map['chain']}). "
                    f"Chains {CHAINS[0]} and {CHAINS[1]} are not aligned "
                    f"position-by-position; check lambdareference.dat.")
 
            offset = int(row_map['resid']) - int(row_ref['resid'])
            if resid_offset is None:
                resid_offset = offset
            elif offset != resid_offset:
                raise ValueError(
                    f"Chain mapping mismatch: coord {cid_ref} -> {cid_map} has a "
                    f"resid offset of {offset}, but the first pair had "
                    f"{resid_offset}. An extra or missing titratable residue in "
                    f"the middle of a chain shifts every later pairing; "
                    f"check lambdareference.dat.")

        # Chains of unequal length: zip() drops the trailing coordinates of the
        # longer chain. Those residues are analysed on chain CHAINS[0] alone.
        unpaired = [cid for cid in coords_ref if cid not in mapping]
        if unpaired:
            print(f"Warning: {len(unpaired)} coordinate(s) of chain {CHAINS[0]} "
                  f"have no equivalent in chain {CHAINS[1]}: " +
                  ", ".join(f"{lambda_ref.iloc[cid-1]['resname']}"
                            f"{lambda_ref.iloc[cid-1]['resid']} (coord {cid})"
                            for cid in unpaired) +
                  f". These are averaged over chain {CHAINS[0]} only, so they "
                  f"rest on half as many samples as the paired residues.",
                  flush=True)

    # In case of single chain
    else:
        mapping = {}

    # Load XVGdata for each path and chain: one entry per loaded (replica,
    # chain), with its output label, its data and the sites it holds
    print("Loading XVG data", flush=True)

    runs = []
    for path in PATHS_MD:
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"Directory {path} does not exist. Please check the path and try again.")

        title = path.rstrip("/").split("/")[-2]
        for chain in (CHAINS if CHAINS is not None else [None]):
            if chain is None:
                label, run_sites = title, sites
            else:
                label = f"{title}_{chain}"
                run_sites = [s for s in sites if s.chain == str(chain)]
            data = XVGData(path, coordids=[c for s in run_sites for c in s.coords],
                           num_rows=XVG_ROWS, num_threads=THREADS, verbose=VERBOSE)
            runs.append((label, data, run_sites))
    xvg_data_list = [data for _, data, _ in runs]

    # Overview lambda distributions
    print("Plotting lambda distributions", flush=True)

    for label, data, run_sites in runs:
        fig = plot_lambda_hist(data, run_sites, opts)
        fig.savefig(os.path.join(OUTPUT_DIR_PLOT, f"{label}_histograms.png"))
        plt.close(fig)

    # Protonation fraction time series
    print("Plotting protonation time series", flush=True)

    for label, data, run_sites in runs:
        csv_path = (os.path.join(CSV_OUTPUT, f"{label}_protonation_timeseries.csv")
                    if CSV_OUTPUT else None)
        fig = plot_protonation_timeseries(data, run_sites, opts, csv_path=csv_path)
        fig.savefig(os.path.join(OUTPUT_DIR_PLOT, f"{label}_timeseries.png"))
        plt.close(fig)

    if RUN_TYPE == "Publication":     # In case we have replicas

        # ## Protonation convergence: the sites of the first chain, every
        # chain of every replica pooled through the chain mapping
        print("Plotting protonation convergence", flush=True)

        fig = plot_protonation_convergence(
            xvg_data_list, runs[0][2], opts, chain_mapping=mapping,
            csv_path=(os.path.join(CSV_OUTPUT, "protonation_convergence.csv")
                      if CSV_OUTPUT else None))
        fig.savefig(os.path.join(
            OUTPUT_DIR_PLOT, f"{CONVERG_PREFIX}_convergence.png"), dpi=300)
        plt.close(fig)

        # ## Protonation fraction
        print("Plotting protonation fractions", flush=True)

        figures = plot_protonation_fraction(
            xvg_data_list, lambda_ref, chain_mapping=mapping,
            npz_output=NPZ_OUTPUT,  single_letter=SINGLE_LETTER,
            show_replicas=SHOW_REPLICAS, csv_output=CSV_OUTPUT)
        for i, fig in enumerate(figures):
            suffix = f"_{i+1}" if len(figures) > 1 else ""
            fig.savefig(os.path.join(OUTPUT_DIR_PLOT,
                                     f"{CONVERG_PREFIX}_protonfraction{suffix}.png"), bbox_inches='tight', dpi=300)
            plt.close(fig)

        # ## Sigle residue protonation fraction time series
        if RES_IDS:
            print("Plotting single-residue convergence", flush=True)

            site_of = {coord: site for site in sites for coord in site.coords}
            for res_id in RES_IDS:
                site = site_of[resid2coordid(res_id, lambda_ref)]
                fig = single_residue_convergence(
                    site, xvg_data_list, chain_mapping=mapping, single_letter=SINGLE_LETTER)
                fig.savefig(os.path.join(
                    OUTPUT_DIR_PLOT, f"Res_{res_id}.png"), dpi=300)
                plt.close(fig)

    print("Done", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run constant-pH MD analysis and generate plots.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    # --- Paths (required) ---
    parser.add_argument('--lambdaref-path', type=str, required=True,
                        help="Directory containing lambdareference.dat")
    parser.add_argument('--paths-md', type=str, nargs='+', required=True,
                        help="One or more paths to MD analysis directories")
    parser.add_argument('--dir-plot', type=str, required=True,
                        help="Output folder for plots")
    # --- Single-residue convergence ---
    parser.add_argument('--res-ids', nargs='+', type=int, default=None,
                        help="Residue IDs for single-residue convergence plots")

    # --- Run / plot mode ---
    parser.add_argument('--run-type', choices=['Debug', 'Publication'],
                        default='Publication',
                        help="Debug runs single-replica plots only; "
                             "Publication adds convergence and fraction plots")
    parser.add_argument('--plot-type', choices=['Debug', 'Publication'],
                        default='Debug',
                        help="Debug shows coordinate and site IDs in the "
                             "panel titles; Publication shows residue names")

    # --- Grid dimensions ---
    parser.add_argument('--plot-rows', type=int, default=21,
                        help="Number of rows in the overview plot grids "
                             "(more are added when the panels do not fit)")
    parser.add_argument('--plot-cols', type=int, default=5,
                        help="Number of columns in the overview plot grids")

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
                        help="Save protonation data as .npz files")
    parser.add_argument('--csv-output', type=str, default=None,
                        help="Directory for CSV export of bar-chart means and "
                             "convergence curves (omit to skip)")

    # --- Performance ---
    parser.add_argument('--threads', type=int, default=8,
                        help="Number of threads for parallel XVG loading")
    parser.add_argument('--xvg-rows', type=int, default=None,
                        help="Read at most this many data rows per XVG file. "
                             "This truncates the trajectories (a warning is "
                             "printed); use it only for quick tests. "
                             "Default: read everything")

    # --- Multi-chain ---
    parser.add_argument('--chains', nargs='+', default=None,
                        help="Chain identifiers for homomeric systems (e.g. A B)")

    # --- Profiling ---
    parser.add_argument('--profile', action='store_true',
                        help="Enable profiling with cProfile")

    # --- Version ---
    parser.add_argument('--version', action='version',
                        version=f"constant-ph-utils {__version__}")

    if argcomplete is not None:
        argcomplete.autocomplete(parser)

    args = parser.parse_args()

    if args.profile:
        profiler = cProfile.Profile()
        profiler.enable()
        main(args)
        profiler.disable()
        profiler.dump_stats('profile_results.prof')

        # Optionally, print the profiling results to a text file
        with open('profile_results.txt', 'w') as f:
            stats = pstats.Stats(profiler, stream=f)
            stats.sort_stats('cumulative')
            stats.print_stats()
    else:
        main(args)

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

    # Derive convergence prefix from MD paths
    CONVERG_PREFIX = "-".join([x.rstrip("/").split("/")[-2] for x in PATHS_MD])
    # Load lambda reference data
    lambda_ref = pd.read_csv(os.path.join(
        LAMBDAREF_PATH, 'lambdareference.dat'), sep=r'\s+', engine='python')

    if lambda_ref['chain'][0].endswith("xvg"):
        lambda_ref = lambda_ref.rename(
            columns={"chain": "coordinateFile", "coordinateFile": "chain"})

    # Create a mapping from coordinate IDs to lambda values
    coord2lambda_dict = parse_lambda_reference(
        os.path.join(LAMBDAREF_PATH, 'lambdareference.dat'))

    # Get the list of coordinate IDs
    coordids = list(coord2lambda_dict.keys())

    # Create an instance of XVGData for the directories
    xvg_data_list = []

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

        coordids_chain = {}
        for chain in CHAINS:
            coordids_chain[str(chain)] = [
                index+1 for index, row in lambda_ref_chains.get_group(str(chain)).iterrows()]

    # In case of single chain
    else:
        mapping = {}

    # Load XVGdata for each path and chain
    print("Loading XVG data", flush=True)

    for path in PATHS_MD:
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"Directory {path} does not exist. Please check the path and try again.")

        if CHAINS is not None:
            for chain in CHAINS:
                xvg_data_list.append(XVGData(path, coordids=coordids_chain[str(
                    chain)], num_rows=XVG_ROWS, num_threads=THREADS, verbose=VERBOSE))
        else:
            xvg_data_list.append(
                XVGData(path, coordids=coordids, num_rows=XVG_ROWS, num_threads=THREADS,
                        verbose=VERBOSE))

    # Get last time of MD1 for plotting time series
    time_MD1 = xvg_data_list[0][1][-1, 0]

    # In case we have replicas
    if RUN_TYPE == "Publication":
        time_MDs = []

        for data in xvg_data_list:
            try:
                time_MDs.append(data[1][-1, 0])
            except KeyError:
                continue
        # Find common minimal time across all simulations for convergence analysis
        min_time = min(time_MDs)

    # Overview lambda distributions
    print("Plotting lambda distributions", flush=True)

    i = 0
    for path in PATHS_MD:
        title = path.rstrip("/").split("/")[-2]
        if CHAINS is not None:
            for chain in lambda_ref_chains.groups.keys():
                lambda_hist = plot_lambda_hist(
                    xvg_data_list[i], coord2lambda_dict, lambda_ref, rows=PLOT_ROWS,
                    cols=PLOT_COLS, single_letter=SINGLE_LETTER)
                lambda_hist.savefig(os.path.join(
                    OUTPUT_DIR_PLOT, f"{title}_{chain}_histograms.png"))
                lambda_hist.close()
                i += 1
        else:
            lambda_hist = plot_lambda_hist(
                xvg_data_list[i], coord2lambda_dict, lambda_ref, rows=PLOT_ROWS,
                cols=PLOT_COLS,  single_letter=SINGLE_LETTER)
            lambda_hist.savefig(os.path.join(
                OUTPUT_DIR_PLOT, f"{title}_histograms.png"))
            lambda_hist.close()
            i += 1

    # Protonation fraction time series
    print("Plotting protonation time series", flush=True)

    i = 0
    for path in PATHS_MD:
        title = path.rstrip("/").split("/")[-2]
        if CHAINS is not None:
            for chain in CHAINS:
                proton_ts = plot_protonation_timeseries(
                    time_MD1, xvg_data_list[i], coord2lambda_dict, lambda_ref,
                    rows=PLOT_ROWS, single_letter=SINGLE_LETTER,
                    csv_output=CSV_OUTPUT, csv_label=f"{title}_{chain}")
                proton_ts.savefig(os.path.join(
                    OUTPUT_DIR_PLOT, f"{title}_{chain}_timeseries.png"))
                proton_ts.close()
                i += 1
        else:
            proton_ts = plot_protonation_timeseries(
                time_MD1, xvg_data_list[i], coord2lambda_dict, lambda_ref,
                rows=PLOT_ROWS, single_letter=SINGLE_LETTER,
                csv_output=CSV_OUTPUT)
            proton_ts.savefig(os.path.join(
                OUTPUT_DIR_PLOT, f"{title}_timeseries.png"))
            proton_ts.close()
            i += 1

    if RUN_TYPE == "Publication":     # In case we have replicas

        # ## Protonation convergence
        print("Plotting protonation convergence", flush=True)

        proton_conv = plot_protonation_convergence(
            PATHS_MD, min_time, xvg_data_list, coord2lambda_dict, lambda_ref,
            chain_mapping=mapping, rows=PLOT_ROWS, quality=PLOT_TYPE,
            single_letter=SINGLE_LETTER, csv_output=CSV_OUTPUT)
        proton_conv.savefig(os.path.join(
            OUTPUT_DIR_PLOT, f"{CONVERG_PREFIX}_convergence.png"), dpi=300)
        proton_conv.close('all')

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

            for res_id in RES_IDS:
                res_coord = resid2coordid(res_id, lambda_ref)
                res_conv = single_residue_convergence(
                    res_coord, xvg_data_list, min_time, lambda_ref, chain_mapping=mapping, single_letter=SINGLE_LETTER)
                res_conv.savefig(os.path.join(
                    OUTPUT_DIR_PLOT, f"Res_{res_id}.png"), dpi=300)
                res_conv.close()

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
                        help="Debug shows coord IDs in titles; "
                             "Publication shows residue names")

    # --- Grid dimensions ---
    parser.add_argument('--plot-rows', type=int, default=21,
                        help="Number of rows in the overview plot grids")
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

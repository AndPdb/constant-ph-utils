"""
Plotting functions for constant-ph-utils.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from analyses import *
import copy
from collections import OrderedDict


def _display_resname(resname, single_letter=False):
    """Clean residue name for publication labels: strip trailing T, HSP -> HIS, title case.
    If single_letter=True, convert to one-letter amino acid code.
    """
    name = resname.rstrip("T")
    if name == "HSP":
        name = "HIS"
    name = name[0] + name[1:].lower()

    if single_letter:
        one_letter_map = {
            "Arg": "R",
            "Lys": "K",
            "Glu": "E",
            "Asp": "D",
            "His": "H",
        }
        return one_letter_map.get(name, name)

    return name


def _group_coordids_by_resname(coordids, lambda_ref):
    """Group coordids by their three-letter residue name.

    Returns an OrderedDict: {resname: [coordid, ...]} preserving
    the order in which each residue type first appears.
    """
    groups = OrderedDict()
    for cid in coordids:
        resname = lambda_ref.iloc[cid - 1]["resname"]
        groups.setdefault(resname, []).append(cid)
    return groups


def _write_fraction_csv(group_data, path):
    """One row per residue: mean, SE, and each replica's value."""
    n_rep = max((len(r) for _, _, _, reps in group_data.values()
                 for r in reps), default=0)
    rows = []
    for resname, (labels, avgs, ses, reps) in group_data.items():
        for resid, avg, se, rep in zip(labels, avgs, ses, reps):
            row = {"resname": resname, "resid": int(resid),
                   "prot_avg": avg, "prot_se": se}
            for k in range(n_rep):
                row[f"replica_{k+1}"] = rep[k] if k < len(rep) else np.nan
            rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)


def plot_lambda_hist(xvg_data, coord2lambda_dict, lambda_ref, rows=20, cols=5,
                     quality='Debug', single_letter=False):
    """Plot histogram of lambda values"""
    # Set up the grid size
    # Create a figure with subplots
    # Adjusted figure size for 5x20 layout
    fig, axes = plt.subplots(rows, cols, figsize=(15, 40))
    coordid = xvg_data.coordids[0]
    # Create a copy of the coordid list to iterate through
    index_coordid = copy.deepcopy(xvg_data.coordids[0])

    # Generate and plot data for each subplot
    if quality == 'Debug':
        fig.suptitle(xvg_data.analysis_dir, fontsize=16,
                     y=0.995)  # Moved suptitle up
    elif quality == 'Publication':
        fig.suptitle("Lambda distributions", fontsize=16,
                     y=0.995)  # Moved suptitle up

    # Adjust layout to leave space for suptitle
    fig.tight_layout(rect=[0, 0, 1, 0.99], pad=2.0)

    for i in range(rows):
        for j in range(cols):
            index = coordid - index_coordid

            if index < len(xvg_data.coordids):
                ax = axes[i, j]
                data = xvg_data[coordid]
                ax.hist(data[:, 1], bins=500)
                ax.set_xlim(-0.125, 1.125)

                # Decide whether to use residue name or coordid in title
                if quality == 'Debug':
                    ax.set_title(
                        f'coord_{coordid}-lambda_{coord2lambda_dict[coordid]}')
                elif quality == 'Publication':
                    rn = _display_resname(
                        lambda_ref.iloc[coordid-1]["resname"], single_letter)
                    ax.set_title(f'{rn}{lambda_ref.iloc[coordid-1]["resid"]}')
            else:
                continue

            coordid += 1

    for ax in axes.flat[coordid-1:]:
        ax.remove()

# Show the plot
    return plt


def plot_protonation_timeseries(time, xvg_data, coord2lambda_dict, lambda_ref, rows=20,
                                cols=5, quality='Debug', npz_output=False, single_letter=False,
                                csv_output=None, csv_label=None):
    """"Plot protonation time-series"""
    # Set up the grid size
    # Create a figure with subplots
    # Adjusted figure size for 5x20 layout
    fig, axes = plt.subplots(rows, cols, figsize=(15, 40))

    coordid = xvg_data.coordids[0]
    index_coordid = copy.deepcopy(xvg_data.coordids[0])
    prv_resid = 0
    plot_points = 2000
    csv_frames = []

    # Generate and plot data for each subplot
    if quality == 'Debug':
        fig.suptitle(xvg_data.analysis_dir, fontsize=16,
                     y=0.995)  # Moved suptitle up
    elif quality == 'Publication':
        fig.suptitle("Protonation time-series", fontsize=16,
                     y=0.995)  # Moved suptitle up

    # Adjust layout to leave space for suptitle
    fig.tight_layout(rect=[0, 0, 1, 0.99], pad=2.0)

    for i in range(rows):
        for j in range(cols):
            index = coordid - index_coordid

            if index < len(xvg_data.coordids):
                ax = axes[i, j]

                if lambda_ref.iloc[index]['resname'] == "HSPT":  # If histidine
                    # If this is histidine lambda1
                    if lambda_ref.iloc[index]['resid'] != prv_resid:

                        coordids = [coordid, coordid+1, coordid+2]

                        res_prot_ts = get_histidine_protonation_timeseries(
                            coordids, xvg_data)

                        prv_resid = lambda_ref.iloc[index]['resid']
                    else:
                        res_prot_ts = get_histidine_protonation_timeseries(
                            coordids, xvg_data)

                else:
                    res_prot_ts = get_protonation_timeseries(
                        coordid, xvg_data)

                if npz_output:
                    # Save output in npz file named after the residue
                    resname = lambda_ref.iloc[index]['resname']
                    resid = lambda_ref.iloc[index]['resid']
                    np.savez(
                        f"{xvg_data.analysis_dir}/{resname}_{resid}_protonation_timeseries.npz",
                          res_prot_ts=res_prot_ts)

                stride = max(1, len(res_prot_ts) // plot_points)
                xs = np.arange(0, len(res_prot_ts), stride)

                if csv_output:
                    csv_frames.append(pd.DataFrame({
                        "resname": lambda_ref.iloc[index]['resname'],
                        "resid": lambda_ref.iloc[index]['resid'],
                        "frame": xs,
                        "prot_fraction": res_prot_ts[::stride]}))

                ax.plot(xs, res_prot_ts[::stride], label="MD1")
                ax.set_ylim(-0.1, 1.1)

                # Set xticks and labels aaccording to the simulation time
                length = round(time/10000)*10000
                xticks = np.arange(0, length, length/3)
                xticks = np.round(xticks/10000)*10000
                xticks = np.concatenate((xticks, [length]))
                ax.set_xticks(xticks.astype(int))
                ax.set_xticklabels((xticks/1000).astype(int))

                if quality == 'Debug':
                    ax.set_title(
                        f'coord_{coordid}-lambda_{coord2lambda_dict[coordid]}')
                elif quality == 'Publication':
                    rn = _display_resname(
                        lambda_ref.iloc[coordid-1]["resname"], single_letter)
                    ax.set_title(f'{rn}{lambda_ref.iloc[coordid-1]["resid"]}')

            else:
                continue

            coordid += 1

    for ax in axes.flat[coordid-1:]:
        ax.remove()

    if csv_output and csv_frames:
        os.makedirs(csv_output, exist_ok=True)
        if csv_label is None:
            parts = xvg_data.analysis_dir.rstrip("/").split("/")
            csv_label = parts[-2] if len(parts) > 1 else (parts[-1] or "MD")
        pd.concat(csv_frames, ignore_index=True).to_csv(
            os.path.join(csv_output, f"{csv_label}_protonation_timeseries.csv"),
            index=False)

    return plt


def plot_protonation_convergence(PATH_ANALYSIS, time, xvg_data_list: List[XVGData],
                                 coord2lambda_dict, lambda_ref, chain_mapping={},
                                 rows=20, cols=5, quality='Debug', single_letter=False,
                                 csv_output=None):
    """Plot protonation avg and standard error time-series."""
    # Set up the grid size
    # Create a figure with subplots
    # Adjusted figure size for 5x20 layout
    fig, axes = plt.subplots(rows, cols, figsize=(15, 40))
    dimensions = len(xvg_data_list[0].coordids)
    coordid = 1
    prv_resid = 0
    plot_points = 2000
    csv_frames = []

    # Generate and plot data for each subplot
    if quality == 'Debug':
        fig.suptitle(PATH_ANALYSIS, fontsize=16, y=0.995)  # Moved suptitle up
    elif quality == 'Publication':
        fig.suptitle("Protonation convergence", fontsize=16,
                     y=0.995)  # Moved suptitle up

    # Adjust layout to leave space for suptitle
    fig.tight_layout(rect=[0, 0, 1, 0.99], pad=2.0)
    length = round(time/10000)*10000
    xticks = np.arange(0, length, length/3)
    xticks = np.round(xticks/10000)*10000
    xticks = np.concatenate((xticks, [length]))

    for i in range(rows):
        for j in range(cols):
            list_residues = []

            index = coordid-1

            if index < dimensions:
                ax = axes[i, j]

                if lambda_ref.iloc[index]['resname'] == "HSPT":  # If histidine
                    # If this is histidine lambda1
                    if lambda_ref.iloc[index]['resid'] != prv_resid:

                        coordids = [coordid, coordid+1, coordid+2]

                        for xvg_data in xvg_data_list:
                            list_residues.append(get_histidine_protonation_timeseries(
                                coordids, xvg_data, chain_mapping))

                        prv_resid = lambda_ref.iloc[index]['resid']
                    else:
                        for xvg_data in xvg_data_list:
                            list_residues.append(get_histidine_protonation_timeseries(
                                coordids, xvg_data, chain_mapping))
                else:
                    for xvg_data in xvg_data_list:
                        list_residues.append(get_protonation_timeseries(
                            coordid, xvg_data, chain_mapping))
                # Drop chains/replicas with no data for this coordinate
                list_residues = [r for r in list_residues if len(r) > 0]
                min_length = min(map(len, list_residues))
                total_protarray = np.vstack(
                    [res_array[:min_length] for res_array in list_residues])
                total_protonse = np.std(
                    total_protarray, axis=0, ddof=1) / np.sqrt(len(total_protarray))

                total_protmean = np.mean(total_protarray, axis=0)

                # Draw at most `plot_points` vertices per panel. x stays in
                # frame units, so the tick positions below remain valid.
                stride = max(1, min_length // plot_points)
                xs = np.arange(0, min_length, stride)

                if csv_output:
                    csv_frames.append(pd.DataFrame({
                        "resname": lambda_ref.iloc[index]['resname'],
                        "resid": lambda_ref.iloc[index]['resid'],
                        "frame": xs,
                        "prot_mean": total_protmean[::stride],
                        "prot_se": total_protonse[::stride]}))
                    
                ax.plot(xs, total_protmean[::stride])
                ax.fill_between(xs,
                                (total_protmean - total_protonse)[::stride],
                                (total_protmean + total_protonse)[::stride],
                                alpha=0.5)

                # Set xticks and labels according to the simulation time

                ax.set_xticks(xticks.astype(int))
                ax.set_xticklabels((xticks/1000).astype(int))

                ax.set_ylim(-0.1, 1.1)

                # Decide whether to use residue name or coordid in title
                if quality == 'Debug':
                    ax.set_title(
                        f'coord_{coordid}-lambda_{coord2lambda_dict[coordid]}')
                elif quality == 'Publication':
                    rn = _display_resname(
                        lambda_ref.iloc[coordid-1]["resname"], single_letter)
                    ax.set_title(f'{rn}{lambda_ref.iloc[coordid-1]["resid"]}')

            else:
                continue

            coordid += 1

    for ax in axes.flat[coordid-1:]:
        ax.remove()

    if csv_output and csv_frames:
        os.makedirs(csv_output, exist_ok=True)
        pd.concat(csv_frames, ignore_index=True).to_csv(
            os.path.join(csv_output, "protonation_convergence.csv"),
            index=False)

    return plt


def plot_protonation_fraction(xvg_data_list: List[XVGData], lambda_ref,
                              chain_mapping={}, npz_output=False, single_letter=False,
                              max_bars_per_subplot=25, show_replicas=True, csv_output=None):
    """Plot protonation fractions, one figure per residue type.
    All residues of the same type are shown as bars on a single axis.
    """
    all_coordids = list(range(1, len(xvg_data_list[0].coordids) + 1))
    groups = _group_coordids_by_resname(all_coordids, lambda_ref)

    if npz_output:
        npz_dir = "npz_protfrac"
        if not os.path.exists(npz_dir):
            os.makedirs(npz_dir)

    # Collect per-group data first so we can size the figure
    group_data = OrderedDict()  # {resname: (labels, avgs, ses, reps)}
    for resname, cids in groups.items():
        labels = []
        avgs = []
        ses = []
        reps = []

        prv_resid = 0
        seen_resids = set()

        for coordid in cids:
            index = coordid - 1
            resid = lambda_ref.iloc[index]['resid']

            if lambda_ref.iloc[index]['resname'] == "HSPT":
                if resid in seen_resids:
                    continue
                seen_resids.add(resid)
                if resid != prv_resid:
                    hist_coordids = [coordid, coordid + 1, coordid + 2]
                    prv_resid = resid
                proton_avg, proton_se = get_histidine_statistics(
                    hist_coordids, xvg_data_list, chain_mapping)
                proton_reps = get_histidine_replica_fractions(
                    hist_coordids, xvg_data_list, chain_mapping)
            else:
                proton_avg, deproton_avg, proton_se, deproton_se = \
                    get_statistics(coordid, xvg_data_list, chain_mapping)
                proton_reps, _ = get_replica_fractions(
                    coordid, xvg_data_list, chain_mapping)

            labels.append(str(resid))
            avgs.append(proton_avg)
            ses.append(proton_se)
            reps.append(proton_reps)

            if npz_output:
                rn = lambda_ref.iloc[index]['resname']
                np.savez(f"{npz_dir}/{rn}_{resid}_protonation_fraction.npz",
                         res_prot_avg=proton_avg, res_prot_se=proton_se)

        group_data[resname] = (labels, avgs, ses, reps)

        if csv_output:
            os.makedirs(csv_output, exist_ok=True)
            _write_fraction_csv(group_data, os.path.join(
                                csv_output, "protonation_fractions.csv"))

    # --- Layout: bin-pack groups into rows so small groups share a line ---
    # Split large groups into chunks so no subplot has more than max_bars_per_subplot bars
    groups_list = []

    for rn, (lbl, avg, se, rep) in group_data.items():
        n = len(lbl)
        if n <= max_bars_per_subplot:
            groups_list.append((rn, lbl, avg, se, rep))
        else:
            for i in range(0, n, max_bars_per_subplot):
                groups_list.append((rn, lbl[i:i+max_bars_per_subplot],
                                    avg[i:i+max_bars_per_subplot],
                                    se[i:i+max_bars_per_subplot],
                                    rep[i:i+max_bars_per_subplot]))

    max_slots = max(len(g[1]) for g in groups_list)

    # each element: list of (resname, labels, avgs, ses, reps)
    layout_rows = []
    current_row = []
    current_slots = 0
    for g in groups_list:
        n_bars = len(g[1])
        if current_slots + n_bars > max_slots and current_row:
            layout_rows.append(current_row)
            current_row = [g]
            current_slots = n_bars
        else:
            current_row.append(g)
            current_slots += n_bars
    if current_row:
        layout_rows.append(current_row)

    # --- Figure dimensions (publication-ready) ---
    fig_width = 180 / 25.4       # mm → inches
    max_fig_height = 170 / 25.4      # mm → inches
    row_height = 2.2             # inches per row (including labels + padding)
    rows_per_figure = max(1, int(max_fig_height / row_height))

    # --- Group rows so that no residue type is split across figures ---
    # 1. Find the row-span of each residue type
    resname_spans = {}
    for i, row in enumerate(layout_rows):
        for g in row:
            rn = g[0]
            if rn not in resname_spans:
                resname_spans[rn] = [i, i]
            else:
                resname_spans[rn][1] = i

    # 2. Merge overlapping spans (e.g. ASP rows 0-1 + ARG rows 1-2 → block 0-2)
    spans = sorted(resname_spans.values())
    merged_blocks = [spans[0]]
    for start, end in spans[1:]:
        if start <= merged_blocks[-1][1]:
            merged_blocks[-1][1] = max(merged_blocks[-1][1], end)
        else:
            merged_blocks.append([start, end])

    # 3. Pack merged blocks into figures, never splitting a block
    figure_pages = []
    current_page = []
    current_row_count = 0
    for start, end in merged_blocks:
        block_rows = layout_rows[start:end + 1]
        block_size = len(block_rows)
        if current_row_count + block_size <= rows_per_figure:
            current_page.extend(block_rows)
            current_row_count += block_size
        else:
            if current_page:
                figure_pages.append(current_page)
            current_page = list(block_rows)
            current_row_count = block_size
    if current_page:
        figure_pages.append(current_page)

    # --- Render each figure page ---
    figures = []
    bar_color = "#4472C4"
    bar_width = 0.5
    dot_color = "#333333"
    dot_spread = 0.12
    y_top = 1.15
    label_pad = 5

    for fig_rows in figure_pages:
        n_fig_rows = len(fig_rows)

        fig_height = min(max_fig_height, n_fig_rows * row_height)
        fig = plt.figure(figsize=(fig_width, fig_height))
        outer_gs = GridSpec(n_fig_rows, 1, figure=fig, hspace=0.55,
                            top=1.0 - 0.02, bottom=0.08)

        for row_idx, row_groups in enumerate(fig_rows):
            # Width ratios proportional to bar count → equal physical bar width
            width_ratios = [len(g[1]) + 1 for g in row_groups]
            # Make the gap between subplots match the gap between bars within a subplot
            avg_data_range = np.mean(width_ratios)
            wspace = (1.0 - bar_width) / avg_data_range
            inner_gs = outer_gs[row_idx].subgridspec(
                1, len(row_groups), width_ratios=width_ratios, wspace=wspace)

            for col_idx, (resname, labels, avgs, ses, reps) in enumerate(row_groups):
                ax = fig.add_subplot(inner_gs[0, col_idx])
                n = len(avgs)
                x = np.arange(n)
                bars = ax.bar(x, avgs, yerr=ses, capsize=3, width=bar_width,
                              color=bar_color, edgecolor=bar_color,
                              error_kw=dict(lw=0.8, capthick=0.8))

                # Per-replica averages as a dot plot on top of each bar
                dot_top = np.full(n, -np.inf)
                if show_replicas:
                    dot_x, dot_y = [], []
                    for i_bar, (xi, rep_vals) in enumerate(zip(x, reps)):
                        rep_vals = np.asarray(rep_vals, dtype=float)
                        rep_vals = rep_vals[np.isfinite(rep_vals)]   # undefined replicas: no dot
                        if rep_vals.size == 0:
                            continue
                        offsets = (np.linspace(-dot_spread, dot_spread, rep_vals.size)
                                   if rep_vals.size > 1 else np.zeros(1))
                        dot_x.extend(xi + offsets)
                        dot_y.extend(rep_vals)
                        dot_top[i_bar] = rep_vals.max()
                    ax.scatter(dot_x, dot_y, s=6, facecolors='white',
                               edgecolors=dot_color, linewidths=0.5, zorder=5)

                # Keep bar_label where nothing is in the way; re-anchor to the
                # top dot only on the bars where the label would overlap it
                cap = np.asarray(avgs, dtype=float) + \
                    np.nan_to_num(np.asarray(ses, dtype=float))
                ax_pts = ax.get_window_extent().height * 72.0 / fig.dpi
                pts_per_unit = ax_pts / y_top
                r_pts = np.sqrt(6.0 / np.pi)
                clash = (dot_top - cap) * pts_per_unit + r_pts > label_pad

                ax.bar_label(bars,
                             labels=["" if c else f"{a:.2f}"
                                     for a, c in zip(avgs, clash)],
                             padding=label_pad, fontsize=6)
                for xi, a, t, c in zip(x, avgs, dot_top, clash):
                    if c:
                        ax.annotate(f"{a:.2f}", (xi, t),
                                    textcoords="offset points",
                                    xytext=(0, label_pad),
                                    ha="center", va="bottom", fontsize=6)

                display_name = _display_resname(resname, single_letter)
                res_labels = [f"{display_name}{lid}" for lid in labels]
                ax.set_xticks(x)
                ax.set_xticklabels(res_labels, fontsize=8,
                                   rotation=45, ha='right')
                ax.set_xlim(-1.0, n)
                ax.set_ylim(0.0, y_top)
                ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                ax.tick_params(axis='both', which='both', labelsize=8)

                # Only leftmost axis in each row gets the y-label
                if col_idx == 0:
                    ax.set_ylabel("Protonation Fraction", fontsize=9)
                else:
                    ax.set_yticklabels([])

        figures.append(fig)

    return figures


def single_residue_convergence(coordid, xvg_data_list: List[XVGData], time, lambda_ref,
                               chain_mapping={}, single_letter=True):
    """THIS WORKS ONLY FOR NON HISTIDINES! Plot convergence of single residue."""

    res_fractions = []

    display_name = _display_resname(
        lambda_ref.iloc[coordid-1]["resname"], single_letter)
    display_id = lambda_ref.iloc[coordid-1]["resid"]
    for xvg_data in xvg_data_list:
        res_fractions.append(get_protonation_timeseries(
            coordid, xvg_data, chain_mapping=chain_mapping))

    # Drop chains/replicas with no data for this coordinate
    res_fractions = [r for r in res_fractions if len(r) > 0]
    if not res_fractions:
        raise ValueError(
            f"No data for residue {display_name}{display_id} (coord {coordid}) "
            f"in any replica or chain.")
    min_length = min(map(len, res_fractions))

    total_protarray = np.vstack(
        [res_frac[:min_length] for res_frac in res_fractions])

    total_protonse = np.std(total_protarray, axis=0, ddof=1) / \
        np.sqrt(len(total_protarray))

    plt.plot(np.mean(total_protarray, axis=0),
             label=f'{display_name}{display_id}')
    plt.fill_between(np.arange(len(total_protarray[0, :])), np.mean(
        total_protarray, axis=0) - total_protonse, np.mean(total_protarray, axis=0) + total_protonse, alpha=0.5)

    length = round(time/10000)*10000
    xticks = np.arange(0, length, length/3)
    xticks = np.round(xticks/10000)*10000
    xticks = np.concatenate((xticks, [length]))
    title = f"Convergence {display_name}{display_id}"

    plt.xticks(xticks.astype(int), (xticks/1000).astype(int))
    plt.ylim(0, 1.1)
    plt.ylabel("Protonation fraction")
    plt.xlabel("Time (ns)")
    plt.legend()
    plt.title(title)

    return plt

"""
constant-ph-utils: analysis and plotting for GROMACS constant-pH MD simulations.

Copyright (C) 2026  Andrea Pasquadibisceglie
Contact: https://orcid.org/0000-0002-1630-6982

This program is free software: you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free Software
Foundation, either version 3 of the License, or (at your option) any later
version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.  See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with
this program.  If not, see <https://www.gnu.org/licenses/>.
"""

__version__ = "0.1.0"

from dataclasses import dataclass, field
import numpy as np
import pandas as pd
import operator
import os
from typing import Dict, Tuple, List, Optional
from concurrent.futures import ProcessPoolExecutor, as_completed


def load_xvg(filepath: str, max_rows: Optional[int] = None) -> Tuple[np.ndarray, bool]:
    """
    Read the time (ps) and lambda columns of a ``gmx cphmd`` XVG file.

    Lines starting with '#' or '@' and blank lines are skipped. Any malformed
    data line raises a ValueError that names the file.

    Args:
        filepath: Path to the XVG file.
        max_rows: Optional cap on the number of data rows read. None reads the
            whole file.

    Returns:
        (data, truncated): an (n, 2) float64 array of (time, lambda), and
        whether the file had more than ``max_rows`` data rows.
    """
    try:
        # Read one row beyond the cap so that truncation can be detected.
        data = np.loadtxt(filepath, comments=('#', '@'), usecols=(0, 1), ndmin=2,
                          max_rows=None if max_rows is None else max_rows + 1)
    except ValueError as err:
        raise ValueError(f"{filepath}: cannot parse XVG data ({err})") from err
    truncated = max_rows is not None and len(data) > max_rows
    if truncated:
        data = data[:max_rows]
    return data, truncated


def _load_for_pool(filepath: str, coord_id: int,
                   max_rows: Optional[int]) -> Tuple[int, np.ndarray, bool]:
    """ProcessPoolExecutor worker: load one coordinate file."""
    data, truncated = load_xvg(filepath, max_rows)
    return coord_id, data, truncated


@dataclass
class XVGData:
    """
    Lambda-coordinate data of one MD directory (``cphmd-coord-N.xvg`` files),
    loaded in parallel and indexed by coordinate id.

    Args:
        analysis_dir: Directory containing the ``cphmd-coord-N.xvg`` files.
        coordids: Coordinate ids to load. Every file must exist.
        num_rows: Optional cap on the data rows read per file (truncates the
            trajectory; a warning is printed when it does). None reads all.
        num_threads: Number of worker processes used for loading.
        verbose: Print each file path as it is queued.
    """

    analysis_dir: str
    coordids: List[int] = field(default_factory=list)
    num_rows: Optional[int] = None
    num_threads: int = 2
    verbose: bool = False
    data: Dict[int, np.ndarray] = field(
        default_factory=dict, init=False, repr=False)

    def __post_init__(self):
        # safe place to call the loader after the instance exists
        self.load_all_data()

    def _path(self, coord_id: int) -> str:
        return os.path.join(self.analysis_dir, f"cphmd-coord-{coord_id}.xvg")

    def load_all_data(self):
        """
        Load every requested coordinate file into memory.

        Raises:
            FileNotFoundError: if any requested file is missing.
            ValueError: if a file cannot be parsed, or if the coordinates of
                this directory do not share the same time column.
        """
        missing = [self._path(cid) for cid in self.coordids
                   if not os.path.exists(self._path(cid))]
        if missing:
            shown = "\n  ".join(missing[:10])
            more = f"\n  ... and {len(missing) - 10} more" if len(missing) > 10 else ""
            raise FileNotFoundError(
                f"{len(missing)} lambda-coordinate file(s) missing in "
                f"{self.analysis_dir}:\n  {shown}{more}\n"
                f"(gmx cphmd writes one cphmd-coord-N.xvg per coordinate only "
                f"with -numplot 1)")

        truncated = []
        with ProcessPoolExecutor(max_workers=self.num_threads) as executor:
            futures_dict = {}

            for coord_id in self.coordids:
                coord_xvg_path = self._path(coord_id)
                if self.verbose:
                    print(coord_xvg_path, flush=True)
                future = executor.submit(
                    _load_for_pool, coord_xvg_path, coord_id, self.num_rows)
                futures_dict[future] = coord_id

            # Process results as they complete
            for future in as_completed(futures_dict):
                coord_id, arr, was_truncated = future.result()
                self.data[coord_id] = arr
                if was_truncated:
                    truncated.append(coord_id)

        if truncated:
            t_last = self.data[truncated[0]][-1, 0]
            print(f"Warning: --xvg-rows {self.num_rows} truncated "
                  f"{len(truncated)} file(s) in {self.analysis_dir}; only "
                  f"t <= {t_last:g} ps is analysed.", flush=True)

        self._check_consistent()

    def _check_consistent(self):
        """All coordinates of one simulation must share the same time column."""
        if not self.data:
            return

        def span(t):
            return f"t = {t[0]:g}..{t[-1]:g} ps" if len(t) else "no data"

        ref_id = min(self.data)
        ref_time = self.data[ref_id][:, 0]
        for coord_id, arr in self.data.items():
            if len(arr) != len(ref_time) or not np.array_equal(arr[:, 0], ref_time):
                raise ValueError(
                    f"{self.analysis_dir}: cphmd-coord-{coord_id}.xvg has "
                    f"{len(arr)} frames ({span(arr[:, 0])}) but "
                    f"cphmd-coord-{ref_id}.xvg has {len(ref_time)} frames "
                    f"({span(ref_time)}). All coordinates of one simulation "
                    f"must share the same time column.")

    def __getitem__(self, coord_id: int) -> np.ndarray:
        """Return the (n, 2) array of (time, lambda) for a coordinate id."""
        return self.data[operator.index(coord_id)]

    def __len__(self) -> int:
        """Returns the number of loaded coordinate files."""
        return len(self.data)

    def __contains__(self, coord_id: int) -> bool:
        """Check if a coordinate ID exists in the loaded data."""
        return coord_id in self.data


def calculate_fractions(array_xvg: np.ndarray) -> Tuple[float, float]:
    """
    Calculates protonation and deprotonation fractions from the given data.
    """
    # Identify protonated and deprotonated states based on a threshold
    prot = array_xvg[:, 1] < 0.2
    deprot = array_xvg[:, 1] > 0.8

    # Calculate total number of frames in protonated or deprotonated states
    total = prot.sum() + deprot.sum()

    # Handle the case where there are no protonated or deprotonated frames
    if total == 0:
        return 0.0, 0.0

    # Calculate fractions
    prot_frac = prot.sum() / total
    deprot_frac = deprot.sum() / total
    return prot_frac, deprot_frac


def get_replica_fractions(coord_id: int, xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[List[float], List[float]]:
    """
    Per-replica protonation/deprotonation fractions for a single coordinate.
    One value per XVGData in xvg_data_list (replicas without data are skipped).
    """
    prot_fractions = []
    deprot_fractions = []

    for xvg_data in xvg_data_list:
        try:
            array_xvg = xvg_data[coord_id]
        except KeyError:
            try:
                array_xvg = xvg_data[chain_mapping[coord_id]]
            except KeyError:
                continue

        if array_xvg.size > 0:
            prot_frac, deprot_frac = calculate_fractions(array_xvg)
            prot_fractions.append(prot_frac)
            deprot_fractions.append(deprot_frac)

    return prot_fractions, deprot_fractions


def get_statistics(coord_id: int, xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float, float, float]:
    """
    Reads XVG files from replicas and computes statistics on protonation fractions.
    Returns averages and standard errors for protonation and deprotonation.
    """
    prot_fractions, deprot_fractions = get_replica_fractions(
        coord_id, xvg_data_list, chain_mapping)

    # Calculate average and standard error for protonation and deprotonation
    prot_avg = np.mean(prot_fractions)
    deprot_avg = np.mean(deprot_fractions)
    # ddof=1 use N-1 in the denominator
    prot_se = np.std(prot_fractions, ddof=1) / np.sqrt(len(prot_fractions))
    deprot_se = np.std(deprot_fractions, ddof=1) / \
        np.sqrt(len(deprot_fractions))
    return prot_avg, deprot_avg, prot_se, deprot_se


def get_protonation_timeseries(coord_id: int, xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """
    Computes the protonation fraction time series for the given coord_id.
    """

    try:
        array_xvg = xvg_data[coord_id]
    except KeyError:
        try:
            array_xvg = xvg_data[chain_mapping[coord_id]]
        except KeyError:
            # Coordinate absent here and with no cross-chain equivalent
            # (residue present in one chain only): no data to contribute.
            return np.array([])
        
    # Identify protonated and deprotonated states
    prot = array_xvg[:, 1] < 0.2
    deprot = array_xvg[:, 1] > 0.8
    # Calculate cumulative sums of protonated and deprotonated states
    prot_cumsum = np.cumsum(prot)
    deprot_cumsum = np.cumsum(deprot)
    total_cumsum = prot_cumsum + deprot_cumsum
    # Calculate the protonation fraction time series
    return prot_cumsum / total_cumsum


def calculate_histidine_fractions(array_xvgs: List[np.ndarray]) -> float:
    """
    Calculates the protonation fraction for histidine states.

    Args:
        array_xvgs: A list of three NumPy arrays, each representing a different histidine state (HSP, HSD, HSE).

    Returns:
        The protonation fraction of the histidine residue.
    """

    # Sum the number of neutral (nde) and protonated (npr) states
    nde = np.sum(array_xvgs[1][:, 1] > 0.8) + np.sum(array_xvgs[2][:, 1] > 0.8)
    npr = np.sum(array_xvgs[0][:, 1] > 0.8)

    # Calculate the protonation fraction
    prot_frac = npr / (nde + npr)

    return prot_frac


def get_histidine_replica_fractions(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> List[float]:
    """Per-replica protonation fraction for a histidine (3-coordinate group)."""
    prot_fractions = []

    # Iterate over directories (replicas)
    for xvg_data in xvg_data_list:
        # Read XVG data for each histidine coordinate
        try:
            histidine_data = [xvg_data[coord_id] for coord_id in coord_ids]
        except KeyError:
            # If any coordinate is missing, skip this replica
            histidine_data = [xvg_data[chain_mapping[coord_id]]
                              for coord_id in coord_ids]
        # Calculate the protonation fraction for this replica
        prot_fractions.append(calculate_histidine_fractions(histidine_data))

    return prot_fractions


def get_histidine_statistics(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float]:
    """
    Reads XVG files for histidines and computes statistics on protonation fractions.
    """
    prot_fractions = get_histidine_replica_fractions(
        coord_ids, xvg_data_list, chain_mapping)
    # Calculate average and standard error for protonation
    prot_avg = np.mean(prot_fractions)
    prot_se = np.std(prot_fractions, ddof=1) / np.sqrt(len(prot_fractions))
    return prot_avg, prot_se


def get_histidine_protonation_timeseries(coord_ids: List[int], xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """
    Computes the time series of protonation fractions for histidines.

    Args:
        coord_ids: A list of coordinate IDs for the histidine residues.
        xvg_data: The XVGData object containing the XVG data.

    Returns:
        A NumPy array representing the protonation fraction time series for the histidine residue.
    """

    # Read XVG data for each histidine coordinate
    try:
        xvg_his_dict = {cid: xvg_data[cid] for cid in coord_ids}
    except KeyError:
        coord_ids = [chain_mapping[cid] for cid in coord_ids]
        xvg_his_dict = {cid: xvg_data[cid] for cid in coord_ids}

    # Identify protonated and deprotonated states for each time step
    # If the first coordinate (HSP) is > 0.8, it's protonated
    protonated_states = xvg_his_dict[coord_ids[0]][:, 1] > 0.8
    # If either HSD or HSE is > 0.8, it's deprotonated
    deprotonated_states = np.any(
        [xvg_his_dict[cid][:, 1] > 0.8 for cid in coord_ids[1:]], axis=0)

    # Calculate cumulative sums of protonated and deprotonated states over time
    prot_cumsum = np.cumsum(protonated_states)
    deprot_cumsum = np.cumsum(deprotonated_states)

    # Calculate the protonation fraction time series, handling potential division by zero
    protonation_timeseries = prot_cumsum / (prot_cumsum + deprot_cumsum)

    return protonation_timeseries


def parse_lambda_reference(lambda_reference_path: str) -> Dict[int, int]:
    """
    Parses the lambda reference file and returns a dictionary mapping coord_id to lambda_id.
    """
    # Initialize a dictionary to store the mapping
    coord_to_lambda = {}
    # Read the lambda reference file
    with open(lambda_reference_path, "r") as file:
        coord_id = 0
        lambda_id = 0
        for line in file:
            # Skip header lines
            if line.startswith("resname"):
                continue
            # Increment coord_id and lambda_id. Count HIS states only once.
            if line[5] != "1":
                coord_id += 1
            else:
                lambda_id += 1
                coord_id += 1
            # Add the mapping to the dictionary
            coord_to_lambda[coord_id] = lambda_id
    return coord_to_lambda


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

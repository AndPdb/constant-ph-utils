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


#: Multistate (three-coordinate) histidine group names written by phbuilder:
#: CHARMM36 (HSPT) and Amber ff14SB (HIPT).
HISTIDINE_GROUPS = ("HSPT", "HIPT")
#: Charge-buffer group name (phbuilder >= 1.5 lists it as the last row).
BUFFER_GROUP = "BUF"


def read_lambda_reference(path: str) -> pd.DataFrame:
    """
    Read ``lambdareference.dat`` (written by phbuilder), once, into a table.

    One row per lambda coordinate. Row i (1-based) is coordinate i, i.e. the
    file ``cphmd-coord-i.xvg``. Returned columns:

    - resname, resid (int), chain (str), coordinateFile;
    - state: the 2nd column (headed 'coord#' or 'state#' depending on the
      phbuilder version), i.e. the state number 1..k of a multistate residue;
    - coord: the coordinate id (row number, 1-based).

    Old phbuilder versions write nothing for an empty chain identifier, which
    shifts the coordinate file into the 'chain' column; such rows are repaired
    (chain = ''). Trailing charge-buffer rows (resname BUF, phbuilder >= 1.5)
    are not titratable sites and are dropped with a note.

    Raises:
        ValueError: on missing columns, non-integer state or resid values, or a
            coordinateFile whose number does not match its row.
    """
    ref = pd.read_csv(path, sep=r"\s+", dtype=str, keep_default_na=False)
    if (len(ref.columns) < 5 or
            not {"resname", "resid", "chain", "coordinateFile"} <= set(ref.columns)):
        raise ValueError(
            f"{path}: expected the columns 'resname coord#|state# resid chain "
            f"coordinateFile', found {list(ref.columns)}.")
    ref = ref.rename(columns={ref.columns[1]: "state"})

    # Rows written with an empty chain: the file name landed in 'chain'.
    shifted = ref["chain"].str.endswith(".xvg") & (ref["coordinateFile"] == "")
    ref.loc[shifted, "coordinateFile"] = ref.loc[shifted, "chain"]
    ref.loc[shifted, "chain"] = ""

    ref["coord"] = np.arange(1, len(ref) + 1)
    file_num = pd.to_numeric(
        ref["coordinateFile"].str.extract(r"-(\d+)\.xvg$")[0], errors="coerce")
    bad = file_num.ne(ref["coord"])
    if bad.any():
        rows = ", ".join(f"row {c}: {f!r}" for c, f in
                         zip(ref.loc[bad, "coord"][:5], ref.loc[bad, "coordinateFile"][:5]))
        raise ValueError(
            f"{path}: the coordinate file of row i must be '...-i.xvg' ({rows}).")

    # Charge-buffer coordinates (phbuilder >= 1.5) are not titratable sites.
    is_buf = ref["resname"] == BUFFER_GROUP
    if is_buf.any():
        n_sites = len(ref) - int(is_buf.sum())
        if is_buf.iloc[:n_sites].any():
            raise ValueError(
                f"{path}: charge-buffer (BUF) rows must come after every "
                f"titratable residue.")
        print(f"Note: ignoring charge-buffer coordinate(s) "
              f"{', '.join(map(str, ref.loc[is_buf, 'coord']))} (BUF) "
              f"listed in {path}.", flush=True)
        ref = ref.loc[~is_buf].reset_index(drop=True)

    for col in ("state", "resid"):
        not_int = ~ref[col].str.fullmatch(r"-?\d+")
        if not_int.any():
            examples = ", ".join(f"row {c}: {v!r}" for c, v in
                                 zip(ref.loc[not_int, "coord"][:5], ref.loc[not_int, col][:5]))
            raise ValueError(
                f"{path}: column '{col}' must hold integers ({examples}). "
                f"Residue numbers with insertion codes are not supported.")
        ref[col] = ref[col].astype(np.int64)
    return ref


@dataclass(frozen=True)
class Site:
    """
    One titratable site: a residue and its lambda coordinate(s).

    Attributes:
        index: 0-based position of the site in the table.
        chain, resid, resname: identity of the residue.
        coords: coordinate ids of states 1..k, in state order. Single-site
            groups have one coordinate (lambda = 0 protonated, 1 deprotonated);
            a multistate histidine has three, one per state, and state 1 is
            the doubly protonated form.
    """
    index: int
    chain: str
    resid: int
    resname: str
    coords: Tuple[int, ...]

    @property
    def multistate(self) -> bool:
        return len(self.coords) > 1


def build_sites(ref: pd.DataFrame) -> List[Site]:
    """
    Group the rows of a lambda-reference table into titratable sites.

    A site starts at every row with state 1; the following rows with states
    2..k of the same residue (same chain, resid and resname) are its other
    multistate coordinates.

    Raises:
        ValueError: if states are not consecutive 1..k rows of one residue, if a
            multistate group is not a histidine (HSPT/HIPT), or if the same
            residue appears twice (e.g. several chains written with an empty
            chain identifier).
    """
    groups = []          # [(chain, resid, resname), [coords]]
    for row in ref.itertuples(index=False):
        key = (row.chain, int(row.resid), row.resname)
        if row.state == 1:
            groups.append((key, [int(row.coord)]))
        elif groups and groups[-1][0] == key and row.state == len(groups[-1][1]) + 1:
            groups[-1][1].append(int(row.coord))
        else:
            raise ValueError(
                f"lambdareference.dat row {row.coord}: {row.resname} {row.resid} "
                f"(chain {row.chain!r}) has state {row.state}, which does not "
                f"continue the preceding residue. The states of a multistate "
                f"residue must be consecutive rows numbered 1..k.")

    sites, seen = [], {}
    for index, ((chain, resid, resname), coords) in enumerate(groups):
        if len(coords) > 1 and resname not in HISTIDINE_GROUPS:
            raise ValueError(
                f"{resname} {resid} (chain {chain!r}) has {len(coords)} states; "
                f"only histidine ({'/'.join(HISTIDINE_GROUPS)}) multistate groups "
                f"are supported.")
        if (chain, resid, resname) in seen:
            raise ValueError(
                f"{resname} {resid} (chain {chain!r}) appears twice in the "
                f"lambda-reference table (coordinates {seen[(chain, resid, resname)]} "
                f"and {coords[0]}). If the system has several chains, the table "
                f"needs distinct chain identifiers.")
        seen[(chain, resid, resname)] = coords[0]
        sites.append(Site(index, chain, resid, resname, tuple(coords)))
    return sites


def lambda_ids(sites: List[Site]) -> Dict[int, int]:
    """Map each coordinate id to its 1-based site ('lambda') number."""
    return {coord: site.index + 1 for site in sites for coord in site.coords}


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

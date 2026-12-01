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


#: Single-site groups: lambda below this is protonated (Aho et al. 2022, eq 18).
PROT_BELOW = 0.2
#: Single-site groups: lambda above this is deprotonated; for a multistate
#: group, a state is "on" when its lambda is above this (eq 19).
DEPROT_ABOVE = 0.8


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
    prot = array_xvg[:, 1] < PROT_BELOW
    deprot = array_xvg[:, 1] > DEPROT_ABOVE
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
            the neutral tautomers, whose identity (HSD or HSE) depends on the
            force field.

    Returns:
        The protonated fraction, or NaN when no state is ever "on".
    """
    npr = np.sum(array_xvgs[0][:, 1] > DEPROT_ABOVE)
    nde = sum(np.sum(a[:, 1] > DEPROT_ABOVE) for a in array_xvgs[1:])
    if npr + nde == 0:
        return float("nan")
    return npr / (nde + npr)


def _site_coords(site) -> Tuple[int, ...]:
    """Coordinate ids of states 1..k of a Site (or of a sequence of ids)."""
    return tuple(getattr(site, "coords", site))


def site_frame_counts(site, xvg_data) -> Tuple[np.ndarray, np.ndarray]:
    """
    Per-frame (protonated, deprotonated) counts of a site in one replica.

    Single-site groups: lambda < 0.2 / lambda > 0.8 (eq 18). Multistate
    groups: state 1 "on" / number of states 2..k "on" (eq 19). Fractions and
    time series both derive from these counts, so the last point of a time
    series always equals the fraction.

    Args:
        site: a Site, or the coordinate ids of its states 1..k.
        xvg_data: the replica's XVGData, or any mapping coord id -> (n, 2) array.
    """
    coords = _site_coords(site)
    if len(coords) == 1:
        lam = xvg_data[coords[0]][:, 1]
        return (lam < PROT_BELOW).astype(np.int64), (lam > DEPROT_ABOVE).astype(np.int64)
    prot = (xvg_data[coords[0]][:, 1] > DEPROT_ABOVE).astype(np.int64)
    deprot = sum((xvg_data[c][:, 1] > DEPROT_ABOVE).astype(np.int64) for c in coords[1:])
    return prot, deprot


def site_fraction(site, xvg_data) -> float:
    """Protonated fraction of a site in one replica (NaN if no frame is assigned)."""
    coords = _site_coords(site)
    if len(coords) == 1:
        return calculate_fractions(xvg_data[coords[0]])[0]
    return calculate_histidine_fractions([xvg_data[c] for c in coords])


def site_timeseries(site, xvg_data) -> Tuple[np.ndarray, np.ndarray]:
    """
    Running protonated fraction of a site in one replica.

    Returns:
        (time in ps, fraction of the assigned frames up to each frame); the
        fraction is NaN until the first assigned frame.
    """
    coords = _site_coords(site)
    prot, deprot = site_frame_counts(coords, xvg_data)
    p, d = np.cumsum(prot), np.cumsum(deprot)
    total = p + d
    frac = np.divide(p, total, out=np.full(total.shape, np.nan), where=total > 0)
    return xvg_data[coords[0]][:, 0], frac


def mean_se(values) -> Tuple[float, float, int]:
    """
    Mean and standard error over replicas, skipping undefined (NaN) values.

    Returns:
        (mean, std(ddof=1) / sqrt(n), n). The SE is NaN when n < 2, and the
        mean when n == 0.
    """
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    n = int(v.size)
    if n == 0:
        return float("nan"), float("nan"), 0
    se = np.std(v, ddof=1) / np.sqrt(n) if n >= 2 else float("nan")
    return np.mean(v), se, n


def _lookup(coord_id: int, xvg_data: XVGData, chain_mapping) -> Optional[np.ndarray]:
    """The coordinate's data in this XVGData, else its chain-mapped equivalent, else None."""
    try:
        return xvg_data[coord_id]
    except KeyError:
        try:
            return xvg_data[chain_mapping[coord_id]]
        except KeyError:
            return None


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


def get_histidine_replica_fractions(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> List[float]:
    """Per-replica protonated fraction of a multistate histidine (NaN if undefined)."""
    return [site_fraction(coord_ids, _histidine_arrays(coord_ids, xvg_data, chain_mapping))
            for xvg_data in xvg_data_list]


def get_histidine_statistics(coord_ids: List[int], xvg_data_list: List[XVGData], chain_mapping={}) -> Tuple[float, float]:
    """Mean and standard error over replicas of a histidine's protonated fraction."""
    prot_avg, prot_se, _ = mean_se(
        get_histidine_replica_fractions(coord_ids, xvg_data_list, chain_mapping))
    return prot_avg, prot_se


def get_histidine_protonation_timeseries(coord_ids: List[int], xvg_data: XVGData, chain_mapping={}) -> np.ndarray:
    """Running protonated fraction of a multistate histidine in one replica."""
    return site_timeseries(coord_ids, _histidine_arrays(coord_ids, xvg_data, chain_mapping))[1]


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

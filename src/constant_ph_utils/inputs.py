"""
Reading the inputs: the λ-coordinate XVG files of each replica, written by
``gmx cphmd -numplot 1``, and phbuilder's ``lambdareference.dat``.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import operator
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
import warnings
from dataclasses import InitVar, dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

__all__ = ["load_xvg", "XVGData", "BUFFER_GROUP", "read_lambda_reference"]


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
    Lambda-coordinate data of one MD directory (one XVG file per coordinate,
    as written by ``gmx cphmd -numplot 1``), loaded in parallel and indexed by
    coordinate id.

    Args:
        analysis_dir: Directory containing the XVG files.
        lambda_coords: Lambda-coordinate ids to load. Every file must exist.
            ``coordids``, the name before 0.4, still works but warns.
        num_rows: Optional cap on the data rows read per file (truncates the
            trajectory; a warning is printed when it does). None reads all.
        num_threads: Number of worker processes used for loading.
        verbose: Print each file path as it is queued.
        filenames: Optional file name of each coordinate (the coordinateFile
            column of lambdareference.dat). The file of coordinate N is the
            first that exists of: this name, cphmd-coord-N.xvg (gmx cphmd's
            default) and lambda-coord-N.xvg (``gmx cphmd -o lambda.xvg``, as
            in phbuilder 1.5's instructions).
    """

    analysis_dir: str
    lambda_coords: List[int] = field(default_factory=list)
    num_rows: Optional[int] = None
    num_threads: int = 2
    verbose: bool = False
    filenames: Optional[Dict[int, str]] = None
    coordids: InitVar[Optional[List[int]]] = None      # name before 0.4; warns
    data: Dict[int, np.ndarray] = field(
        default_factory=dict, init=False, repr=False)

    def __post_init__(self, coordids=None):
        if coordids is not None:
            warnings.warn("XVGData(coordids=...) is deprecated and will be removed in 0.5; "
                          "use XVGData(lambda_coords=...).", FutureWarning, stacklevel=3)
            if not self.lambda_coords:
                self.lambda_coords = list(coordids)
        # safe place to call the loader after the instance exists
        self.load_all_data()

    def _candidates(self, coord_id: int) -> List[str]:
        names = []
        if self.filenames and coord_id in self.filenames:
            names.append(os.path.basename(str(self.filenames[coord_id])))
        for default in (f"cphmd-coord-{coord_id}.xvg", f"lambda-coord-{coord_id}.xvg"):
            if default not in names:
                names.append(default)
        return [os.path.join(self.analysis_dir, n) for n in names]

    def _path(self, coord_id: int) -> str:
        """The coordinate's file: the first candidate that exists, else the first."""
        candidates = self._candidates(coord_id)
        return next((c for c in candidates if os.path.exists(c)), candidates[0])

    def load_all_data(self):
        """
        Load every requested coordinate file into memory.

        Raises:
            FileNotFoundError: if any requested file is missing.
            ValueError: if a file cannot be parsed, or if the coordinates of
                this directory do not share the same time column.
        """
        missing = [self._path(cid) for cid in self.lambda_coords
                   if not os.path.exists(self._path(cid))]
        if missing:
            shown = "\n  ".join(missing[:10])
            more = f"\n  ... and {len(missing) - 10} more" if len(missing) > 10 else ""
            raise FileNotFoundError(
                f"{len(missing)} lambda-coordinate file(s) missing in "
                f"{self.analysis_dir}:\n  {shown}{more}\n"
                f"(gmx cphmd writes one file per coordinate only with -numplot 1; "
                f"the names are taken from the coordinateFile column of "
                f"lambdareference.dat, or else cphmd-coord-N.xvg / lambda-coord-N.xvg)")

        truncated = []
        with ProcessPoolExecutor(max_workers=self.num_threads) as executor:
            futures_dict = {}

            for coord_id in self.lambda_coords:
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
                    f"{self.analysis_dir}: {os.path.basename(self._path(coord_id))} has "
                    f"{len(arr)} frames ({span(arr[:, 0])}) but "
                    f"{os.path.basename(self._path(ref_id))} has {len(ref_time)} frames "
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


#: Charge-buffer group name (phbuilder >= 1.5 lists it as the last row).
BUFFER_GROUP = "BUF"

# Residue names and chain identifiers become parts of output file names (the
# NPZ files of export): nothing in them may lead a file out of its folder.
_NOT_IN_FILE_NAMES = ("/", "\\", "..")


def _leaves_folder(name: str) -> bool:
    """True if ``name``, used in a file name, could lead it out of its folder."""
    return any(text in name for text in _NOT_IN_FILE_NAMES)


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
    (chain = ''). phbuilder >= 1.5 writes '_' instead, read as '' too. Trailing charge-buffer rows (resname BUF, phbuilder >= 1.5)
    are not titratable sites and are dropped with a note.

    Raises:
        ValueError: on missing columns, non-integer state or resid values, a
            coordinateFile whose number does not match its row, or a resname or
            chain holding '/', '\\' or '..' (they become parts of output file
            names).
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
    # phbuilder >= 1.5 writes '_' for an empty chain identifier
    ref.loc[ref["chain"] == "_", "chain"] = ""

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

    for col in ("resname", "chain"):
        unsafe = ref[col].map(_leaves_folder)
        if unsafe.any():
            examples = ", ".join(f"row {c}: {v!r}" for c, v in
                                 zip(ref.loc[unsafe, "coord"][:5], ref.loc[unsafe, col][:5]))
            raise ValueError(
                f"{path}: column '{col}' must not contain '/', '\\' or '..', as it "
                f"becomes part of output file names ({examples}).")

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

"""
The GROMACS λ potentials themselves, compiled from their C++ source, for the
audit of constant_ph_utils.potentials (tests/test_audit_potentials.py).

``tests/gromacs/constant_ph_potentials.cpp`` holds an unmodified copy of
lines 85-365 of ``src/gromacs/applied_forces/constant_ph/constant_ph.cpp`` of
the GROMACS constant-pH source (dwpPotential, pHPotential, init_lambda_dwp),
with a main() that prints their results. This module compiles it with the
system C++ compiler and runs it; the tables in ``tests/gromacs/`` are its
output, so that the audit also runs where no compiler is installed.

Regenerate the tables (after a change of the copy or of the grids below):

    python -m tests.gromacs_harness

The copy is compiled with ``-O2 -ffp-contract=off``: no fused multiply-add
(FMA, a*b + c rounded once), which some processors and compiler settings
would use and which changes the double-well parameters of GROMACS itself by up
to 5e-5 (relative), its energies by up to 7.5e-4 kJ/mol. The reference is the
plain build.

Copyright (C) 2026  Andrea Pasquadibisceglie
Licensed under GPL-3.0-or-later; see LICENSE for the full text.
"""

import hashlib
import shutil
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent / "gromacs"
SOURCE = HERE / "constant_ph_potentials.cpp"
PARAMETERS_TABLE = HERE / "double_well_parameters.txt"
ENERGIES_TABLE = HERE / "energies.txt"
FLAGS = ["-O2", "-ffp-contract=off", "-std=c++14"]

#: md5 of constant_ph.cpp of the GROMACS constant-pH source the copy was taken
#: from, and of its lines 85-365 (the VERBATIM block of the copy).
SOURCE_MD5 = "0f65934c5237b01226cce29b2918aaa4"
BLOCK_MD5 = "af7c03aed93b7256d2f0c3d2cba645dd"
BLOCK_LINES = (85, 365)
#: Where the GROMACS constant-pH source is in the zip archive of the
#: constantph repository (kept out of git in .context/).
ARCHIVE = Path(__file__).parent.parent / ".context" / "constantph-main.zip"
ARCHIVE_MEMBER = ("constantph-main/gromacs-constantph/src/gromacs/applied_forces/"
                  "constant_ph/constant_ph.cpp")

#: The barriers (kJ/mol) of the parameter table: 0 to 40 every 0.25, and
#: values off that grid, around the 0.45 kJ/mol below which there is no well.
TABLE_BARRIERS = [i / 4 for i in range(161)] + [0.3, 0.44, 0.45, 0.46, 1.1, 3.33, 7.3, 13.37, 27.7]
#: The cases of the energy table: barrier, reference pKa, pH, temperature (K).
ENERGY_CASES = [(b, pka, ph, t) for b in (0.3, 2.5, 5.0, 7.5, 15.0, 40.0)
                for pka, ph, t in ((4.25, 6.0, 300.0), (9.5, 6.0, 310.0), (6.0, 6.0, 300.0))]
ENERGY_LAMBDAS = [round(-0.15 + 0.02 * i, 2) for i in range(66)]
PARAMETER_NAMES = ("s", "f", "st", "m", "a", "b", "k", "d")


def verbatim_block(text: str) -> str:
    """The lines of the copy between its VERBATIM markers."""
    lines = text.splitlines(keepends=True)
    start = next(i for i, line in enumerate(lines) if "VERBATIM BEGIN" in line)
    end = next(i for i, line in enumerate(lines) if "VERBATIM END" in line)
    return "".join(lines[start + 1:end])


def md5(text: str) -> str:
    return hashlib.md5(text.encode()).hexdigest()


def compiler():
    """The C++ compiler, or None."""
    return shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")


def build(folder: Path) -> Path:
    """Compile the copy into ``folder``; return the program."""
    program = Path(folder) / "constant_ph_potentials"
    subprocess.run([compiler(), *FLAGS, "-o", str(program), str(SOURCE)], check=True,
                   capture_output=True, text=True)
    return program


def _run(program: Path, args, folder: Path) -> str:
    # init_lambda_dwp writes lambda_dwp.dat in the working folder
    out = subprocess.run([str(program), *map(str, args)], cwd=folder, check=True,
                         capture_output=True, text=True)
    return out.stdout


def run_parameters(program: Path, barriers, folder: Path) -> np.ndarray:
    """One row per barrier: barrier s f st m a b k d, as GROMACS computes them (float32)."""
    text = _run(program, ["params", *barriers], folder)
    return np.loadtxt(text.splitlines(), dtype=np.float32, ndmin=2)


def run_energies(program: Path, case, lambdas, folder: Path) -> np.ndarray:
    """One row per λ: λ, dwpPotential, pHPotential (float32), for case = (barrier, pKa, pH, T)."""
    text = _run(program, ["energies", *case, *lambdas], folder)
    return np.loadtxt(text.splitlines(), dtype=np.float32, ndmin=2)


def parameters_text(program: Path, folder: Path) -> str:
    return _run(program, ["params", *TABLE_BARRIERS], folder)


def energies_text(program: Path, folder: Path) -> str:
    out = []
    for case in ENERGY_CASES:
        prefix = " ".join(f"{v:g}" for v in case)
        out += [f"{prefix} {line}\n" for line in
                _run(program, ["energies", *case, *ENERGY_LAMBDAS], folder).splitlines()]
    return "".join(out)


def _header(columns: str) -> str:
    return (f"# Output of tests/gromacs/constant_ph_potentials.cpp (GROMACS constant-pH\n"
            f"# constant_ph.cpp lines 85-365, md5 of the file {SOURCE_MD5}), compiled with\n"
            f"# {' '.join(FLAGS)}; made by python -m tests.gromacs_harness.\n"
            f"# {columns}\n")


PARAMETERS_COLUMNS = "barrier s f st m a b k d   (init_lambda_dwp; kJ/mol for barrier, k, d, f)"
ENERGIES_COLUMNS = ("barrier pKa pH T lambda dwpPotential pHPotential   "
                    "(kJ/mol, kJ/mol, K; the double well of init_lambda_dwp(barrier))")


def read_table(path: Path) -> np.ndarray:
    return np.loadtxt(path, dtype=np.float64, comments="#", ndmin=2)


def main():
    import tempfile
    if compiler() is None:
        raise SystemExit("no C++ compiler (g++, c++ or clang++) found")
    if md5(verbatim_block(SOURCE.read_text())) != BLOCK_MD5:
        raise SystemExit(f"{SOURCE} is no longer the verbatim GROMACS block")
    with tempfile.TemporaryDirectory() as folder:
        program = build(Path(folder))
        PARAMETERS_TABLE.write_text(_header(PARAMETERS_COLUMNS) + parameters_text(program, Path(folder)))
        ENERGIES_TABLE.write_text(_header(ENERGIES_COLUMNS) + energies_text(program, Path(folder)))
    print(f"wrote {PARAMETERS_TABLE} and {ENERGIES_TABLE}")


if __name__ == "__main__":
    main()

# Audit test suite

This folder holds the automated tests of constant-ph-utils. They check the
scientific results of the tool against an **independent re-implementation of
the published analysis** and against **synthetic data whose answers are known
exactly**. They also record every known bug as an executable specification
that must turn green when the bug is fixed.

The reference systems in [`reference_data/`](reference_data/) (see its README) are the
input data of the examples in the tool's README and [user guide](../docs/user-guide/README.md);
`reference_data/GTR1I_IF_cph6/` is also used here by the slow "golden" test,
which checks the tool's results on these real data against the independent
re-implementation.

## Symbols and abbreviations

These are used throughout this page; terms used only once are explained where
they appear.

| Symbol or abbreviation | Meaning |
|---|---|
| λ (lambda) | The λ coordinate of λ-dynamics, the constant-pH method of the molecular-dynamics program GROMACS. It moves between 0 (the protonated state) and 1 (the deprotonated state) for a single-site residue; a histidine has one λ per state. |
| Replica | An independent simulation of the same system. The synthetic systems and the reference system have three, in the folders `MD1`, `MD2` and `MD3` (MD: molecular dynamics). |
| x̄ | The average of a residue's protonated fraction over the replicas. |
| n, m | n: the number of replicas with a defined fraction; m: the same number for the chain-difference test. |
| SD, std, ddof | Standard deviation. std(ddof=1) is the standard deviation as NumPy (the numerical library for Python) computes it with n − 1 in the denominator: ddof ("delta degrees of freedom") is what NumPy subtracts from n. |
| SE | Standard error of the average over replicas: std(ddof=1)/√n. |
| t | Student's t factor t(0.975, n − 1): the 97.5th percentile of Student's t distribution with n − 1 degrees of freedom, so that x̄ ± t·SE is a 95 % confidence interval (a "95 % interval"). Where t is a time instead, the text says so. |
| τ (tau) | The integrated autocorrelation time ("memory time") of a site's protonation state in one replica. |
| NaN | "Not a number", an undefined value. |
| CLI | Command-line interface: the `cph-analysis` command. |
| API | Application programming interface: the Python functions and classes that a module offers. |
| CSV | Comma-separated values: the text tables that the tool writes. |
| NPZ | NumPy's archive of arrays (`.npz` files). |
| XVG | The text format of the plot files that GROMACS writes (`.xvg`, the format of the Grace plotting program), from which the λ values are read. |
| ns, ps | Nanoseconds, picoseconds. |
| pKa | The pH at which a site is half protonated (−log<sub>10</sub> of its acid dissociation constant); a group type's reference pKa is that of its model compound, a short peptide in water. |
| F01, C03, … | Identifiers (IDs) of the findings of the code review of December 2026 (see [Known bugs](#known-bugs)). |
| Spec | Specification: a test that asserts the correct behaviour, written to pin a known bug (see [Known bugs](#known-bugs)). |
| JCTC, LiveCoMS | The journals J. Chem. Theory Comput. (Journal of Chemical Theory and Computation) and Living Journal of Computational Molecular Science. |
| eq, §, SI | Equation, section and Supporting Information of the cited paper. |

## Running the tests

```bash
pip install -e ".[test]"                 # the package and pytest (or: pip install -r requirements-dev.txt)
pytest                                   # whole suite, a few minutes
pytest -m "not slow"                     # skip the slowest end-to-end runs
pytest tests/test_audit_cli.py -v        # one file, verbose
```

Run pytest, the Python test framework, from the repository root. It tests the
package in `../src/`, whether it is installed or not. No test output is written
inside the repository.
On GitHub, where the repository is hosted, the workflow
[`tests.yml`](../.github/workflows/tests.yml) runs the whole suite on every
pull request and push to the `main` branch: on Python 3.10 to 3.14, on
Python 3.10 with the oldest supported numpy, pandas and matplotlib (the
numerical, table and plotting libraries that the package needs), and on the
package built and installed from its wheel (the built package file), with
`src/` removed so that every import finds the installed copy. It also runs
pyflakes, a checker for unused imports and undefined names, which must report
nothing: `pip install pyflakes`, then `pyflakes src tests run.py`.
Synthetic inputs and the tool's outputs go to pytest's temporary directories
(`/tmp/pytest-of-<user>/`), which pytest cleans up automatically.

## How the tests work

Every audit test follows the same pattern:

```
synth.py      makes input data whose correct answer is known exactly
   │
   ├──► conftest.run_cli()   runs the real command line (cli.main) on it
   │          │
   │          ▼
   │     outputs.py          reads the CSVs / figures the tool wrote
   │          │
   └──► reference.py         computes the answer independently
              │
              ▼
        test compares: tool output == truth == reference
```

There are three independent sources of truth:
- the synthetic data's built-in answer;
- a separately written re-implementation of the published equations;
- the tool's own output.

When the tool agrees with both of the others, the agreement cannot be a
coincidence of shared code.

## Configuration

| File | Role |
|---|---|
| [`../pyproject.toml`](../pyproject.toml) | Configures pytest (`[tool.pytest.ini_options]`): see the options below; its `test` extra (an optional set of requirements) installs `pytest>=9.0.3`. |
| [`../requirements-dev.txt`](../requirements-dev.txt) | The runtime requirements plus `pytest>=9.0.3`, without installing the package. |
| [`__init__.py`](__init__.py) | Makes `tests` a package, so tests import helpers as `from tests.synth import …`. |

The pytest options:
- `testpaths = ["tests"]` makes a plain `pytest` look only here.
- `pythonpath = ["src", "."]` makes the package (`constant_ph_utils`) and the
  test helpers (`tests.*`) importable without installing anything.
- `xfail_strict = true` makes a test marked "expected to fail" that unexpectedly passes fail the suite (see [Known bugs](#known-bugs)).
- `--strict-markers` turns a misspelt marker (a pytest label on a test, such as
  `slow`) into an error.
- The `slow` marker labels the slowest runs: the end-to-end runs of
  `cph-analysis` and `cph-barrier` on the bundled reference data, and
  the bar-chart run with 80 lysines.

## Tooling

### [`synth.py`](synth.py): synthetic data with known answers

To check that the tool computes a fraction correctly, you need data where the
right fraction is already known.

**How a site's λ trajectory is built:**
1. Choose a protonated fraction *p*, at random or given by a `frac` function.
2. Split the frames into *n_p* protonated, *n_d* deprotonated and *n_un*
   unassigned frames (10 % by default), and shuffle them.
3. Turn each frame into λ values:
   - **single site:** protonated → λ ≈ 0, deprotonated → λ ≈ 1, unassigned → λ = 0.5;
   - **histidine (3 coordinates):** protonated → state 1 "on" (≈ 1, the others
     ≈ 0); deprotonated → state 2 *or* 3 on (a random tautomer, one of the two
     neutral forms of histidine); unassigned → all three at ⅓.
4. Add noise **clipped to ±0.05**, so no value comes near the 0.2 / 0.8
   thresholds. The classification, and therefore the truth `n_p / (n_p + n_d)`,
   is then exact, not approximate.
5. Make it realistic:
   - 20 % of the physical frames sit at λ ≈ −0.08 / 1.08, as in real λ-dynamics;
   - histidine noise is re-centred so that λ₁ + λ₂ + λ₃ = 1 (the λ of its
     states 1, 2 and 3), as GROMACS enforces;
   - values are rounded to 4 decimals, as the GROMACS command `gmx cphmd` writes them.
6. Optionally (`markov_tau`), let the protonated and deprotonated frames
   follow a two-state Markov chain (in which each frame's state depends only
   on the previous one) with a known autocorrelation time τ, instead
   of shuffling them, with the unassigned frames at random positions; the
   truth is then the fraction of the states drawn.
7. Optionally (for `--begin`), put `prefix_frames` frames all in one state
   before the others, for every site, and start each replica at its own time
   (`t_start`). The truth is the fraction of the frames after the prefix. The
   prefix is drawn after everything else, so the default data are unchanged.

**API:**
- `generate(rows, ...)` builds a system **in memory** and returns a `SynthData`:
  `rows`, `time`, `lam[replica][coord]` and `truth[(site, chain, replica)]`.
  - The truth is NaN for a replica with no assigned frame (`frac` returning `None`).
  - Generation options: replicas (three by default, see [Writing new tests](#writing-new-tests)),
    `n_frames` / `lengths`, `dt`, `frac`, `unassigned`, `seed`, `t_start`,
    `prefix_frames` / `prefix_state`, `markov_tau`.
- `write(data, root, ...)` writes a system in the layout produced by phbuilder
  (the tool that sets up GROMACS constant-pH simulations) plus
  `gmx cphmd -numplot 1`: `lambdareference.dat` and
  `<root>/<replica>/analysis/cphmd-coord-N.xvg`. Format options:
  - `header="state#"` (phbuilder ≥ 1.3);
  - `blank_chain=True` (old phbuilder);
  - `layout="flat"` (no `analysis/` subfolder);
  - `table_tail` (for example trailing blank lines, or a row for the charge
    buffer, the particles that keep the system neutral);
  - `file_prefix="lambda"` (XVG files named `lambda-coord-N.xvg`, as with phbuilder 1.5).

  Files are needed only by tests that drive the CLI or a file parser.
- `make_fixture(root, rows, ...)` is `write(generate(...))`. It returns a
  `Fixture`: in these tests, a fixture is a synthetic system written to disk.
- `basic_rows()` is the standard test protein: ASP, GLU, a 3-state His, LYS
  and ARG, that is, acids, bases and a multistate site.
- `table_rows()` returns the table rows in memory.
- `mdp_text(rows, ph=6.0, temperature=300.0, barrier=..., buffer=True)` returns the
  λ-dynamics part of an mdp file (the GROMACS run parameters) for those rows, as
  phbuilder writes it: one group type per residue name with the reference pKa
  of `REFERENCE_PKA`, one atom set per row in table order with its barrier
  (`barrier(i, row)`) and its index group `LAMBDA<n>`, and the charge buffer last.
- `structure_text(rows, beta, box)` returns a `.gro` structure (the GROMACS
  coordinate file) and its index file for those rows: each residue has the
  atoms N, CA, CB and CG, with its Cβ (CB, the first side-chain carbon) at
  `beta[i]`, and its index group `LAMBDA<n>` holds its CG.

### [`reference.py`](reference.py): the independent reference implementation

A deliberately simple, separately written version of the analysis. It imports
nothing from the tool, except, for the barrier estimate, the two λ potentials
of GROMACS (`constant_ph_utils.potentials`), which `test_audit_potentials.py`
checks against the GROMACS code itself. Its docstring states where each rule
comes from:

- **Published** (Aho et al., JCTC 2022, eqs 18–19; Buslaev et al., JCTC 2022,
  eqs 2–3):
  - strict thresholds: λ < 0.2 is protonated, λ > 0.8 is deprotonated, other frames are ignored;
  - histidine: the protonated fraction is N₁ / (N₁ + N₂ + N₃), with N₁, N₂ and
    N₃ the numbers of frames in which states 1, 2 and 3 are on, and state 1 the
    doubly protonated form.
- **From the official tutorial script** `analyze_titration.py` (and `get_s.py`
  of Buslaev et al., 2022): the fraction is computed per replica, then averaged
  without weights.
- **Published uncertainty:** SE = std(ddof=1)/√n over replicas, "the standard
  error of the mean for the different replicas" (Aho et al., JCTC 2022; also
  Aho, JCTC 2026), with 95 % intervals from Student's t coverage factor, the
  number of SEs on each side of the interval (Grossfield et al., LiveCoMS 2019, §7.2 and §7.5).
- **Project conventions:**
  - a replica without any assigned frame is skipped, and `n` is reported;
  - homomers (proteins made of identical chains) analysed with `--chains`
    (decided for version 0.2): the replica is the
    independent sample. Each replica's value is the mean of its chains, and mean
    and SE are taken over the replicas (n = replicas, n − 1 degrees of freedom),
    with the t intervals above;
  - a chain differs from the others when the paired differences over replicas
    (the chain minus the mean of the other chains) have a mean beyond
    t(0.975, m − 1)·SE and beyond 0.1 in fraction;
  - convergence is cut to the shortest replica;
  - `--begin T`: a replica's frames at times t with t − t₀ < T are dropped,
    t₀ being the time of its first frame and T the time given to `--begin`.

**Functions:**
- **Reading:**
  - `read_xvg` parses an XVG in plain Python, deliberately not with the tool's parser.
  - `read_table` handles both headers and blank-chain rows, skips charge-buffer
    (`BUF`) rows, and keeps each row's file name, which `analyse` reads.
  - `sites` groups table rows into sites (a new site starts at every state-1 row).
- **Per frame:** `frame_counts` returns per-frame protonated / deprotonated
  counts (for histidine, the number of states 2..k above 0.8, k being the last
  state, that is, N₂ + N₃).
  `counts`, `fraction` and `cumulative` are derived from it, so the end of a
  running average always equals the bar value. `fraction` is NaN when nothing is assigned.
- **Statistics:**
  - `mean_se` computes the mean ± std(ddof=1)/√n by hand.
  - `replica_level` averages the chains of each replica, then takes mean ± SE
    over the replicas, skipping NaN.
  - `chain_difference` runs the paired chain test; `t975` gives Student's t
    (exact for 1 and 2 degrees of freedom, 4-decimal table values otherwise).
  - `convergence` gives the mean and SE across replicas frame by frame, skipping
    replicas that are not yet defined, and also returns `n` per frame;
    `convergence_elapsed` aligns the replicas on the time elapsed since each
    start instead, by plain loops.
- **Whole system:** `analyse_arrays` (in memory) and `analyse` (from files) give, per
  `(chain, resname, resid)`: the replica fractions, cumulative series, mean, SE and `n`,
  and the fractions and mean with the cutoffs 0.1/0.9 (`log_odds_shift` gives the shift
  that these cutoffs cause in the log10 odds, log10(f / (1 − f)), of the fraction f).
  `analyse(begin_ps=...)` drops the start of each replica first.
- **Sampling checks of a residue:** `residue_checks` (per chain, the worst
  chain; limits of the chi-squared (χ²) distribution by hand) and
  `analyse_sampling` (every site and replica
  from the files).
- **Sampling inside one replica:** `states` and `tautomers` per frame,
  `autocovariance` by direct sums (`np.correlate`, not the
  fast Fourier transform, FFT), `tau_geyer`
  (initial positive and monotone sequences) and `tau_sokal` (automatic
  window) by plain loops, and `sampling`, every field of
  `ReplicaSampling` from its definition.
- **Barrier estimate:** `read_mdp_sites` reads the mdp file by hand;
  `OracleReference` integrates the reference site by the midpoint rule (the
  tool uses the trapezoid rule), a histidine by a direct sum over its plane
  (the tool convolves), and fits its tilts with SciPy's `root` (the tool:
  least squares); `barrier_check` reweights each replica, computes the
  allowances, the excess, the verdicts, the predictions and the reach by
  plain loops.

### [`outputs.py`](outputs.py): reading what the tool wrote

All knowledge of the CSV format lives here, so a format change only touches
this file. The formats of version 0.1 (`replica_<k>` columns, no chain), of
versions 0.2-0.3 (a `chain` column, replica columns named after the replicas,
`prot_avg`, `prot_se`, `n`) and of version 0.4 (`proton_avg`, `proton_se`,
`n_replicas`) are accepted. The oracle (`reference.py`, the source of the
expected answers) keeps its own names (`mean_se`, `coords`):
it is written independently of the tool.

- `read_fractions` reads `protonation_fractions.csv` into
  `{(chain|None, resname, resid): FractionRow(avg, se, replicas, n)}`. Per-replica
  columns are `replica_<k>`, `<label>` or `<label>_<chain>`; `NA`, `N/A`, `<NA>` and
  empty cells are undefined (NaN), and any other non-numeric cell raises.
- `find` looks a residue up with or without a chain column, and raises if the lookup is ambiguous.
- `count_rows` and `columns` inspect a CSV without interpreting it (for example to
  count duplicated rows, which `read_fractions` would reject).
- `read_series` reads the time-series and convergence CSVs. Identical repeated
  blocks (version 0.1 wrote each histidine three times) are collapsed;
  conflicting values for the same residue and frame raise.
- `tick_time_ns` returns the time (ns) that a figure's x-axis labels assign to
  a data point, by fitting tick labels against tick positions. It is used to
  check time axes. A panel whose labels are hidden by `sharex` is read through a
  visible panel sharing its axis; labels like `5 ns` are accepted, and labels
  relative to an offset (`+1e3`) are refused rather than misread.
- `histogram_total` returns the total count of the histogram drawn in a panel,
  whether its bins are separate bars or one step outline.
- `read_long` reads `protonation_fractions_long.csv`, indexed by residue,
  replica and chain; `read_flag` reads a flag column as True, False or None
  (an empty cell) and refuses anything else; `read_npz` reads an NPZ file
  without allowing pickled (serialized Python) objects.
- `bar_errors` returns every bar of a bar-chart page with its residue's tick
  label, its height and the two ends of its error bar (NaN where it has none).
- Every reader error is an `OutputFormatError`, deliberately **not** an
  `AssertionError`, so a broken reader can never pass for the expected failure
  of a known-bug test.

### [`conftest.py`](conftest.py): running the real program

**`run_cli(args, cwd)`** runs the command line exactly as `cph-analysis …`
would, but inside the test process, so the figures can be inspected afterwards:
- It calls `constant_ph_utils.cli.main(argv)` with the arguments as strings, so
  the **real argparse** (Python's command-line parser) is used (`sys.argv[0]` is `cph-analysis`, the program
  name in its messages).
- The working directory is `cwd`, and the **real worker processes** load the
  XVGs. The other ways to start the program, `python -m constant_ph_utils` and
  the checkout's `run.py`, are run as subprocesses by
  `test_entry_points_run_the_command_line`.
- **Figures:** every saved figure is recorded under its file name and really
  rendered. `render=False` skips drawing but still validates the format and
  writes an empty file, for large runs where only the numbers matter.
- **Output and warnings:** the standard output and error streams (stdout and
  stderr) are captured. Python warnings are
  captured in an isolated context, so the tool behaves like a fresh process and
  pytest's own `-W` options (warning filters) cannot change its behaviour. `logging` records also
  end up in `res.stderr`.
- **Exceptions:** any exception, or a non-zero `SystemExit`, is recorded rather
  than raised. `--help` / `--version` count as success.
- **Result:** a `Result` with `exc`, `tb`, `stdout`, `stderr`, `figures` and
  `warnings`. `res.check()` fails the test with the traceback if the run crashed.
- `main=` replaces the program's `main(argv)`; it is used to test the harness itself.

**Other helpers:**
- `known_bug(finding, expected)` and `no_crash(...)`: see [Known bugs](#known-bugs).
- `assert_user_error(res, match=...)`: the run must be rejected *cleanly*, with a
  `ValueError`, `FileNotFoundError` or non-zero `SystemExit` rather than a raw
  `KeyError`, `IndexError`, … crash. `match` (a regular expression, or regex) must appear in the
  message, so only the tool's own explanation counts. Any dedicated error class
  the tool introduces for bad input must therefore subclass `ValueError`.
- `cli_args(fx, ...)`: the standard argument list for a synthetic system. It
  uses small grids to keep runs fast, plus `--csv-output` and 2 threads.
- `make_run(name, build)` (a session fixture: a helper that pytest creates once
  per test run and passes to each test that names it): caches a CLI run so that several
  tests inspect it. It creates the `--dir-plot` directory, and refuses to reuse
  a name with a different `build` function.

### [`gromacs_harness.py`](gromacs_harness.py): the GROMACS code itself

`constant_ph_utils.potentials` translates two potentials of the constant-pH
build of GROMACS (the double well and the pH term) into Python. To check the
translation against the original rather than against a second translation,
[`gromacs/constant_ph_potentials.cpp`](gromacs/constant_ph_potentials.cpp)
holds an unmodified copy of the C++ functions (`constant_ph.cpp` lines
85-365 of GROMACS 2021-beta1 with the constant-pH code, commit `28807b1` of
<https://gitlab.com/gromacs-constantph/constantph>, under its GNU Lesser
General Public License, LGPL) between two `VERBATIM` markers, with a `main()`
that prints their results. This module:
- compiles the copy with the system C++ compiler (`g++`, `c++` or `clang++`),
  with `-O2 -ffp-contract=off`: no fused multiply-add (FMA, a·b + c rounded
  once), which changes GROMACS's own double well by up to 7.5e-4 kJ/mol
  (kilojoules per mole) between builds;
- runs it for parameters (`run_parameters`) or energies (`run_energies`);
- reads the two tables the copy wrote, kept in [`gromacs/`](gromacs/) so the
  audit also runs without a compiler: the double-well parameters for 0 to
  40 kJ/mol every 0.25 and nine barriers off that grid, and the energies at
  66 values of λ for 18 cases (barrier, reference pKa, pH, temperature);
- records the GROMACS version and commit, the address of the source file
  (`SOURCE_URL`), and the md5 checksums of that file and of the copied lines,
  so that anyone can download the file and check the copy by hand.

`python -m tests.gromacs_harness` rewrites the tables.

## Test files

| File | Tests | What it checks |
|---|---|---|
| [`test_harness.py`](test_harness.py) | 22 | **The tooling itself**, before anything is judged against it: see below. |
| [`test_audit_units.py`](test_audit_units.py) | 105 | **The science at function level**, on in-memory data: see below. |
| [`test_audit_sampling.py`](test_audit_sampling.py) | 25 | **Sampling inside one replica** (`constant_ph_utils.sampling`) and the sampling checks of each residue (`ResidueStats`), at function level: see below. |
| [`test_audit_cli.py`](test_audit_cli.py) | 49 | **End to end on synthetic systems**: see below. |
| [`test_audit_golden.py`](test_audit_golden.py) (`slow`) | 10 | **The reference system** `reference_data/GTR1I_IF_cph6/` (the plant transporter GTR1/NPF2.10 at pH 6: 85 λ coordinates, 77 sites, three replicas of about 564, 404 and 512 ns, a frame every 100 ps; see [`reference_data/README.md`](reference_data/README.md)): see below. |
| [`test_findings_loading.py`](test_findings_loading.py) | 8 | **Regression tests** (tests that keep a fixed bug from coming back) for the input-reading bugs F02–F07 and F53, all fixed (they started as `known_bug` specs: see [Known bugs](#known-bugs)). |
| [`test_findings_multichain.py`](test_findings_multichain.py) | 12 | **Regression tests** for the multi-chain bugs F09–F16, F20, F32 and C01, all fixed. |
| [`test_findings_histidine_stats.py`](test_findings_histidine_stats.py) | 5 | **Regression tests** for the histidine and statistics bugs F17–F19 and F25, all fixed. |
| [`test_findings_cli_plots.py`](test_findings_cli_plots.py) | 15 | **Regression tests** for the command-line and plot bugs F01, F28–F31, F34–F38, C03 and C04, all fixed. |
| [`test_audit_potentials.py`](test_audit_potentials.py) | 15 | **The λ potentials of GROMACS** (`constant_ph_utils.potentials`) against the GROMACS C++ code itself: see below. |
| [`test_audit_barrier.py`](test_audit_barrier.py) | 78 | **The λ double-well barrier estimate** (`cph-barrier`), at function level: see below. |
| [`test_audit_barrier_cli.py`](test_audit_barrier_cli.py) (5 `slow`) | 35 | **`cph-barrier` end to end**, on synthetic systems and on the reference system, and the two shortcuts that make it fast: see below. |
| [`test_audit_barrier_record.py`](test_audit_barrier_record.py) | 53 | **The barrier search across rounds** (`constant_ph_utils.barrier_record`), **the neighbours of every site** (`constant_ph_utils.neighbours`), and both through `cph-barrier --previous`: see below. |
| [`test_docs_terms.py`](test_docs_terms.py) | 105 | **The documents**: every Markdown document explains its abbreviations at their first use and writes out Latin abbreviations: see below. |

**`test_harness.py`** checks that:
- the reference implementation reproduces the synthetic truth exactly
  (fractions, cumulative series, mean, SE, `n`), in memory and through files
  (`coord#` / `state#` headers, blank chains, trailing blank lines, unequal
  lengths, a replica with no assigned frame);
- the synthetic λ stay far from the thresholds, include values beyond [0, 1],
  and histidine λ sum to 1;
- the reference's XVG reader equals `np.loadtxt`;
- hand-computed cases of the thresholds, eq 19, mean ± SE, the replica-level
  chain estimator, the chain-difference test, Student's t and convergence come
  out right;
- the CSV readers never hide data, and the figure readers (tick labels,
  histogram totals) read every way the figures can be drawn;
- the harness captures output, warnings and figures (also under `pytest -W error`),
  enforces the error contract and caches runs safely;
- a real Debug run works.

**`test_audit_units.py`** checks, through the tool's own functions:
- strict thresholds (exactly 0.2 and 0.8 are not assigned);
- `convergence_spread` accepting only `replicas` or `se`;
- the stricter cutoffs 0.1/0.9: frames at 0.15 or 0.85 counted only with
  0.2/0.8, a histidine state "on" above 0.9, invalid pairs refused; the
  average with them and the shift of log10 odds on a hand case, undefined at
  0 or 1 or without `residue_stats`;
- intermediate frames excluded and excursions beyond [0, 1] counted;
- `calculate_fractions` and `calculate_histidine_fractions` bit-identical to the truth and the reference;
- state 1 being the protonated histidine state;
- `XVGData` reading exactly what is in the files, under the file names of the
  table or the default ones (`cphmd-coord-N.xvg`, `lambda-coord-N.xvg`);
- `begin_ps` keeping the rows from the first frame at least `begin_ps` after
  the first one (row 1500 for 1.5 ns at 1 ps from a start at time t = 250 ps; 1501 for
  1500.5 ps), the same rows for every coordinate, after `num_rows`; a
  `begin_ps` beyond the end, negative or not finite refused;
- `xvg_time_span` giving the first and last times of the reference reader
  (long file, trailing blank lines, `max_rows`), and refusing a file without data;
- a phbuilder 1.5 table (`state#`, `_` for an empty chain, a `BUF` row);
- a residue name or chain holding `/`, `\` or `..` rejected when the table is
  read, and refused by the NPZ writers before they write anything;
- the replica names derived from the folders, and a folder given twice rejected;
- a replica name or pooled chain that would overwrite a column of
  `protonation_fractions.csv` (`n_replicas`, `dof`, `chain`, `proton_avg`, `A_avg`,
  `chains_differ`; a chain `proton`) refused, and ordinary names keeping every column;
- the plotting functions only draw: none writes a file;
- the replica statistics: Student's t,
  the 95 % interval clipped to [0, 1] with
  its flag (below 0, above 1, both, inside, SE 0, n = 1) and written to the
  NPZ files, chains averaged within each replica,
  undefined values left out, the chain-difference flag (two and three chains),
  and convergence on elapsed time for three replicas written at different
  spacing and starting at different times; with `begin_ps`, convergence
  counting from each replica's start (curves starting at `begin_ps`, a replica
  left out before its first frame kept) and the `frame` columns giving rows of
  the XVG files; `ConvergenceCurve` unpacking as before, with each replica's
  values at the points drawn averaging to `avg`, per chain too; a column per
  replica in `convergence_table`, refused for a label named like a column or
  for curves computed for other points;
- which residues of a homomer are pooled (`build_residues`, `chain_offsets`):
  pairing by residue identity with per-chain numbering offsets, residues
  missing from some chains, chains not listed, ties and invalid chain lists;
- residue labels, including the Amber force field's `ASHT`, `GLHT` and `HIPT` (Asp, Glu, His);
- each chain's own clipped interval (`chain_ci95_bounded`, NaN with one
  replica), bar charts refusing an unknown `error_bars`, one-replica bar
  charts (also per chain, with either `error_bars`) drawing no error bar under
  a caption that says why, and every public plotting name (constants
  included) resolving;
- the numbers that the reference manual derives from formulas: the coverage
  (how often the interval contains the true value)
  of x̄ ± 1 SE, ± 1 SD, ± 1.96 SE and ± t SE for 3, 5 and 10 replicas, the
  half-widths t / √n, and the share of λ between 0.2 and 0.8 of the GROMACS
  double well, the bias potential with two minima that GROMACS puts on λ
  (Aho et al. 2022, SI eq S1 and Table S1), with its pH step at 2a, a being a
  width parameter of the potential (Table S1);
- the package layout: each module imports only the modules before it
  (`inputs` → `potentials` → `residues` → `mdp` → `neighbours` → `protonation` →
  `sampling` → `stats` → `barrier` → `barrier_record` → `export` → `plotting` →
  `cli` → `barrier_cli`), and the analysis modules never import matplotlib;
- the coordinate-based functions of version 0.1, deprecated in version 0.2, are gone.
- the names deprecated in version 0.4 are gone: the renamed functions,
  classes and constants (from the package, from their module and from its
  `__all__`), `t_cdf`, the old attributes of `ResidueStats` and `Site`,
  `XVGData(coordids=...)` and the keywords `group=` and `groups=` (now a
  `TypeError`, as for any unknown keyword); unknown names still raise.

**`test_audit_sampling.py`** checks, through `constant_ph_utils.sampling`:
- hand-worked cases: states, changes skipping unassigned frames, the start
  state from the first assigned frame, time in each state with the last state
  carried, the longest stay, the halves; strict thresholds; a histidine's
  tautomer changes counted apart, and two states on unassigned; nothing
  defined without an assigned frame, and no τ without a change;
- changes at 100 ps: equal to all frames at 100-ps output, none for 50-ps
  stays at 1-ps output, undefined for 200-ps output;
- τ converted with the time per assigned frame (every other frame unassigned);
- τ of two-state Markov chains and of an AR(1) process (a first-order
  autoregressive process), whose τ is known
  exactly: within the sampling error over 1000 τ, biased low over 10 τ; a long
  Markov series marked reliable; a slow hidden conformational mode giving a τ
  over 20 times that of the flips, or a τ marked not reliable;
- the FFT autocovariance, Geyer's sequences and Sokal's window equal to the
  direct definitions of the reference;
- every field equal to the reference on three synthetic replicas with memory
  (`markov_tau`) and unassigned frames at 2 ps;
- `residue_sampling` as replicas × chains, with None as NaN and flags as 1/0;
- the sampling checks of a residue: `n_eff_replicas`, the effective number
  of independent samples behind the average (18 for 0.2, 0.4, 0.6,
  flagged; 72 for 0.3, 0.4, 0.5; undefined for identical values or one
  replica; the smaller of two chains); `slow_modes` on either side of the
  hand-computed χ² thresholds (2.9957 at n = 3, 2.3719 at n = 5), undefined
  when a replica has no τ, the worst of two chains; `never_left` keeping SE 0
  with the interval undefined and the exit rate 3 / T<sub>total</sub>,
  T<sub>total</sub> being the total time analysed; replicas that disagree
  without exchange, some replicas or one chain that never left, one change in
  every replica, a replica without assigned frames ignored; the largest
  half difference, unassigned share (and its limit) and stay; one replica or
  no sampling leaving the checks undefined; `residue_stats` attaching the
  sampling.

**`test_audit_barrier.py`** checks, through `constant_ph_utils.mdp`:
- the bundled `MD.mdp`: pH 6, 300 K, 77 titratable atom sets at 7.5 kJ/mol
  (kilojoules per mole) and the buffer last at 0; a histidine's three
  coordinates, reference pKa per state and initial λ; every site of
  `lambdareference.dat` matched to the atom set with its λ coordinates;
- synthetic mdp files (`synth.mdp_text`): coordinates numbered as GROMACS
  numbers them, a barrier per site, keys matched without regard to case or to
  `-` and `_`, comments, the first `ref-t`, and GROMACS's defaults (no barrier
  means 7.5, a buffer has 0, no number of states means 1);
- every error: λ-dynamics off, a missing pH, `ref-t` or reference pKa, an
  unknown group type, a wrong number of initial λ, a key given twice, two
  group types with one name, a value that is not a number; and sites that do
  not match the atom sets;
- `replace_barriers`: only the named atom sets' barrier values change, every
  other line stays byte for byte and reads back with the new barriers (also
  on the bundled `MD.mdp`); the key as written, spaces, a comment and CRLF
  line ends (Windows-style, carriage return and line feed) are kept; atom set
  1 is not atom set 10; a missing barrier line is added after its atom set;
  and its errors (an unknown atom set, an empty value, a barrier given twice).

and, through `constant_ph_utils.barrier.ReferenceSite` (the reference site:
the residue alone in water, its populations set by a tilt of each λ), that:
- a single-λ site's shares equal those of SciPy's adaptive quadrature (`quad`)
  within 1e-5 (relative), and a histidine's equal a plain sum over the plane
  where its three λ add up to 1, within 1e-4, each state summed over its own
  λ so that the cutoff falls on cell edges; the default grid gives the shares
  of a five times finer one within 1e-6;
- the fitted tilts give back the populations within 1e-8, for single-λ sites
  and histidines, from 50 % to 99.9 %; a histidine's first tilt is 0;
- a histidine's tilts matter only by their differences: adding the same
  amount to all three, up to 50 kJ/mol, changes no share;
- the shares quoted in the documents hold: 16.9 % and 29.9 % unassigned for
  the double well alone at 7.5 and 5.0 kJ/mol, 13.8 % for a Glu at 50 % at
  pH 4.5 but 3.9 % at pH 6, 1 to 2.5 % for a histidine at pH 6; the share
  falls with the barrier and with the distance of the pKa from the pH;
- stricter cutoffs leave more unassigned; populations of any scale are
  normalised and clipped to [1e-4, 1 − 1e-4]; and every error.

and, through `constant_ph_utils.barrier.reweight` (a replica reweighted to
other barriers), that:
- 200 000 frames drawn at random (fixed seeds) from the exact density of the
  reference site at 7.5 kJ/mol, reweighted to 10, 15 and 20, give its
  unassigned share and populations at those barriers within four standard
  errors (from the Kish effective frames), for a Glu at pH 4.5 and 6, a Lys
  and a histidine; kish_neff is 1 at 7.5 and falls above it;
- the negative control: weights from the double well alone, without the pH
  term, put the populations at 15 kJ/mol more than six standard errors off,
  for a Glu at pH 6 and a histidine at pH 8 (400 000 frames);
- at the simulated barrier the shares are plain counts; a state no frame has
  gets population 0, and a replica with no assigned frame NaN;
- `site_clean_states` keeps a histidine's tautomers apart (state k − 1 when
  λ_k alone is above 0.8) and, on every site of MD1–MD3, agrees with
  `site_frame_counts` and `site_states`; `reweight_site` equals `reweight` on
  the replica's λ and states; and every error.

and, through the check, K and the predictions (`barrier.check_site`,
`calibrate_k`, `predict_barrier`), on hand-computed cases, that:
- the allowance is max(floor, K × reference share);
- the excess weights replicas equally and its standard error is s/√n over
  replicas, at one barrier or several; an excess of 2.5 standard errors is
  clear at 90 % (t = 1.886) but borderline at 95 % (t = 2.920);
- each limit of the healthy filter excludes a site, as do a histidine and a
  single replica;
- K equals exp(median + 1.645 × 1.4826 × MAD) of the log ratios by hand, is
  not moved by one outlier, lies within 5 % of the known 95 % point of 2000
  log-normal ratios, and is the same with the same seed; it stops with fewer
  than 10 healthy sites or a median ratio outside 0.75–1.33;
- the predicted barrier up after a FAIL, down after a PASS (to the bottom of
  the grid), its interval and each replica's prediction, by hand; the data
  reach is the lowest replica's, and a replica without clean frames reaches
  only the simulated barrier; the allowance at each barrier follows the
  reweighted populations; and every error.

**`test_audit_barrier_cli.py`** checks the two shortcuts of the barrier
estimate:
- the histidine's sum read at Σλ = 1 equals the full last convolution within
  1e-13 (relative), on random arrays and on tilted factors;
- `max_unassigned_share` bounds the share at 40 random populations, and comes
  within 0.1 % of their largest (2 % for a histidine); it is 2.1 % for a
  histidine at pH 6 and 16.9 % for a Glu at its pKa;
- `allowance_curves` gives the same allowances with and without skipping the
  fits;

and `cph-barrier` (through `barrier_cli.main`, as `run_cli` runs
`cph-analysis`) on synthetic systems with their mdp file (`synth.mdp_text`,
frames of 2 ps so that every replica has 12 ns):
- `--version`, that the inputs are required, and that it takes no subcommand;
- its outputs: one row per site, one curve row per site, replica and barrier,
  a column per replica, round 1 (a search round) and K in the table and in
  `barrier_k.json`, the files of the record, and the populations of a
  histidine's three states;
- 10 % unassigned frames at 50/50: each allowance is max(0.05, K × the
  reference share), the excess 0.1 minus it, the verdicts follow, and the
  failing sites get a figure; a floor of 0.2 passes every site;
- twelve Glu at their pKa with 17 % unassigned: all healthy, and K their
  common ratio; without enough healthy sites the run stops and writes
  nothing; one mdp file per replica gives the same outputs;
- every input error (one replica, mdp files that disagree on a barrier or the
  pH, a missing mdp file, a bad grid, clear level, kish_neff, floor or K)
  stops the run before anything is written, and replicas shorter than
  10 ns stop it after loading;

and, on the reference system with K = 1.5 (`slow`), against `barrier_check`
of `reference.py`: the seven failing sites (Glu78, Asp333, Glu363, Glu364,
Glu472, Glu513, His559) with their figures; for every site the shares and
transitions exactly, the verdict and its clearness, the excess and the
allowances within 1e-5, the reference shares within 0.5 %; for the failing
sites the predicted barrier, its interval, each replica's prediction and the
reach exactly, and their curves; without `--barrier-k` the run stops and
names its two healthy sites, Lys79 and Asp127.

**`test_audit_barrier_record.py`** checks, through
`constant_ph_utils.barrier_record` (adapted from the tests of
constantph-barrier-setup, `tests/test_rules.py`), with B_fail the highest
barrier that failed and B_pass the lowest that passed:
- the grid arithmetic, and the worked example of that project's METHOD.md:
  7.5 FAIL, 18 PASS, 13 FAIL, 15.5 PASS (borderline), then 14;
- every row of the next-barrier table: a PASS goes to its downward
  prediction above B_fail; a FAIL to its upward prediction, capped at the
  data reach, or to the midpoint of B_fail and B_pass when the prediction is
  at or above B_pass; a borderline FAIL to the lowest of its replicas' own
  predictions, at least one grid step up (two in a row at one barrier, rule
  (d), to the average), shown on Glu363 and Glu472 of the bundled run; a
  borderline FAIL set aside by rule (c) goes above the barrier just run; one set aside by (b) stays; a site failing at 30 stays;
- rules (a) to (d), the three ways to settle and the two ways to reopen, a
  replay that gives the same record twice in any input order, the kind of
  the next round, the confirmation barriers and the final verdicts;
- a site whose data reach no higher than its barrier: one grid step when a
  neighbour moves (or that is unknown), else the fixed raise, never beyond
  its prediction, B_pass or 30;
- the record from rows of `barrier_check.csv`: "raised" from consecutive
  barriers, a record rebuilt from shuffled rows is the same, the neighbours
  turn a fixed raise into one grid step, and the next round is a search,
  the confirmation round, or none after it;

and, through `constant_ph_utils.neighbours`, on small `.gro` and index files:
- two consecutive glutamates each get their own Cβ; two chains with the same
  residue numbers are told apart by their atom numbers; residue numbers that
  wrap after 99 999 still match;
- coordinates read at the width the decimal points give, a triclinic box,
  and index groups found as grompp finds them (the first, ignoring case);
- distances under the minimum-image convention, in a rectangular and a
  triclinic box (checked against every image), and the pairs within 7 Å;
- every error names the site: atoms in two residues, a residue with two or
  no CB atoms, an index file of another structure, an atom beyond the file,
  an empty group;

and, end to end on a synthetic system with three replicas, three rounds of
`cph-barrier`: round 2 runs on the `next_round.mdp` that round 1 wrote
(its mdp file with the barrier lines changed, and nothing else), round 3 at
round 2's barriers with one changed; round 1 fails every site and proposes its upward
predictions, with one pair of neighbours 6 Å apart; round 2 (`--floor 0.2`,
one site `--seeded`) passes every site, builds an eight-row record with
"raised" and "seeded", and, with `--max-search-rounds 2`, proposes the
confirmation round at B_pass; round 3, with one site 0.5 kJ/mol above its
proposal (noted), gives the final verdicts and no next barriers; no round
follows it; every input error of the new options stops the run before
anything is written; and an `--out` folder that is not empty, an earlier
round's included, is never overwritten; with one mdp file per replica, each
replica gets its own `next_round_<replica>.mdp`, which keeps its other settings.

**`test_audit_potentials.py`** checks, against the GROMACS code compiled by
`gromacs_harness.py`, that:
- the copy is GROMACS's code: its block has the md5 of the source's lines and
  keeps the LGPL notice;
- the copy, its two tables, the port (the module and each of its functions)
  and the references page all name the same GROMACS version (2021-beta1) and
  commit;
- the parameters of the double well equal GROMACS's table (the four fixed ones
  exactly, the four fitted ones within 1e-7), and the energies equal its table
  within 1e-5 kJ/mol for the double well (−0.1 ≤ λ ≤ 1.1) and 2e-5 kJ/mol for
  the pH term;
- with GROMACS's own parameters, the port's pH term is identical bit for bit
  and its double well within one unit in the last place (ULP) of the
  single-precision value: the remaining differences come from the fitted
  parameters, whose exp and erf are rounded differently;
- where a C++ compiler is installed (as on GitHub's runners), the committed
  tables are what the copy prints: the same rows exactly, the parameters
  within 4 float32 ULPs and the energies within 2e-5 kJ/mol, since another
  version of the C library (glibc) may round its single-precision exp and erf
  differently in the last bit; and the port agrees with the copy
  run now on random barriers and on random λ, barriers, pKa, pH and
  temperatures;
- the physics: the double well rises by the barrier from its wells to
  λ = 0.5 and is symmetric; its wells have the Boltzmann mean 0 and width 0.02
  that the fit aims at; 0.45 kJ/mol and less give no well; it leaves 17 %
  (7.5 kJ/mol) and 30 % (5.0 kJ/mol) of λ between 0.2 and 0.8 at 300 K; the pH
  term steps from 0 to R T ln(10) (pKa − pH) (R the gas constant, T the
  temperature) at 2a or 1 − 2a, so it changes with the barrier; a site's
  energy sums its coordinates.

**`test_audit_cli.py`** checks that:
- all outputs are written, the bar charts with their y axis labelled
  "Protonated fraction";
- there is one CSV row per site, with per-replica fractions, mean and SE equal
  to the truth and the reference (relative tolerance, rtol, 1e-12);
- time-series and convergence CSVs equal the reference, with each replica's
  column of the convergence tables equal to its running fraction aligned on
  elapsed time (`convergence_elapsed`), also for replicas of different
  lengths, after `--begin`, and per chain;
- every frame appears in the λ histograms;
- the time axes are labelled in ns of simulated time at 1 ps output spacing;
- Debug mode makes only the per-replica plots;
- every SE comes with n, its degrees of freedom and a 95 % interval from
  Student's t, clipped to [0, 1] with a flag, the raw interval rebuilt from
  the average and SE, and the run says "average ± SE over the 3 replicas",
  weighted equally, and intervals clipped;
- a `--chains A B` dimer (a homomer of two chains) averages the chains within each replica: mean, SE,
  n = 3, the replica values, each chain's mean ± SE and difference, and the
  3 × 2 values of the long table;
- chain differences are flagged only when consistent across replicas and above
  0.1 in fraction;
- replicas of different lengths count once each, the run says so, and
  convergence ends at the shortest;
- `--begin 1` drops a 1-ns start in one state from replicas starting at 0,
  250 and 1000 ps: fractions equal to the truth after it and to the
  reference with the same cut, running averages from row 1000 at their own
  times, convergence from 1 ns, NPZ values, and the note on the frames
  discarded; `--begin 0` writes the same bytes as no `--begin`; after
  `--xvg-rows 3000`, `--begin 2` keeps rows 2000–2999 and warns that more
  than half of each replica is discarded; a negative, NaN, infinite or too
  long `--begin` (also after `--xvg-rows`) stops the run before loading;
- `--chain-plots both` adds per-chain figures (bars at each chain's mean,
  one convergence average per chain over its replicas' thin lines, equal to
  the reference, `Res_{N}` plots
  labelled "Protonated fraction"), the default keeps
  the averaged figures while the CSV still holds each chain, `separate` draws
  only the per-chain figures while the CSV still holds the average, and the
  option has no effect without `--chains`;
- a phbuilder 1.5 system (files `lambda-coord-N.xvg`, `_` chain, `BUF` row)
  gives the exact fractions;
- a residue protonated in every frame of every replica keeps SE 0, but its
  interval is left empty in the CSV and NaN in the NPZ file, and its bar has
  no error bar, with a note in the caption of its page only;
- the bar charts draw, by default, each residue's 95 % interval of the
  reference, clipped to [0, 1] (clipped and unclipped ones), with a caption
  that says so; `--fraction-error-bars se` draws the average ± 1 SE of the
  reference and the caption of version 0.3; per-chain bars draw each chain's own
  interval, and none for the chain of a dimer that never changed state;
- on a system with one residue built for each sampling check (never left,
  once only, stuck in different states, 40 % unassigned, slow modes with few
  samples, one replica stuck, a histidine, a clean control): every check
  column, every field of the long table and every NPZ array equal the
  reference (`residue_checks`, `analyse_sampling`); each residue raises
  exactly the flags it was built for; integers stay integers and fields that
  do not apply stay empty; the run messages name the flagged residues and
  never print "nan"; `--unassigned-max` changes the limit, and a share
  outside [0, 1] stops the run before loading;
- on a dimer whose chain B never leaves one state, the checks take the worst
  chain (`some_never_left`, not `never_left`, so the interval stays);
- twelve residues that never change state are named ten at a time, "and 2
  more";
- a residue with frames at λ = 0.15 and 0.85 has its average with 0.1/0.9
  and its log-odds shift equal to the reference (CSV and NPZ), and only it
  has a shift;
- bad inputs (missing replica folders or table, a replica given twice,
  `--threads 0`) stop the run before any data is loaded;
- a replica folder named like a CSV column (`n_replicas`) or a pooled chain `proton`
  stops the run before any data is loaded, naming the culprit;
- a residue name that would put an NPZ file outside `--dir-plot`
  (`../../ASPT`) stops the run before any output;
- without `--plot-rows`, each grid has exactly the rows its panels need, 2
  inches each plus the title, and a one-row grid keeps panels over 1 inch
  high;
- each convergence panel draws the three replicas as thin lines (with the gids,
  matplotlib's identifiers of drawn elements, `replica:MD1`, …) equal to the replica columns of the convergence table,
  under the average (`average`) equal to `proton_avg`, with a legend of the
  replicas; `--convergence-spread se` draws the average and its ± SE band and
  no replica lines; seven pooled chains (21 lines per panel) shade each
  chain's replica range instead;
- `python -m constant_ph_utils` and the checkout's `run.py` run the
  command line, the command and version that `pyproject.toml` declares name
  real objects, and the analysis API imports without loading matplotlib;
- `requirements.txt` and `environment.yml` list the same requirements as
  `pyproject.toml`.

**`test_audit_golden.py`** runs the CLI on the reference system and checks that
fractions, SE, running averages and convergence equal the reference computed from
the raw XVG files, for every site; that every field of the sampling of
every site in every replica equals the reference; that the intervals are
empty for exactly the 38 residues that never change state in any replica;
and that every sampling column of both CSV tables equals the reference, with
the bundled results quoted in the documentation (38 never left, Glu75 and
Glu78 once only, few samples at Asp333 and Glu473, slow modes at Glu341,
Glu445 and Glu473, Glu472 unassigned, 30 of 39 intervals clipped, τ not
reliable in 12 of 92 series); and that the averages with the cutoffs 0.1/0.9
and their log-odds shifts equal the reference (shift defined for 38
residues, quartiles of its size 0.01, 0.05 and 0.09, largest 0.30); and
that the numbers of the uncertainty recipe hold: the seven residues with an
average between 0.1 and 0.9, their replicas scattering 1.1 to 4.2 times
(median 1.6) the variance their τ predicts and 4 to 43 times (median 13) what
their counts of changes of state predict, Glu473 at 0.647 when frames are
pooled, and 12–21 % unassigned frames for Asp333, Glu364 and Glu513.

**`test_docs_terms.py`** checks every Markdown document of the repository (the
README files, `SECURITY.md` and everything under `docs/`) on its prose, that
is, without code blocks, code spans, URLs, link targets, image alt text and
HTML comments: each listed abbreviation (`SE`, `SD`, `95 % interval`, `MD`, `CpHMD`, `CSV`,
`NPZ`, `XVG`, `API`, `CLI`, `DOI`, `SI`, `RMSE`, `NaN`, `FFT`, `pKa`,
`ns`, `ps`) is explained in the paragraph of its first use, or before
it (after a heading, in the paragraph below); `e.g.`, `i.e.` and `vs` are
written out. A last test checks the
checker on small examples. Symbols (x̄, τ, λ, …) are not checked
automatically: each document defines them at their first use or in a table
of symbols and abbreviations near its top.

## Known bugs

The code review of December 2026 found bugs that were then fixed one commit at a
time. Each one was pinned by a test that asserts the **correct** behaviour and
is marked with `known_bug` until the fix:

```python
@known_bug("F01", "--res-ids writes Res_*.png instead of crashing")
def test_res_ids_produce_figures(...):
    ...
```

`known_bug` is a strict `xfail` (pytest's mark for a test expected to fail) that
only accepts a failed *assertion*, that is, a failed `assert`, `pytest.raises` or `pytest.fail` (`SPEC_FAILURES` in `conftest.py`):

| The test… | Reported as | Meaning |
|---|---|---|
| fails an assertion | `xfail` | the bug is still there, as expected |
| passes | **failure** (`XPASS(strict)`, an unexpected pass) | the bug was fixed: remove the marker in the same commit |
| fails with any other exception | **error** | something else broke (for example an unrelated crash or a broken reader); it can never pass for the expected failure |

So `pytest -ra` (which adds a summary line for each test that did not pass)
lists the open bugs, with their finding IDs, as `XFAIL` (expected failure) lines.
When a bug is fixed, its marker is removed in the fixing commit and the test stays
as a regression test.

**Every bug pinned by the review of December 2026 is fixed**: C01, C03, C04, F01,
F02, F03, F04, F05, F06, F07, F09, F10, F11, F12, F13, F14, F15, F16, F17, F18,
F19, F20, F25, F28, F29, F30, F31, F32, F34, F35, F36, F37, F38, F53. Their tests
stay as regression tests. To pin a new bug, mark its test with `known_bug`.

When the bug's symptom is itself an exception (for example a `TypeError` from a
function call), wrap the call in `no_crash(TypeError, fn, ...)`. That exact
exception becomes the spec's assertion failure, and anything else still counts
as an error. CLI runs never raise, because `run_cli` records the exception in
`res.exc`, so CLI specs use `res.check()` or `assert_user_error(...)`.

Before a spec is committed it is checked from both sides. On the buggy code it
must fail with the bug's documented symptom (`pytest --runxfail`, which runs
marked tests as ordinary ones, shows why); on
code with the fix it must pass.

Output contract assumed by the specs: with `--chains`, a residue paired across
chains is reported in **one** row; λ histograms stay one panel per λ
coordinate, while running averages, convergence and fractions are one per residue.
Multi-chain statistics treat the replica as the independent sample (chains
averaged within each replica), as decided for version 0.2. The F37 test needs a single
replica, so it is the one deliberate exception to the three-replica rule.

## Writing new tests

- **Always use three replicas** (the default of `synth.generate`), also in
  hand-worked examples, like the reference systems in `reference_data/`. The only
  exception is the F37 spec, which is about a single replica.
- **Choose the data source.**
  - Prefer in-memory data (`synth.generate`) for function-level tests.
  - Write files (`synth.make_fixture` under `tmp_path`, pytest's temporary
    folder for each test) only when the CLI or a parser must read them.
- **Running the CLI:**
  - Share a CLI run between tests with `make_run(name, build)`, where `build(base)`
    returns `(fixture, args)` (see `test_audit_cli.py`).
  - Use `res.check()` when the run must succeed, and `assert_user_error(res, match=...)`
    when bad input must be rejected.
- **Checking results:**
  - Compare against `reference.py` and the synthetic truth, not against values
    copied from a previous run.
  - Read outputs through `outputs.py` only, so a format change touches one file.

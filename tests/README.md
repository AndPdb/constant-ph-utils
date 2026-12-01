# Audit test suite

This folder holds the automated tests of constant-ph-utils. They check the
scientific results of the tool against an **independent re-implementation of
the published analysis** and against **synthetic data whose answers are known
exactly**. They also record every known bug as an executable specification
that must turn green when the bug is fixed.

The reference systems in [`reference_data/`](reference_data/) (see its README) are the
input data of the examples in the tool's README; `reference_data/GTR1I_IF_cph6/` is also
used here by the slow "golden" test.

## Running the tests

```bash
pip install -r requirements-dev.txt      # the tool's requirements + pytest
pytest                                   # whole suite, about 5 min
pytest -m "not slow"                     # skip the two slowest end-to-end runs, about 4 min
pytest tests/test_audit_cli.py -v        # one file, verbose
```

Run pytest from the repository root. Nothing is written inside the repository.
Synthetic inputs and the tool's outputs go to pytest's temporary directories
(`/tmp/pytest-of-<user>/`), which pytest cleans up automatically.

## How the tests work

Every audit test follows the same pattern:

```
synth.py      makes input data whose correct answer is known exactly
   │
   ├──► conftest.run_cli()   runs the real run_analysis.py on it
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
| [`../pytest.ini`](../pytest.ini) | Configures pytest: see the options below. |
| [`../requirements-dev.txt`](../requirements-dev.txt) | The runtime requirements plus `pytest>=8`. |
| [`__init__.py`](__init__.py) | Makes `tests` a package, so tests import helpers as `from tests.synth import …`. |

The `pytest.ini` options:
- `testpaths = tests` makes a plain `pytest` look only here.
- `pythonpath = .` makes `analyses` and `plot` importable, as the CLI does.
- `xfail_strict = true` makes a test marked "expected to fail" that unexpectedly passes fail the suite (see [Known bugs](#known-bugs)).
- `--strict-markers` turns a misspelt marker into an error.
- The `slow` marker labels the end-to-end run on the bundled reference data.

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
     ≈ 0); deprotonated → state 2 *or* 3 on (a random tautomer); unassigned → all
     three at ⅓.
4. Add noise **clipped to ±0.05**, so no value comes near the 0.2 / 0.8
   thresholds. The classification, and therefore the truth `n_p / (n_p + n_d)`,
   is then exact, not approximate.
5. Make it realistic:
   - 20 % of the physical frames sit at λ ≈ −0.08 / 1.08, as in real λ-dynamics;
   - histidine noise is re-centred so that λ₁ + λ₂ + λ₃ = 1, as GROMACS enforces;
   - values are rounded to 4 decimals, as `gmx cphmd` writes them.

**API:**
- `generate(rows, ...)` builds a system **in memory** and returns a `SynthData`:
  `rows`, `time`, `lam[replica][coord]` and `truth[(site, chain, replica)]`.
  - The truth is NaN for a replica with no assigned frame (`frac` returning `None`).
  - Generation options: replicas (three by default, see [Writing new tests](#writing-new-tests)),
    `n_frames` / `lengths`, `dt`, `frac`, `unassigned`, `seed`.
- `write(data, root, ...)` writes a system in the layout produced by phbuilder
  plus `gmx cphmd -numplot 1`: `lambdareference.dat` and
  `<root>/<replica>/analysis/cphmd-coord-N.xvg`. Format options:
  - `header="state#"` (phbuilder ≥ 1.3);
  - `blank_chain=True` (old phbuilder);
  - `layout="flat"` (no `analysis/` subfolder);
  - `table_tail` (e.g. trailing blank lines).

  Files are needed only by tests that drive the CLI or a file parser.
- `make_fixture(root, rows, ...)` is `write(generate(...))`.
- `basic_rows()` is the standard test protein: ASP, GLU, a 3-state His, LYS
  and ARG, i.e. acids, bases and a multistate site.
- `table_rows()` returns the table rows in memory.
- `MIN_LAST_TIME_PS` documents a limit of the current code: runs ending at or
  before 5 ns crash in the tick computation. Fixtures for unrelated tests must
  be longer.

### [`reference.py`](reference.py): the independent reference implementation

A deliberately simple, separately written version of the analysis. It imports
nothing from the tool. Its docstring states where each rule comes from:

- **Published** (Aho et al., JCTC 2022, eqs 18–19; Buslaev et al., JCTC 2022,
  eqs 2–3):
  - strict thresholds: λ < 0.2 is protonated, λ > 0.8 is deprotonated, other frames are ignored;
  - histidine: the protonated fraction is N₁ / (N₁ + N₂ + N₃), with state 1 the doubly protonated form.
- **From the official tutorial script** `analyze_titration.py`: the fraction is
  computed per replica, then averaged without weights.
- **Project conventions:**
  - SE = std(ddof=1)/√n;
  - a replica without any assigned frame is skipped, and `n` is reported;
  - homomers analysed with `--chains`: every chain of every replica is one sample
    (pooled mean and SE over replicas × chains), as the current tool does. How
    chains should enter the STD/SE is still open and will be revisited together
    with the code;
  - convergence is cut to the shortest replica.

**Functions:**
- **Reading:**
  - `read_xvg` parses an XVG in plain Python, deliberately not with the tool's parser.
  - `read_table` handles both headers and blank-chain rows.
  - `sites` groups table rows into sites (a new site starts at every state-1 row).
- **Per frame:** `frame_counts` returns per-frame protonated / deprotonated
  counts (for histidine, the number of states 2..k above 0.8, i.e. N₂ + N₃).
  `counts`, `fraction` and `cumulative` are derived from it, so the end of a
  time series always equals the bar value. `fraction` is NaN when nothing is assigned.
- **Statistics:**
  - `mean_se` computes the mean ± std(ddof=1)/√n by hand.
  - `pooled` takes mean ± SE over all (replica, chain) values, skipping NaN.
  - `convergence` gives the mean and SE across replicas frame by frame, skipping
    replicas that are not yet defined, and also returns `n` per frame.
- **Whole system:** `analyse_arrays` (in memory) and `analyse` (from files) give, per
  `(chain, resname, resid)`: the replica fractions, cumulative series, mean, SE and `n`.

### [`outputs.py`](outputs.py): reading what the tool wrote

All knowledge of the CSV format lives here, so a format change only touches
this file. Both the current format and the planned one (a `chain` column,
replica columns named after the replicas, an `n` column) are accepted.

- `read_fractions` reads `protonation_fractions.csv` into
  `{(chain|None, resname, resid): FractionRow(avg, se, replicas, n)}`. Per-replica
  columns are `replica_<k>`, `<label>` or `<label>_<chain>`; `NA`, `N/A`, `<NA>` and
  empty cells are undefined (NaN), and any other non-numeric cell raises.
- `find` looks a residue up with or without a chain column, and raises if the lookup is ambiguous.
- `count_rows` and `columns` inspect a CSV without interpreting it (e.g. to
  count duplicated rows, which `read_fractions` would reject).
- `read_series` reads the time-series and convergence CSVs. Identical repeated
  blocks (the current code writes each histidine three times) are collapsed;
  conflicting values for the same residue and frame raise.
- `tick_time_ns` returns the time (ns) that a figure's x-axis labels assign to
  a data point, by fitting tick labels against tick positions. It is used to
  check time axes. A panel whose labels are hidden by `sharex` is read through a
  visible panel sharing its axis; labels like `5 ns` are accepted, and labels
  relative to an offset (`+1e3`) are refused rather than misread.
- Every reader error is an `OutputFormatError`, deliberately **not** an
  `AssertionError`, so a broken reader can never pass for the expected failure
  of a known-bug test.

### [`conftest.py`](conftest.py): running the real program

**`run_cli(args, cwd)`** runs `run_analysis.py` exactly as
`python run_analysis.py …` would, but inside the test process, so the figures
can be inspected afterwards:
- It uses `runpy.run_path(..., run_name="__main__")`, so the **real argparse** is used.
- `sys.argv` is set to the arguments and the working directory to `cwd`; the
  **real worker processes** load the XVGs.
- **Figures:** every saved figure is recorded under its file name and really
  rendered. `render=False` skips drawing but still validates the format and
  writes an empty file, for large runs where only the numbers matter.
- **Output and warnings:** stdout and stderr are captured. Python warnings are
  captured in an isolated context, so the tool behaves like a fresh process and
  pytest's own `-W` options cannot change its behaviour. `logging` records also
  end up in `res.stderr`.
- **Exceptions:** any exception, or a non-zero `SystemExit`, is recorded rather
  than raised. `--help` / `--version` count as success.
- **Result:** a `Result` with `exc`, `tb`, `stdout`, `stderr`, `figures` and
  `warnings`. `res.check()` fails the test with the traceback if the run crashed.
- `script=` replaces the program; it is used to test the harness itself.

**Other helpers:**
- `known_bug(finding, expected)` and `no_crash(...)`: see [Known bugs](#known-bugs).
- `assert_user_error(res, match=...)`: the run must be rejected *cleanly*, with a
  `ValueError`, `FileNotFoundError` or non-zero `SystemExit` rather than a raw
  `KeyError`, `IndexError`, … crash. `match` (a regex) must appear in the
  message, so only the tool's own explanation counts. Any dedicated error class
  the tool introduces for bad input must therefore subclass `ValueError`.
- `cli_args(fx, ...)`: the standard argument list for a synthetic system. It
  uses small grids to keep runs fast, plus `--csv-output` and 2 threads.
- `make_run(name, build)` (session fixture): caches a CLI run so that several
  tests inspect it. It creates the `--dir-plot` directory, and refuses to reuse
  a name with a different `build` function.

## Test files

| File | Tests | What it checks |
|---|---|---|
| [`test_harness.py`](test_harness.py) | 18 | **The tooling itself**, before anything is judged against it: see below. |
| [`test_audit_units.py`](test_audit_units.py) | 19 | **The science at function level**, on in-memory data: see below. |
| [`test_audit_cli.py`](test_audit_cli.py) | 9 | **End to end on synthetic systems**: see below. |
| [`test_audit_golden.py`](test_audit_golden.py) (`slow`) | 5 | **The reference system** `reference_data/GTR1I_IF_cph6/` (GTR1/NPF2.10 at pH 6: 85 coordinates, 77 sites, three replicas of ~564, ~404 and ~512 ns every 100 ps; see [`reference_data/README.md`](reference_data/README.md)): see below. |
| [`test_findings_loading.py`](test_findings_loading.py) | 8 | **Known bugs** in reading the inputs (F02–F07, F53), as `known_bug` specs: see [Known bugs](#known-bugs). |
| [`test_findings_multichain.py`](test_findings_multichain.py) | 12 | **Known bugs** of multi-chain systems (F09–F16, F20, F32, C01). |
| [`test_findings_histidine_stats.py`](test_findings_histidine_stats.py) | 5 | **Known bugs** in histidine handling and replica statistics (F17–F19, F25). |
| [`test_findings_cli_plots.py`](test_findings_cli_plots.py) | 15 | **Known bugs** of the command line and the plots (F01, F28–F31, F34–F38, C03, C04). |

**`test_harness.py`** checks that:
- the reference implementation reproduces the synthetic truth exactly
  (fractions, cumulative series, mean, SE, `n`), in memory and through files
  (`coord#` / `state#` headers, blank chains, trailing blank lines, unequal
  lengths, a replica with no assigned frame);
- the synthetic λ stay far from the thresholds, include values beyond [0, 1],
  and histidine λ sum to 1;
- the reference's XVG reader equals `np.loadtxt`;
- hand-computed cases of the thresholds, eq 19, mean ± SE, the pooled chain
  estimator and convergence come out right;
- the CSV readers never hide data;
- the harness captures output, warnings and figures (also under `pytest -W error`),
  enforces the error contract and caches runs safely;
- a real Debug run works.

**`test_audit_units.py`** checks, through the tool's own functions:
- strict thresholds (exactly 0.2 and 0.8 are not assigned);
- intermediate frames excluded and excursions beyond [0, 1] counted;
- `calculate_fractions` and `calculate_histidine_fractions` bit-identical to the truth and the reference;
- state 1 being the protonated histidine state;
- `XVGData` reading exactly what is in the files;
- residue labels.

**`test_audit_cli.py`** checks that:
- all outputs are written;
- there is one CSV row per site, with per-replica fractions, mean and SE equal
  to the truth and the reference (rtol 1e-12);
- time-series and convergence CSVs equal the reference;
- every frame appears in the λ histograms;
- the time axes are labelled in ns of simulated time at 1 ps output spacing;
- Debug mode makes only the per-replica plots;
- a `--chains A B` dimer pools every chain of every replica (mean, SE and the
  3 × 2 per-replica values), as the current tool does.

**`test_audit_golden.py`** runs the CLI on the reference system and checks that
fractions, SE, time series and convergence equal the reference computed from
the raw XVG files, for every site.

## Known bugs

The code review of December 2026 found bugs that are being fixed on a separate
branch. Each one is pinned by a test that asserts the **correct** behaviour and
is marked with `known_bug`:

```python
@known_bug("F01", "--res-ids writes Res_*.png instead of crashing")
def test_res_ids_produce_figures(...):
    ...
```

`known_bug` is a strict `xfail` that only accepts a failed *assertion*, i.e. a
failed `assert`, `pytest.raises` or `pytest.fail` (`SPEC_FAILURES` in `conftest.py`):

| The test… | Reported as | Meaning |
|---|---|---|
| fails an assertion | `xfail` | the bug is still there, as expected |
| passes | **failure** (`XPASS(strict)`) | the bug was fixed: remove the marker in the same commit |
| fails with any other exception | **error** | something else broke (e.g. an unrelated crash or a broken reader); it can never pass for the expected failure |

So `pytest -ra` lists the open bugs, with their finding IDs, as `XFAIL` lines.
When a bug is fixed, its marker is removed in the fixing commit and the test stays
as a regression test; the table below lists the bugs that are still open.

Fixed so far: F01.

When the bug's symptom is itself an exception (e.g. a `TypeError` from a
function call), wrap the call in `no_crash(TypeError, fn, ...)`. That exact
exception becomes the spec's assertion failure, and anything else still counts
as an error. CLI runs never raise, because `run_cli` records the exception in
`res.exc`, so CLI specs use `res.check()` or `assert_user_error(...)`.

Before a spec is committed it is checked from both sides. On the buggy code it
must fail with the bug's documented symptom (`pytest --runxfail` shows why); on
code with the fix it must pass.

| File | Findings | Expected behaviour |
|---|---|---|
| `test_findings_loading.py` | F02 | `XVGData(dir, coordids)` works with its defaults and reads every frame |
| | F53 | NumPy integer coordinate ids are accepted |
| | F03 | a missing `cphmd-coord-N.xvg` is reported by name, not skipped |
| | F04 | `--xvg-rows` warns when it truncates the trajectories |
| | F05 | blank XVG lines are skipped; a malformed line gives an error naming the file |
| | F06 | a table with trailing blank lines is read correctly |
| | F07 | numeric chain identifiers are accepted |
| `test_findings_multichain.py` | F09 | a histidine present in one chain only is analysed from that chain |
| | F10 | `--chains A B C` uses all three chains |
| | F11 | an invalid `--chains` list (one chain, unknown chain) is rejected with a clear message |
| | F12 | chains of the table that are not listed in `--chains` do not scramble the listed chains' outputs |
| | F13 | `--chains` works whichever chain comes first |
| | F14 | a residue present only in the second chain is kept |
| | F15 | chains are paired by residue identity, not by position (a gap in the middle is fine) |
| | F16 | the second chain's time series carry that chain's residues and data |
| | F32 | the second chain's figures have no empty panels |
| | F20 | without `--chains`, same-numbered histidines of different chains are both analysed |
| | C01 | outputs identify the chain of every residue (CSV `chain` column, distinct NPZ files) |
| `test_findings_histidine_stats.py` | F17 | Amber `HIPT` histidines are one multistate residue |
| | F18 | each histidine appears once in time-series and convergence outputs |
| | F19 | `--res-ids` on a histidine plots its protonated fraction |
| | F25 | a fraction without any assigned frame is NaN, and such a replica is left out of mean and SE |
| `test_findings_cli_plots.py` | F28 | time axes are in ns of simulated time at any output spacing (checked at 2 ps) |
| | F29 | runs of 5 ns or less are analysed |
| | F30 | every λ coordinate gets a histogram, whatever `--plot-rows`/`--plot-cols` |
| | F31 | single-row and single-column grids work |
| | F34 | `--plot-type`, `--plot-cols` and `--no-single-letter` reach every grid |
| | F35 | replica folders without a parent work, and siblings in one parent get distinct outputs |
| | F36 | every NPZ file is written inside `--dir-plot`, never in the working directory or the input folders |
| | F38 | a missing `--dir-plot` folder, including missing parents, is created |
| | C03 | cysteine and tyrosine get their one-letter codes |
| | C04 | more than 75 residues of one type keep readable bar-chart rows (`slow`) |
| | F37 | Publication mode with a single replica warns that the SE is undefined |

Output contract assumed by these specs: with `--chains`, a residue paired across
chains is reported in **one** (pooled) row; λ histograms stay one panel per λ
coordinate, while time series, convergence and fractions are one per residue.
Multi-chain statistics follow the current tool (every chain of every replica is
one sample); the choice of estimator is deliberately not pinned (findings F23 and F24
wait for that decision). F37 needs a single replica, so its test is the one deliberate exception to the
three-replica rule.

## Writing new tests

- **Always use three replicas** (the default of `synth.generate`), also in
  hand-worked examples, like the reference systems in `reference_data/`. The only
  exception is the F37 spec, which is about a single replica.
- **Choose the data source.**
  - Prefer in-memory data (`synth.generate`) for function-level tests.
  - Write files (`synth.make_fixture` under `tmp_path`) only when the CLI or a parser must read them.
- **Running the CLI:**
  - Share a CLI run between tests with `make_run(name, build)`, where `build(base)`
    returns `(fixture, args)` (see `test_audit_cli.py`).
  - Keep fixtures longer than `MIN_LAST_TIME_PS` unless the test is about short runs.
  - Use `res.check()` when the run must succeed, and `assert_user_error(res, match=...)`
    when bad input must be rejected.
- **Checking results:**
  - Compare against `reference.py` and the synthetic truth, not against values
    copied from a previous run.
  - Read outputs through `outputs.py` only, so a format change touches one file.

"""
Shared harness for the audit suite.

``run_cli`` runs the command line, ``constant_ph_utils.cli.main(argv)``,
exactly as ``cph-analysis`` would (real argparse, real worker processes, real
figure rendering) but in-process, so that the produced figures can be
inspected afterwards. Python warnings raised by the
tool are captured into the result (as the real CLI would print them to
stderr), independently of pytest's own warning filters.

Synthetic inputs are generated in memory (tests/synth.py) and written to
pytest's temporary directories only when a test drives the CLI or a file
parser; nothing is ever written inside the repository.
"""

import contextlib
import io
import logging
import os
import re
import sys
import traceback
import warnings
from warnings import WarningMessage
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure                    # noqa: E402
import matplotlib.pyplot as plt             # noqa: E402
import pytest                               # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DATA = ROOT / "tests" / "reference_data"   # bundled reference systems, one per subfolder

#: Exceptions that mean "the tool rejected bad input with a clear message".
USER_ERRORS = (ValueError, FileNotFoundError)

_REAL_SAVEFIG = matplotlib.figure.Figure.savefig


#: How a spec "fails as expected": a failed assert, or a failed
#: pytest.raises / pytest.fail. Anything else (a crash, a reader error) is a
#: real error even inside a known-bug test.
SPEC_FAILURES = (AssertionError, pytest.fail.Exception)


def known_bug(finding: str, expected: str):
    """
    Mark a test as the executable spec of a known bug (strict xfail).

    The test asserts the *correct* behaviour. It is expected to fail with an
    assertion (SPEC_FAILURES) until the bug is fixed; any other exception is a
    real error, and an unexpected pass (XPASS) fails the suite, so the fix
    must remove the marker in the same commit. To pin a bug whose symptom is
    an exception (e.g. a TypeError), catch that specific exception in the test
    with ``no_crash``.
    """
    return pytest.mark.xfail(strict=True, raises=SPEC_FAILURES,
                             reason=f"{finding}: {expected}")


def no_crash(expected_crash, fn, *args, **kwargs):
    """
    Call ``fn``; if it raises ``expected_crash`` (the known symptom of a bug),
    turn that into an assertion failure. Other exceptions propagate.
    """
    try:
        return fn(*args, **kwargs)
    except expected_crash as e:
        raise AssertionError(f"{type(e).__name__}: {e}") from e


@dataclass
class Result:
    """Outcome of one CLI run."""
    exc: Optional[BaseException]
    tb: str
    stdout: str
    stderr: str
    cwd: Path
    figures: Dict[str, matplotlib.figure.Figure] = field(default_factory=dict)
    # WarningMessage, not warnings.WarningMessage: before Python 3.14 the annotation
    # is evaluated after this field is assigned, when `warnings` is the field
    warnings: List[WarningMessage] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return self.exc is None

    def check(self) -> "Result":
        """Fail the calling test with the traceback if the run did not finish."""
        assert self.exc is None, (f"cph-analysis failed:\n{self.tb}\n"
                                  f"--- stdout (tail) ---\n{self.stdout[-2000:]}")
        return self

    @property
    def output(self) -> str:
        return self.stdout + self.stderr


def run_cli(args, cwd, render: bool = True,
            main: Optional[Callable[[Sequence[str]], object]] = None) -> Result:
    """
    Run ``cph-analysis *args`` in-process from directory ``cwd``: the command
    line's ``main(argv)`` with the arguments as strings. Python warnings and
    ``logging`` records end up in the result's stderr; SystemExit (argparse
    errors, --version) is recorded like any other exception.

    Every saved figure is recorded by file name. With ``render=False`` the
    figure is not drawn: the requested format is validated and an empty file
    is written instead (only for very large runs where drawing is irrelevant).
    ``main`` replaces the command line's (used to self-test the harness).
    """
    if main is None:
        from constant_ph_utils.cli import main
    argv = [str(a) for a in args]
    figures: Dict[str, matplotlib.figure.Figure] = {}

    def record_savefig(fig, fname, *a, **k):
        path = os.fspath(fname)
        figures[os.path.basename(path)] = fig
        if render:
            return _REAL_SAVEFIG(fig, fname, *a, **k)
        fmt = k.get("format") or os.path.splitext(path)[1][1:] or "png"
        if fmt not in fig.canvas.get_supported_filetypes():
            raise ValueError(f"unsupported figure format {fmt!r}")
        with open(path, "wb"):              # raises like the real savefig if the dir is missing
            pass

    out, err = io.StringIO(), io.StringIO()
    exc, tb = None, ""
    with pytest.MonkeyPatch.context() as mp, warnings.catch_warnings(record=True) as caught:
        warnings.resetwarnings()            # behave like a fresh `cph-analysis` process
        warnings.simplefilter("default")
        mp.setattr(matplotlib.figure.Figure, "savefig", record_savefig)
        mp.chdir(cwd)
        mp.setattr(sys, "argv", ["cph-analysis", *argv])      # argparse's program name
        # logging records reach the captured stderr, as they would on a terminal
        log_handler = logging.StreamHandler(err)
        log_handler.setFormatter(logging.Formatter("%(levelname)s:%(name)s:%(message)s"))
        logging.getLogger().addHandler(log_handler)
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                main(argv)
            except SystemExit as e:
                if e.code not in (0, None):
                    exc, tb = e, traceback.format_exc()
            except Exception as e:          # noqa: BLE001 - recorded for the test to judge
                exc, tb = e, traceback.format_exc()
    logging.getLogger().removeHandler(log_handler)
    for w in caught:
        err.write(warnings.formatwarning(w.message, w.category, w.filename, w.lineno, w.line))
    plt.close("all")
    return Result(exc=exc, tb=tb, stdout=out.getvalue(), stderr=err.getvalue(),
                  cwd=Path(cwd), figures=figures, warnings=list(caught))


def assert_user_error(res: Result, match: Optional[str] = None) -> None:
    """
    The run must have been rejected *cleanly*: a clear user-facing error
    (ValueError, FileNotFoundError or a non-zero SystemExit), not a crash.
    ``match`` (a regex) must appear in the error message (or, for SystemExit,
    in the program's output), so that only the tool's own message counts.
    """
    assert res.exc is not None, "expected the run to be rejected, but it finished"
    if isinstance(res.exc, SystemExit):
        text = res.output
    else:
        assert isinstance(res.exc, USER_ERRORS), (
            f"expected a clear ValueError/FileNotFoundError/SystemExit, got a crash:\n{res.tb}")
        text = str(res.exc)
    if match is not None:
        assert re.search(match, text), f"error message does not match {match!r}:\n{text}"


def cli_args(fx, out: str = "out", run_type: str = "Publication", extra=(),
             replicas=None, rows: int = 3, cols: int = 5):
    """Standard argument list for a synthetic fixture (small grids keep runs fast)."""
    reps = replicas if replicas is not None else fx.replicas
    return ["--lambdaref-path", fx.root,
            "--paths-md", *[fx.replica_dirs[r] for r in reps],
            "--dir-plot", out, "--csv-output", f"{out}/csv",
            "--run-type", run_type, "--plot-rows", rows, "--plot-cols", cols,
            "--threads", 2, *extra]


@pytest.fixture(scope="session")
def make_run(tmp_path_factory):
    """
    Factory for cached CLI runs shared by several tests.

    ``make_run(name, build)`` calls ``build(base_dir) -> (fixture, args)`` once
    per session, creates the ``--dir-plot`` directory, runs the CLI from
    ``base_dir`` and returns ``(fixture, Result)``. Reusing a name with a
    different build function is an error.
    """
    cache = {}

    def _make(name, build, render: bool = True):
        if name in cache:
            assert cache[name][0] is build, f"make_run({name!r}) reused with a different build"
            return cache[name][1:]
        base = tmp_path_factory.mktemp(name)
        fx, args = build(base)
        args = [str(a) for a in args]
        if "--dir-plot" in args:
            (base / args[args.index("--dir-plot") + 1]).mkdir(parents=True, exist_ok=True)
        cache[name] = (build, fx, run_cli(args, cwd=base, render=render))
        return cache[name][1:]
    return _make

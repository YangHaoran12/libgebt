"""Drift guard: run the runnable tutorials in ``bindings/python/examples``.

Each tutorial is a standalone script with a ``PASS`` / ``FAILED`` last line and a matching
exit status, so running it as a subprocess is the honest test: it checks the documented
command line, the API calls the module docstring teaches and the numerical assertions in one
go.  ``--quick`` keeps the runs well under 5 s; the subprocesses start from a temporary
working directory, which also pins the "data is located relative to the script" contract of
the IEA-15MW tutorial.

The blade tutorial's default input is the windIO YAML deck (``xval/data/iea15mw_blade.yaml``,
translated in Python by ``gebt.read_windio_blade_yaml``); the second blade test runs the same
tutorial in ``--data`` mode against kynema's builder dump, which is the regression path the
C++ cross-validation test and the pytest mirror use.
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

_HERE = Path(__file__).resolve().parent  # <repo>/bindings/python/tests
_PYTHON_DIR = _HERE.parent  # <repo>/bindings/python
_REPO_ROOT = _HERE.parents[2]  # <repo>
_EXAMPLES_DIR = _PYTHON_DIR / "examples"
_LIBRARY = _REPO_ROOT / "build" / "libgebt.so"
_IEA15MW_YAML = _REPO_ROOT / "xval" / "data" / "iea15mw_blade.yaml"
_IEA15MW_TSV = _REPO_ROOT / "xval" / "data" / "iea15mw_beam.tsv"

#: Per-script ceiling: the quick runs take ~0.1 s (cantilever) and ~0.2 s (blade, YAML) to
#: ~0.4 s (blade, TSV) on a Release build, so 5 s keeps each run well inside the tutorial's
#: 5 s budget even on a slow machine.
_MAX_SECONDS = 5.0


def _run_tutorial(script, *arguments, cwd):
    """Run one tutorial with this checkout's library and package.

    Returns ``(completed_process, elapsed_seconds)``.
    """
    environment = dict(os.environ)
    environment["GEBT_LIB"] = str(_LIBRARY)
    environment["PYTHONPATH"] = str(_PYTHON_DIR)
    started = time.perf_counter()
    completed = subprocess.run(
        [sys.executable, str(script), *arguments],
        cwd=str(cwd),
        env=environment,
        capture_output=True,
        text=True,
        timeout=120,
    )
    return completed, time.perf_counter() - started


def _failure_message(completed):
    return (
        f"tutorial exited with status {completed.returncode}\n"
        f"--- stdout ---\n{completed.stdout}\n"
        f"--- stderr ---\n{completed.stderr}"
    )


@pytest.mark.skipif(not _LIBRARY.is_file(), reason=f"shared library not built: {_LIBRARY}")
def test_cantilever_static_tutorial(tmp_path):
    """The static cantilever tutorial runs, exits 0 and prints PASS."""
    script = _EXAMPLES_DIR / "cantilever_static.py"
    assert script.is_file(), f"missing tutorial: {script}"
    completed, seconds = _run_tutorial(script, "--quick", cwd=tmp_path)
    assert completed.returncode == 0, _failure_message(completed)
    assert "PASS" in completed.stdout, _failure_message(completed)
    assert seconds < _MAX_SECONDS, f"tutorial took {seconds:.1f} s"


@pytest.mark.skipif(not _LIBRARY.is_file(), reason=f"shared library not built: {_LIBRARY}")
@pytest.mark.skipif(
    not _IEA15MW_YAML.is_file(),
    reason=f"IEA-15MW windIO deck not checked out: {_IEA15MW_YAML}",
)
def test_iea15mw_free_decay_yaml_tutorial(tmp_path):
    """The IEA-15MW tutorial reads the windIO YAML in Python, exits 0 and prints PASS."""
    script = _EXAMPLES_DIR / "iea15mw_free_decay.py"
    assert script.is_file(), f"missing tutorial: {script}"
    completed, seconds = _run_tutorial(script, "--quick", cwd=tmp_path)
    assert completed.returncode == 0, _failure_message(completed)
    assert "PASS" in completed.stdout, _failure_message(completed)
    assert "windIO YAML" in completed.stdout, _failure_message(completed)
    assert seconds < _MAX_SECONDS, f"tutorial took {seconds:.1f} s"


@pytest.mark.skipif(not _LIBRARY.is_file(), reason=f"shared library not built: {_LIBRARY}")
@pytest.mark.skipif(
    not _IEA15MW_TSV.is_file(),
    reason=f"IEA-15MW geometry dump not checked out: {_IEA15MW_TSV}",
)
def test_iea15mw_free_decay_tsv_contrast_tutorial(tmp_path):
    """The ``--data`` (kynema dump) mode still runs, exits 0 and prints PASS."""
    script = _EXAMPLES_DIR / "iea15mw_free_decay.py"
    assert script.is_file(), f"missing tutorial: {script}"
    completed, seconds = _run_tutorial(
        script, "--quick", "--data", str(_IEA15MW_TSV), cwd=tmp_path
    )
    assert completed.returncode == 0, _failure_message(completed)
    assert "PASS" in completed.stdout, _failure_message(completed)
    assert "regression data" in completed.stdout, _failure_message(completed)
    assert seconds < _MAX_SECONDS, f"tutorial took {seconds:.1f} s"

"""
Tests that the installed package coexists with the OpenMP runtime of the environment.

A wheel that loads a second copy of ``libomp`` next to the one numpy already loaded aborts the
process, so the trace runs in a child process.
"""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys

import pytest

import mapflpy

_MARKER = "mapflpy-trace-complete"

_CHILD_SCRIPT = f"""
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])

from mapflpy.tracer import Tracer

r = np.linspace(1.0, 10.0, 31)
t = np.linspace(0.0, np.pi, 31)
p = np.linspace(0.0, 2.0 * np.pi, 61)
_, tt, rr = np.meshgrid(p, t, r, indexing="ij")
br = (2.0 * np.cos(tt) / rr**3, r, t, p)
bt = (np.sin(tt) / rr**3, r, t, p)
bp = (np.zeros_like(rr), r, t, p)
launch_points = np.array([[1.5, 2.0, 2.5], [0.5, 1.0, 2.0], [0.0, 1.0, 2.0]])

with Tracer(br, bt, bp, num_threads=2) as tracer:
    traces = tracer.trace_fwd(launch_points)
assert np.isfinite(traces.end_pos).all()
print("{_MARKER}")
"""


def _loaded_libomp_paths(dyld_log: str) -> set[str]:
    """
    Collect the OpenMP runtime paths from ``DYLD_PRINT_LIBRARIES`` output.

    Parameters
    ----------
    dyld_log : str
        The standard error of a process run with ``DYLD_PRINT_LIBRARIES=1``.

    Returns
    -------
    out : set[str]
        The distinct loaded paths whose file name starts with ``libomp``.
    """
    paths = (
        line.split("> ", 1)[-1].strip() for line in dyld_log.splitlines() if line.startswith("dyld")
    )
    return {path for path in paths if Path(path).name.startswith("libomp")}


@pytest.mark.skipif(sys.platform == "win32", reason="OpenMP runtime clash is a POSIX check")
def test_trace_runs_with_one_openmp_runtime(tmp_path: Path) -> None:
    """A trace after importing numpy succeeds with at most one ``libomp`` loaded."""
    env = dict(os.environ)
    env.pop("KMP_DUPLICATE_LIB_OK", None)
    if sys.platform == "darwin":
        env["DYLD_PRINT_LIBRARIES"] = "1"

    package_root = Path(mapflpy.__file__).resolve().parents[1]

    result = subprocess.run(
        [sys.executable, "-c", _CHILD_SCRIPT, str(package_root)],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )

    errors = "\n".join(line for line in result.stderr.splitlines() if not line.startswith("dyld"))
    assert result.returncode == 0, errors
    assert _MARKER in result.stdout
    if sys.platform == "darwin":
        libomp_paths = _loaded_libomp_paths(result.stderr)
        assert len(libomp_paths) <= 1, libomp_paths

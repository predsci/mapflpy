"""OpenMP thread scaling of a single :class:`~mapflpy.tracer.Tracer`."""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
import os
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray
import pytest

from mapflpy.globals import Traces
from mapflpy.tracer import Tracer
from mapflpy.utils import fetch_default_launch_points

if TYPE_CHECKING:
    from tests.test_performance.conftest import BestOf
    from tests.test_performance.conftest import MasFiles
    from tests.test_performance.conftest import PerfReport

pytestmark = pytest.mark.benchmark

_THREADS = [n for n in (1, 2, 4, 8) if n <= (os.cpu_count() or 1)]


@dataclass(frozen=True)
class _Case:
    """Tracing method, launch radius, number of lines and table title of one scaling test."""

    method: str
    radius: float
    n: int
    group: str


def _scale(mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf, case: _Case) -> None:
    """Time ``case.method`` at each thread count and check the geometry never changes."""
    n = case.n
    lps = fetch_default_launch_points(n, case.radius)
    reference: NDArray[np.float64] | None = None
    with Tracer(mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp) as tracer:
        for threads in _THREADS:
            tracer.num_threads = threads
            call: Callable[[NDArray[np.float64]], Traces] = getattr(tracer, case.method)
            seconds = best_of(partial(call, lps))
            perf_report.record(case.group, f"{threads} thread(s)", seconds, lines=n)
            geometry = call(lps).geometry
            if reference is None:
                reference = geometry
            np.testing.assert_array_equal(geometry, reference)


def test_trace_fwd_thread_scaling(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time ``trace_fwd`` of 4096 lines at r = 1.01 for 1, 2, 4 and 8 threads."""
    _scale(mas_files, perf_report, best_of,
           _Case("trace_fwd", 1.01, 4096,
                 "trace_fwd thread scaling (cor, 4096 lines)"))


def test_trace_fbwd_thread_scaling(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time ``trace_fbwd`` of 2048 points at r = 2.5 for 1, 2, 4 and 8 threads."""
    _scale(mas_files, perf_report, best_of,
           _Case("trace_fbwd", 2.5, 2048,
                 "trace_fbwd thread scaling (cor, 2048 lines)"))

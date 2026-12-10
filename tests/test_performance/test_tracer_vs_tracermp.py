"""Cost of :class:`~mapflpy.tracer.Tracer` compared with the deprecated ``TracerMP``."""
from __future__ import annotations

from typing import TYPE_CHECKING
import warnings

import numpy as np
import pytest

from mapflpy.globals import Traces
from mapflpy.tracer import Tracer
from mapflpy.tracer import TracerMP
from mapflpy.utils import fetch_default_launch_points

if TYPE_CHECKING:
    from tests.test_performance.conftest import BestOf
    from tests.test_performance.conftest import MasFiles
    from tests.test_performance.conftest import PerfReport

pytestmark = pytest.mark.benchmark

_N = 1024


def _paths(mas_files: MasFiles) -> tuple[str, str, str]:
    """Return the ``cor`` field paths."""
    return mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp


def _make_mp(br: str, bt: str, bp: str) -> TracerMP:
    """Create a ``TracerMP`` with its ``DeprecationWarning`` silenced."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        return TracerMP(br, bt, bp)


def test_cold_start_tracer_vs_tracermp(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time construct, load, trace 1024 points forward and close for each tracer kind.

    The three geometries must be equal.
    """
    paths = _paths(mas_files)
    lps = fetch_default_launch_points(_N)

    def with_tracer(num_threads: int | None = None) -> Traces:
        with Tracer(*paths, num_threads=num_threads) as tracer:
            return tracer.trace_fwd(lps)

    def with_one_thread() -> Traces:
        return with_tracer(num_threads=1)

    def with_default_threads() -> Traces:
        return with_tracer()

    def with_tracermp() -> Traces:
        with _make_mp(*paths) as tracer:
            traces: Traces = tracer.trace_fwd(lps)
        return traces

    group = "cold start: construct, load, trace 1024 lines, close (cor)"
    perf_report.record(group, "Tracer(num_threads=1)", best_of(with_one_thread), lines=_N)
    perf_report.record(group, "Tracer(default threads)", best_of(with_default_threads), lines=_N)
    perf_report.record(group, "TracerMP", best_of(with_tracermp), lines=_N)
    reference = with_one_thread().geometry
    np.testing.assert_array_equal(with_default_threads().geometry, reference)
    np.testing.assert_array_equal(with_tracermp().geometry, reference)


def test_warm_trace_tracer_vs_tracermp(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time the trace call alone on running objects and check both return equal geometry."""
    paths = _paths(mas_files)
    lps = fetch_default_launch_points(_N)
    group = "warm trace: 1024 lines on running objects (cor)"
    with Tracer(*paths) as tracer, _make_mp(*paths) as tracer_mp:
        tracer.trace_fwd(lps)
        tracer_mp.trace_fwd(lps)
        perf_report.record(group, "Tracer", best_of(lambda: tracer.trace_fwd(lps)), lines=_N)
        perf_report.record(group, "TracerMP", best_of(lambda: tracer_mp.trace_fwd(lps)), lines=_N)
        np.testing.assert_array_equal(tracer.trace_fwd(lps).geometry,
                                      tracer_mp.trace_fwd(lps).geometry)

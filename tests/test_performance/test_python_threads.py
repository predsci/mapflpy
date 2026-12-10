"""Several :class:`~mapflpy.tracer.Tracer` objects driven from Python threads."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from typing import TYPE_CHECKING

import numpy as np
import pytest

from mapflpy.globals import Traces
from mapflpy.tracer import Tracer
from mapflpy.utils import fetch_default_launch_points

if TYPE_CHECKING:
    from tests.test_performance.conftest import BestOf
    from tests.test_performance.conftest import MasFiles
    from tests.test_performance.conftest import PerfReport

pytestmark = pytest.mark.benchmark


def test_four_tracers_sequential_vs_python_threads(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time four single-thread tracers one after the other and from four Python threads."""
    n = 512
    lps = fetch_default_launch_points(n)
    paths = (mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp)
    group = "4 tracers, 512 lines each (cor, num_threads=1)"
    with ExitStack() as stack:
        tracers = [stack.enter_context(Tracer(*paths, num_threads=1)) for _ in range(4)]

        def sequential() -> list[Traces]:
            return [t.trace_fwd(lps) for t in tracers]

        with ThreadPoolExecutor(max_workers=4) as pool:
            def threaded() -> list[Traces]:
                return list(pool.map(lambda t: t.trace_fwd(lps), tracers))

            perf_report.record(group, "sequential", best_of(sequential), lines=4 * n)
            perf_report.record(group, "4 python threads", best_of(threaded), lines=4 * n)
            for seq, thr in zip(sequential(), threaded(), strict=True):
                np.testing.assert_array_equal(thr.geometry, seq.geometry)


def test_cor_and_hel_tracers_concurrently(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time a ``cor`` and a ``hel`` tracer one after the other and at the same time."""
    n = 512
    cor_lps = fetch_default_launch_points(n, 1.01)
    hel_lps = fetch_default_launch_points(n, 31.0)
    group = "cor + hel tracers, 512 lines each (num_threads=1)"
    with (Tracer(mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp, num_threads=1) as cor,
          Tracer(mas_files.hel_br, mas_files.hel_bt, mas_files.hel_bp, num_threads=1) as hel,
          ThreadPoolExecutor(max_workers=2) as pool):
        def sequential() -> tuple[Traces, Traces]:
            return cor.trace_fwd(cor_lps), hel.trace_fwd(hel_lps)

        def concurrent() -> tuple[Traces, Traces]:
            cor_future = pool.submit(cor.trace_fwd, cor_lps)
            hel_future = pool.submit(hel.trace_fwd, hel_lps)
            return cor_future.result(), hel_future.result()

        perf_report.record(group, "one after the other", best_of(sequential), lines=2 * n)
        perf_report.record(group, "2 python threads", best_of(concurrent), lines=2 * n)
        for seq, con in zip(sequential(), concurrent(), strict=True):
            np.testing.assert_array_equal(con.geometry, seq.geometry)

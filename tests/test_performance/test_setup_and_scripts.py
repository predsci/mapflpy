"""Setup cost of a :class:`~mapflpy.tracer.Tracer` and the cost of the helper scripts."""
from __future__ import annotations

import os
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray
from psi_io import read_hdf_data
import pytest

from mapflpy.globals import MagneticFieldArrayType
from mapflpy.globals import Mapping
from mapflpy.scripts import inter_domain_tracing
from mapflpy.scripts import map_pt_forward
from mapflpy.tracer import Tracer
from mapflpy.utils import fetch_default_launch_points

if TYPE_CHECKING:
    from tests.test_performance.conftest import BestOf
    from tests.test_performance.conftest import MasFiles
    from tests.test_performance.conftest import PerfReport

pytestmark = pytest.mark.benchmark

_TRACE_NDIM = 2
_COMPONENTS = 3


_Fields = tuple[MagneticFieldArrayType, MagneticFieldArrayType, MagneticFieldArrayType]


def _setup_from(fields: _Fields) -> None:
    """Construct a tracer from ``fields`` and run it, leaving it ready to trace."""
    with Tracer() as tracer:
        tracer.load_fields(*fields)
        tracer.run()


def _geometry_from(fields: _Fields, radius: float) -> NDArray[np.float64]:
    """Trace 16 forward lines from ``fields`` at ``radius`` and return the geometry."""
    with Tracer() as tracer:
        tracer.load_fields(*fields)
        geometry: NDArray[np.float64] = tracer.trace_fwd(
            fetch_default_launch_points(16, radius)).geometry
    return geometry


def test_tracer_setup_from_files_and_arrays(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time construct and ``run`` from file paths and from in-memory arrays.

    A tracer built from files and one built from arrays must trace the same geometry.
    """
    group = "tracer setup: construct and run"
    cor = (mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp)
    hel = (mas_files.hel_br, mas_files.hel_bt, mas_files.hel_bp)
    cor_arrays = (read_hdf_data(cor[0]), read_hdf_data(cor[1]), read_hdf_data(cor[2]))
    hel_arrays = (read_hdf_data(hel[0]), read_hdf_data(hel[1]), read_hdf_data(hel[2]))
    perf_report.record(group, "cor from files", best_of(lambda: _setup_from(cor)))
    perf_report.record(group, "cor from arrays", best_of(lambda: _setup_from(cor_arrays)))
    perf_report.record(group, "hel from files", best_of(lambda: _setup_from(hel)))
    perf_report.record(group, "hel from arrays", best_of(lambda: _setup_from(hel_arrays)))
    np.testing.assert_array_equal(_geometry_from(cor_arrays, 1.01), _geometry_from(cor, 1.01))
    np.testing.assert_array_equal(_geometry_from(hel_arrays, 31.0), _geometry_from(hel, 31.0))


def test_map_pt_forward_nproc_scaling(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time ``map_pt_forward`` on a 64 x 128 grid at one and all cores and check equal results."""
    p1d = np.linspace(0.0, 2.0 * np.pi, 128, endpoint=False)
    t1d = np.linspace(0.05, np.pi - 0.05, 64)
    paths = (mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp)
    group = "map_pt_forward 64 x 128 grid (cor)"
    results: dict[int, Mapping] = {}
    for nproc in (1, os.cpu_count() or 1):
        def call(nproc: int = nproc) -> Mapping:
            return map_pt_forward(*paths, p1d, t1d, radius=1.0, nproc=nproc)

        perf_report.record(group, f"nproc={nproc}", best_of(call), lines=64 * 128)
        results[nproc] = call()
    first, *rest = results.values()
    for other in rest:
        for a, b in zip(first, other, strict=True):
            np.testing.assert_array_equal(a, b)


def test_inter_domain_tracing_end_to_end(
        mas_files: MasFiles, perf_report: PerfReport, best_of: BestOf) -> None:
    """Time ``inter_domain_tracing`` from 128 launch points at r = 1 and check the result."""
    n = 128
    lps = fetch_default_launch_points(n, 1.0)
    fields = (mas_files.cor_br, mas_files.cor_bt, mas_files.cor_bp,
              mas_files.hel_br, mas_files.hel_bt, mas_files.hel_bp)

    seconds = best_of(lambda: inter_domain_tracing(*fields, launch_points=lps))
    perf_report.record("inter_domain_tracing (cor + hel)", "128 launch points at r = 1",
                       seconds, lines=n)
    traces, traced_to_boundary, boundary_recross = inter_domain_tracing(
        *fields, launch_points=lps)
    assert len(traces) == n
    assert traced_to_boundary.shape == boundary_recross.shape == (n,)
    assert all(trace.ndim == _TRACE_NDIM and trace.shape[0] == _COMPONENTS for trace in traces)
    assert not all(np.isnan(trace).all() for trace in traces)

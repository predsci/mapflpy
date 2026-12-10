"""Tests for several ``Tracer`` objects in one process and for their lifetime."""
from __future__ import annotations

import gc
import os

import numpy as np
from numpy.testing import assert_array_equal
import pytest

from mapflpy import tracer as tracer_module
from tests.test_tracer.conftest import CallLog

_BUFFER = 600


def _assert_same_traces(a, b) -> None:
    """Assert that two ``Traces`` are bitwise identical."""
    for x, y in zip(a, b):
        assert_array_equal(x, y)


def test_multiple_tracers_coexist_in_one_process(make_tracer, coarse_fields, lps):
    tracers = [make_tracer(coarse_fields) for _ in range(3)]
    assert len({t.mapfl_id for t in tracers}) == 3
    assert all(t.mapfl_id // 65536 == os.getpid() for t in tracers)
    results = [t.trace_fwd(lps, buffer_size=_BUFFER) for t in tracers]
    for other in results[1:]:
        _assert_same_traces(results[0], other)


def test_tracers_with_different_fields_give_independent_traces(make_tracer, coarse_fields,
                                                               tilted_fields, lps):
    a, b = make_tracer(coarse_fields), make_tracer(tilted_fields)
    traces_a = a.trace_fwd(lps, buffer_size=_BUFFER)
    traces_b = b.trace_fwd(lps, buffer_size=_BUFFER)
    assert not np.array_equal(traces_a.end_pos, traces_b.end_pos, equal_nan=True)
    solo_a = make_tracer(coarse_fields).trace_fwd(lps, buffer_size=_BUFFER)
    solo_b = make_tracer(tilted_fields).trace_fwd(lps, buffer_size=_BUFFER)
    _assert_same_traces(traces_a, solo_a)
    _assert_same_traces(traces_b, solo_b)


def test_interleaved_runs_do_not_cross_contaminate(make_tracer, coarse_fields, tilted_fields, lps):
    solo = {}
    for name, fields in (("a", coarse_fields), ("b", tilted_fields)):
        for direction in "fb":
            t = make_tracer(fields)
            t.set_tracing_direction(direction)
            solo[name, direction] = t.trace(lps, buffer_size=_BUFFER)

    a, b = make_tracer(coarse_fields), make_tracer(tilted_fields)
    for name, direction in (("a", "f"), ("b", "b"), ("a", "b"), ("b", "f"), ("a", "f"), ("b", "b")):
        tracer = a if name == "a" else b
        tracer.set_tracing_direction(direction)
        _assert_same_traces(tracer.trace(lps, buffer_size=_BUFFER), solo[name, direction])


def test_direction_change_does_not_rebuild_field(make_tracer, coarse_fields, lps):
    tracer = make_tracer(coarse_fields)
    log = CallLog(tracer._mapfl)
    tracer._mapfl = log
    tracer.trace_fwd(lps, buffer_size=_BUFFER)
    tracer.trace_bwd(lps, buffer_size=_BUFFER)
    tracer.trace_fwd(lps, buffer_size=_BUFFER)
    assert log.calls.count("tracer_set_field") == 1
    assert log.calls.count("trace_batch") == 3

    br, bt, bp, r, t, p = coarse_fields
    tracer.br = (br, r, t, p)
    tracer.trace_fwd(lps, buffer_size=_BUFFER)
    assert log.calls.count("tracer_set_field") == 2


def test_close_and_context_manager_release_the_handle(Tracer, coarse_fields, lps):
    mapfl = tracer_module._load_mapfl()
    br, bt, bp, r, t, p = coarse_fields
    with Tracer() as tracer:
        handle = tracer._handle
        tracer.load_fields((br, r, t, p), (bt, r, t, p), (bp, r, t, p))
        tracer.trace_fwd(lps, buffer_size=_BUFFER)
        assert not tracer.closed
    assert tracer.closed
    assert mapfl.tracer_destroy(handle) == 1
    tracer.close()
    for action in (tracer.run, lambda: tracer.trace(lps), lambda: tracer.mapfl_id,
                   tracer.__enter__):
        with pytest.raises(RuntimeError, match="closed"):
            action()


def test_garbage_collected_tracer_is_freed_when_the_lock_is_next_taken(Tracer):
    tracer = Tracer()
    handle = tracer._handle
    del tracer
    gc.collect()
    assert handle in tracer_module._DEFERRED_HANDLES
    other = Tracer()
    try:
        assert handle not in tracer_module._DEFERRED_HANDLES
    finally:
        other.close()


def test_full_pool_raises_runtime_error(Tracer, monkeypatch):
    class FullPool(CallLog):
        def tracer_create(self):
            return 0

    monkeypatch.setattr(tracer_module, "_load_mapfl", lambda: FullPool(tracer_module.import_module(
        "mapflpy.fortran.mapflpy_fortran").mapfl))
    with pytest.raises(RuntimeError, match="1024"):
        Tracer()


def test_num_threads_property(Tracer):
    with Tracer(num_threads=3) as tracer:
        assert tracer.num_threads == 3
        tracer.num_threads = None
        assert tracer.num_threads is None
        tracer.num_threads = np.int64(5)
        assert tracer.num_threads == 5

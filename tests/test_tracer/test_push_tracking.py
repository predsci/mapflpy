"""Tests that ``Tracer`` pushes only what changed to Fortran and avoids needless locking."""
from __future__ import annotations

import os
import threading

import numpy as np
from numpy.testing import assert_allclose
from numpy.testing import assert_array_equal
from psi_io import wrhdf_3d
import pytest

from mapflpy import tracer as tracer_module
from tests.test_tracer.conftest import CallLog

_BUFFER = 600
_PUSH_ROUTINES = {"tracer_set_field", "tracer_set_step", "tracer_set_scalar", "run_modes"}


@pytest.fixture
def exclusive_count(monkeypatch):
    """Count how often the exclusive module lock is taken."""
    counter = {"n": 0}
    original = tracer_module._exclusive

    def counting():
        counter["n"] += 1
        return original()

    monkeypatch.setattr(tracer_module, "_exclusive", counting)
    return counter


def _spy(tracer) -> CallLog:
    """Replace the Fortran module of ``tracer`` by a recording wrapper."""
    log = CallLog(tracer._mapfl)
    tracer._mapfl = log
    return log


def test_repeated_and_direction_changing_traces_push_nothing(make_tracer, coarse_fields, lps,
                                                             exclusive_count):
    tracer = make_tracer(coarse_fields)
    tracer.trace_fwd(lps, buffer_size=_BUFFER)
    log = _spy(tracer)
    exclusive_count["n"] = 0
    for name in ("trace_fwd", "trace_bwd", "trace_fbwd", "trace", "trace_fwd"):
        getattr(tracer, name)(lps, buffer_size=_BUFFER)
    assert not _PUSH_ROUTINES & set(log.calls)
    assert log.calls.count("trace_batch") == 6
    assert exclusive_count["n"] == 0


def test_changing_a_step_parameter_pushes_step_only(make_tracer, coarse_fields, lps):
    tracer = make_tracer(coarse_fields)
    tracer.trace_fwd(lps, buffer_size=_BUFFER)
    log = _spy(tracer)
    tracer["ds_max_"] = 5.0
    tracer.trace(lps, buffer_size=_BUFFER)
    assert [c for c in log.calls if c in _PUSH_ROUTINES] == ["tracer_set_step"]
    tracer.trace(lps, buffer_size=_BUFFER)
    assert [c for c in log.calls if c in _PUSH_ROUTINES] == ["tracer_set_step"]


def test_changing_scalar_parameters_pushes_scalar_only(make_tracer, coarse_fields, scalar_files,
                                                       lps):
    twos, _ = scalar_files
    tracer = make_tracer(coarse_fields, integrate_along_fl_=True, scalar_input_file_=str(twos))
    first = tracer.trace_fwd(lps, buffer_size=_BUFFER)
    log = _spy(tracer)
    tracer.trace(lps, buffer_size=_BUFFER)
    assert not _PUSH_ROUTINES & set(log.calls)

    tracer["weight_integral_by_area_"] = True
    tracer.trace(lps, buffer_size=_BUFFER)
    assert [c for c in log.calls if c in _PUSH_ROUTINES] == ["tracer_set_scalar"]
    tracer["weight_integral_by_area_"] = False

    br, _, _, r, t, p = coarse_fields
    wrhdf_3d(str(twos), r, t, p, np.full_like(br, 5.0))
    stamp = twos.stat().st_mtime_ns + 10**9
    os.utime(twos, ns=(stamp, stamp))
    log.calls.clear()
    rewritten = tracer.trace(lps, buffer_size=_BUFFER)
    assert [c for c in log.calls if c in _PUSH_ROUTINES] == ["tracer_set_scalar"]
    assert_allclose(rewritten.integral, 2.5 * first.integral, rtol=1e-6)


def test_explicit_run_repushes_field_after_in_place_edit(make_tracer, coarse_fields, lps):
    br, bt, bp, r, t, p = coarse_fields
    tracer = make_tracer(coarse_fields)
    before = tracer.trace_fwd(lps, buffer_size=_BUFFER)
    tracer["br"][...] = -tracer["br"]
    assert_array_equal(tracer.trace(lps, buffer_size=_BUFFER).geometry, before.geometry)
    tracer.run()
    after = tracer.trace(lps, buffer_size=_BUFFER)
    assert not np.array_equal(after.end_pos, before.end_pos, equal_nan=True)
    expected = make_tracer((-br, bt, bp, r, t, p)).trace_fwd(lps, buffer_size=_BUFFER)
    for x, y in zip(after, expected):
        assert_array_equal(x, y)


def test_small_trace_is_not_blocked_by_another_tracers_long_trace(make_tracer, coarse_fields,
                                                                  tilted_fields, lps):
    long_tracer = make_tracer(coarse_fields, num_threads=1)
    long_tracer.set_tracing_direction("f")
    long_tracer.trace(lps, buffer_size=_BUFFER)
    small_tracer = make_tracer(tilted_fields, num_threads=1)
    small_tracer.trace_fwd(lps, buffer_size=_BUFFER)
    expected = (make_tracer(tilted_fields).trace_fwd(lps, buffer_size=_BUFFER),
                make_tracer(tilted_fields).trace_bwd(lps, buffer_size=_BUFFER))
    started, finished = threading.Event(), threading.Event()
    big = np.tile(lps, (1, 100))

    def long_trace() -> None:
        started.set()
        long_tracer.trace(big, buffer_size=_BUFFER)
        finished.set()

    thread = threading.Thread(target=long_trace)
    thread.start()
    try:
        assert started.wait(30)
        threading.Event().wait(0.2)
        assert not finished.is_set()
        forward = small_tracer.trace_fwd(lps, buffer_size=_BUFFER)
        backward = small_tracer.trace_bwd(lps, buffer_size=_BUFFER)
        assert not finished.is_set()
    finally:
        thread.join(60)
    for got, want in zip((forward, backward), expected):
        for x, y in zip(got, want):
            assert_array_equal(x, y)

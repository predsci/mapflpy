"""Tests of ``buffer_size`` and ``num_threads`` as attributes with per-call overrides."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from mapflpy.globals import DEFAULT_BUFFER_SIZE
from tests.test_tracer.conftest import CallLog

_METHODS = ["trace", "trace_fwd", "trace_bwd"]
_BAD_BUFFER_SIZES = [1, 2.5, True]
_BAD_NUM_THREADS = [0, 513, 1.5, True]


def test_defaults_and_instantiation(Tracer, make_tracer, coarse_fields):
    with Tracer() as tracer:
        assert tracer.buffer_size == DEFAULT_BUFFER_SIZE
        assert tracer.num_threads is None
    tracer = make_tracer(coarse_fields, num_threads=3, buffer_size=50)
    assert tracer.buffer_size == 50
    assert tracer.num_threads == 3


def test_trace_uses_the_buffer_size_attribute(make_tracer, coarse_fields, lps):
    tracer = make_tracer(coarse_fields, buffer_size=40)
    assert tracer.trace_fwd(lps).geometry.shape[0] == 40
    tracer.buffer_size = 60
    assert tracer.trace_fwd(lps).geometry.shape[0] == 60


@pytest.mark.parametrize("method", _METHODS)
def test_per_call_buffer_size_overrides_and_leaves_attribute(
    make_tracer, coarse_fields, lps, method,
):
    tracer = make_tracer(coarse_fields, buffer_size=40)
    assert getattr(tracer, method)(lps, buffer_size=30).geometry.shape[0] == 30
    assert getattr(tracer, method)(lps, 25).geometry.shape[0] == 25
    assert tracer.buffer_size == 40


def test_trace_fbwd_applies_buffer_size_per_direction(make_tracer, coarse_fields, lps):
    n = 30
    tracer = make_tracer(coarse_fields)
    assert tracer.trace_fbwd(lps, buffer_size=n).geometry.shape[0] == 2 * n - 1


def test_num_threads_reaches_fortran(monkeypatch, make_tracer, coarse_fields, lps):
    tracer = make_tracer(coarse_fields, num_threads=2)
    log = CallLog(tracer._mapfl)
    seen: list[Any] = []
    real = log.trace_batch

    def spy(**kwargs: Any) -> Any:
        seen.append(kwargs["num_threads"])
        return real(**kwargs)

    log.trace_batch = spy
    monkeypatch.setattr(tracer, "_mapfl", log)
    tracer.trace_fwd(lps, buffer_size=20)
    tracer.trace_fwd(lps, buffer_size=20, num_threads=1)
    assert tracer.num_threads == 2
    tracer.num_threads = None
    tracer.trace_fwd(lps, buffer_size=20)
    tracer.trace_fwd(lps, buffer_size=20, num_threads=3)
    assert seen == [2, 1, 0, 3]
    assert tracer.num_threads is None


def test_results_do_not_depend_on_per_call_num_threads(make_tracer, coarse_fields, lps):
    tracer = make_tracer(coarse_fields)
    one = tracer.trace_fwd(lps, buffer_size=200, num_threads=1)
    two = tracer.trace_fwd(lps, buffer_size=200, num_threads=2)
    np.testing.assert_array_equal(one.end_pos, two.end_pos)


def test_settings_are_not_mapping_keys_and_do_not_mark_stale(make_tracer, coarse_fields):
    tracer = make_tracer(coarse_fields)
    assert "buffer_size" not in tracer
    assert "num_threads" not in tracer
    tracer.run()
    tracer.buffer_size = 77
    tracer.num_threads = 1
    assert tracer.stale is False


@pytest.mark.parametrize(
    "name, bad",
    [("buffer_size", v) for v in _BAD_BUFFER_SIZES]
    + [("num_threads", v) for v in _BAD_NUM_THREADS],
)
def test_invalid_settings_raise(Tracer, make_tracer, coarse_fields, lps, name, bad):
    with pytest.raises(ValueError, match=name):
        Tracer(**{name: bad})
    tracer = make_tracer(coarse_fields)
    with pytest.raises(ValueError, match=name):
        setattr(tracer, name, bad)
    with pytest.raises(ValueError, match=name):
        tracer.trace_fwd(lps, **{name: bad})

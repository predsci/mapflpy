"""Tests that each directional trace call keeps its own direction on a shared ``Tracer``."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import threading
from typing import Any

from numpy.testing import assert_array_equal
import pytest

from mapflpy.utils import combine_fwd_bwd_traces

_BUFFER = 600
_ROUNDS = 40


def _assert_same_traces(a: Any, b: Any) -> None:
    """Assert that two ``Traces`` are bitwise identical."""
    for x, y in zip(a, b):
        assert_array_equal(x, y)


@pytest.mark.parametrize("name, opposite", [("trace_fwd", "b"), ("trace_bwd", "f")])
def test_trace_fwd_keeps_its_direction_when_the_stored_direction_changes_mid_call(
    make_tracer, coarse_fields, lps, name, opposite,
):
    expected = getattr(make_tracer(coarse_fields), name)(lps, buffer_size=_BUFFER)
    tracer = make_tracer(coarse_fields)
    original = tracer._parse_launch_points
    fired: list[bool] = []

    def flipping(*args: Any, **kwargs: Any) -> Any:
        if not fired:
            fired.append(True)
            tracer.set_tracing_direction(opposite)
        return original(*args, **kwargs)

    tracer._parse_launch_points = flipping
    result = getattr(tracer, name)(lps, buffer_size=_BUFFER)
    assert fired
    _assert_same_traces(result, expected)


def test_shared_tracer_from_two_threads_returns_requested_directions(
    make_tracer, coarse_fields, lps,
):
    reference = make_tracer(coarse_fields)
    expected = {
        name: getattr(reference, name)(lps, buffer_size=_BUFFER)
        for name in ("trace_fwd", "trace_bwd")
    }
    tracer = make_tracer(coarse_fields, num_threads=1)
    barrier = threading.Barrier(2, timeout=30)

    def work(name: str) -> list[Any]:
        results = []
        for _ in range(_ROUNDS):
            barrier.wait()
            results.append(getattr(tracer, name)(lps, buffer_size=_BUFFER))
        return results

    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = {name: pool.submit(work, name) for name in expected}
        outcomes = {name: future.result() for name, future in futures.items()}
    for name, results in outcomes.items():
        for traces in results:
            _assert_same_traces(traces, expected[name])


def test_trace_fbwd_on_shared_tracer_from_threads_matches_serial(make_tracer, coarse_fields, lps):
    serial = make_tracer(coarse_fields).trace_fbwd(lps, buffer_size=_BUFFER)
    tracer = make_tracer(coarse_fields, num_threads=1)

    def work(_: int) -> Any:
        return tracer.trace_fbwd(lps, buffer_size=_BUFFER)

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(work, range(16)))
    for traces in results:
        _assert_same_traces(traces, serial)


@pytest.mark.parametrize("direction, name", [("f", "trace_fwd"), ("b", "trace_bwd")])
def test_plain_trace_follows_stored_direction(make_tracer, coarse_fields, lps, direction, name):
    expected = getattr(make_tracer(coarse_fields), name)(lps, buffer_size=_BUFFER)
    tracer = make_tracer(coarse_fields)
    tracer.set_tracing_direction(direction)
    _assert_same_traces(tracer.trace(lps, buffer_size=_BUFFER), expected)


@pytest.mark.parametrize(
    "name, flags", [("trace_fwd", (True, False)), ("trace_bwd", (False, True))],
)
def test_trace_fwd_still_sets_the_stored_direction_flags(
    make_tracer, coarse_fields, lps, name, flags,
):
    tracer = make_tracer(coarse_fields)
    getattr(tracer, name)(lps, buffer_size=_BUFFER)
    assert (tracer["trace_fwd_"], tracer["trace_bwd_"]) == flags


def test_combined_fbwd_equals_combined_serial_directions(make_tracer, coarse_fields, lps):
    tracer = make_tracer(coarse_fields)
    expected = combine_fwd_bwd_traces(
        tracer.trace_fwd(lps, buffer_size=_BUFFER), tracer.trace_bwd(lps, buffer_size=_BUFFER),
    )
    _assert_same_traces(tracer.trace_fbwd(lps, buffer_size=_BUFFER), expected)

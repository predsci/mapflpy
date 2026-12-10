"""Tests for tracing from several Python threads and for the readers-writer lock."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import threading

from numpy.testing import assert_allclose
from numpy.testing import assert_array_equal

from mapflpy.tracer import _ReadWriteLock

_BUFFER = 600


def _assert_same_traces(a, b) -> None:
    """Assert that two ``Traces`` are bitwise identical."""
    for x, y in zip(a, b):
        assert_array_equal(x, y)


def test_concurrent_tracing_from_python_threads_matches_serial(make_tracer, coarse_fields,
                                                               tilted_fields, lps):
    fields = (coarse_fields, tilted_fields)
    tracers = [make_tracer(fields[i % 2], num_threads=2) for i in range(4)]
    serial = {
        (i % 2, name): getattr(make_tracer(fields[i % 2]), name)(lps, buffer_size=_BUFFER)
        for i in range(2) for name in ("trace_fwd", "trace_bwd")
    }

    def work(index: int):
        tracer = tracers[index % 4]
        results = []
        for repeat in range(6):
            name = "trace_fwd" if (index + repeat) % 2 else "trace_bwd"
            results.append(((index % 4) % 2, name, getattr(tracer, name)(lps, buffer_size=_BUFFER)))
        return results

    with ThreadPoolExecutor(max_workers=8) as pool:
        batches = list(pool.map(work, range(8)))
    for batch in batches:
        for which, name, traces in batch:
            _assert_same_traces(traces, serial[which, name])


def test_integration_tracers_with_different_scalar_fields_are_isolated(make_tracer, coarse_fields,
                                                                       scalar_files, lps):
    twos, threes = scalar_files
    length = make_tracer(coarse_fields).trace_fwd(lps, buffer_size=_BUFFER).integral
    tracers = [
        make_tracer(coarse_fields, integrate_along_fl_=True, scalar_input_file_=str(path))
        for path in (twos, threes)
    ]
    plain = make_tracer(coarse_fields)
    for tracer in (*tracers, plain):
        tracer.set_tracing_direction("f")
        tracer.run()

    def work(index: int):
        tracer = (*tracers, plain)[index % 3]
        return index % 3, tracer.trace(lps, buffer_size=_BUFFER)

    with ThreadPoolExecutor(max_workers=6) as pool:
        results = list(pool.map(work, range(18)))
    expected = (2.0 * length, 3.0 * length, length)
    for which, traces in results:
        assert_allclose(traces.integral, expected[which], rtol=1e-6)


def test_integral_is_independent_of_num_threads(make_tracer, coarse_fields, scalar_files, lps):
    twos, _ = scalar_files
    serial = make_tracer(coarse_fields, num_threads=1, integrate_along_fl_=True,
                         scalar_input_file_=str(twos))
    parallel = make_tracer(coarse_fields, num_threads=4, integrate_along_fl_=True,
                           scalar_input_file_=str(twos))
    _assert_same_traces(serial.trace_fwd(lps, buffer_size=_BUFFER),
                        parallel.trace_fwd(lps, buffer_size=_BUFFER))


def test_exclusive_lock_is_not_starved_by_readers():
    lock = _ReadWriteLock()
    order: list[str] = []
    first_reader_in = threading.Event()
    release_first_reader = threading.Event()
    writer_waiting = threading.Event()

    def first_reader() -> None:
        with lock.shared():
            first_reader_in.set()
            release_first_reader.wait(10)

    def writer() -> None:
        writer_waiting.set()
        with lock.exclusive():
            order.append("writer")

    def late_reader() -> None:
        with lock.shared():
            order.append("late reader")

    threads = [threading.Thread(target=first_reader)]
    threads[0].start()
    assert first_reader_in.wait(10)
    threads.append(threading.Thread(target=writer))
    threads[1].start()
    assert writer_waiting.wait(10)
    while lock._writers_waiting == 0:
        threading.Event().wait(0.001)
    threads.append(threading.Thread(target=late_reader))
    threads[2].start()
    threading.Event().wait(0.05)
    assert order == []
    release_first_reader.set()
    for thread in threads:
        thread.join(10)
    assert order == ["writer", "late reader"]


def test_shared_mode_admits_several_readers():
    lock = _ReadWriteLock()
    barrier = threading.Barrier(3, timeout=10)

    def reader() -> None:
        with lock.shared():
            barrier.wait()

    threads = [threading.Thread(target=reader) for _ in range(3)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join(10)
    assert not any(thread.is_alive() for thread in threads)

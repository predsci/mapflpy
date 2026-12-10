"""Tests that invalid input raises before the Fortran code can abort the process."""
from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.test_tracer.conftest import CallLog

_ALWAYS_FORBIDDEN = {"trace_batch", "run_modes"}
_PUSHES = {"tracer_set_field", "tracer_set_step", "tracer_set_scalar"}
_BUFFER = 600


def _nan_launch_point(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    points = np.array([[2.0], [1.0], [np.nan]])
    return lambda: tracer.trace(points, buffer_size=_BUFFER)


def _nan_field_value(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    br, _, _, r, t, p = fields
    bad = br.copy()
    bad[3, 4, 5] = np.nan
    tracer.br = (bad, r, t, p)
    return tracer.run


def _non_monotonic_scale(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    br, _, _, r, t, p = fields
    swapped = t.copy()
    swapped[[2, 3]] = swapped[[3, 2]]
    tracer.br = (br, r, swapped, p)
    return tracer.run


def _bad_staggering(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    _, _, bp, r, t, p = fields
    tracer.bp = (np.ones((7, len(t), len(r))), r, t, p[:7])
    return tracer.run


def _make_set(key: str, value: Any) -> Callable[[Any, tuple, Path], Callable[[], Any]]:
    def build(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
        tracer[key] = value
        return tracer.run
    return build


def _missing_scalar_file(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    tracer.update(integrate_along_fl_=True, scalar_input_file_=str(tmp_path / "missing.h5"))
    return tracer.run


def _both_scalar_modes(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    tracer.update(integrate_along_fl_=True, max_along_fl_=True,
                  scalar_input_file_=str(tmp_path))
    return tracer.run


def _buffer_too_small(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    return lambda: tracer.trace([2.0, 1.0, 1.0], buffer_size=1)


def _num_threads_attribute(value: int) -> Callable[[Any, tuple, Path], Callable[[], Any]]:
    def build(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
        def action() -> None:
            tracer.num_threads = value
        return action
    return build


def _long_path(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    tracer.update(trace_3d_=True, volume3d_output_file_r_="x" * 513)
    return tracer.run


def _long_root(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    tracer.update(trace_3d_=True, write_traces_root_="x" * 65)
    return tracer.run


def _missing_mesh_file(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    tracer.update(trace_3d_=True, mesh_file_r_=str(tmp_path / "missing_mesh.h5"))
    return tracer.run


def _empty_mesh(tracer: Any, fields: tuple, tmp_path: Path) -> Callable[[], Any]:
    tracer.update(trace_3d_=True, nrss_=0)
    return tracer.run


_CASES = {
    "nan-launch-point": (ValueError, _nan_launch_point, False),
    "nan-field-value": (ValueError, _nan_field_value, False),
    "non-monotonic-scale": (ValueError, _non_monotonic_scale, False),
    "bad-staggering": (ValueError, _bad_staggering, True),
    "dsmult-zero": (ValueError, _make_set("dsmult_", 0.0), False),
    "dsmult-negative": (ValueError, _make_set("dsmult_", -1.0), False),
    "ds-min-zero": (ValueError, _make_set("ds_min_", 0.0), False),
    "ds-lmax-nan": (ValueError, _make_set("ds_lmax_", float("nan")), False),
    "missing-scalar-file": (FileNotFoundError, _missing_scalar_file, False),
    "both-scalar-modes": (ValueError, _both_scalar_modes, False),
    "analytic-function": (NotImplementedError, _make_set("use_analytic_function_", True), False),
    "buffer-size-below-2": (ValueError, _buffer_too_small, False),
    "num-threads-zero": (ValueError, _num_threads_attribute(0), False),
    "num-threads-100000": (ValueError, _num_threads_attribute(100000), False),
    "path-too-long": (ValueError, _long_path, False),
    "write-traces-root-too-long": (ValueError, _long_root, False),
    "missing-mesh-file": (FileNotFoundError, _missing_mesh_file, False),
    "empty-uniform-mesh": (ValueError, _empty_mesh, False),
}


@pytest.mark.parametrize("case", list(_CASES))
def test_invalid_input_raises_before_fortran(case, make_tracer, coarse_fields, tmp_path):
    exception, build, fortran_checks_it = _CASES[case]
    tracer = make_tracer(coarse_fields)
    action = build(tracer, coarse_fields, tmp_path)
    log = CallLog(tracer._mapfl)
    tracer._mapfl = log
    with pytest.raises(exception):
        action()
    forbidden = _ALWAYS_FORBIDDEN if fortran_checks_it else _ALWAYS_FORBIDDEN | _PUSHES
    assert not forbidden & set(log.calls)


@pytest.mark.parametrize("num_threads", [0, -1, 100000, 513, 2.5, "4", True])
def test_constructor_rejects_invalid_num_threads(Tracer, num_threads):
    with pytest.raises(ValueError, match="num_threads"):
        Tracer(num_threads=num_threads)


def test_missing_field_component_raises_type_error(Tracer):
    with Tracer() as tracer:
        with pytest.raises(TypeError, match="'br'"):
            tracer.run()


@pytest.mark.parametrize(
    ("routine", "ierr", "exception"),
    [
        ("tracer_set_field", 2, ValueError),
        ("tracer_set_field", 5, ValueError),
        ("tracer_set_step", 1, RuntimeError),
        ("tracer_set_scalar", 3, FileNotFoundError),
        ("trace_batch", 3, ValueError),
        ("run_modes", 3, FileNotFoundError),
        ("trace_batch", 99, RuntimeError),
    ],
)
def test_ierr_codes_map_to_exceptions_naming_the_cause(routine, ierr, exception):
    from mapflpy.tracer import _check_ierr

    with pytest.raises(exception, match=routine):
        _check_ierr(routine, ierr)
    _check_ierr(routine, 0)

"""Tests for the ``map_pt_*`` helpers and the deprecated ``timeout`` and ``context`` options."""
from __future__ import annotations

from functools import partial
import warnings

import numpy as np
from numpy.testing import assert_array_equal
import pytest

from mapflpy.scripts import (inter_domain_tracing, map_field_lines_in_parallel, map_pt_backward,
                             map_pt_forward, run_backward_tracing, run_forward_tracing,
                             run_fwdbwd_tracing)
from mapflpy.tracer import Tracer
from psi_io import wrhdf_3d
from tests.utils import _BASE_MESH_PARAMS, _DOMAIN_RANGES, _OLD_MAS_MAPPING, dipole_field

_P1D = np.linspace(0.2, 6.0, 7)
_T1D = np.linspace(0.3, 2.8, 5)
_RADIUS = {"f": 1.5, "b": 9.5}


def _write_dipole(directory, suffix="", **mesh_params):
    """Write a dipole field to ``directory`` and return the ``br``, ``bt`` and ``bp`` paths."""
    br, bt, bp, r, t, p = dipole_field(**{**_BASE_MESH_PARAMS, **_OLD_MAS_MAPPING["new_mas"],
                                          **mesh_params})
    paths = []
    for name, data in zip(("br", "bt", "bp"), (br, bt, bp)):
        path = directory / f"{name}{suffix}.h5"
        wrhdf_3d(str(path), r, t, p, data)
        paths.append(str(path))
    return tuple(paths)


@pytest.fixture(scope="module")
def field_paths(tmp_path_factory):
    """Paths of one dipole ``br``, ``bt`` and ``bp`` file set."""
    return _write_dipole(tmp_path_factory.mktemp("scripts_dipole"))


@pytest.fixture(scope="module")
def interdomain_paths(tmp_path_factory):
    """Paths of the coronal and heliospheric dipole file sets, split at ``r = 4``."""
    directory = tmp_path_factory.mktemp("scripts_interdomain")
    return (_write_dipole(directory, "_cor", **_DOMAIN_RANGES["cor"])
            + _write_dipole(directory, "_hel", **_DOMAIN_RANGES["hel"]))


def _grid_launch_points(direction):
    """Return the ``(3, N)`` launch points of the test grid, in ``map_pt_*`` order."""
    p2d, t2d = np.meshgrid(_P1D, _T1D)
    r2d = np.full_like(p2d, _RADIUS[direction])
    return np.stack([r2d.ravel(), t2d.ravel(), p2d.ravel()], axis=0), p2d.shape


def _check_map_pt_matches_single_tracer(field_paths, direction, script, map_pt):
    """Compare ``map_pt`` with one tracer and with the thread-pool route for ``script``."""
    lps, shape = _grid_launch_points(direction)
    with Tracer(*field_paths, num_threads=1) as tracer:
        solo = tracer.trace_fwd(lps, buffer_size=3) if direction == "f" \
            else tracer.trace_bwd(lps, buffer_size=3)

    mapping = map_pt(*field_paths, _P1D, _T1D, radius=_RADIUS[direction], nproc=3)

    for i, field in enumerate((mapping.r, mapping.t, mapping.p)):
        assert field.shape == shape
        assert_array_equal(field.ravel(), solo.end_pos[i])
    assert mapping.traced_to_boundary.shape == shape
    assert_array_equal(mapping.traced_to_boundary.ravel(), solo.traced_to_boundary)
    assert mapping.integral.shape == shape
    assert_array_equal(mapping.integral.ravel(), solo.integral)

    trace_function = partial(script, *field_paths, buffer_size=3, num_threads=1)
    r2d = np.full(shape, _RADIUS[direction])
    p2d, t2d = np.meshgrid(_P1D, _T1D)
    pooled = map_field_lines_in_parallel(trace_function, r2d, t2d, p2d, nproc=3)
    for new, old in zip(mapping, pooled):
        assert_array_equal(new, old)


def test_map_pt_forward_matches_single_tracer_endpoints(field_paths):
    _check_map_pt_matches_single_tracer(field_paths, "f", run_forward_tracing, map_pt_forward)


def test_map_pt_backward_matches_single_tracer_endpoints(field_paths):
    _check_map_pt_matches_single_tracer(field_paths, "b", run_backward_tracing, map_pt_backward)


@pytest.mark.parametrize(("direction", "map_pt"), [("f", map_pt_forward), ("b", map_pt_backward)])
def test_map_pt_clamps_nproc_to_the_thread_limit(field_paths, monkeypatch, direction, map_pt):
    requested = []

    def spy(*args, num_threads=None, **kwargs):
        requested.append(num_threads)
        return Tracer(*args, num_threads=1, **kwargs)

    monkeypatch.setattr("mapflpy.scripts.Tracer", spy)
    clamped = map_pt(*field_paths, _P1D, _T1D, radius=_RADIUS[direction], nproc=100000)
    assert requested == [512]
    monkeypatch.undo()
    reference = map_pt(*field_paths, _P1D, _T1D, radius=_RADIUS[direction], nproc=1)
    for new, old in zip(clamped, reference):
        assert_array_equal(new, old)


def _calls(field_paths, interdomain_paths):
    """Return one callable per public entry point that accepts ``timeout`` and ``context``."""
    lps = np.array([[1.5], [1.0], [1.0]])
    return {
        "forward": lambda **kw: run_forward_tracing(*field_paths, lps, buffer_size=50, **kw),
        "backward": lambda **kw: run_backward_tracing(*field_paths, lps, buffer_size=50, **kw),
        "fwdbwd": lambda **kw: run_fwdbwd_tracing(*field_paths, lps, buffer_size=50, **kw),
        "map_pt_forward": lambda **kw: map_pt_forward(*field_paths, _P1D[:2], _T1D[:2],
                                                      nproc=1, **kw),
        "map_pt_backward": lambda **kw: map_pt_backward(*field_paths, _P1D[:2], _T1D[:2],
                                                        radius=9.5, nproc=1, **kw),
        "inter_domain": lambda **kw: inter_domain_tracing(*interdomain_paths, lps,
                                                          buffer_size=50, **kw),
    }


@pytest.fixture
def entry_points(field_paths, interdomain_paths):
    """Map each public entry point to a callable taking only the options under test."""
    return _calls(field_paths, interdomain_paths)


@pytest.mark.parametrize("name", ["forward", "backward", "fwdbwd", "map_pt_forward",
                                  "map_pt_backward", "inter_domain"])
@pytest.mark.parametrize("options", [{"timeout": 5.0}, {"context": "spawn"},
                                     {"timeout": 5.0, "context": "fork"}],
                         ids=["timeout", "context", "both"])
def test_scripts_warn_on_timeout_and_context(entry_points, name, options):
    with pytest.warns(DeprecationWarning, match="ignored") as record:
        entry_points[name](**options)
    ours = [w for w in record if "ignored" in str(w.message)]
    assert len(ours) == 1
    assert all(key in str(ours[0].message) for key in options)
    assert ours[0].filename == __file__


@pytest.mark.parametrize("name", ["forward", "backward", "fwdbwd", "map_pt_forward",
                                  "map_pt_backward", "inter_domain"])
def test_scripts_do_not_warn_without_timeout_or_context(entry_points, name):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        entry_points[name]()

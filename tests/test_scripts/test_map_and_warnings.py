"""Tests for the ``map_pt_*`` helpers and the removal of ``timeout``, ``context`` and the pooled mapper."""
from __future__ import annotations

import inspect

import numpy as np
from numpy.testing import assert_array_equal
import pytest

import mapflpy.globals
import mapflpy.scripts
from mapflpy.scripts import map_pt_backward, map_pt_forward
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


def _check_map_pt_matches_single_tracer(field_paths, direction, map_pt):
    """Compare ``map_pt`` with one tracer."""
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


def test_map_pt_forward_matches_single_tracer_endpoints(field_paths):
    _check_map_pt_matches_single_tracer(field_paths, "f", map_pt_forward)


def test_map_pt_backward_matches_single_tracer_endpoints(field_paths):
    _check_map_pt_matches_single_tracer(field_paths, "b", map_pt_backward)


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


@pytest.mark.parametrize("map_pt", [map_pt_forward, map_pt_backward])
def test_map_pt_signatures_have_no_timeout_or_context(map_pt):
    names = list(inspect.signature(map_pt).parameters)
    assert "timeout" not in names
    assert "context" not in names
    assert names[names.index("radius") + 1] == "nproc"


def test_scripts_module_has_no_removed_names():
    assert not hasattr(mapflpy.scripts, "map_field_lines_in_parallel")
    assert not hasattr(mapflpy.scripts, "_warn_ignored_options")
    assert not hasattr(mapflpy.globals, "ContextType")

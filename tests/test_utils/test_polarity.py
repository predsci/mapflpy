"""
Tests for :func:`mapflpy.utils.get_fieldline_polarity`.
"""
from __future__ import annotations

from pathlib import Path
from typing import Tuple

import numpy as np
import pytest
from numpy.typing import NDArray
from psi_io import interpolate_positions_from_hdf, wrhdf_3d

from mapflpy.globals import Polarity, Traces
from mapflpy.utils import get_fieldline_polarity
from tests.utils import dipole_field

_R0 = 1.0
_R1 = 10.0
_POSITIVE = Polarity.R0_R1_POS
_NEGATIVE = Polarity.R0_R1_NEG


@pytest.fixture(scope="module")
def br_file(tmp_path_factory: pytest.TempPathFactory) -> Tuple[Path, NDArray[float]]:
    """
    Write a coarse dipole Br field and return its path and a table of inner footpoints.

    Parameters
    ----------
    tmp_path_factory : pytest.TempPathFactory
        Factory for the module-scoped temporary directory.

    Returns
    -------
    path : Path
        Location of the Br HDF file.
    footpoints : ndarray
        Array of shape (3, K) of inner-boundary grid nodes with strong Br of both signs.
    """
    br, _, _, r, t, p = dipole_field(r0=_R0, r1=_R1, r_resolution=21, t_resolution=31, p_resolution=61)
    path = tmp_path_factory.mktemp("polarity") / "br.h5"
    wrhdf_3d(str(path), r, t, p, br)
    br_inner = br[:, :, 0]
    strong = np.argwhere(np.abs(br_inner) > 0.5 * np.abs(br_inner).max())
    pos = strong[br_inner[tuple(strong.T)] > 0][::37][:3]
    neg = strong[br_inner[tuple(strong.T)] < 0][::37][:3]
    idx = np.concatenate((pos, neg))
    footpoints = np.stack((np.full(len(idx), r[0]), t[idx[:, 1]], p[idx[:, 0]]))
    return path, footpoints


def _expected_signs(path: Path, footpoints: NDArray[float]) -> NDArray[Polarity]:
    """
    Compute the polarity of each footpoint independently, one point at a time.

    Parameters
    ----------
    path : Path
        Location of the Br HDF file.
    footpoints : ndarray
        Array of shape (3, N) of inner-boundary positions.

    Returns
    -------
    polarity : ndarray of Polarity
        Open-line polarity per footpoint.
    """
    values = [interpolate_positions_from_hdf(str(path), *footpoints[:, [i]])[0]
              for i in range(footpoints.shape[1])]
    return np.array([_NEGATIVE if v < 0 else _POSITIVE for v in values], dtype=Polarity)


def _interleaved_endpoints(footpoints: NDArray[float]) -> Tuple[NDArray[float], NDArray[float]]:
    """
    Build start and end positions alternating inner-to-outer and outer-to-inner lines.

    Parameters
    ----------
    footpoints : ndarray
        Array of shape (3, N) of inner-boundary positions.

    Returns
    -------
    start, end : ndarray
        Arrays of shape (3, N); odd-numbered lines run from the outer to the inner boundary.
    """
    outer = footpoints.copy()
    outer[0] = _R1
    inverted = np.arange(footpoints.shape[1]) % 2 == 1
    start = np.where(inverted, outer, footpoints)
    end = np.where(inverted, footpoints, outer)
    return start, end


def test_polarity_sign_matches_each_lines_inner_footpoint(br_file):
    """Each open line takes the sign of Br at its own inner footpoint."""
    path, footpoints = br_file
    order = [0, 3, 4, 1, 2, 5]
    footpoints = footpoints[:, order]
    expected = _expected_signs(path, footpoints)
    assert len(set(expected)) == 2
    start, end = _interleaved_endpoints(footpoints)
    result = get_fieldline_polarity(_R0, _R1, path, start, end)
    np.testing.assert_array_equal(result, expected)


def test_polarity_is_invariant_to_endpoint_order(br_file):
    """Swapping start and end of every line gives the same result."""
    path, footpoints = br_file
    start, end = _interleaved_endpoints(footpoints[:, [0, 3, 4, 1, 2, 5]])
    forward = get_fieldline_polarity(_R0, _R1, path, start, end)
    swapped = get_fieldline_polarity(_R0, _R1, path, end, start)
    np.testing.assert_array_equal(forward, swapped)


def test_polarity_closed_disconnected_and_error_classes(br_file):
    """Closed, disconnected and non-boundary lines are classified without sampling Br."""
    path, footpoints = br_file
    mid = footpoints[:, [0]].copy()
    mid[0] = 5.0
    inner = footpoints[:, [0]]
    outer = inner.copy()
    outer[0] = _R1
    start = np.hstack((inner, outer, mid, inner))
    end = np.hstack((inner, outer, outer, mid))
    result = get_fieldline_polarity(_R0, _R1, path, start, end)
    np.testing.assert_array_equal(
        result, [Polarity.R0_R0, Polarity.R1_R1, Polarity.ERROR, Polarity.ERROR])


def test_polarity_accepts_traces_geometry_and_endpoint_pair_inputs(br_file):
    """A `Traces` tuple, a geometry array and a start/end pair give identical results."""
    path, footpoints = br_file
    start, end = _interleaved_endpoints(footpoints[:, [0, 3, 4, 1, 2, 5]])
    n = start.shape[1]
    geometry = np.full((4, 3, n), np.nan)
    geometry[0] = start
    geometry[1] = 0.5 * (start + end)
    geometry[2] = end
    traces = Traces(geometry, start, end, np.ones(n, dtype=bool), np.zeros(n))
    from_pair = get_fieldline_polarity(_R0, _R1, path, start, end)
    from_traces = get_fieldline_polarity(_R0, _R1, path, traces)
    from_geometry = get_fieldline_polarity(_R0, _R1, path, geometry)
    np.testing.assert_array_equal(from_traces, from_pair)
    np.testing.assert_array_equal(from_geometry, from_pair)

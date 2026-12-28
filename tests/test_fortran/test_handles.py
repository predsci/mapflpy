"""
Tests for the handle-based Fortran interface (``mapflpy_fortran.mapfl``).

These tests call the compiled module directly: ``tracer_create``,
``tracer_set_field``, ``tracer_set_step``, ``tracer_set_scalar``,
``trace_batch``, ``run_modes`` and ``tracer_destroy``.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
import json
import re
import subprocess
import sys
from types import SimpleNamespace
from typing import Any

import numpy as np
from numpy.testing import assert_allclose
from numpy.testing import assert_array_equal
from numpy.typing import NDArray
from psi_io import wrhdf_3d
import pytest

from mapflpy.globals import DEFAULT_PARAMS
from mapflpy.utils import trim_fieldline_nan_buffer
from tests.utils import _BASE_LPS_PARAMS
from tests.utils import _BASE_MESH_PARAMS
from tests.utils import _MESH_RESO_MAPPING
from tests.utils import _OLD_MAS_MAPPING
from tests.utils import _TEST_TOLERANCES
from tests.utils import _TRACING_DIR_MAPPING
from tests.utils import compute_weighted_fieldline_difference
from tests.utils import dipole_field

_BUFFER = 1000

_STEP: dict[str, Any] = dict(
    ds_variable=True,
    ds_min=5e-5,
    ds_max=10.0,
    ds_over_rc=0.0025,
    ds_lmax=5000.0,
    ds_limit_by_local_mesh=True,
    ds_local_mesh_factor=1.0,
    set_ds_automatically=True,
    dsmult=1.0,
)

FieldTuple = tuple[NDArray, NDArray, NDArray, NDArray, NDArray, NDArray]


@pytest.fixture
def mapfl() -> Any:
    """
    Return the compiled ``mapfl`` module.

    Returns
    -------
    Any
        ``mapflpy.fortran.mapflpy_fortran.mapfl``.
    """
    import mapflpy.fortran.mapflpy_fortran as compiled

    return compiled.mapfl


class _Factory:
    """
    Create tracer handles and destroy whatever is left at the end of a test.

    Parameters
    ----------
    mapfl : Any
        The compiled ``mapfl`` module.
    """

    def __init__(self, mapfl: Any) -> None:
        self.mapfl = mapfl
        self.handles: list[int] = []

    def create(
        self, fields: FieldTuple, *, cubic: bool = False, with_step: bool = True, **step: Any,
    ) -> int:
        """
        Create a tracer, load a field and (optionally) set the step parameters.

        Parameters
        ----------
        fields : tuple
            ``(br, bt, bp, r, t, p)`` as returned by :func:`tests.utils.dipole_field`.
        cubic : bool
            Build cubic splines.
        with_step : bool
            Call ``tracer_set_step`` with the defaults updated by ``step``.
        **step
            Overrides for the step parameters.

        Returns
        -------
        int
            The tracer handle.
        """
        handle = self.mapfl.tracer_create()
        assert handle > 0
        self.handles.append(handle)
        assert set_field(self.mapfl, handle, fields, cubic=cubic) == 0
        if with_step:
            assert self.mapfl.tracer_set_step(handle, **{**_STEP, **step}) == 0
        return handle

    def destroy_all(self) -> None:
        """Destroy every handle that is still alive."""
        for handle in self.handles:
            self.mapfl.tracer_destroy(handle)
        self.handles.clear()


@pytest.fixture
def tracers(mapfl: Any) -> Iterator[_Factory]:
    """
    Provide a handle factory that cleans up after the test.

    Parameters
    ----------
    mapfl : Any
        The compiled ``mapfl`` module.

    Yields
    ------
    _Factory
        The factory.
    """
    factory = _Factory(mapfl)
    yield factory
    factory.destroy_all()


def set_field(
    mapfl: Any,
    handle: int,
    fields: FieldTuple,
    *,
    cubic: bool = False,
    domain_r_min: float = 1.0,
    domain_r_max: float = 300.0,
) -> int:
    """
    Call ``tracer_set_field`` with a dipole field (``(n_p, n_t, n_r)`` arrays).

    Parameters
    ----------
    mapfl : Any
        The compiled ``mapfl`` module.
    handle : int
        Tracer handle.
    fields : tuple
        ``(br, bt, bp, r, t, p)``.
    cubic : bool
        Build cubic splines.
    domain_r_min, domain_r_max : float
        Radial domain limits.

    Returns
    -------
    int
        The ``ierr`` code.
    """
    br, bt, bp, r, t, p = fields
    return mapfl.tracer_set_field(
        handle,
        br.T,
        r,
        t,
        p,
        bt.T,
        r,
        t,
        p,
        bp.T,
        r,
        t,
        p,
        cubic,
        domain_r_min,
        domain_r_max,
        False,
    )


def trace(
    mapfl: Any,
    handle: int,
    lps: NDArray,
    direction: int,
    *,
    num_threads: int = 2,
    buffer_size: int = _BUFFER,
) -> SimpleNamespace:
    """
    Call ``trace_batch`` and name its outputs.

    Parameters
    ----------
    mapfl : Any
        The compiled ``mapfl`` module.
    handle : int
        Tracer handle.
    lps : ndarray
        Launch points, shape ``(3, N)``.
    direction : int
        ``+1`` or ``-1``.
    num_threads : int
        Number of OpenMP threads.
    buffer_size : int
        Points per field line in the output.

    Returns
    -------
    SimpleNamespace
        ``s1``, ``s``, ``traced``, ``svec`` and ``ierr``.
    """
    s1, s, traced, svec, ierr = mapfl.trace_batch(
        handle=handle,
        direction=direction,
        num_threads=num_threads,
        s0=np.asfortranarray(lps, dtype=np.float64),
        svec_n=buffer_size,
    )
    return SimpleNamespace(s1=s1, s=s, traced=traced, svec=svec, ierr=ierr)


def launch_points(r_values: NDArray, n_t: int = 4, n_p: int = 8) -> NDArray:
    """
    Build a ``(3, N)`` grid of launch points.

    Parameters
    ----------
    r_values : ndarray
        Radii.
    n_t, n_p : int
        Number of colatitudes and longitudes.

    Returns
    -------
    ndarray
        Launch points.
    """
    mesh = np.meshgrid(
        r_values, np.linspace(0, np.pi, n_t), np.linspace(0, 2 * np.pi, n_p), indexing="ij",
    )
    return np.stack([m.ravel() for m in mesh])


def uniform_field(n_r: int, n_t: int, n_p: int) -> FieldTuple:
    """
    Build a trivial field with valid scales, shaped like :func:`dipole_field` output.

    Parameters
    ----------
    n_r, n_t, n_p : int
        Number of points in each dimension.

    Returns
    -------
    tuple
        ``(br, bt, bp, r, t, p)``.
    """
    r = np.linspace(1.0, 2.0, n_r)
    t = np.linspace(0.0, np.pi, n_t)
    p = np.linspace(0.0, 2 * np.pi, n_p)
    ones = np.ones((n_p, n_t, n_r))
    return ones, ones.copy(), ones.copy(), r, t, p


_LEAK_SCRIPT = """
import json, sys
import numpy as np
cfg = json.loads(sys.argv[1])
sys.path.append(cfg["root"])
import mapflpy.fortran.mapflpy_fortran as compiled
from tests.utils import _BASE_MESH_PARAMS, _MESH_RESO_MAPPING, _OLD_MAS_MAPPING, dipole_field
mapfl = compiled.mapfl
step = dict(ds_variable=True, ds_min=5e-5, ds_max=10.0, ds_over_rc=0.0025, ds_lmax=5000.0,
            ds_limit_by_local_mesh=True, ds_local_mesh_factor=1.0, set_ds_automatically=True, dsmult=1.0)
br, bt, bp, r, t, p = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING[cfg["res"]],
                                   **_OLD_MAS_MAPPING[cfg["mas"]])

def load(handle):
    return mapfl.tracer_set_field(handle, br.T, r, t, p, bt.T, r, t, p, bp.T, r, t, p,
                                  cfg["cubic"], 1.0, 300.0, False)

def rss_mib():
    # Linux carries the parent's peak RSS into a child's ru_maxrss across fork and exec,
    # which hides the child's growth; VmHWM is the peak of this process alone.
    if sys.platform.startswith("linux"):
        with open("/proc/self/status") as status:
            for line in status:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024
        raise RuntimeError("VmHWM not found in /proc/self/status")
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / (1024 ** 2 if sys.platform == "darwin" else 1024)

held = mapfl.tracer_create()
def cycle():
    global held
    if cfg["mode"] == "replace":
        if cfg["leak"]:
            held = mapfl.tracer_create()
        assert load(held) == 0
        assert mapfl.tracer_set_step(held, **step) == 0
    else:
        handle = mapfl.tracer_create()
        assert load(handle) == 0
        assert mapfl.tracer_set_step(handle, **step) == 0
        if not cfg["leak"]:
            assert mapfl.tracer_destroy(handle) == 0

for _ in range(6):
    cycle()
before = rss_mib()
for _ in range(cfg["iterations"]):
    cycle()
print(rss_mib() - before)
"""

_LEAK_ITERATIONS = 60
_LEAK_THRESHOLD_MIB = 250.0


def rss_growth_mib(
    *, res: str, mas: str, cubic: bool, mode: str, leak: bool = False,
) -> float:
    """
    Measure how much a repeated tracer setup grows the resident memory of a fresh process.

    The cycles run in a child process so that the high-water mark of the test
    session does not hide a leak; the child reports its own peak RSS (``VmHWM`` on Linux, where
    ``ru_maxrss`` includes the parent's peak, and ``ru_maxrss`` elsewhere; both are
    meaningful in a fresh process and immune to memory compression) before and after ``_LEAK_ITERATIONS`` cycles, after six warm-up cycles.

    Parameters
    ----------
    res : str
        Mesh resolution key of ``_MESH_RESO_MAPPING``.
    mas : str
        ``"old_mas"`` (phi point is added by ``set_btype``) or ``"new_mas"``.
    cubic : bool
        Build cubic splines.
    mode : str
        ``"cycle"`` (create, set field and step, destroy) or ``"replace"``
        (set the field of one handle again).
    leak : bool, optional
        Test-side deliberate leak: skip ``tracer_destroy`` (``"cycle"``) or use a
        new handle each time (``"replace"``). Default is ``False``.

    Returns
    -------
    float
        RSS growth in MiB over the measured cycles.
    """
    # The repository root is appended to the child's path, after site-packages, so that
    # ``tests`` is importable while an installed mapflpy is not shadowed by the source tree.
    root = Path(__file__).resolve().parents[2]
    cfg = {"res": res, "mas": mas, "cubic": cubic, "mode": mode, "leak": leak,
           "iterations": _LEAK_ITERATIONS, "root": str(root)}
    out = subprocess.run(
        [sys.executable, "-c", _LEAK_SCRIPT, json.dumps(cfg)],
        capture_output=True, text=True, check=True,
    )
    return float(out.stdout.strip().splitlines()[-1])


def test_two_handles_with_different_fields_trace_independently(
    mapfl: Any, tracers: _Factory,
) -> None:
    """Interleaved tracers give each their own field's result, equal to a solo run."""
    base = {**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"]}
    fields_a = dipole_field(**{**base, "lon": 180.0, "lat": 45.0})
    fields_b = dipole_field(**{**base, "lon": 60.0, "lat": -30.0})
    lps = launch_points(np.array([1.5, 4.5]))

    handle_a = tracers.create(fields_a)
    solo_a = trace(mapfl, handle_a, lps, +1)
    handle_b = tracers.create(fields_b)
    after_a = trace(mapfl, handle_a, lps, +1)
    with_b = trace(mapfl, handle_b, lps, +1)
    tracers.destroy_all()
    handle_b_solo = tracers.create(fields_b)
    solo_b = trace(mapfl, handle_b_solo, lps, +1)

    assert solo_a.ierr == after_a.ierr == with_b.ierr == solo_b.ierr == 0
    assert_array_equal(solo_a.svec, after_a.svec)
    assert_array_equal(solo_a.s1, after_a.s1)
    assert_array_equal(with_b.svec, solo_b.svec)
    assert not np.allclose(solo_a.s1, with_b.s1)


@pytest.mark.parametrize("direction_name, direction", [("fwd", +1), ("bwd", -1)])
def test_trace_batch_matches_reference_traces(
    mapfl: Any,
    tracers: _Factory,
    reference_traces: Any,
    mesh_resolution: str,
    mas_type: str,
    direction_name: str,
    direction: int,
) -> None:
    """One batched call reproduces the stored reference traces."""
    fields = dipole_field(
        **_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING[mesh_resolution], **_OLD_MAS_MAPPING[mas_type],
    )
    lps = np.stack(
        [
            m.ravel()
            for m in np.meshgrid(
                _TRACING_DIR_MAPPING[direction_name]["r_values"],
                _BASE_LPS_PARAMS["t_values"],
                _BASE_LPS_PARAMS["p_values"],
                indexing="ij",
            )
        ],
    )
    handle = tracers.create(fields)

    result = trace(mapfl, handle, lps, direction, num_threads=2)

    assert result.ierr == 0
    trimmed = trim_fieldline_nan_buffer(result.svec)
    assert len(trimmed) == lps.shape[1]
    for i, line in enumerate(trimmed):
        reference = reference_traces[f"{mesh_resolution}_{mas_type}_{direction_name}_{i}"]
        wdist = compute_weighted_fieldline_difference(line, reference)
        assert_allclose(wdist, 0, atol=_TEST_TOLERANCES["atol_exact"])


@pytest.mark.parametrize("direction", [+1, -1])
def test_trace_batch_result_is_independent_of_num_threads(
    mapfl: Any, tracers: _Factory, direction: int,
) -> None:
    """Arrays are bit-identical for 1 thread and for many threads."""
    fields = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["normal"])
    lps = launch_points(np.array([1.01, 2.5, 4.5, 9.99]), n_t=7, n_p=12)
    handle = tracers.create(fields, cubic=True)

    serial = trace(mapfl, handle, lps, direction, num_threads=1)
    assert serial.ierr == 0
    for num_threads in (3, 8, 0):
        parallel = trace(mapfl, handle, lps, direction, num_threads=num_threads)
        assert parallel.ierr == 0
        assert_array_equal(serial.svec, parallel.svec)
        assert_array_equal(serial.s1, parallel.s1)
        assert_array_equal(serial.s, parallel.s)
        assert_array_equal(serial.traced, parallel.traced)


def test_trace_batch_unused_buffer_is_nan_and_first_point_is_launch_point(
    mapfl: Any, tracers: _Factory,
) -> None:
    """Each line starts at its launch point and is NaN-padded beyond its last point."""
    fields = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"])
    lps = launch_points(np.array([2.0, 6.0]))
    handle = tracers.create(fields)

    result = trace(mapfl, handle, lps, +1, buffer_size=5000)

    assert result.ierr == 0
    assert_array_equal(result.svec[0], lps)
    n_valid = (~np.isnan(result.svec[:, 0, :])).sum(axis=0)
    assert (n_valid < 5000).all()
    assert np.isnan(result.svec[-1]).all()


@pytest.mark.parametrize("mas_type", ["old_mas", "new_mas"])
@pytest.mark.parametrize("cubic", [False, True])
def test_set_field_does_not_modify_input_arrays(
    tracers: _Factory, mas_type: str, cubic: bool,
) -> None:
    """The field and scales passed in are copied, never changed in place."""
    fields = dipole_field(
        **_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"], **_OLD_MAS_MAPPING[mas_type],
    )
    before = [np.copy(a) for a in fields]

    tracers.create(fields, cubic=cubic)

    for original, saved in zip(fields, before):
        assert_array_equal(original, saved)


def test_set_field_rejects_unknown_staggering_and_nonmonotonic_scales(mapfl: Any) -> None:
    """Invalid fields return their documented ``ierr`` and leave the tracer without a field."""
    handle = mapfl.tracer_create()
    try:
        br, bt, bp, r, t, p = good = uniform_field(6, 7, 8)

        bad_bp = np.ones((7, 7, 6))
        assert mapfl.tracer_set_field(
            handle, br.T, r, t, p, bt.T, r, t, p, bad_bp.T, r, t, p[:7], False, 1.0, 300.0, False,
        ) == 2

        t_swapped = t.copy()
        t_swapped[[2, 3]] = t_swapped[[3, 2]]
        assert set_field(mapfl, handle, (br, bt, bp, r, t_swapped, p)) == 3
        t_nan = t.copy()
        t_nan[3] = np.nan
        assert set_field(mapfl, handle, (br, bt, bp, r, t_nan, p)) == 3
        t_repeat = t.copy()
        t_repeat[3] = t_repeat[2]
        assert set_field(mapfl, handle, (br, bt, bp, r, t_repeat, p)) == 3

        assert set_field(mapfl, handle, uniform_field(1, 7, 8)) == 4
        assert set_field(mapfl, handle, uniform_field(6, 7, 1)) == 4

        assert set_field(mapfl, handle, good, domain_r_min=5.0) == 5

        assert mapfl.tracer_set_step(handle, **_STEP) == 1
        assert set_field(mapfl, handle, good) == 0
        assert mapfl.tracer_set_step(handle, **_STEP) == 0
    finally:
        mapfl.tracer_destroy(handle)


def test_failed_set_field_keeps_the_previous_field(mapfl: Any, tracers: _Factory) -> None:
    """A rejected ``tracer_set_field`` leaves the tracer able to trace as before."""
    fields = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"])
    lps = launch_points(np.array([2.0, 6.0]))
    handle = tracers.create(fields)
    before = trace(mapfl, handle, lps, +1)

    bad_r = fields[3].copy()
    bad_r[[3, 4]] = bad_r[[4, 3]]
    assert set_field(mapfl, handle, (*fields[:3], bad_r, *fields[4:])) == 3
    after = trace(mapfl, handle, lps, +1)

    assert after.ierr == 0
    assert_array_equal(before.svec, after.svec)


def test_destroyed_or_unready_handle_returns_error(mapfl: Any, tracers: _Factory) -> None:
    """Invalid, destroyed, field-less and step-less handles all return ``ierr`` 1."""
    fields = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"])
    lps = launch_points(np.array([2.0]))

    for bad in (0, -1, 99999):
        assert mapfl.tracer_destroy(bad) == 1
        assert trace(mapfl, bad, lps, +1).ierr == 1
        assert mapfl.tracer_set_step(bad, **_STEP) == 1
        assert set_field(mapfl, bad, fields) == 1

    empty = mapfl.tracer_create()
    tracers.handles.append(empty)
    assert mapfl.tracer_set_step(empty, **_STEP) == 1
    assert trace(mapfl, empty, lps, +1).ierr == 1

    assert set_field(mapfl, empty, fields) == 0
    assert trace(mapfl, empty, lps, +1).ierr == 1
    assert mapfl.tracer_set_step(empty, **_STEP) == 0
    assert trace(mapfl, empty, lps, +1).ierr == 0

    assert mapfl.tracer_destroy(empty) == 0
    assert mapfl.tracer_destroy(empty) == 1
    assert trace(mapfl, empty, lps, +1).ierr == 1
    assert mapfl.tracer_set_step(empty, **_STEP) == 1
    assert set_field(mapfl, empty, fields) == 1
    tracers.handles.clear()


def test_reused_handle_slot_starts_empty(mapfl: Any) -> None:
    """A slot released by ``tracer_destroy`` can be reused and carries nothing over."""
    fields = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"])
    lps = launch_points(np.array([2.0]))
    first = mapfl.tracer_create()
    assert set_field(mapfl, first, fields, cubic=True) == 0
    assert mapfl.tracer_set_step(first, **_STEP) == 0
    assert mapfl.tracer_destroy(first) == 0

    second = mapfl.tracer_create()
    try:
        assert second == first
        assert trace(mapfl, second, lps, +1).ierr == 1
        assert mapfl.tracer_set_step(second, **_STEP) == 1
        assert set_field(mapfl, second, fields) == 0
        assert mapfl.tracer_set_step(second, **_STEP) == 0
        assert trace(mapfl, second, lps, +1).ierr == 0
    finally:
        mapfl.tracer_destroy(second)


def test_trace_batch_argument_validation(mapfl: Any, tracers: _Factory) -> None:
    """Bad direction, thread count, buffer size and launch points return ``ierr``."""
    handle = tracers.create(dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"]))
    lps = launch_points(np.array([2.0]))

    assert trace(mapfl, handle, lps, 0).ierr == 2
    assert trace(mapfl, handle, lps, +1, num_threads=-1).ierr == 2
    assert trace(mapfl, handle, lps, +1, buffer_size=1).ierr == 2
    nan_lps = lps.copy()
    nan_lps[1, 0] = np.nan
    assert trace(mapfl, handle, nan_lps, +1).ierr == 3
    assert trace(mapfl, handle, lps, +1).ierr == 0


def test_tracer_set_step_rejects_nonpositive_dsmult(mapfl: Any, tracers: _Factory) -> None:
    """A non-positive ``dsmult`` returns ``ierr`` 2 without touching the previous step."""
    handle = tracers.create(dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"]))
    lps = launch_points(np.array([2.0]))
    before = trace(mapfl, handle, lps, +1)

    assert mapfl.tracer_set_step(handle, **{**_STEP, "dsmult": 0.0}) == 2
    assert mapfl.tracer_set_step(handle, **{**_STEP, "dsmult": -1.0}) == 2

    assert_array_equal(before.svec, trace(mapfl, handle, lps, +1).svec)


def test_scalar_validation_and_integration(mapfl: Any, tracers: _Factory, tmp_path: Path) -> None:
    """Scalar setup validates its input; a constant scalar of 2 integrates to twice the length."""
    fields = dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"])
    br, _, _, r, t, p = fields
    scalar_file = tmp_path / "twos.h5"
    wrhdf_3d(str(scalar_file), r, t, p, np.full_like(br, 2.0))
    lps = launch_points(np.array([2.0, 6.0]))
    handle = tracers.create(fields)
    plain = trace(mapfl, handle, lps, +1)

    assert mapfl.tracer_set_scalar(handle, str(scalar_file), True, False, True) == 2
    assert mapfl.tracer_set_scalar(handle, str(tmp_path / "missing.h5"), True, False, False) == 3
    assert mapfl.tracer_set_scalar(handle, str(scalar_file), True, False, False) == 0
    integrated = trace(mapfl, handle, lps, +1)
    assert_allclose(integrated.s, 2.0 * plain.s, rtol=1e-6)

    assert mapfl.tracer_set_scalar(handle, "", False, False, False) == 0
    cleared = trace(mapfl, handle, lps, +1)
    assert_array_equal(cleared.svec, plain.svec)
    assert_array_equal(cleared.s, plain.s)
    assert mapfl.tracer_set_scalar(handle + 1000, str(scalar_file), True, False, False) == 1


def test_run_modes_with_every_mode_off_is_a_no_op(mapfl: Any, tracers: _Factory) -> None:
    """``run_modes`` checks the handle and does nothing when no mode is requested."""
    names = re.search(r"run_modes\((.*?)\)", mapfl.run_modes.__doc__, re.DOTALL).group(1)
    kwargs = {
        name.strip(): DEFAULT_PARAMS[name.strip()]
        for name in names.split(",")
        if name.strip() not in ("handle", "")
    }
    for mode in (
        "trace_fwd_",
        "trace_bwd_",
        "trace_3d_",
        "trace_slice_",
        "compute_ch_map_",
        "compute_ch_map_3d_",
    ):
        kwargs[mode] = False
    kwargs["verbose_"] = False
    handle = tracers.create(dipole_field(**_BASE_MESH_PARAMS, **_MESH_RESO_MAPPING["coarse"]))
    lps = launch_points(np.array([2.0]))
    before = trace(mapfl, handle, lps, +1)

    assert mapfl.run_modes(handle, **kwargs) == 0
    assert mapfl.run_modes(handle + 1000, **kwargs) == 1

    assert_array_equal(before.svec, trace(mapfl, handle, lps, +1).svec)


@pytest.mark.parametrize(
    ("res", "cubic"), [("normal", False), ("coarse", True)], ids=["plain-field", "cubic-splines"],
)
def test_create_destroy_loop_does_not_grow_memory(res: str, cubic: bool) -> None:
    """
    Repeated create, set field and destroy cycles do not leak.

    Leak per cycle if nothing were freed (3 components of ``n_r*n_t*n_p`` doubles):
    plain field, ``normal`` mesh 71x91x181 = 1.17e6 points = 8.9 MiB per component,
    26.7 MiB per field copy, 1602 MiB over 60 cycles. Cubic splines, ``coarse`` mesh
    36x46x91 = 1.5e5 points = 1.15 MiB per array: 8 spline arrays x 3 components
    = 27.6 MiB per cycle, 1656 MiB over 60 cycles. The threshold is 250 MiB, so a
    leak of one field copy or one set of splines per cycle fails with a margin of
    at least 6.4x, while the unleaked growth is at most about 90 MiB.
    """
    assert rss_growth_mib(res=res, mas="new_mas", cubic=cubic, mode="cycle") < _LEAK_THRESHOLD_MIB


def test_repeated_set_field_does_not_grow_memory() -> None:
    """
    Replacing the field of one tracer frees the previous field and splines.

    Same arithmetic as the cubic case above: 27.6 MiB of splines (plus 3.5 MiB of
    field) per replacement, 1656 MiB over 60, against a 250 MiB threshold (6.6x).
    """
    assert rss_growth_mib(res="coarse", mas="new_mas", cubic=True, mode="replace") < _LEAK_THRESHOLD_MIB


def test_destroy_frees_phi_wrapped_field() -> None:
    """
    An old-MAS-style field (phi point added by ``set_btype``) is freed completely.

    The ``normal`` mesh with 180 phi points is 8.85 MiB per component; ``set_btype``
    replaces each by a 181-point copy (8.9 MiB), 26.7 MiB per cycle for the wrapped
    arrays alone, 1602 MiB over 60 cycles against a 250 MiB threshold (6.4x).
    """
    assert rss_growth_mib(res="normal", mas="old_mas", cubic=False, mode="cycle") < _LEAK_THRESHOLD_MIB


@pytest.mark.parametrize(
    ("res", "mas", "cubic", "mode"),
    [
        ("normal", "new_mas", False, "cycle"),
        ("coarse", "new_mas", True, "cycle"),
        ("coarse", "new_mas", True, "replace"),
        ("normal", "old_mas", False, "cycle"),
    ],
)
def test_memory_measurement_detects_a_deliberate_leak(
    res: str, mas: str, cubic: bool, mode: str,
) -> None:
    """The measurement exceeds the threshold when the test side deliberately leaks."""
    growth = rss_growth_mib(res=res, mas=mas, cubic=cubic, mode=mode, leak=True)
    assert growth > _LEAK_THRESHOLD_MIB

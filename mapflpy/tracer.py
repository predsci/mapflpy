"""
Fieldline Tracing Interface for mapflpy

This module provides a Python interface for fieldline tracing using ``mapflpy_fortran``
(a wrapper for the Fortran-based ``mapfl`` tracing engine).

It defines the tracing API through :class:`Tracer`, which traces in the current Python process.
Every instance owns an independent Fortran tracer (a handle into a pool of 1024), so any number
of :class:`Tracer` objects can coexist, be used from different Python threads, and trace with
several OpenMP threads each. Instances are released by :meth:`Tracer.close`, by leaving a
``with`` block, or when they are garbage collected.

Concurrency is controlled by one module-level readers-writer lock. Tracing with a tracer that
has no scalar integration runs in shared mode, so several such traces proceed at once. Creating,
destroying or configuring a tracer, running the file-driven modes and tracing with a tracer that
integrates a scalar field (``integrate_along_fl_`` or ``max_along_fl_``, which use process-wide
``mapfl`` state) run in exclusive mode.

Examples
--------
Two tracers with independent fields in one process:

>>> from mapflpy.tracer import Tracer
>>> with Tracer(br_path, bt_path, bp_path, num_threads=4) as tracer:  # doctest: +SKIP
...     traces = tracer.trace_fwd(launch_points)

``num_threads`` and ``buffer_size`` are attributes that one trace call can override:

>>> with Tracer(br_path, bt_path, bp_path, buffer_size=5000) as tracer:  # doctest: +SKIP
...     tracer.num_threads = 2
...     traces = tracer.trace_fwd(launch_points, buffer_size=500, num_threads=1)
"""
from __future__ import annotations

import os
import threading
import weakref
from collections import ChainMap
from collections.abc import Iterator, MutableMapping
from contextlib import contextmanager
from functools import wraps
from importlib import import_module
from os import PathLike
from pathlib import Path
from types import MappingProxyType, ModuleType, TracebackType
from typing import Any
from typing import Optional

import numpy as np
from numpy.typing import ArrayLike, NDArray
from psi_io import read_hdf_data

from mapflpy.globals import (
    DEFAULT_PARAMS,
    DEFAULT_FIELDS,
    MAGNETIC_FIELD_LABEL,
    DIRECTION,
    DEFAULT_BUFFER_SIZE,
    MagneticFieldArrayType,
    DirectionType,
    MagneticFieldLabelType,
    ArrayType,
    Traces)
from mapflpy.utils import fetch_default_launch_points, combine_fwd_bwd_traces

__all__ = ["Tracer"]

_MAX_NUM_THREADS = 512
"""Largest accepted ``num_threads`` (larger values abort inside the OpenMP runtime)."""

_MAX_PATH_LENGTH = 512
"""Longest string accepted for a file name passed to Fortran (``character(512)``)."""

_MAX_ROOT_LENGTH = 64
"""Longest string accepted for ``write_traces_root_`` (``character(64)``)."""

_FIELD_NDIM = 3
"""Number of dimensions of a magnetic field component, ``(n_r, n_t, n_p)``."""

_MIN_BUFFER_SIZE = 2
"""Smallest accepted ``buffer_size`` (points per traced field line)."""

_MIN_SCALE_POINTS = 2
"""Smallest number of points of a field scale."""

_MIN_MESH_POINTS = 1
"""Smallest number of points of a requested uniform mesh."""

_STEP_PARAMS = (
    'ds_variable', 'ds_min', 'ds_max', 'ds_over_rc', 'ds_lmax',
    'ds_limit_by_local_mesh', 'ds_local_mesh_factor', 'set_ds_automatically', 'dsmult',
)
"""Parameter names (without the trailing underscore) passed to ``tracer_set_step``."""

_RUN_MODES_PARAMS = (
    'debug_level_', 'bfile_r_', 'trace_fwd_', 'trace_bwd_',
    'rffile_', 'tffile_', 'pffile_', 'effile_', 'kffile_', 'qffile_', 'lffile_',
    'rbfile_', 'tbfile_', 'pbfile_', 'ebfile_', 'kbfile_', 'qbfile_', 'lbfile_',
    'new_r_mesh_', 'mesh_file_r_', 'nrss_', 'r0_', 'r1_',
    'new_t_mesh_', 'mesh_file_t_', 'ntss_', 't0_', 't1_',
    'new_p_mesh_', 'mesh_file_p_', 'npss_', 'p0_', 'p1_', 'trace_3d_',
    'volume3d_output_file_r_', 'volume3d_output_file_t_', 'volume3d_output_file_p_',
    'trace_slice_', 'slice_coords_are_xyz_', 'trace_slice_direction_is_along_b_',
    'compute_q_on_slice_', 'q_increment_h_',
    'slice_input_file_r_', 'slice_input_file_t_', 'slice_input_file_p_',
    'trace_from_slice_forward_',
    'slice_output_file_forward_r_', 'slice_output_file_forward_t_',
    'slice_output_file_forward_p_',
    'trace_from_slice_backward_',
    'slice_output_file_backward_r_', 'slice_output_file_backward_t_',
    'slice_output_file_backward_p_',
    'slice_q_output_file_', 'slice_length_output_file_', 'compute_ch_map_', 'ch_map_r_',
    'ch_map_output_file_', 'compute_ch_map_3d_', 'ch_map_3d_output_file_',
    'write_traces_to_hdf_', 'write_traces_root_', 'write_traces_as_xyz_', 'verbose_',
)
"""Parameter names passed to ``run_modes``, in the order of the Fortran signature."""

_FORWARD_MAP_FILES = ('rffile_', 'tffile_', 'pffile_', 'effile_', 'kffile_', 'qffile_', 'lffile_')
"""Output files that make ``trace_fwd_`` request a forward map."""

_BACKWARD_MAP_FILES = ('rbfile_', 'tbfile_', 'pbfile_', 'ebfile_', 'kbfile_', 'qbfile_', 'lbfile_')
"""Output files that make ``trace_bwd_`` request a backward map."""

_IERR_MESSAGES: dict[tuple[str, int], tuple[type[Exception], str]] = {
    ('tracer_destroy', 1): (RuntimeError, "the tracer handle is invalid"),
    ('tracer_set_field', 1): (RuntimeError, "the tracer handle is invalid"),
    ('tracer_set_field', 2): (ValueError, "the staggering of the field components is unsupported"),
    ('tracer_set_field', 3): (ValueError, "a field scale is not finite and strictly increasing"),
    ('tracer_set_field', 4): (ValueError, "a field scale or dimension has fewer than 2 points"),
    ('tracer_set_field', 5): (ValueError, "the radial domain is empty after applying the limits"),
    ('tracer_set_step', 1): (RuntimeError, "the tracer handle is invalid or no field is set"),
    ('tracer_set_step', 2): (ValueError, "a step parameter is not finite or not positive"),
    ('tracer_set_scalar', 1): (RuntimeError, "the tracer handle is invalid"),
    ('tracer_set_scalar', 2): (ValueError, "'integrate_along_fl_' and 'max_along_fl_' both set"),
    ('tracer_set_scalar', 3): (FileNotFoundError, "the scalar field file does not exist"),
    ('tracer_set_scalar', 4): (ValueError, "the scalar field file cannot be read"),
    ('trace_batch', 1): (RuntimeError, "the tracer handle is invalid or has no field and step"),
    ('trace_batch', 2): (ValueError, "the direction, thread count or buffer size is invalid"),
    ('trace_batch', 3): (ValueError, "a launch point is not finite"),
    ('run_modes', 1): (RuntimeError, "the tracer handle is invalid or has no field and step"),
    ('run_modes', 2): (ValueError, "a requested uniform mesh has fewer than 1 point"),
    ('run_modes', 3): (FileNotFoundError, "a mesh file or slice input file does not exist"),
}
"""Exception type and message for each non-zero ``ierr`` of the handle-based Fortran routines."""


def _check_ierr(routine: str, ierr: int) -> None:
    """
    Raise the exception that corresponds to a non-zero Fortran ``ierr``.

    Parameters
    ----------
    routine : str
        Name of the Fortran routine that returned ``ierr``.
    ierr : int
        The error code; zero means success.

    Raises
    ------
    ValueError
        If the routine rejected a value.
    FileNotFoundError
        If the routine could not find an input file.
    RuntimeError
        If the handle is invalid, the tracer is not ready, or the code is unknown.
    """
    if ierr == 0:
        return
    exc_type, text = _IERR_MESSAGES.get((routine, int(ierr)),
                                        (RuntimeError, "an unexpected error occurred"))
    msg = f"{routine} failed (ierr={int(ierr)}): {text}."
    raise exc_type(msg)


class _ReadWriteLock:
    """
    Writer-preferring readers-writer lock built on :py:class:`threading.Condition`.

    Any number of threads may hold the lock in shared mode at once. Exclusive mode needs
    sole ownership. Once a writer is waiting, new readers wait too, so a stream of readers
    cannot starve a writer. The lock is not reentrant.
    """

    def __init__(self) -> None:
        self._cond = threading.Condition(threading.Lock())
        self._readers = 0
        self._writer = False
        self._writers_waiting = 0

    @contextmanager
    def shared(self) -> Iterator[None]:
        """Hold the lock in shared mode for the duration of the ``with`` block."""
        with self._cond:
            while self._writer or self._writers_waiting:
                self._cond.wait()
            self._readers += 1
        try:
            yield
        finally:
            with self._cond:
                self._readers -= 1
                if not self._readers:
                    self._cond.notify_all()

    @contextmanager
    def exclusive(self) -> Iterator[None]:
        """Hold the lock in exclusive mode for the duration of the ``with`` block."""
        with self._cond:
            self._writers_waiting += 1
            try:
                while self._writer or self._readers:
                    self._cond.wait()
            finally:
                self._writers_waiting -= 1
                self._cond.notify_all()
            self._writer = True
        try:
            yield
        finally:
            with self._cond:
                self._writer = False
                self._cond.notify_all()


_LOCK = _ReadWriteLock()
"""Process-wide lock that serializes access to the Fortran tracer pool and ``mapfl`` globals."""

_DEFERRED_HANDLES: list[int] = []
"""Handles of garbage-collected tracers, freed the next time the exclusive lock is taken."""


def _load_mapfl() -> ModuleType:
    """
    Import the compiled extension and return its ``mapfl`` module.

    Returns
    -------
    ModuleType
        ``mapflpy.fortran.mapflpy_fortran.mapfl`` (a module-like f2py object).

    Raises
    ------
    ImportError
        If the extension is not built.
    """
    mapfl: ModuleType = import_module('mapflpy.fortran.mapflpy_fortran').mapfl
    return mapfl


@contextmanager
def _exclusive() -> Iterator[None]:
    """
    Hold the module lock exclusively and free the handles of collected tracers first.

    The handles are destroyed here, never in the finalizer, because a finalizer can run on a
    thread that already holds the lock.
    """
    with _LOCK.exclusive():
        while _DEFERRED_HANDLES:
            _load_mapfl().tracer_destroy(_DEFERRED_HANDLES.pop())
        yield


def _validated_buffer_size(value: Any) -> int:
    """
    Check a ``buffer_size`` value.

    Parameters
    ----------
    value : Any
        The candidate value.

    Returns
    -------
    out : int
        The value as a Python integer.

    Raises
    ------
    ValueError
        If the value is not an integer (``bool`` excluded) of at least 2.
    """
    is_int = isinstance(value, (int, np.integer)) and not isinstance(value, bool)
    if not is_int or value < _MIN_BUFFER_SIZE:
        msg = f"buffer_size must be an integer of at least {_MIN_BUFFER_SIZE}, got {value!r}."
        raise ValueError(msg)
    return int(value)


def _validated_num_threads(value: Any) -> int | None:
    """
    Check a ``num_threads`` value.

    Parameters
    ----------
    value : Any
        The candidate value.

    Returns
    -------
    out : int | None
        ``None``, or the value as a Python integer.

    Raises
    ------
    ValueError
        If the value is neither ``None`` nor an integer (``bool`` excluded) from 1 to 512.
    """
    if value is None:
        return None
    is_int = isinstance(value, (int, np.integer)) and not isinstance(value, bool)
    if not is_int or not 1 <= value <= _MAX_NUM_THREADS:
        msg = (f"num_threads must be None or an integer between 1 and "
               f"{_MAX_NUM_THREADS}, got {value!r}.")
        raise ValueError(msg)
    return int(value)


def _same(a: object, b: object) -> bool:
    """
    Compare two values taken from the parameters without comparing array contents.

    Parameters
    ----------
    a, b : Any
        Values to compare; arrays match only when they are the same object.

    Returns
    -------
    bool
        ``True`` if the values are identical (arrays) or equal (everything else).
    """
    if a is b:
        return True
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return False
    return bool(a == b)


def state_modifier(method):
    """
    Decorator for mutator methods that modify internal state.

    This decorator marks the tracer instance as "stale" by setting ``self._stale = True``
    after executing the wrapped method. It is intended to be applied to methods that
    modify the internal parameter dictionary or magnetic field data in a way that
    requires the tracer to be re-initialized (e.g., calling ``run()`` again).

    Parameters
    ----------
    method : Callable
        The instance method that mutates the tracer’s state.

    Returns
    -------
    Callable
        A wrapped version of the method that also sets `_stale = True`.
    """

    @wraps(method)
    def wrapper(self, *args, **kwargs):
        result = method(self, *args, **kwargs)
        self._stale = True
        return result

    return wrapper


class Tracer(MutableMapping):
    """
    Fieldline tracing with :mod:`mapflpy_fortran`, in the current Python process.

    A mapping-like interface to configure the tracing parameters of the cross-compiled ``mapfl``
    Fortran code. It supports custom loading of magnetic field data and manages the tracing
    lifecycle.

    Every instance owns an independent Fortran tracer (a handle into a fixed pool of 1024), so
    any number of instances, with different fields and parameters, can coexist in one process
    and be used from different Python threads. One :meth:`~mapflpy.tracer.Tracer.trace` call
    traces all launch points at once, in parallel with OpenMP, and releases the GIL while it runs.

    .. attention::
        The Fortran tracer is released by :meth:`close`, by leaving a ``with`` block, or when the
        instance is garbage collected. Close tracers you no longer need when creating many.

    Parameters
    ----------
    br : MagneticFieldArrayType, optional
        The radial component of the magnetic field: an HDF filepath, or a tuple of the
        data array and its ``(r, t, p)`` scales.
    bt : MagneticFieldArrayType, optional
        The theta component of the magnetic field: an HDF filepath, or a tuple of the
        data array and its ``(r, t, p)`` scales.
    bp : MagneticFieldArrayType, optional
        The phi component of the magnetic field: an HDF filepath, or a tuple of the
        data array and its ``(r, t, p)`` scales.
    num_threads : int | None, optional
        Number of OpenMP threads used by one trace call, between 1 and 512. ``None`` uses the
        OpenMP default (all cores, or ``OMP_NUM_THREADS``). The result does not depend on it.
        Default is ``None``. Also an attribute, and overridden for one call by the ``num_threads``
        argument of the ``trace`` methods.
    buffer_size : int, optional
        Maximum number of points per traced field line, at least 2. Also an attribute, and
        overridden for one call by the ``buffer_size`` argument of the ``trace`` methods.
        Default is :data:`~mapflpy.globals.DEFAULT_BUFFER_SIZE`.

    Other Parameters
    ----------------
    **mapfl_params
        Additional tracing parameters (named as in the ``mapfl.in`` file, with a trailing
        underscore). These parameters will override the default parameters defined in
        :data:`~mapflpy.globals.DEFAULT_PARAMS`.

    Attributes
    ----------
    _mapfl_params : ~collections.ChainMap
        Mapping of parameters pushed to the Fortran tracer by :meth:`~mapflpy.tracer.Tracer.run`.
    _stale : bool
        Indicates whether changes to :attr:`_mapfl_params` need to be propagated through :meth:`run`.

    Raises
    ------
    RuntimeError
        If all 1024 Fortran tracers are in use, or when a closed tracer is used.
    ValueError
        If an invalid value is provided for the magnetic field components, ``num_threads``,
        ``buffer_size`` or any tracing parameter (raised before any Fortran code is entered).
    TypeError
        If the provided values for magnetic fields are not of the expected type (tuple or str),
        or a magnetic field component is missing when the state is pushed.
    FileNotFoundError
        If the provided file paths for magnetic fields or scalar fields do not exist.
    NotImplementedError
        If ``use_analytic_function_`` is set.
    ImportError
        If the `mapflpy_fortran` module cannot be imported, indicating that the Fortran
        shared library is not available or not built correctly.

    Notes
    -----
    :meth:`trace` pushes only what changed since the last successful push, and takes no lock
    when nothing did. The field is copied into the Fortran tracer when a field array, its
    scales, ``cubic_``, ``domain_r_min_``, ``domain_r_max_`` or ``verbose_`` was replaced (arrays
    are compared by identity, so edits made in place are not noticed); the step parameters are
    set again when they changed or the field was copied; the scalar field is read again when
    its parameters changed or the file's size or modification time did. Changing the tracing
    direction pushes nothing (unless file-driven modes are requested). An explicit :meth:`run`
    always copies the field again, then sets the step parameters and the scalar field; call it
    after editing a stored field array in place.

    ``buffer_size`` and ``num_threads`` are plain attributes, not tracing parameters: changing
    them pushes nothing and does not make the tracer stale. A value passed to a ``trace`` call
    takes precedence over the attribute for that call only; ``None`` there means "use the
    attribute".

    Without a direction flag set, :meth:`~mapflpy.tracer.Tracer.trace` traces backward; when both
    flags are set it also traces backward.

    One :class:`Tracer` must not be reconfigured (parameters, fields, :meth:`run`,
    :meth:`close`) from one thread while another thread is tracing with it. Different
    instances can be used from different threads freely. The directional methods
    :meth:`~mapflpy.tracer.Tracer.trace_fwd`, :meth:`~mapflpy.tracer.Tracer.trace_bwd` and
    :meth:`~mapflpy.tracer.Tracer.trace_fbwd` may also be called on one instance from several
    threads and each uses the direction it was asked for; plain
    :meth:`~mapflpy.tracer.Tracer.trace` follows the stored direction.

    Tracers with scalar integration (``integrate_along_fl_`` or ``max_along_fl_``) use
    process-wide ``mapfl`` state, so their traces run one at a time; all other traces from
    different threads run concurrently.

    Examples
    --------
    >>> with Tracer(br_path, bt_path, bp_path, num_threads=2) as tracer:  # doctest: +SKIP
    ...     traces = tracer.trace_fwd(launch_points)
    """

    __hash__ = object.__hash__

    def __init__(self,
                 br: Optional[MagneticFieldArrayType] = None,
                 bt: Optional[MagneticFieldArrayType] = None,
                 bp: Optional[MagneticFieldArrayType] = None,
                 *,
                 num_threads: int | None = None,
                 buffer_size: int = DEFAULT_BUFFER_SIZE,
                 **mapfl_params):
        self._handle = 0
        self._num_threads: int | None = None
        self._buffer_size = DEFAULT_BUFFER_SIZE
        self.num_threads = num_threads
        self.buffer_size = buffer_size
        self._mapfl = _load_mapfl()
        self._pushed_fields: tuple[Any, ...] | None = None
        self._pushed_step: tuple[Any, ...] | None = None
        self._pushed_scalar: tuple[Any, ...] | None = None
        self._pushed_modes: tuple[Any, ...] | None = None
        self._integrating = False
        self._push_lock = threading.Lock()

        # Combine user-provided, default, and fallback fields
        self._mapfl_params = ChainMap(mapfl_params, DEFAULT_PARAMS, DEFAULT_FIELDS)

        # Optionally load the magnetic field datasets
        for label, dim in zip(('br', 'bt', 'bp'), (br, bt, bp)):
            if dim is not None:
                self._set_field(label, dim)
        self._stale = True

        with _exclusive():
            handle = self._mapfl.tracer_create()
        if handle == 0:
            msg = "Cannot create a Tracer: all 1024 Fortran tracers are in use; close unused ones."
            raise RuntimeError(msg)
        self._handle = handle
        self._finalizer = weakref.finalize(self, _DEFERRED_HANDLES.append, handle)

    def __repr__(self):
        return f"Tracer({self._mapfl_params})"

    def __str__(self):
        return f"Tracer({self._mapfl_params})"

    # -----------------------
    # MutableMapping protocol
    # -----------------------

    def __iter__(self):
        return iter(self._mapfl_params)

    def __len__(self):
        return len(self._mapfl_params)

    def __getitem__(self, __item):
        return self._mapfl_params[__item]

    @state_modifier
    def __setitem__(self, __key, __value):
        self._mapfl_params[__key] = __value

    @state_modifier
    def __delitem__(self, __key):
        del self._mapfl_params[__key]

    @state_modifier
    def clear(self):
        """Reset the mapfl :attr:`params` to their default values."""
        self._mapfl_params.clear()

    @state_modifier
    def update(self, *args, **kwargs):
        """Update mapfl :attr:`params` with the provided key-value pairs."""
        self._mapfl_params.update(*args, **kwargs)

    @state_modifier
    def popitem(self):
        """Remove and return the value of the given mapfl :attr:`params` key."""
        return self._mapfl_params.popitem()

    @state_modifier
    def pop(self, __key):
        """Pop an item from the mapfl :attr:`params` ."""
        return self._mapfl_params.pop(__key)

    # -----------------------------------
    # Magnetic field component properties
    # -----------------------------------

    @property
    def br(self) -> MagneticFieldArrayType:
        """Return the radial component of the magnetic field and its scales."""
        return self._get_field('br')

    @br.setter
    @state_modifier
    def br(self, value: MagneticFieldArrayType) -> None:
        self._set_field('br', value)

    @property
    def bt(self) -> MagneticFieldArrayType:
        """Return the theta component of the magnetic field and its scales."""
        return self._get_field('bt')

    @bt.setter
    @state_modifier
    def bt(self, value: MagneticFieldArrayType) -> None:
        self._set_field('bt', value)

    @property
    def bp(self) -> MagneticFieldArrayType:
        """Return the phi component of the magnetic field and its scales."""
        return self._get_field('bp')

    @bp.setter
    @state_modifier
    def bp(self, value: MagneticFieldArrayType) -> None:
        self._set_field('bp', value)

    # ----------------------------------
    # Core Tracer properties and methods
    # ----------------------------------

    @property
    def params(self) -> MappingProxyType:
        """Return an immutable view of the mapfl :attr:`_mapfl_params` dictionary."""
        return MappingProxyType(self._mapfl_params)

    @property
    def stale(self) -> bool:
        """Indicates whether the parameters have changed since the last :meth:`run` call."""
        return self._stale

    @property
    def mapfl_id(self) -> int:
        """Return an integer that identifies the Fortran tracer (useful for debugging).

        The value is unique per process and instance: ``os.getpid() * 65536 + handle``.
        """
        return self._mapfl_id()

    @state_modifier
    def load_fields(self,
                    br: MagneticFieldArrayType,
                    bt: MagneticFieldArrayType,
                    bp: MagneticFieldArrayType
                    ) -> None:
        """
        Load Br, Bt, and Bp fields into the input parameters.

        .. note::
            This method is equivalent to calling `Tracer.br = br, Tracer.bt = bt, and Tracer.bp = bp`.
            The same constraints apply to the input values as for the individual setters.

        Parameters
        ----------
        br, bt, bp : MagneticFieldArrayType
            Each should be an HDF filepath or tuple of (bx, bx_r, bx_t, bx_p),
            where bx is the magnetic field component and bx_r, bx_t, bx_p are
            the radial, theta, and phi scales respectively.

        Raises
        ------
        FileNotFoundError
            If the provided file paths do not exist.
        TypeError
            If the provided values are not of the expected type (tuple or str).
        """
        self._set_field('br', br)
        self._set_field('bt', bt)
        self._set_field('bp', bp)

    def _set_field(self,
                   key: MagneticFieldLabelType,
                   value: MagneticFieldArrayType | None,
                   ) -> None:
        """
        Internal helper to register a magnetic field and its coordinate axes.

        Parameters
        ----------
        key : MagneticFieldLabelType
            The magnetic field component label.
        value : MagneticFieldArrayType | None
            A 4-tuple of field data (data, r, t, p), or a path to an HDF file; ``None`` clears
            the component.
        """
        if key not in MAGNETIC_FIELD_LABEL:
            raise ValueError(f"Key '{key}' is not a valid magnetic field component. "
                             f"Valid keys are: {MAGNETIC_FIELD_LABEL}")
        match value:
            case (bx, bx_r, bx_t, bx_p):
                pass
            case filepath if isinstance(filepath, (str, Path, PathLike)):
                if not Path(filepath).exists():
                    raise FileNotFoundError(f"File '{filepath}' does not exist.")
                bx, bx_r, bx_t, bx_p = read_hdf_data(str(filepath))
            case None:
                self._mapfl_params[key] = None
                for dim in 'rtp':
                    self._mapfl_params[f"{key}_{dim}"] = None
                    self._mapfl_params[f"{key}_n{dim}"] = None
                return
            case _:
                raise TypeError(f"Value for '{key}' must be a tuple of (bx, bx_r, bx_t, bx_p) "
                                f"or a path to an HDF file containing these values.")

        # Ensure that the data values array for the field has the correct shape
        # Expected shapes are (n_r, n_t, n_p) or (n_p, n_t, n_r)
        # mapflpy_fortran expects (n_r, n_t, n_p), which is the transpose of the
        # default output from PSI's hdf readers and writers **i.e.** (n_p, n_t, n_r)
        match bx.shape:
            case fshape if fshape == (len(bx_p), len(bx_t), len(bx_r)):
                self._mapfl_params[key] = bx.astype('float64').T
            case cshape if cshape == (len(bx_r), len(bx_t), len(bx_p)):
                self._mapfl_params[key] = bx.astype('float64')
            case _:
                raise ValueError(f"Magnetic field array for '{key}' has invalid shape {bx.shape}. "
                                 f"Expected shape (n_r, n_t, n_p) or (n_p, n_t, n_r).")

        for dim in 'rtp':
            self._mapfl_params[f"{key}_{dim}"] = locals()[f"bx_{dim}"].astype('float64')
            self._mapfl_params[f"{key}_n{dim}"] = len(self._mapfl_params[f"{key}_{dim}"])

    def _get_field(self,
                   key: MagneticFieldLabelType
                   ) -> MagneticFieldArrayType:
        """
        Retrieve a magnetic field component and its coordinates.

        Returns
        -------
        field : MagneticFieldLabelType
            A tuple of (bx, bx_r, bx_t, bx_p) for the specified magnetic field component.
        """
        if key not in MAGNETIC_FIELD_LABEL:
            raise ValueError(f"Key '{key}' is not a valid magnetic field component. "
                             f"Valid keys are: {MAGNETIC_FIELD_LABEL}")
        return self._mapfl_params[key], *[self._mapfl_params[f"{key}_{dim}"] for dim in 'rtp']

    def _check_trace_request(self,
                             lps: NDArray[np.float64],
                             buffer_size: int,
                             ) -> None:
        """
        Validate launch points and buffer size before any state is pushed.

        Parameters
        ----------
        lps : ndarray
            Launch points of shape (3, N).
        buffer_size : int
            Maximum number of points per fieldline.

        Raises
        ------
        ValueError
            If a launch point is not finite or ``buffer_size`` is not an integer of at least 2.
        """
        _validated_buffer_size(buffer_size)
        if not np.all(np.isfinite(lps)):
            msg = "Launch points must be finite; found NaN or infinite values."
            raise ValueError(msg)

    def _parse_launch_points(self,
                             lps: Optional[ArrayLike],
                             **kwargs
                             ) -> ArrayType:
        """
        Parse or generate launch points for tracing.

        Parameters
        ----------
        lps : ArrayLike | None
            Launch points of shape (3, N) in spherical coordinates (r, t, p).
        kwargs : dict
            If `lps` is None, these are passed to :func:`~mapflpy.utils.fetch_default_launch_points`.

        Returns
        -------
        launch_points : ndarray
            A (3, N) Fortran-ordered array.
        """
        if lps is None:
            return fetch_default_launch_points(**kwargs)
        else:
            launch_points = np.asarray(lps)
            try:
                return launch_points.swapaxes(0, launch_points.shape.index(3)).reshape((3, -1))
            except ValueError:
                raise ValueError("Launch points could not be reshaped into a (3, N) array.")

    @state_modifier
    def set_tracing_direction(self,
                              direction: DirectionType = 'f'
                              ) -> None:
        """Set tracing direction flags.

        Parameters
        ----------
        direction : DirectionType
            'f' for forward tracing, 'b' for backward tracing.
        """
        if direction not in DIRECTION:
            raise ValueError("Direction must be either 'f' (forward) or 'b' (backward).")
        self._mapfl_params['trace_fwd_'] = direction == 'f'
        self._mapfl_params['trace_bwd_'] = direction == 'b'

    def trace(self,
              launch_points: Optional[ArrayLike] = None,
              buffer_size: int | None = None,
              *,
              num_threads: int | None = None,
              **kwargs
              ) -> Traces:
        """
        Perform fieldline tracing from launch points.

        The direction is the one stored by :meth:`set_tracing_direction`.

        Parameters
        ----------
        launch_points : Arraylike | None, optional
            Array of shape (3, N) for r, t, p coordinates. If None, uses defaults.
        buffer_size : int | None, optional
            Maximum number of points per fieldline, at least 2, for this call only. ``None`` uses
            :attr:`buffer_size`. Default is ``None``.
        num_threads : int | None, optional
            Number of OpenMP threads, between 1 and 512, for this call only. ``None`` uses
            :attr:`num_threads`. Default is ``None``.
        **kwargs
            Extra arguments passed to default launch point generator if ``launch_points`` is None.

        Returns
        -------
        Traces
            Structured container with traced fieldline geometry, starting points, ending points,
            and whether the fieldlines reached the radial boundary of the provided mesh.

        Raises
        ------
        ValueError
            If the launch points are not finite or cannot be shaped into (3, N), if
            ``buffer_size`` is not an integer of at least 2, if ``num_threads`` is not an integer
            between 1 and 512, or if the state is invalid (see :meth:`run`).
        RuntimeError
            If the tracer is closed.

        Notes
        -----
        The ``launch_points`` should be in Fortran (column-major) order, i.e., shape (3, N).
        where N is the number of launch points, and the first dimension (of size 3) corresponds
        to r, t, p coordinates in the carrington frame, such that:

        - r (radial distance) is in R_sun,
        - t (co-latitude) is in radians,
        - p (longitude) is in radians.
        """
        return self._trace_directed(None, launch_points, buffer_size,
                                    num_threads=num_threads, **kwargs)

    def _trace_directed(self,
                        direction: int | None,
                        launch_points: Optional[ArrayLike] = None,
                        buffer_size: int | None = None,
                        *,
                        num_threads: int | None = None,
                        **kwargs: Any
                        ) -> Traces:
        """
        Trace from launch points in a direction fixed by the caller.

        Parameters
        ----------
        direction : int | None
            ``+1`` (forward), ``-1`` (backward) or ``None`` to use the stored direction flags.
        launch_points : Arraylike | None, optional
            Array of shape (3, N) for r, t, p coordinates. If None, uses defaults.
        buffer_size : int | None, optional
            Per-call buffer size; ``None`` uses :attr:`buffer_size`. Default is ``None``.
        num_threads : int | None, optional
            Per-call thread count; ``None`` uses :attr:`num_threads`. Default is ``None``.
        **kwargs
            Extra arguments passed to default launch point generator if ``launch_points`` is None.

        Returns
        -------
        Traces
            Structured container with the traced fieldlines.

        Raises
        ------
        ValueError
            See :meth:`trace`.
        RuntimeError
            If the tracer is closed.
        """
        lps = self._parse_launch_points(launch_points, **kwargs)
        if buffer_size is None:
            buffer_size = self._buffer_size
        self._check_trace_request(lps, buffer_size)
        if num_threads is None:
            num_threads = self._num_threads
        else:
            num_threads = _validated_num_threads(num_threads)
        if self._stale:
            self._run()
        return self._trace(lps, buffer_size, direction, num_threads)

    def trace_fwd(self, *args: Any, **kwargs: Any) -> Traces:
        """
        Perform forward fieldline tracing from launch points.

        This is a convenience method equivalent to calling ``set_tracing_direction('f')``
        before invoking ``trace``.

        Parameters
        ----------
        *args
            ``launch_points`` and ``buffer_size``, as for :meth:`trace`.
        **kwargs
            ``buffer_size`` and ``num_threads`` (this call only, ``None`` uses the attribute)
            and the launch point generator arguments, as for :meth:`trace`.

        See Also
        --------
        :meth:`trace`
        :meth:`set_tracing_direction`
        """
        self.set_tracing_direction('f')
        return self._trace_directed(1, *args, **kwargs)

    def trace_bwd(self, *args: Any, **kwargs: Any) -> Traces:
        """
        Perform backward fieldline tracing from launch points.

        This is a convenience method equivalent to calling ``set_tracing_direction('b')``
        before invoking ``trace``.

        Parameters
        ----------
        *args
            ``launch_points`` and ``buffer_size``, as for :meth:`trace`.
        **kwargs
            ``buffer_size`` and ``num_threads`` (this call only, ``None`` uses the attribute)
            and the launch point generator arguments, as for :meth:`trace`.

        See Also
        --------
        :meth:`trace`
        :meth:`set_tracing_direction`
        """
        self.set_tracing_direction('b')
        return self._trace_directed(-1, *args, **kwargs)

    def trace_fbwd(self, *args: Any, **kwargs: Any) -> Traces:
        """
        Perform fieldline tracing in both forward and backward directions.

        This is a convenience method equivalent to calling ``trace_fwd()`` and ``trace_bwd()``
        sequentially, combining the results into a single :class:`~mapflpy.globals.Traces` object.
        ``buffer_size`` and ``num_threads`` apply to each direction.

        Parameters
        ----------
        *args
            ``launch_points`` and ``buffer_size``, as for :meth:`trace`.
        **kwargs
            ``buffer_size`` and ``num_threads`` (this call only, ``None`` uses the attribute)
            and the launch point generator arguments, as for :meth:`trace`.

        See Also
        --------
        :meth:`trace`
        :meth:`trace_fwd`
        :meth:`trace_bwd`
        :meth:`set_tracing_direction`
        """
        fwd_traces = self.trace_fwd(*args, **kwargs)
        bwd_traces = self.trace_bwd(*args, **kwargs)
        return combine_fwd_bwd_traces(fwd_traces, bwd_traces)

    def __enter__(self) -> Tracer:  # noqa: PYI034 (typing.Self needs Python 3.11)
        """Return the tracer; it is closed when the ``with`` block ends."""
        self._require_open()
        return self

    def __exit__(self,
                 exc_type: type[BaseException] | None,
                 exc_value: BaseException | None,
                 traceback: TracebackType | None) -> None:
        """Close the tracer."""
        self.close()

    @property
    def num_threads(self) -> int | None:
        """
        Number of OpenMP threads for a trace call that gives none (``None``: the OpenMP default).

        Raises
        ------
        ValueError
            On assignment, if the value is neither ``None`` nor an integer between 1 and 512.
        """
        return self._num_threads

    @num_threads.setter
    def num_threads(self, value: int | None) -> None:
        self._num_threads = _validated_num_threads(value)

    @property
    def buffer_size(self) -> int:
        """
        Maximum number of points per traced field line, used when a trace call gives none.

        Raises
        ------
        ValueError
            On assignment, if the value is not an integer of at least 2.
        """
        return self._buffer_size

    @buffer_size.setter
    def buffer_size(self, value: int) -> None:
        self._buffer_size = _validated_buffer_size(value)

    @property
    def closed(self) -> bool:
        """Whether :meth:`close` has been called."""
        return self._handle == 0

    def close(self) -> None:
        """
        Release the Fortran tracer and its memory.

        Calling :meth:`close` again does nothing. Any other use of a closed tracer, such as
        :meth:`~mapflpy.tracer.Tracer.run` or :meth:`~mapflpy.tracer.Tracer.trace`, raises
        :py:class:`RuntimeError`.
        """
        with self._push_lock:
            if self._handle == 0:
                return
            handle, self._handle = self._handle, 0
            self._finalizer.detach()
            self._pushed_fields = self._pushed_step = self._pushed_scalar = None
            self._pushed_modes = None
            self._integrating = False
            with _exclusive():
                ierr = self._mapfl.tracer_destroy(handle)
        _check_ierr('tracer_destroy', ierr)

    def _require_open(self) -> None:
        """Raise :py:class:`RuntimeError` if the tracer is closed."""
        if self._handle == 0:
            msg = "This Tracer is closed; create a new Tracer."
            raise RuntimeError(msg)

    def _mapfl_id(self) -> int:
        """
        Return an identifier of the Fortran tracer, unique per process and instance.

        Returns
        -------
        int
            ``os.getpid() * 65536 + handle``.
        """
        self._require_open()
        return os.getpid() * 65536 + self._handle

    def _field_key(self) -> tuple[Any, ...]:
        """Return the parameters that determine the Fortran field (arrays, scales, options)."""
        params = self._mapfl_params
        names = [f"{label}{suffix}"
                 for label in MAGNETIC_FIELD_LABEL for suffix in ('', '_r', '_t', '_p')]
        names += ['cubic_', 'domain_r_min_', 'domain_r_max_', 'verbose_']
        return tuple(params[name] for name in names)

    def _field_changed(self) -> bool:
        """Whether the field must be copied again, i.e. differs from the last successful push."""
        if self._pushed_fields is None:
            return True
        return not all(_same(a, b) for a, b in zip(self._field_key(), self._pushed_fields))

    def _prepare_fields(self) -> list[NDArray[np.float64]]:
        """
        Validate the three field components and return them as float64 arrays.

        Returns
        -------
        list[ndarray]
            ``br, br_r, br_t, br_p, bt, ..., bp_p`` with each component of shape (n_r, n_t, n_p).

        Raises
        ------
        TypeError
            If a component or one of its scales is not set.
        ValueError
            If shapes are inconsistent, a scale is not finite, strictly increasing and at least two
            points long, or a field value is not finite.
        """
        arrays: list[NDArray[np.float64]] = []
        for label in MAGNETIC_FIELD_LABEL:
            parts = [self._mapfl_params[label]]
            parts += [self._mapfl_params[f"{label}_{dim}"] for dim in 'rtp']
            if any(part is None for part in parts):
                msg = f"Magnetic field '{label}' is not set; assign it or call load_fields() first."
                raise TypeError(msg)
            data, *scales = (np.asarray(part, dtype=np.float64) for part in parts)
            sizes = tuple(len(scale) for scale in scales)
            if data.ndim != _FIELD_NDIM or any(scale.ndim != 1 for scale in scales) \
                    or data.shape != sizes:
                msg = (f"Magnetic field '{label}' has shape {data.shape}, which does not match "
                       f"its scales {sizes} (expected (n_r, n_t, n_p)).")
                raise ValueError(msg)
            for dim, scale in zip('rtp', scales):
                increasing = np.all(np.isfinite(scale)) and np.all(np.diff(scale) > 0)
                if len(scale) < _MIN_SCALE_POINTS or not increasing:
                    msg = (f"The '{label}_{dim}' scale must be finite, strictly increasing and "
                           f"have at least 2 points.")
                    raise ValueError(msg)
            if not np.all(np.isfinite(data)):
                msg = f"Magnetic field '{label}' contains NaN or infinite values."
                raise ValueError(msg)
            arrays += [data, *scales]
        return arrays

    def _validate_step(self) -> dict[str, Any]:
        """
        Validate the step parameters and return the arguments of ``tracer_set_step``.

        Raises
        ------
        ValueError
            If ``dsmult_``, ``ds_min_`` or ``ds_lmax_`` is not positive and finite.
        """
        for key in ('dsmult_', 'ds_min_', 'ds_lmax_'):
            value = self._mapfl_params[key]
            if not (np.isfinite(value) and value > 0):
                msg = f"'{key}' must be positive and finite, got {value!r}."
                raise ValueError(msg)
        return {key: self._mapfl_params[f"{key}_"] for key in _STEP_PARAMS}

    def _validate_scalar(self) -> tuple[str, bool]:
        """
        Validate the scalar field parameters.

        Returns
        -------
        scalar_file : str
            File to read, or an empty string when no scalar integration is requested.
        integrating : bool
            Whether ``integrate_along_fl_`` or ``max_along_fl_`` is set.

        Raises
        ------
        ValueError
            If both ``integrate_along_fl_`` and ``max_along_fl_`` are set, or the path is too long.
        FileNotFoundError
            If integration is requested and the scalar file does not exist.
        """
        params = self._mapfl_params
        integrate, maximum = bool(params['integrate_along_fl_']), bool(params['max_along_fl_'])
        if integrate and maximum:
            msg = "'integrate_along_fl_' and 'max_along_fl_' cannot both be set."
            raise ValueError(msg)
        if not (integrate or maximum):
            return '', False
        scalar_file = os.fspath(params['scalar_input_file_'])
        if not scalar_file.strip() or not Path(scalar_file.strip()).exists():
            msg = f"Scalar field file '{scalar_file}' does not exist."
            raise FileNotFoundError(msg)
        if len(scalar_file) > _MAX_PATH_LENGTH:
            msg = f"'scalar_input_file_' is longer than {_MAX_PATH_LENGTH} characters."
            raise ValueError(msg)
        return scalar_file, True

    def _modes_requested(self) -> bool:
        """Whether any file-driven mode (maps, 3D volume, slice, coronal hole map) is requested."""
        params = self._mapfl_params
        forward = params['trace_fwd_'] and any(
            str(params[key]).strip() for key in _FORWARD_MAP_FILES)
        backward = params['trace_bwd_'] and any(
            str(params[key]).strip() for key in _BACKWARD_MAP_FILES)
        return bool(forward or backward or params['trace_3d_'] or params['trace_slice_']
                    or params['compute_ch_map_'] or params['compute_ch_map_3d_'])

    def _validate_modes(self) -> dict[str, Any]:
        """
        Validate the parameters of the file-driven modes and return the ``run_modes`` arguments.

        Raises
        ------
        ValueError
            If a uniform mesh has fewer than 1 point or a string is too long for Fortran.
        FileNotFoundError
            If a mesh file or slice input file does not exist.
        """
        params = self._mapfl_params
        kwargs = {key: os.fspath(params[key]) if isinstance(params[key], PathLike) else params[key]
                  for key in _RUN_MODES_PARAMS}
        for key, value in kwargs.items():
            limit = _MAX_ROOT_LENGTH if key == 'write_traces_root_' else _MAX_PATH_LENGTH
            if isinstance(value, str) and len(value) > limit:
                msg = f"'{key}' is longer than {limit} characters."
                raise ValueError(msg)
        for dim, count in zip('rtp', ('nrss_', 'ntss_', 'npss_')):
            if params[f"new_{dim}_mesh_"] and not str(params[f"mesh_file_{dim}_"]).strip() \
                    and params[count] < _MIN_MESH_POINTS:
                msg = f"'{count}' must be at least 1 when a new {dim} mesh is requested."
                raise ValueError(msg)
        required = [params[f"mesh_file_{dim}_"] for dim in 'rtp'
                    if params[f"new_{dim}_mesh_"] and str(params[f"mesh_file_{dim}_"]).strip()]
        if params['trace_slice_']:
            required += [params[f"slice_input_file_{dim}_"] for dim in 'rtp']
        for path in required:
            if not Path(str(path).strip()).exists():
                msg = f"File '{path}' does not exist."
                raise FileNotFoundError(msg)
        return kwargs

    def run(self) -> None:
        """
        Initialize or reinitialize the internal Fortran state with current parameters.

        Unlike the implicit update that :meth:`trace` performs, this always copies the field
        arrays again (so edits made in place to a stored array are picked up), then sets the
        step parameters and the scalar field again, and runs the file-driven modes if requested.
        :meth:`trace` compares field arrays by identity and pushes only what changed.

        Raises
        ------
        TypeError
            If a magnetic field component has not been set.
        ValueError
            If a parameter or field is invalid (see :class:`Tracer`).
        FileNotFoundError
            If a scalar field, mesh or slice input file does not exist.
        NotImplementedError
            If ``use_analytic_function_`` is set.
        RuntimeError
            If the tracer is closed or the Fortran tracer pool is full.
        """
        self._run(force=True)
        self._stale = False

    def _scalar_key(self, scalar_file: str, *, integrating: bool) -> tuple[Any, ...]:
        """
        Return the values that determine the scalar field, including the file's size and mtime.

        Parameters
        ----------
        scalar_file : str
            File to read, or an empty string when no scalar integration is requested.
        integrating : bool
            Whether ``integrate_along_fl_`` or ``max_along_fl_`` is set.

        Returns
        -------
        tuple
            The arguments passed to ``tracer_set_scalar`` and ``(size, mtime_ns)`` of the file
            (``None`` without integration).
        """
        params = self._mapfl_params
        signature = None
        if integrating:
            info = Path(scalar_file.strip()).stat()
            signature = (info.st_size, info.st_mtime_ns)
        return (scalar_file, bool(params['integrate_along_fl_']),
                bool(params['weight_integral_by_area_']), bool(params['max_along_fl_']), signature)

    def _run(self, *, force: bool = False) -> None:
        """
        Validate the parameters and push what changed to the Fortran tracer.

        The field is copied when it changed since the last successful push (or ``force``); the
        step parameters are set when they changed or the field was copied (a new field
        invalidates the step setup); the scalar field when its parameters or file changed; the
        file-driven modes when requested and their parameters or the field changed. With
        ``force`` everything is pushed. When nothing changed no lock is taken. Everything is
        validated before the first Fortran call.

        Parameters
        ----------
        force : bool, optional
            Push the field, step parameters, scalar field and modes unconditionally.
            Default is ``False``.

        Raises
        ------
        RuntimeError
            If the tracer is closed.
        NotImplementedError
            If ``use_analytic_function_`` is set.
        TypeError, ValueError, FileNotFoundError
            If the field, step, scalar or mode parameters are invalid (see :class:`Tracer`).
        """
        with self._push_lock:
            self._require_open()
            params = self._mapfl_params
            if params['use_analytic_function_']:
                msg = "'use_analytic_function_' is not supported by Tracer."
                raise NotImplementedError(msg)
            push_field = force or self._field_changed()
            fields = self._prepare_fields() if push_field else None
            field_key = self._field_key()
            step = self._validate_step()
            step_key = tuple(step.values())
            scalar_file, integrating = self._validate_scalar()
            scalar_key = self._scalar_key(scalar_file, integrating=integrating)
            modes = self._validate_modes() if self._modes_requested() else None
            modes_key = None if modes is None else tuple(modes.values())
            push_step = push_field or step_key != self._pushed_step
            push_scalar = force or scalar_key != self._pushed_scalar
            push_modes = modes is not None and (push_field or modes_key != self._pushed_modes)
            if modes is None:
                self._pushed_modes = None
            if not (push_step or push_scalar or push_modes):
                return
            mapfl, handle = self._mapfl, self._handle
            with _exclusive():
                if fields is not None:
                    self._pushed_step = None
                    ierr = mapfl.tracer_set_field(handle, *fields, bool(params['cubic_']),
                                                  float(params['domain_r_min_']),
                                                  float(params['domain_r_max_']),
                                                  bool(params['verbose_']))
                    _check_ierr('tracer_set_field', ierr)
                    self._pushed_fields = field_key
                if push_step:
                    _check_ierr('tracer_set_step', mapfl.tracer_set_step(handle, **step))
                    self._pushed_step = step_key
                if push_scalar:
                    ierr = mapfl.tracer_set_scalar(
                        handle, scalar_file, bool(params['integrate_along_fl_']),
                        bool(params['weight_integral_by_area_']), bool(params['max_along_fl_']))
                    _check_ierr('tracer_set_scalar', ierr)
                    self._pushed_scalar = scalar_key
                    self._integrating = integrating
                if modes is not None and push_modes:
                    _check_ierr('run_modes', mapfl.run_modes(handle, **modes))
                    self._pushed_modes = modes_key

    def _batch(self,
               lps: ArrayLike,
               buff: int,
               direction: int,
               num_threads: int | None = None) -> tuple[Any, ...]:
        """
        Call ``trace_batch`` (the caller holds the module lock).

        Parameters
        ----------
        lps : ArrayLike
            Launch points of shape (3, N).
        buff : int
            Maximum number of points per fieldline.
        direction : int
            ``+1`` (forward) or ``-1`` (backward).
        num_threads : int | None, optional
            Number of OpenMP threads; ``None`` uses the OpenMP default. Default is ``None``.

        Returns
        -------
        tuple
            ``(s1, s, traced_to_r_boundary, svec, ierr)`` as returned by the Fortran routine.
        """
        result: tuple[Any, ...] = self._mapfl.trace_batch(
            handle=self._handle,
            direction=direction,
            num_threads=num_threads or 0,
            s0=np.asfortranarray(lps, dtype=np.float64),
            svec_n=buff)
        return result

    def _trace(self,
               lps: ArrayLike,
               buff: int,
               direction: int | None = None,
               num_threads: int | None = None) -> Traces:
        """
        Run fieldline tracing from a set of launch points.

        Parameters
        ----------
        lps : ArrayLike
            Launch points in shape (3, N), in Fortran (column-major) order.
            Each column corresponds to a (r, t, p) coordinate.
        buff : int
            Maximum number of steps for each fieldline trace.
        direction : int | None, optional
            ``+1`` (forward) or ``-1`` (backward). ``None`` derives it from the stored direction
            flags. Default is ``None``.
        num_threads : int | None, optional
            Number of OpenMP threads for this call; ``None`` uses the OpenMP default. Default is
            ``None``.

        Returns
        -------
        Traces
            Structured container with traced fieldline geometry, starting points, ending points,
            and whether the fieldlines reached the radial boundary of the provided mesh.

        Raises
        ------
        RuntimeError
            If the tracer is closed or has no pushed state.
        ValueError
            If Fortran rejects the launch points or buffer size.

        Notes
        -----
        Tracing runs under the shared lock unless the tracer integrates a scalar field. The
        integration flag is read again once the shared lock is held, and the trace falls back to
        the exclusive lock if it changed, so a tracer with a scalar field never traces in
        shared mode.
        """
        self._require_open()
        if direction is None:
            params = self._mapfl_params
            direction = 1 if params['trace_fwd_'] and not params['trace_bwd_'] else -1
        result = None
        if not self._integrating:
            with _LOCK.shared():
                if not self._integrating:
                    result = self._batch(lps, buff, direction, num_threads)
        if result is None:
            with _exclusive():
                result = self._batch(lps, buff, direction, num_threads)
        s1, integral, traced, traces, ierr = result
        _check_ierr('trace_batch', ierr)
        return Traces(traces, lps, s1, traced.astype(bool), integral)

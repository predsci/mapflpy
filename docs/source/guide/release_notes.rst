.. _release_notes:

Release Notes
=============

2.0.1 (2026-12-30)
------------------

New
~~~

- Wheels for Python 3.14.

Fixed
~~~~~

- The macOS wheels no longer abort with ``OMP: Error #15`` in a conda environment whose numpy
  uses conda's OpenMP runtime. The extension now shares an already loaded ``libomp.dylib`` and
  uses the copy bundled in the wheel only when there is none. A pip package that carries its
  own ``libomp`` can still conflict (see :ref:`openmp`).

2.0.0 (2026-12-28)
------------------

New
~~~

- Any number of :class:`~mapflpy.tracer.Tracer` objects can exist in one process. Each owns an
  independent Fortran tracer, so tracers with different fields and parameters do not affect one
  another (see :ref:`overview`).
- Tracing is parallel. One call traces all launch points on several cores with OpenMP; the
  ``num_threads`` keyword and property of :class:`~mapflpy.tracer.Tracer` set the thread count
  (``None``, the default, uses the OpenMP default; the maximum is 512).
- ``buffer_size`` and ``num_threads`` are attributes of :class:`~mapflpy.tracer.Tracer`. Each can
  be given at instantiation, changed afterward, or passed to a single ``trace`` call, which takes
  precedence over the attribute for that call only.
- :class:`~mapflpy.tracer.Tracer` is thread-safe and releases the Python GIL while tracing, so
  different tracers can trace at the same time from different Python threads.
- :class:`~mapflpy.tracer.Tracer` is a context manager and gains
  :meth:`~mapflpy.tracer.Tracer.close` and :attr:`~mapflpy.tracer.Tracer.closed`.
- Invalid input (non-finite launch points, non-monotonic scales, unsupported staggering, missing
  files, non-positive step sizes) raises a Python exception before the Fortran code is entered.
- For developers: ``tools/compare_performance.py`` and the ``nox -s compare`` session compare the
  performance of two commits (see :ref:`development`), and the ``test`` extra includes ``scipy``.

Changed
~~~~~~~

- :func:`~mapflpy.scripts.run_forward_tracing`, :func:`~mapflpy.scripts.run_backward_tracing`,
  :func:`~mapflpy.scripts.run_fwdbwd_tracing` and :func:`~mapflpy.scripts.inter_domain_tracing`
  trace in the current process with :class:`~mapflpy.tracer.Tracer` and no longer start a
  subprocess.
- :func:`~mapflpy.scripts.map_pt_forward` and :func:`~mapflpy.scripts.map_pt_backward` trace the
  whole grid with one tracer; ``nproc`` is the number of OpenMP threads (values above 512 are
  reduced to 512).
- The ``mapfl`` Fortran source is built from the public `MapFL <https://github.com/predsci/MapFL>`_
  repository (a git submodule) with OpenMP enabled (see :ref:`development`).

Removed
~~~~~~~

- The ``TracerMP`` class (and its gallery section). It started one subprocess per instance and is no
  longer needed. Use :class:`~mapflpy.tracer.Tracer`, which traces with
  ``Tracer(..., num_threads=...)``.
- ``map_field_lines_in_parallel`` from :mod:`mapflpy.scripts`. Use
  :func:`~mapflpy.scripts.map_pt_forward` or :func:`~mapflpy.scripts.map_pt_backward`, or one
  :class:`~mapflpy.tracer.Tracer` call with ``num_threads``.
- The ``timeout`` and ``context`` options of the tracing scripts, and ``ContextType`` from
  :mod:`mapflpy.globals`. They are no longer named parameters. A call that still passes them by
  keyword hands them to :class:`~mapflpy.tracer.Tracer` as unrecognized parameters, which are
  ignored. ``nproc`` is now the seventh positional parameter of
  :func:`~mapflpy.scripts.map_pt_forward` and :func:`~mapflpy.scripts.map_pt_backward`.
- ``MAGNETIC_FIELD_PATHS`` from :mod:`mapflpy.globals`, which only ``TracerMP`` used.
- The limit of one :class:`~mapflpy.tracer.Tracer` per process. Code that relied on a second
  instance raising an error no longer gets that error.
- The ``flush_state`` and ``check_process_state`` decorators in :mod:`mapflpy.tracer`, and the
  ``run``, ``init``, ``trace`` and ``print_stats`` entry points of the compiled ``mapflpy_fortran``
  module (all internal).

Fixed
~~~~~

- :func:`~mapflpy.utils.get_fieldline_polarity` took the sign of :math:`B_r` for some open field
  lines from another line's footpoint when a set mixed inner-to-outer and outer-to-inner lines.
  Each open line now takes its polarity from its own inner-boundary footpoint.
- :meth:`~mapflpy.tracer.Tracer.trace_fwd` and :meth:`~mapflpy.tracer.Tracer.trace_bwd` always
  trace in the direction they name, also when several threads share one tracer.
- The docstring of :class:`~mapflpy.globals.Traces` states the array shapes that tracing returns:
  ``geometry`` is ``(M, 3, N)`` and ``start_pos`` and ``end_pos`` are ``(3, N)``, for ``M`` points
  per field line and ``N`` field lines. It previously said ``(N, M, 3)`` and ``(N, 3)``. The arrays
  themselves did not change.

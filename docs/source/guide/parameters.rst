:orphan:

.. _parameters:

MAPFL Parameters
================

This page documents every key of :data:`mapflpy.globals.DEFAULT_PARAMS`: 84 keywords that mirror the
namelist of ``mapfl.in``, the input file of the Fortran code MAPFL. For each key it gives the Python type,
the default, the MAPFL variable the value becomes, which execution path it affects, what MAPFL does with
it, and the settings that are known to fail. Statements about MAPFL describe the source at the pinned
commit ``09aa2ba`` of the MapFL submodule; statements marked as observed come from runs with gfortran on
arm64 macOS and hold for that build only.

Parameters are passed as keyword arguments when a tracer is created, as in
``Tracer(br, bt, bp, ds_min_=1e-4, cubic_=True)``. A :class:`~mapflpy.tracer.Tracer` is a mapping, so a
parameter can also be read, set or updated afterward (``tracer['ds_min_'] = 1e-4``,
``tracer.update(cubic_=True)``; see :ref:`overview`). The functions of :mod:`mapflpy.scripts` that create
a tracer (for example :func:`~mapflpy.scripts.run_forward_tracing`) forward their extra keyword arguments to
it unchanged, except that the inter-domain tracing script sets ``domain_r_min_`` and ``domain_r_max_`` on
its two tracers. The keywords ``num_threads`` and ``buffer_size`` of :class:`~mapflpy.tracer.Tracer` are not
MAPFL parameters and never enter the mapping.

How Parameters Reach MAPFL
--------------------------

mapflpy does not read a ``mapfl.in`` file. The stored values are copied into the Fortran state of the
tracer in four groups, by two paths.

.. rubric:: The two paths

**Tracing.** The ``trace*`` methods return their results in memory. When the tracer has pending changes, a
trace call first pushes what changed: the field, the step parameters and the scalar field groups, and the
file-driven modes when one is requested (see below). Plain ``trace()`` also reads ``trace_fwd_`` and
``trace_bwd_`` in Python to choose its direction.

**File-driven modes.** :meth:`~mapflpy.tracer.Tracer.run` pushes every group again and runs the modes that
are requested: forward and backward maps, the 3D volume mapping, the slice mapping, and the coronal hole
maps. These modes write their results to files. A mode is also run by a ``trace*`` call, because the pending
push includes the modes when one is requested. A mode is requested when ``trace_fwd_`` is true and one of the
seven forward map file names is not blank, when ``trace_bwd_`` is true and one of the seven backward map file
names is not blank, or when ``trace_3d_``, ``trace_slice_``, ``compute_ch_map_`` or ``compute_ch_map_3d_`` is
true.

.. rubric:: The four push groups

.. list-table::
   :header-rows: 1
   :widths: 14 10 76

   * - Group
     - Keys
     - Parameters and when the group is pushed
   * - field
     - 4
     - ``cubic_``, ``domain_r_min_``, ``domain_r_max_`` and ``verbose_``, together with the field arrays
       and scales. Pushed when one of them changed, and always by ``run()``. Arrays are compared by
       identity, not by content.
   * - step
     - 9
     - ``ds_variable_``, ``ds_over_rc_``, ``ds_min_``, ``ds_max_``, ``ds_limit_by_local_mesh_``,
       ``ds_local_mesh_factor_``, ``ds_lmax_``, ``set_ds_automatically_`` and ``dsmult_``. Pushed
       whenever the field was pushed or one of the nine values changed.
   * - scalar
     - 4
     - ``integrate_along_fl_``, ``scalar_input_file_``, ``weight_integral_by_area_`` and
       ``max_along_fl_``. Pushed when one of them, or the size or modification time of the scalar file,
       changed, and always by ``run()``.
   * - modes
     - 64
     - The 59 keys of the last two groups of the summary below, plus ``bfile_r_``, ``debug_level_``,
       ``verbose_``, ``trace_fwd_`` and ``trace_bwd_``. Validated and pushed only when a mode is requested, and then when the field
       was pushed or one of the 64 values changed.

``verbose_`` belongs to two groups. ``trace_fwd_`` and ``trace_bwd_`` are in the modes group and are also
read by plain ``trace()``. In total 80 keys reach Fortran. The other four do not: ``function_params_file_``,
``bfile_t_`` and ``bfile_p_`` are never read by mapflpy, and ``use_analytic_function_`` is only tested in
Python, where a true value raises ``NotImplementedError``.

Because the modes group is pushed only when a mode is requested, the 61 keys that belong only to that
group are not used by a trace call unless a mode is requested. One exception: ``debug_level_`` is a process-wide MAPFL variable that
is set only when a mode runs, and it stays set afterward, so once any tracer has run a mode with
``debug_level_`` above zero, the later plain traces of every tracer in the process see that value.

.. rubric:: Settings shared by all tracers

``verbose_`` is a process-wide MAPFL variable, set from whichever tracer last pushed a field or ran modes.
Changing only ``verbose_`` makes the tracer copy its whole field again. mapflpy forces the MAPFL variable
``gather_stats`` to 0 (standalone MAPFL sets it to ``verbose``), so the branches of ``tracefl`` that gather
step-size statistics are not taken through mapflpy.

.. rubric:: Unknown keys

A key that is not in ``DEFAULT_PARAMS`` is stored in the mapping and never sent to Fortran. No error or
warning is raised, so a misspelled key (``ds_min`` without the trailing underscore) or a MAPFL namelist
variable that mapflpy does not expose (``slogqffile_``) is silently ignored. Observed: ``Tracer(..., foo_=1,
ds_min=123.0)`` stored both keys, left ``tracer['ds_min_']`` at its default and traced normally. Setting
an unknown key marks the tracer stale.

.. rubric:: Clearing parameters

:meth:`~mapflpy.tracer.Tracer.clear` empties only the first map of the parameter mapping, which holds the
user values, the loaded field arrays and scales, and the direction flags that ``trace_fwd()`` and
``trace_bwd()`` set. Observed: after ``clear()`` the field is unset, parameters are back at their defaults,
the tracer is stale, and ``trace()`` and ``run()`` raise ``TypeError`` ("Magnetic field 'br' is not set")
until the field is loaded again. ``del tracer[key]`` and ``tracer.pop(key)`` raise ``KeyError`` for a key
that is present only in ``DEFAULT_PARAMS``.

.. rubric:: Accepted Python types

Python checks very little, and MAPFL receives most values through the f2py interface. Observed with the
installed numpy, gfortran, arm64 macOS:

- **Booleans** accept any Python object, and its truth value is used. The string ``'False'`` is true
  (observed for ``new_r_mesh_``, ``ds_variable_`` and ``cubic_``). An array with more than one element
  raises ``ValueError``. ``cubic_``, ``verbose_`` (in the field push only), ``integrate_along_fl_``,
  ``weight_integral_by_area_`` and ``max_along_fl_`` are passed through ``bool()`` first.
- **Integers** (``debug_level_``, ``nrss_``, ``ntss_``, ``npss_``) are converted as ``int()`` converts them:
  a float is truncated toward zero (``nrss_=3.7`` gave 3 points) and ``True`` is 1. Numpy integer and float
  scalars are accepted.
- **Reals** accept ``int``, ``float``, numpy scalars and one-element arrays; ``True`` behaves as 1.0.
  ``None`` raises ``TypeError``. A numeric string is accepted where Python does not touch the value first
  (``ds_max_='-1.0'`` behaved as ``-1.0``). ``domain_r_min_`` and ``domain_r_max_`` pass through ``float()``
  first.
- **Strings** accept ``str`` and path-like objects, which mapflpy converts with ``os.fspath`` for the
  mode parameters and the scalar file. An ``int`` was accepted and used as text (``5`` became the file
  name ``5``).

mapflpy tests ``dsmult_``, ``ds_min_`` and ``ds_lmax_`` with ``np.isfinite(value) and value > 0``, so a
string or ``None`` for one of them raises ``TypeError``, not ``ValueError``. The same holds for ``nrss_``,
``ntss_`` and ``npss_`` when the matching new mesh is requested with a blank mesh file.

.. rubric:: What mapflpy validates before pushing

All of this happens before the first Fortran call, in this order.

- ``use_analytic_function_``: a true value raises ``NotImplementedError``.
- Field (only when the field is pushed): a missing array or scale raises ``TypeError``; a wrong shape, a
  scale that is not finite, strictly increasing and at least two points long, or a NaN or infinite field
  value raises ``ValueError``.
- Step: ``dsmult_``, ``ds_min_`` and ``ds_lmax_`` must be finite and positive, else ``ValueError``. Even
  when ``set_ds_automatically_`` is true and ``ds_min_`` will be overwritten, the check is made. The other
  six step values are passed as stored.
- Scalar: ``integrate_along_fl_`` and ``max_along_fl_`` cannot both be true (``ValueError``). When one is
  true, ``scalar_input_file_`` must exist (``FileNotFoundError``) and be at most 512 characters
  (``ValueError``).
- Modes (only when a mode is requested): a string value longer than 512 characters (64 for
  ``write_traces_root_``) raises ``ValueError``; a new uniform mesh with a blank mesh file and fewer than one
  point raises ``ValueError``; a mesh file or, with ``trace_slice_``, a slice input file that does not exist
  raises ``FileNotFoundError``.

Fortran then rejects a field whose components are staggered in an unsupported way and an empty radial domain,
and mapflpy raises ``ValueError`` for both. No other mode parameter is validated: not the types, not the
ranges of ``r0_`` to ``p1_``, ``q_increment_h_`` or ``ch_map_r_``, and not whether an output directory
exists.

Summary
-------

One row per key, in the order of the entries below. Each key links to its entry. The default is the value
in ``DEFAULT_PARAMS``.

.. rubric:: Field, Domain and Diagnostics

.. list-table::
   :header-rows: 1
   :widths: 30 10 25 35

   * - Parameter
     - Type
     - Default
     - Applies to
   * - :ref:`verbose_ <param-verbose_>`
     - ``bool``
     - ``False``
     - tracing and file-driven modes
   * - :ref:`cubic_ <param-cubic_>`
     - ``bool``
     - ``False``
     - tracing and file-driven modes
   * - :ref:`debug_level_ <param-debug_level_>`
     - ``int``
     - ``0``
     - tracing and file-driven modes
   * - :ref:`use_analytic_function_ <param-use_analytic_function_>`
     - ``bool``
     - ``False``
     - Python only
   * - :ref:`function_params_file_ <param-function_params_file_>`
     - ``str``
     - ``' '``
     - not used by mapflpy
   * - :ref:`domain_r_min_ <param-domain_r_min_>`
     - ``float``
     - ``1``
     - tracing and file-driven modes
   * - :ref:`domain_r_max_ <param-domain_r_max_>`
     - ``float``
     - ``300``
     - tracing and file-driven modes
   * - :ref:`bfile_r_ <param-bfile_r_>`
     - ``str``
     - ``'br002.h5'``
     - file-driven modes only
   * - :ref:`bfile_t_ <param-bfile_t_>`
     - ``str``
     - ``'bt002.h5'``
     - not used by mapflpy
   * - :ref:`bfile_p_ <param-bfile_p_>`
     - ``str``
     - ``'bp002.h5'``
     - not used by mapflpy

.. rubric:: Step Size

.. list-table::
   :header-rows: 1
   :widths: 30 10 25 35

   * - Parameter
     - Type
     - Default
     - Applies to
   * - :ref:`ds_variable_ <param-ds_variable_>`
     - ``bool``
     - ``True``
     - tracing and file-driven modes
   * - :ref:`ds_over_rc_ <param-ds_over_rc_>`
     - ``float``
     - ``0.0025``
     - tracing and file-driven modes
   * - :ref:`ds_min_ <param-ds_min_>`
     - ``float``
     - ``5e-05``
     - tracing and file-driven modes
   * - :ref:`ds_max_ <param-ds_max_>`
     - ``float``
     - ``10.0``
     - tracing and file-driven modes
   * - :ref:`ds_limit_by_local_mesh_ <param-ds_limit_by_local_mesh_>`
     - ``bool``
     - ``True``
     - tracing and file-driven modes
   * - :ref:`ds_local_mesh_factor_ <param-ds_local_mesh_factor_>`
     - ``float``
     - ``1.0``
     - tracing and file-driven modes
   * - :ref:`ds_lmax_ <param-ds_lmax_>`
     - ``float``
     - ``5000.0``
     - tracing and file-driven modes
   * - :ref:`set_ds_automatically_ <param-set_ds_automatically_>`
     - ``bool``
     - ``True``
     - tracing and file-driven modes
   * - :ref:`dsmult_ <param-dsmult_>`
     - ``float``
     - ``1.0``
     - tracing and file-driven modes

.. rubric:: Field Line Integrals and Direction

.. list-table::
   :header-rows: 1
   :widths: 30 10 25 35

   * - Parameter
     - Type
     - Default
     - Applies to
   * - :ref:`integrate_along_fl_ <param-integrate_along_fl_>`
     - ``bool``
     - ``False``
     - tracing and file-driven modes
   * - :ref:`scalar_input_file_ <param-scalar_input_file_>`
     - ``str``
     - ``''``
     - tracing and file-driven modes
   * - :ref:`weight_integral_by_area_ <param-weight_integral_by_area_>`
     - ``bool``
     - ``False``
     - tracing and file-driven modes
   * - :ref:`max_along_fl_ <param-max_along_fl_>`
     - ``bool``
     - ``False``
     - tracing and file-driven modes
   * - :ref:`trace_fwd_ <param-trace_fwd_>`
     - ``bool``
     - ``False``
     - tracing direction and file-driven modes
   * - :ref:`trace_bwd_ <param-trace_bwd_>`
     - ``bool``
     - ``False``
     - tracing direction and file-driven modes

.. rubric:: Forward and Backward Maps and Output Meshes

.. list-table::
   :header-rows: 1
   :widths: 30 10 25 35

   * - Parameter
     - Type
     - Default
     - Applies to
   * - :ref:`rffile_ <param-rffile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`tffile_ <param-tffile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`pffile_ <param-pffile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`effile_ <param-effile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`kffile_ <param-kffile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`qffile_ <param-qffile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`lffile_ <param-lffile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`rbfile_ <param-rbfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`tbfile_ <param-tbfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`pbfile_ <param-pbfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`ebfile_ <param-ebfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`kbfile_ <param-kbfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`qbfile_ <param-qbfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`lbfile_ <param-lbfile_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`new_r_mesh_ <param-new_r_mesh_>`
     - ``bool``
     - ``True``
     - file-driven modes only
   * - :ref:`mesh_file_r_ <param-mesh_file_r_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`nrss_ <param-nrss_>`
     - ``int``
     - ``1``
     - file-driven modes only
   * - :ref:`r0_ <param-r0_>`
     - ``float``
     - ``0.0``
     - file-driven modes only
   * - :ref:`r1_ <param-r1_>`
     - ``float``
     - ``0.0``
     - file-driven modes only
   * - :ref:`new_t_mesh_ <param-new_t_mesh_>`
     - ``bool``
     - ``True``
     - file-driven modes only
   * - :ref:`mesh_file_t_ <param-mesh_file_t_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`ntss_ <param-ntss_>`
     - ``int``
     - ``2``
     - file-driven modes only
   * - :ref:`t0_ <param-t0_>`
     - ``float``
     - ``0.5``
     - file-driven modes only
   * - :ref:`t1_ <param-t1_>`
     - ``float``
     - ``0.6``
     - file-driven modes only
   * - :ref:`new_p_mesh_ <param-new_p_mesh_>`
     - ``bool``
     - ``True``
     - file-driven modes only
   * - :ref:`mesh_file_p_ <param-mesh_file_p_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`npss_ <param-npss_>`
     - ``int``
     - ``2``
     - file-driven modes only
   * - :ref:`p0_ <param-p0_>`
     - ``float``
     - ``0.1``
     - file-driven modes only
   * - :ref:`p1_ <param-p1_>`
     - ``float``
     - ``0.2``
     - file-driven modes only

.. rubric:: 3D Volume, Slice, Coronal Hole Map and Trace Output

.. list-table::
   :header-rows: 1
   :widths: 30 10 25 35

   * - Parameter
     - Type
     - Default
     - Applies to
   * - :ref:`trace_3d_ <param-trace_3d_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`volume3d_output_file_r_ <param-volume3d_output_file_r_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`volume3d_output_file_t_ <param-volume3d_output_file_t_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`volume3d_output_file_p_ <param-volume3d_output_file_p_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`trace_slice_ <param-trace_slice_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`slice_coords_are_xyz_ <param-slice_coords_are_xyz_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`trace_slice_direction_is_along_b_ <param-trace_slice_direction_is_along_b_>`
     - ``bool``
     - ``True``
     - file-driven modes only
   * - :ref:`compute_q_on_slice_ <param-compute_q_on_slice_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`q_increment_h_ <param-q_increment_h_>`
     - ``float``
     - ``0.0001``
     - file-driven modes only
   * - :ref:`slice_input_file_r_ <param-slice_input_file_r_>`
     - ``str``
     - ``'lp_r.hdf'``
     - file-driven modes only
   * - :ref:`slice_input_file_t_ <param-slice_input_file_t_>`
     - ``str``
     - ``'lp_t.hdf'``
     - file-driven modes only
   * - :ref:`slice_input_file_p_ <param-slice_input_file_p_>`
     - ``str``
     - ``'lp_p.hdf'``
     - file-driven modes only
   * - :ref:`trace_from_slice_forward_ <param-trace_from_slice_forward_>`
     - ``bool``
     - ``True``
     - file-driven modes only
   * - :ref:`slice_output_file_forward_r_ <param-slice_output_file_forward_r_>`
     - ``str``
     - ``'rf.hdf'``
     - file-driven modes only
   * - :ref:`slice_output_file_forward_t_ <param-slice_output_file_forward_t_>`
     - ``str``
     - ``'tf.hdf'``
     - file-driven modes only
   * - :ref:`slice_output_file_forward_p_ <param-slice_output_file_forward_p_>`
     - ``str``
     - ``'pf.hdf'``
     - file-driven modes only
   * - :ref:`trace_from_slice_backward_ <param-trace_from_slice_backward_>`
     - ``bool``
     - ``True``
     - file-driven modes only
   * - :ref:`slice_output_file_backward_r_ <param-slice_output_file_backward_r_>`
     - ``str``
     - ``'rb.hdf'``
     - file-driven modes only
   * - :ref:`slice_output_file_backward_t_ <param-slice_output_file_backward_t_>`
     - ``str``
     - ``'tb.hdf'``
     - file-driven modes only
   * - :ref:`slice_output_file_backward_p_ <param-slice_output_file_backward_p_>`
     - ``str``
     - ``'pb.hdf'``
     - file-driven modes only
   * - :ref:`slice_q_output_file_ <param-slice_q_output_file_>`
     - ``str``
     - ``'q_output.hdf'``
     - file-driven modes only
   * - :ref:`slice_length_output_file_ <param-slice_length_output_file_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`compute_ch_map_ <param-compute_ch_map_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`ch_map_r_ <param-ch_map_r_>`
     - ``float``
     - ``1.0``
     - file-driven modes only
   * - :ref:`ch_map_output_file_ <param-ch_map_output_file_>`
     - ``str``
     - ``'ch_output.hdf'``
     - file-driven modes only
   * - :ref:`compute_ch_map_3d_ <param-compute_ch_map_3d_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`ch_map_3d_output_file_ <param-ch_map_3d_output_file_>`
     - ``str``
     - ``' '``
     - file-driven modes only
   * - :ref:`write_traces_to_hdf_ <param-write_traces_to_hdf_>`
     - ``bool``
     - ``False``
     - file-driven modes only
   * - :ref:`write_traces_root_ <param-write_traces_root_>`
     - ``str``
     - ``'fl'``
     - file-driven modes only
   * - :ref:`write_traces_as_xyz_ <param-write_traces_as_xyz_>`
     - ``bool``
     - ``True``
     - file-driven modes only

Known Hazards
-------------

In every case under the first three headings below, MAPFL prints an error message and calls the Fortran
``exit``, so **the Python process ends** with status 1 and no exception is raised, unless the text says
otherwise. mapflpy does not check any of these inputs first.

.. rubric:: Output and input files

- An output file name that is not accepted as HDF5 by the file-name rule, or a file that cannot be written
  (for example because the directory does not exist), in any mode: :ref:`rffile_ <param-rffile_>` and the
  other thirteen map files, :ref:`volume3d_output_file_r_ <param-volume3d_output_file_r_>` (and ``_t_``,
  ``_p_``), :ref:`slice_output_file_forward_r_ <param-slice_output_file_forward_r_>` and its backward and
  ``_t_``/``_p_`` counterparts, :ref:`slice_length_output_file_ <param-slice_length_output_file_>`,
  :ref:`slice_q_output_file_ <param-slice_q_output_file_>`,
  :ref:`ch_map_output_file_ <param-ch_map_output_file_>` and
  :ref:`ch_map_3d_output_file_ <param-ch_map_3d_output_file_>`.
- A mesh file that exists but is not accepted: :ref:`mesh_file_r_ <param-mesh_file_r_>`,
  :ref:`mesh_file_t_ <param-mesh_file_t_>` and :ref:`mesh_file_p_ <param-mesh_file_p_>`. Observed with
  gfortran on arm64 macOS: a file with more than four root objects also ends the process with status 1,
  and a file with two plain one-dimensional data sets aborts with signal 6.
- A slice input file that ``rdhdf`` reports as unreadable (for example a ``.hdf`` name, or a file that is
  not HDF5), or whose structure differs from the other two:
  :ref:`slice_input_file_r_ <param-slice_input_file_r_>`, :ref:`slice_input_file_t_ <param-slice_input_file_t_>`
  and :ref:`slice_input_file_p_ <param-slice_input_file_p_>`.
- A scalar file with a 3D data set and three other root data sets, any of which is not an HDF5 dimension
  scale, is not rejected by ``rdh5``; observed with gfortran on arm64 macOS (all three plain data sets),
  the Python process ends with a segmentation fault: :ref:`scalar_input_file_ <param-scalar_input_file_>`.
- :ref:`bfile_r_ <param-bfile_r_>` that does not resolve to ``h5`` while slice traces are written
  (:ref:`write_traces_to_hdf_ <param-write_traces_to_hdf_>`); this happens only when ``map_slice`` runs,
  which needs :ref:`compute_q_on_slice_ <param-compute_q_on_slice_>` false.

.. rubric:: Values and combinations

- :ref:`cubic_ <param-cubic_>` true with a launch point outside the scale range of one field component.
- With :ref:`cubic_ <param-cubic_>` true, a forward map whose theta mesh is the field's own mesh
  (:ref:`new_t_mesh_ <param-new_t_mesh_>` false) or the full-domain uniform mesh
  (:ref:`t0_ <param-t0_>` = :ref:`t1_ <param-t1_>` = 0) when the field's theta scale ends at :math:`\pi`
  (observed with gfortran on arm64 macOS; the backward map and the other modes were not tested).
- :ref:`ch_map_r_ <param-ch_map_r_>` outside the radial domain with
  :ref:`compute_ch_map_ <param-compute_ch_map_>` true (see also :ref:`domain_r_min_ <param-domain_r_min_>`).
- :ref:`compute_ch_map_ <param-compute_ch_map_>` true with a blank
  :ref:`ch_map_output_file_ <param-ch_map_output_file_>`, and
  :ref:`compute_ch_map_3d_ <param-compute_ch_map_3d_>` true with a blank
  :ref:`ch_map_3d_output_file_ <param-ch_map_3d_output_file_>`.
- :ref:`trace_slice_ <param-trace_slice_>` true with :ref:`compute_q_on_slice_ <param-compute_q_on_slice_>`
  false and both :ref:`trace_from_slice_forward_ <param-trace_from_slice_forward_>` and
  :ref:`trace_from_slice_backward_ <param-trace_from_slice_backward_>` false.
- :ref:`debug_level_ <param-debug_level_>` of 2 or more with
  :ref:`compute_q_on_slice_ <param-compute_q_on_slice_>` true, when a ``fl_*.dat`` file cannot be created
  (read from the source, not triggered).

.. rubric:: Defaults that cannot work

HDF4 is disabled in the I/O library of MAPFL, so a name ending in ``.hdf`` can be neither read nor written.
These defaults end the Python process as soon as the mode that uses them runs unchanged:

- :ref:`slice_input_file_r_ <param-slice_input_file_r_>`, ``_t_`` and ``_p_`` (``lp_r.hdf``, ``lp_t.hdf``,
  ``lp_p.hdf``): with the default names, mapflpy raises ``FileNotFoundError`` when no such file exists, and
  the process ends when one does.
- :ref:`slice_output_file_forward_r_ <param-slice_output_file_forward_r_>`,
  :ref:`slice_output_file_backward_r_ <param-slice_output_file_backward_r_>` and their ``_t_`` and ``_p_``
  counterparts (``rf.hdf`` to ``pb.hdf``).
- :ref:`slice_q_output_file_ <param-slice_q_output_file_>` (``q_output.hdf``).
- :ref:`ch_map_output_file_ <param-ch_map_output_file_>` (``ch_output.hdf``).
- :ref:`ch_map_3d_output_file_ <param-ch_map_3d_output_file_>`: the default is blank, so
  :ref:`compute_ch_map_3d_ <param-compute_ch_map_3d_>` needs a name.

.. rubric:: Surprising defaults

- Plain ``trace()`` goes backward with the default flags (:ref:`trace_fwd_ <param-trace_fwd_>`,
  :ref:`trace_bwd_ <param-trace_bwd_>`).
- ``trace_fwd()`` and ``trace_bwd()`` write a requested map when its file names are set, because they
  request the mode (:ref:`rffile_ <param-rffile_>`).
- With :ref:`set_ds_automatically_ <param-set_ds_automatically_>` true, the default, MAPFL replaces
  :ref:`ds_min_ <param-ds_min_>` and :ref:`ds_max_ <param-ds_max_>`.
- ``bfile_r_``, ``bfile_t_`` and ``bfile_p_`` never read a file in mapflpy; see :ref:`bfile_r_ <param-bfile_r_>`.
- The default output meshes are a 1 x 2 x 2 mesh, not the mesh of the field (see the output meshes above).
- :ref:`trace_3d_ <param-trace_3d_>` true with the default blank ``volume3d_output_file_*`` names writes
  nothing and prints no message.

.. rubric:: Silent surprises

- A line that takes no step under :ref:`max_along_fl_ <param-max_along_fl_>` returns ``-huge`` (about
  -1.8e308) as its integral, for example when the launch point lies exactly on a radial boundary and the
  first step would leave the domain.
- A very small :ref:`ds_lmax_ <param-ds_lmax_>` (a line that ends in fewer than 10 steps) returns a line much
  shorter than ``ds_lmax_``; MAPFL prints "Short field line after max tries".
- With a variable step in manual mode (``ds_variable_=True``, ``set_ds_automatically_=False``), a
  :ref:`ds_max_ <param-ds_max_>` of zero or less is accepted, and the line ends after one step with
  ``traced_to_boundary`` false, no error and no warning.
- Alternating ``trace_fwd()`` and ``trace_bwd()`` calls rewrite a requested map (see
  :ref:`trace_fwd_ <param-trace_fwd_>`).
- ``num_threads`` does not reach the file-driven modes; ``OMP_NUM_THREADS`` does (see
  the "Threads" paragraph of the introduction to the 3D volume, slice, coronal hole map and trace output
  group).
- With more than 9999 slice traces, observed with gfortran on arm64 macOS with 10001 launch points and
  forward tracing only, lines 10000 and 10001 both map to one file named ``fl_f_****.h5`` and the later
  overwrites the earlier (see :ref:`write_traces_to_hdf_ <param-write_traces_to_hdf_>`).
- Observed with gfortran on arm64 macOS: MAPFL messages bypass Python's ``sys.stdout`` (see
  :ref:`verbose_ <param-verbose_>`).


.. include:: parameters/field.inc

.. include:: parameters/step.inc

.. include:: parameters/scalar_direction.inc

.. include:: parameters/maps_meshes.inc

.. include:: parameters/modes.inc

MAPFL Variables Not Exposed
---------------------------

These variables of the MAPFL namelist (``/datum/``) have no key in ``DEFAULT_PARAMS``. They cannot be set from
mapflpy. Those that have a MAPFL default keep it; ``function_mu`` has no default in MAPFL, and the ``ds``
members in the last row are set by the wrapper. Passing them as keyword arguments (``slogqffile_``, ``ns_dips_``)
stores them and changes nothing.

.. list-table::
   :header-rows: 1
   :widths: 25 45 30

   * - Variable
     - Meaning in ``mapfl.in``
     - Why unreachable
   * - ``slogqffile``
     - File name for the forward mapping SLOG(Q) factor file. Default blank.
     - No wrapper argument; read only by ``map_forward``.
   * - ``slogqbfile``
     - File name for the backward mapping SLOG(Q) factor file. Default blank.
     - No wrapper argument; read only by ``map_backward``.
   * - ``compute_dips_map_3d``
     - Compute a 3D dips map. Default false.
     - ``get_dips_map_3d`` is called only by the MAPFL main program.
   * - ``dips_map_3d_output_file``
     - File name for the dips map output file. Default ``'dips3d.h5'``.
     - Used only by ``get_dips_map_3d``.
   * - ``ns_dips``
     - Number of segments to search for dips. Default 10.
     - Used only by the dips map.
   * - ``function_index``, ``function_b0``, ``function_mu``
     - Parameters of the analytic magnetic field.
     - ``use_analytic_function`` stays false, so the analytic field is never evaluated.
   * - ``ds%direction``, ``ds%direction_is_along_b`` and six tuning members of ``ds``
     - Members of the step structure that a standalone input file can set.
     - The wrapper fixes them.

The key ``function_params_file_`` exists but is never read by mapflpy, and MAPFL itself does not use it at the
pinned commit.

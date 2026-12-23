3D Volume, Slice, Coronal Hole Map and Trace Output
---------------------------------------------------

These 30 keys control four modes that MAPFL runs over a mesh or a set of launch points and writes to
files: the 3D volume mapping, the slice mapping (including Q on the slice), the coronal hole maps and the
per-line trace files of the slice mapping. They apply to the file-driven modes only. None of them is read
by the ``trace*`` calls, which return their results in memory.

.. rubric:: Requesting a mode

A mode is requested when ``trace_3d_``, ``trace_slice_``, ``compute_ch_map_`` or
``compute_ch_map_3d_`` is true. The other 26 keys only modify a requested mode. mapflpy does not check the
type of any of these values. Requested modes run on ``run()``, and also implicitly: a ``trace*`` call on a
``Tracer`` with pending changes runs them first (observed: with ``compute_ch_map_=True``, a single
``trace_fwd`` call wrote the map file). The modes run again whenever the field is pushed again or any of the
mode arguments has changed since the last run, and then every requested mode runs again, not only the one
whose key changed. The modes use the field, the domain limits, ``cubic_`` and the step-size keys of the
``Tracer`` exactly as ordinary traces do, and each mode sets its own tracing direction.

.. rubric:: What mapflpy validates first

Before MAPFL is called, mapflpy converts path-like values to strings and
raises ``ValueError`` for a string longer than 512 characters (64 for ``write_traces_root_``) or for an
invalid uniform mesh point count. It raises ``FileNotFoundError`` when a mesh file in use does not exist
and, only when ``trace_slice_`` is true, when one of the three ``slice_input_file_*`` files does not exist.
The Fortran wrapper repeats the mesh-count and file-existence checks. mapflpy checks nothing else: not the
types, not ``ch_map_r_``, not blank output names, not the file extension and not whether a slice tracing
direction is set. The conditions that MAPFL itself cannot survive are collected in the warning at the end of
this introduction.

.. rubric:: 3D volume

The 3D volume mapping, and both coronal hole maps, trace on the output meshes ``rss``,
``tss`` and ``pss``. For each coordinate the mesh is read from a mesh file, built as a uniform mesh, or
taken from the main mesh of the field, as set by the mesh keys described under "Forward and Backward Maps
and Output Meshes". With the untouched mapflpy defaults these modes run on a 1 x 2 x 2 mesh: one radius at the
lower radial limit of the domain, theta 0.5 and 0.6 and phi 0.1 and 0.2 (theta and phi observed). ``trace_3d_`` traces one line from every
mesh point toward decreasing radius. The three ``volume3d_output_file_*`` files hold the end-point radius
(negated when the trace did not reach a radial boundary), theta and phi. They are all optional; with all
three blank the mapping is computed and nothing is written.

.. rubric:: Slice

The slice mode traces from launch points read from three HDF5 files, one per coordinate
(``slice_input_file_r_``, ``_t_`` and ``_p_``). The values are spherical ``(r, theta, phi)`` in radians, or
Cartesian ``(x, y, z)`` when ``slice_coords_are_xyz_`` is true, in which case they are converted with
``c2s`` before tracing. The files may be 1D, 2D or 3D and must share one structure. In ``map_slice``,
``trace_from_slice_forward_`` and ``trace_from_slice_backward_`` choose the directions, and
``trace_slice_direction_is_along_b_`` chooses what they mean: along and opposite to B when true, toward
increasing and decreasing radius when false. For each requested direction the routine writes the end point
of every trace to the three output files of that direction, in the coordinates selected by
``slice_coords_are_xyz_``. ``slice_length_output_file_`` optionally receives a length for every launch
point. With ``write_traces_to_hdf_`` it also writes every traced line (see "Trace output" below).

Q on the slice is computed by ``get_q_on_slice`` when ``compute_q_on_slice_`` is true. For each launch
point it calls ``getq``, which works as follows.

1. The result is invalid if the point is outside the domain.
2. The central line is traced forward and backward along B. The result is invalid if either trace does not
   reach a radial boundary. The length ``lfl`` of the central line is the sum of the two returned values
   ``s``.
3. The Cartesian field ``B`` at the launch point gives the unit vector ``bhat``; the result is invalid if
   :math:`|\mathbf{B}| = 0`. Two unit vectors ``e1`` and ``e2``, perpendicular to each other and to ``bhat``,
   are built from the Cartesian axis along which ``bhat`` has the smallest absolute component.
4. Four more lines are traced, forward and backward, from the launch point displaced by
   ``+h*e1``, ``-h*e1``, ``+h*e2`` and ``-h*e2`` in Cartesian space, where ``h`` is ``q_increment_h_``.
5. The Jacobian coefficients of the forward end-point mapping (``a_f``, ``b_f``, ``c_f``, ``d_f``) and of
   the backward one (``a_b`` to ``d_b``) are formed from differences divided by ``dx_1p + dx_1m`` or
   ``dx_2p + dx_2m``. Spherical differences are used normally; Cartesian ``x, y`` differences are used when
   :math:`\sin\theta` of the central end point is below ``st_pole_limit_max = 5e-3``.
6. With ``br0_f`` and ``br0_b`` the radial field at the two end points of the central line and ``bmag`` the
   magnitude of B at the launch point::

      nsq = (a_f*d_b - b_f*c_b)**2 + (a_b*b_f - a_f*b_b)**2
          + (d_b*c_f - d_f*c_b)**2 + (a_b*d_f - b_b*c_f)**2
      q   = nsq * abs(br0_f*br0_b) / bmag**2

The routine stores ``q`` when ``getq`` reports a valid result and ``0`` otherwise. When one
point of a +/- pair is outside the domain, the central line's end points stand in for it and a one-sided
difference is used; when both are outside, the result is invalid.

Difference from standalone MAPFL: the standalone program runs ``get_q_on_slice`` when Q is requested and then
always runs ``map_slice``. The mapflpy wrapper runs ``get_q_on_slice`` or ``map_slice``, never both. When
``compute_q_on_slice_`` is true, the following keys therefore have no effect: ``trace_from_slice_forward_``,
``trace_from_slice_backward_``, the six ``slice_output_file_*`` keys, ``trace_slice_direction_is_along_b_``
and the three ``write_traces_*`` keys. Observed: a Q run with a length file requested wrote only the Q
file and the length file.

.. rubric:: Coronal hole maps

``compute_ch_map_`` traces from ``(ch_map_r_, theta, phi)`` for every point of the
theta-phi output mesh. ``compute_ch_map_3d_`` traces from every point of the 3D output mesh and does not use
``ch_map_r_``. Both trace once along B and once opposite to B from each point, and both write one code per
point. R0 and R1 are the lower and upper radial limits of the domain.

.. list-table:: Codes in the coronal hole map files
   :header-rows: 1
   :widths: 10 90

   * - Code
     - Meaning
   * - ``1``
     - Open: one end point on R0, the other on R1; positive polarity.
   * - ``-1``
     - Open: one end point on R0, the other on R1; negative polarity.
   * - ``0``
     - Closed: both end points on R0.
   * - ``2``
     - Closed: both end points on R1.
   * - ``-2``
     - A trace did not reach the R0 or R1 boundary, or the end radii match none of the cases above.

The polarity is the sign of the radial field at the R0 end point; a radial field of exactly zero counts as
positive. Only the codes ``-1``, ``0`` and ``1`` have been observed (with gfortran on arm64 macOS, on a dipole field); the
codes ``2`` and ``-2`` follow from the source and were not observed. These codes are not the values of
``mapflpy.globals.Polarity`` (``-2`` open negative, ``-1`` closed on R0, ``0`` error, ``1`` closed on R1,
``2`` open positive). ``Polarity`` is used by a Python utility of mapflpy and is not written by any of these
files.

.. rubric:: Trace output

``write_traces_to_hdf_`` is honored only by ``map_slice``. It is ignored by the 3D volume,
the coronal hole maps, the forward and backward maps and Q on the slice. One file is written for each slice
point and direction, named ``<write_traces_root_>_f_NNNN.<ext>`` for forward and
``<write_traces_root_>_b_NNNN.<ext>`` for backward, with a four-digit counter. Each file holds the points of
one line, as ``(r, t, p)`` or ``(x, y, z)`` according to ``write_traces_as_xyz_``. The extension ``<ext>``
is chosen once per run from the string ``bfile_r_``: the name must follow the same rule as every other file
name (see "File names" below) to give ``h5``, and anything else gives ``hdf``. ``bfile_r_`` is only that
string here; it is not updated when fields are loaded. The default ``'br002.h5'`` gives ``h5``. A value that
gives ``hdf`` makes every trace file fail to write.

.. rubric:: File format and shapes

Every file is HDF5. A written file holds one data set named ``Data`` and, where
scales are present, scale data sets ``dim1``, ``dim2`` and ``dim3``. Existing files are overwritten. The
dimensions are those passed to the Fortran writer, in Fortran order; h5py reports them reversed.

.. list-table:: Dimensions of the files written by these modes
   :header-rows: 1
   :widths: 30 25 25 20

   * - File
     - Fortran dimensions
     - Shape seen from h5py
     - Scales
   * - 3D volume files, 3D coronal hole map
     - ``(nrss, ntss, npss)``
     - ``(npss, ntss, nrss)``
     - ``dim1`` r, ``dim2`` theta, ``dim3`` phi
   * - 2D coronal hole map
     - ``(npss, ntss)``
     - ``(ntss, npss)``
     - ``dim1`` phi, ``dim2`` theta
   * - Slice outputs, Q file, length file
     - those of the slice input files
     - those of the slice input files
     - those of the slice input files (none when the inputs have none)
   * - Per-line trace files
     - ``(3, npts)``
     - ``(npts, 3)``
     - none

The 3D volume files and both coronal hole maps are always written as 32-bit reals; the precision is fixed
in MAPFL and cannot be set from mapflpy. The slice outputs and the per-line trace files take the precision
of the slice input files (observed: float64 inputs give float64 outputs and float32 inputs give float32
outputs).

.. rubric:: File names

Only HDF5 files can be read or written, because HDF4 is disabled in the I/O library of MAPFL.
The library tests the complete file name as follows. It finds the first occurrence of the two characters
``.h`` in the name. If there is one, the name is accepted only if the two characters after the dot are
``h5``. If there is none, the name is accepted only if its first two characters are ``h5``. For any other
name it prints "HDF4 has been disabled" and reports an error, and the MAPFL routine that called it ends the
process. Observed with gfortran on arm64 macOS: ``./h5out/ch.h5`` and ``h5map`` are accepted; ``ch_output.hdf``,
``chmap`` and ``out.high/ch.h5`` are rejected (the first ``.h`` of the last one is followed by ``i``). A name
that is accepted can still fail to write, for example when its directory does not exist.

.. rubric:: Threads

The loops of these modes are OpenMP-parallel in MAPFL, but the thread count of ``num_threads``
is not applied to them. Observed: a coronal hole map ran in parallel with ``num_threads=1`` and ran serially
when ``OMP_NUM_THREADS=1`` was set, whatever ``num_threads`` was. The thread count is the OpenMP default of
the process.

.. rubric:: Not exposed

The dips map of MAPFL (``compute_dips_map_3d``, ``dips_map_3d_output_file``, ``ns_dips``)
has no key and is never run by mapflpy. A keyword with such a name passed to ``Tracer`` is stored and not
read.

.. warning::

   Several settings of these modes end the Python process: MAPFL prints an error message to standard output
   and calls the Fortran ``exit``, so no exception is raised and the interpreter stops with status 1
   (observed with gfortran on arm64 macOS). mapflpy checks none of them first.

   * A file that cannot be written, for any reason: a name that does not follow the file-name rule above
     (including the ``.hdf`` names that are the defaults of ``ch_map_output_file_``,
     ``slice_output_file_forward_*``, ``slice_output_file_backward_*`` and ``slice_q_output_file_``), or a
     missing directory. Output names are used only when their mode is active, and the failure occurs after
     the tracing of that mode, except for the blank-name cases below.
   * ``compute_ch_map_3d_`` true with the default blank ``ch_map_3d_output_file_``, and ``compute_ch_map_``
     true with a blank ``ch_map_output_file_``, before any tracing.
   * ``ch_map_r_`` outside the radial domain when ``compute_ch_map_`` is true.
   * ``trace_slice_`` true, ``compute_q_on_slice_`` false, and both ``trace_from_slice_forward_`` and
     ``trace_from_slice_backward_`` false.
   * A slice input file that ``rdhdf`` reports as unreadable (for example a ``.hdf`` name, or a file that
     is not HDF5), and slice input files whose structures differ. With the default ``lp_*.hdf`` names,
     mapflpy raises ``FileNotFoundError`` when no such file exists; the process ends when one does.
   * ``bfile_r_`` that does not follow the file-name rule while ``write_traces_to_hdf_`` is effective.
   * ``debug_level_`` of 2 or more with ``compute_q_on_slice_`` true, when ``write_trace`` cannot create a
     ``fl_*.dat`` file (read from the source, not triggered).

   The defaults of the slice and coronal hole file names cannot work as they are, because they end in
   ``.hdf``: a slice run, a Q run or a coronal hole map run needs ``.h5`` names for every file it reads or
   writes, and ``ch_map_3d_output_file_`` needs a name.

.. _param-trace_3d_:

``trace_3d_``
~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``trace_3d``
:Applies to: file-driven modes only

Requests the 3D volume mapping. When the value is true, the routine ``map_3d`` traces one field line from
every point ``(rss(i), tss(j), pss(k))`` of the output mesh and stores the end point of each line. The three
``volume3d_output_file_*`` keys name the files that receive the end points.

Every line is traced toward decreasing radius (``ds%direction=-1`` with ``direction_is_along_b`` false).
There is no option for another direction. The stored radius is the end radius when the trace reached a
radial boundary and the negative of the end radius when it did not. The stored theta and phi are the
end-point values in both cases; for a trace that did not reach a boundary, ``tracefl`` documents that the
end point does not necessarily have valid values.

With all three output names blank (the default), the whole 3D trace is computed and nothing is written. The
key has no effect on the ``trace*`` calls themselves. mapflpy does not check the type of the value.

.. _param-volume3d_output_file_r_:

``volume3d_output_file_r_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``volume3d_output_file%r``
:Applies to: file-driven modes only

File name for the end-point radius of the 3D volume mapping. The file is written by ``map_3d`` only when
``trace_3d_`` is true and the name is not blank; a blank name skips this file without an error. The data set
holds the end radius, negated when the trace did not reach a radial boundary at each mesh point.

Layout: one 3D data set of dimensions ``(nrss, ntss, npss)`` in Fortran order with the output-mesh scales
``rss``, ``tss`` and ``pss`` attached, always written as 32-bit reals. Seen from h5py the shape is ``(npss,
ntss, nrss)`` with ``dim1`` the r scale, ``dim2`` the theta scale and ``dim3`` the phi scale. MAPFL does not
state the units of the stored values; they are in the coordinates of the field's own scales. The name is
limited to 512 characters and may be a path-like object.

.. warning::

   A name that does not follow the file-name rule in the introduction, or a file that cannot be written (for
   example because the directory does not exist), ends the Python process.

.. _param-volume3d_output_file_t_:

``volume3d_output_file_t_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``volume3d_output_file%t``
:Applies to: file-driven modes only

File name for the end-point colatitude (theta) of the 3D volume mapping. The file is written by ``map_3d``
only when ``trace_3d_`` is true and the name is not blank; a blank name skips this file without an error.
The data set holds the end-point theta at each mesh point.

Layout: one 3D data set of dimensions ``(nrss, ntss, npss)`` in Fortran order with the output-mesh scales
``rss``, ``tss`` and ``pss`` attached, always written as 32-bit reals. Seen from h5py the shape is ``(npss,
ntss, nrss)`` with ``dim1`` the r scale, ``dim2`` the theta scale and ``dim3`` the phi scale. MAPFL does not
state the units of the stored values; they are in the coordinates of the field's own scales. The name is
limited to 512 characters and may be a path-like object.

.. warning::

   A name that does not follow the file-name rule in the introduction, or a file that cannot be written (for
   example because the directory does not exist), ends the Python process.

.. _param-volume3d_output_file_p_:

``volume3d_output_file_p_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``volume3d_output_file%p``
:Applies to: file-driven modes only

File name for the end-point longitude (phi) of the 3D volume mapping. The file is written by ``map_3d`` only
when ``trace_3d_`` is true and the name is not blank; a blank name skips this file without an error. The
data set holds the end-point phi at each mesh point.

Layout: one 3D data set of dimensions ``(nrss, ntss, npss)`` in Fortran order with the output-mesh scales
``rss``, ``tss`` and ``pss`` attached, always written as 32-bit reals. Seen from h5py the shape is ``(npss,
ntss, nrss)`` with ``dim1`` the r scale, ``dim2`` the theta scale and ``dim3`` the phi scale. MAPFL does not
state the units of the stored values; they are in the coordinates of the field's own scales. The name is
limited to 512 characters and may be a path-like object.

.. warning::

   A name that does not follow the file-name rule in the introduction, or a file that cannot be written (for
   example because the directory does not exist), ends the Python process.

.. _param-trace_slice_:

``trace_slice_``
~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``trace_slice``
:Applies to: file-driven modes only

Requests the slice mapping. When the value is true, mapflpy first requires the three ``slice_input_file_*``
files to exist (``FileNotFoundError`` otherwise). MAPFL then reads the launch coordinates with
``read_slice_coordinates`` and runs either ``get_q_on_slice`` (when ``compute_q_on_slice_`` is true) or
``map_slice``, followed by ``deallocate_slice_coordinates``.

A "slice" is not restricted to a plane. The launch points are the elements of the input arrays, which may be
1D, 2D or 3D data sets (unused dimensions are 1). The difference from standalone MAPFL, which can run both
routines, is described in the introduction.

.. warning::

   With ``compute_q_on_slice_`` false, ``map_slice`` ends the Python process when both
   ``trace_from_slice_forward_`` and ``trace_from_slice_backward_`` are false. The default values of the
   three ``slice_input_file_*`` keys end in ``.hdf`` and cannot be read, so a slice run needs ``.h5`` names
   for all three input files.

.. _param-slice_coords_are_xyz_:

``slice_coords_are_xyz_``
~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``slice_coords_are_xyz``
:Applies to: file-driven modes only

Selects the coordinate system of the slice launch points and of the ``map_slice`` end-point files.

Input: when true, the three values at each point are Cartesian ``(x, y, z)`` and are converted with ``c2s``
to spherical coordinates before tracing; when false they are used directly as ``(r, t, p)``. ``c2s`` returns
theta in ``[0, pi]`` and phi in ``[0, 2*pi)``, in radians. Angles in spherical input are in radians.

Output of ``map_slice``: when true, the end point of a trace that reached a radial boundary is converted
with ``s2c`` and stored as ``(x, y, z)`` in the files named by the ``%r``, ``%t`` and ``%p`` output keys,
and a trace that did not reach a boundary stores ``0`` in all three. When false, the files hold ``r``
(negated when the trace did not reach a radial boundary), ``t`` and ``p``. The marker for "did not reach a
boundary" therefore differs between the two settings.

The key does not control the coordinates of the per-line trace files; that is :ref:`write_traces_as_xyz_
<param-write_traces_as_xyz_>` (observed: ``slice_coords_are_xyz_=True`` with ``write_traces_as_xyz_=False``
gave Cartesian end points and ``(r, t, p)`` trace files). The Q output is not affected except through the
input conversion.

.. _param-trace_slice_direction_is_along_b_:

``trace_slice_direction_is_along_b_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True``
:MAPFL variable: ``trace_slice_direction_is_along_b``
:Applies to: file-driven modes only

Defines what "forward" and "backward" mean in ``map_slice``. When true, forward is along the magnetic field
vector and backward is opposite to it. When false, forward is toward increasing radius and backward toward
decreasing radius. ``map_slice`` sets ``ds_f%direction=1`` and ``ds_b%direction=-1`` and copies this flag
into ``direction_is_along_b``.

The key has no effect when ``compute_q_on_slice_`` is true: ``map_slice`` is then not run, and
``get_q_on_slice`` always traces along B. Observed: setting it to false changed the forward and backward
end-point files of a small slice run.

.. _param-compute_q_on_slice_:

``compute_q_on_slice_``
~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``compute_q_on_slice`` (a local variable of the wrapper)
:Applies to: file-driven modes only

Selects ``get_q_on_slice`` instead of ``map_slice`` when ``trace_slice_`` is true. ``get_q_on_slice``
computes Q at every slice point, as described in the introduction, using :ref:`q_increment_h_
<param-q_increment_h_>`. The value stored for a point is ``q`` when ``getq`` reports a valid result and
``0`` otherwise. The routine prints a warning to standard output for every point where a trace fails.

Output files: the Q file named by :ref:`slice_q_output_file_ <param-slice_q_output_file_>` and, when its
name is not blank, the length file named by :ref:`slice_length_output_file_
<param-slice_length_output_file_>`. Observed: a Q run wrote only those two files.

In mapflpy, when this key is true, ``map_slice`` is not run. The keys ``trace_from_slice_forward_``,
``trace_from_slice_backward_``, the six ``slice_output_file_*`` keys, ``trace_slice_direction_is_along_b_``
and the three ``write_traces_*`` keys then have no effect. Standalone MAPFL would run both routines.

With ``debug_level_`` of 2 or more, ``getq`` prints diagnostics and writes text trace files named
``fl_00_f_NNNNNN.dat`` and ``fl_00_b_NNNNNN.dat`` in the current directory (``NNNNNN`` is the point sequence
number; at level 3 or more also ``fl_p0_*``, ``fl_m0_*``, ``fl_0p_*`` and ``fl_0m_*``). Observed at level 2:
twelve files for six points, each with a header ``r``, ``t``, ``p``.

.. warning::

   With ``debug_level_`` of 2 or more, ``write_trace`` ends the Python process if it cannot create one of
   these ``fl_*.dat`` files. This was read from the source and not triggered. The default Q file name
   ``q_output.hdf`` cannot be written; see :ref:`slice_q_output_file_ <param-slice_q_output_file_>`.

.. _param-q_increment_h_:

``q_increment_h_``
~~~~~~~~~~~~~~~~~~

:Type: float
:Default: ``0.0001``
:MAPFL variable: ``q_increment_h``
:Applies to: file-driven modes only

The increment ``h`` that ``getq`` uses when it computes Q on the slice. It is the displacement of the four
neighboring launch points from the central launch point, applied in Cartesian space along the two unit
vectors ``e1`` and ``e2`` perpendicular to B: ``x0 +/- h*e1`` and ``x0 +/- h*e2``, with ``x0`` the Cartesian
position of the launch point. It is also the difference increment: the derivatives are divided by ``dx_p +
dx_m``, which is ``2h`` for a centered difference and ``h`` for a one-sided one.

The value is used only when ``trace_slice_`` and ``compute_q_on_slice_`` are both true. It is not used by
the Q maps of the forward and backward map modes (``qffile_``, ``qbfile_``). Because it is added to
Cartesian positions built from ``(r, t, p)``, it is a length in the same units as the radial coordinate. The
MAPFL source has no check on its sign or magnitude and does not state a recommended range, and mapflpy does
not validate it.

.. _param-slice_input_file_r_:

``slice_input_file_r_``
~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'lp_r.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_input_file%r``
:Applies to: file-driven modes only

HDF5 file holding the r (or x) coordinate of every slice launch point, one value per point. Whether the
values are spherical or Cartesian is set by :ref:`slice_coords_are_xyz_ <param-slice_coords_are_xyz_>`. The
file is read by ``read_slice_coordinates`` and is used only when ``trace_slice_`` is true; with
``trace_slice_`` false the name causes no file access.

The file must hold one data set (1D, 2D or 3D) at root index 0, optionally with scales; the scales are not
used as coordinates, only the data values. The three input files must have the same number of dimensions,
the same scale flag and the same dimension sizes. The launch point for index ``(i, j, k)`` is the triple of
the three files at that index. The dimensions, scale flag, precision and scales of the inputs are copied to
every slice output data set.

mapflpy checks that the file exists when ``trace_slice_`` is true (``FileNotFoundError``). A blank name
passes the Python check; observed with gfortran on arm64 macOS, the wrapper's own check then reports the file as missing
and mapflpy raises ``FileNotFoundError``. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf``. HDF4 is disabled, so a file with this name cannot be read. With the
   default ``lp_*.hdf`` names, mapflpy raises ``FileNotFoundError`` when no such file exists; when one
   does, MAPFL prints "HDF4 has been disabled" and the Python process ends (observed with gfortran on
   arm64 macOS with HDF5 content stored under the default name). A slice run needs ``.h5`` names. A slice
   input file that ``rdhdf`` reports as unreadable (for example a ``.hdf`` name, or a file that is not
   HDF5) ends the Python process, as do slice input files whose structures differ.

.. _param-slice_input_file_t_:

``slice_input_file_t_``
~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'lp_t.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_input_file%t``
:Applies to: file-driven modes only

HDF5 file holding the theta (or y) coordinate of every slice launch point, one value per point. Whether the
values are spherical or Cartesian is set by :ref:`slice_coords_are_xyz_ <param-slice_coords_are_xyz_>`. The
file is read by ``read_slice_coordinates`` and is used only when ``trace_slice_`` is true; with
``trace_slice_`` false the name causes no file access.

The file must hold one data set (1D, 2D or 3D) at root index 0, optionally with scales; the scales are not
used as coordinates, only the data values. The three input files must have the same number of dimensions,
the same scale flag and the same dimension sizes. The launch point for index ``(i, j, k)`` is the triple of
the three files at that index. The dimensions, scale flag, precision and scales of the inputs are copied to
every slice output data set.

mapflpy checks that the file exists when ``trace_slice_`` is true (``FileNotFoundError``). A blank name
passes the Python check; observed with gfortran on arm64 macOS, the wrapper's own check then reports the file as missing
and mapflpy raises ``FileNotFoundError``. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf``. HDF4 is disabled, so a file with this name cannot be read. With the
   default ``lp_*.hdf`` names, mapflpy raises ``FileNotFoundError`` when no such file exists; when one
   does, MAPFL prints "HDF4 has been disabled" and the Python process ends (observed with gfortran on
   arm64 macOS with HDF5 content stored under the default name). A slice run needs ``.h5`` names. A slice
   input file that ``rdhdf`` reports as unreadable (for example a ``.hdf`` name, or a file that is not
   HDF5) ends the Python process, as do slice input files whose structures differ.

.. _param-slice_input_file_p_:

``slice_input_file_p_``
~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'lp_p.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_input_file%p``
:Applies to: file-driven modes only

HDF5 file holding the phi (or z) coordinate of every slice launch point, one value per point. Whether the
values are spherical or Cartesian is set by :ref:`slice_coords_are_xyz_ <param-slice_coords_are_xyz_>`. The
file is read by ``read_slice_coordinates`` and is used only when ``trace_slice_`` is true; with
``trace_slice_`` false the name causes no file access.

The file must hold one data set (1D, 2D or 3D) at root index 0, optionally with scales; the scales are not
used as coordinates, only the data values. The three input files must have the same number of dimensions,
the same scale flag and the same dimension sizes. The launch point for index ``(i, j, k)`` is the triple of
the three files at that index. The dimensions, scale flag, precision and scales of the inputs are copied to
every slice output data set.

mapflpy checks that the file exists when ``trace_slice_`` is true (``FileNotFoundError``). A blank name
passes the Python check; observed with gfortran on arm64 macOS, the wrapper's own check then reports the file as missing
and mapflpy raises ``FileNotFoundError``. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf``. HDF4 is disabled, so a file with this name cannot be read. With the
   default ``lp_*.hdf`` names, mapflpy raises ``FileNotFoundError`` when no such file exists; when one
   does, MAPFL prints "HDF4 has been disabled" and the Python process ends (observed with gfortran on
   arm64 macOS with HDF5 content stored under the default name). A slice run needs ``.h5`` names. A slice
   input file that ``rdhdf`` reports as unreadable (for example a ``.hdf`` name, or a file that is not
   HDF5) ends the Python process, as do slice input files whose structures differ.

.. _param-trace_from_slice_forward_:

``trace_from_slice_forward_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True`` (MAPFL: ``.false.``)
:MAPFL variable: ``trace_from_slice_forward``
:Applies to: file-driven modes only

In ``map_slice``, traces every launch point in the forward direction. "Forward" is along B or toward
increasing radius according to :ref:`trace_slice_direction_is_along_b_
<param-trace_slice_direction_is_along_b_>`. When true, the routine stores the forward end points, enables
the three ``slice_output_file_forward_*`` files, contributes the forward arc length to the length array and
enables the forward per-line trace files.

The key has no effect when ``compute_q_on_slice_`` is true. The mapflpy default differs from the MAPFL
default.

.. warning::

   When ``map_slice`` runs and both this key and ``trace_from_slice_backward_`` are false, MAPFL prints "At
   least one tracing direction (forward and/or backward) must be requested" and ends the Python process.

.. _param-slice_output_file_forward_r_:

``slice_output_file_forward_r_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'rf.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_output_file_forward%r``
:Applies to: file-driven modes only

Output file for the r (or x) component of the forward end point of the trace launched from each slice point.
``map_slice`` writes it only when ``trace_from_slice_forward_`` is true and the name is not blank; a blank
name skips the file. The values are spherical or Cartesian according to :ref:`slice_coords_are_xyz_
<param-slice_coords_are_xyz_>`, including the marker for a trace that did not reach a boundary. Shape,
scales and precision are those of the corresponding input file (float64 inputs give float64 outputs and
float32 inputs give float32 outputs, as observed).

The key has no effect when ``compute_q_on_slice_`` is true. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written. Because the default is not blank and
   ``trace_from_slice_forward_`` defaults to true, a slice run that leaves this name unchanged ends the
   Python process when it tries to write (observed). A name that does not follow the file-name rule in the
   introduction, or a file that cannot be written (for example because the directory does not exist), ends
   the Python process.

.. _param-slice_output_file_forward_t_:

``slice_output_file_forward_t_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'tf.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_output_file_forward%t``
:Applies to: file-driven modes only

Output file for the theta (or y) component of the forward end point of the trace launched from each slice
point. ``map_slice`` writes it only when ``trace_from_slice_forward_`` is true and the name is not blank; a
blank name skips the file. The values are spherical or Cartesian according to :ref:`slice_coords_are_xyz_
<param-slice_coords_are_xyz_>`, including the marker for a trace that did not reach a boundary. Shape,
scales and precision are those of the corresponding input file (float64 inputs give float64 outputs and
float32 inputs give float32 outputs, as observed).

The key has no effect when ``compute_q_on_slice_`` is true. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written. Because the default is not blank and
   ``trace_from_slice_forward_`` defaults to true, a slice run that leaves this name unchanged ends the
   Python process when it tries to write (observed). A name that does not follow the file-name rule in the
   introduction, or a file that cannot be written (for example because the directory does not exist), ends
   the Python process.

.. _param-slice_output_file_forward_p_:

``slice_output_file_forward_p_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'pf.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_output_file_forward%p``
:Applies to: file-driven modes only

Output file for the phi (or z) component of the forward end point of the trace launched from each slice
point. ``map_slice`` writes it only when ``trace_from_slice_forward_`` is true and the name is not blank; a
blank name skips the file. The values are spherical or Cartesian according to :ref:`slice_coords_are_xyz_
<param-slice_coords_are_xyz_>`, including the marker for a trace that did not reach a boundary. Shape,
scales and precision are those of the corresponding input file (float64 inputs give float64 outputs and
float32 inputs give float32 outputs, as observed).

The key has no effect when ``compute_q_on_slice_`` is true. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written. Because the default is not blank and
   ``trace_from_slice_forward_`` defaults to true, a slice run that leaves this name unchanged ends the
   Python process when it tries to write (observed). A name that does not follow the file-name rule in the
   introduction, or a file that cannot be written (for example because the directory does not exist), ends
   the Python process.

.. _param-trace_from_slice_backward_:

``trace_from_slice_backward_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True`` (MAPFL: ``.false.``)
:MAPFL variable: ``trace_from_slice_backward``
:Applies to: file-driven modes only

Mirror of :ref:`trace_from_slice_forward_ <param-trace_from_slice_forward_>` in ``map_slice``: traces every
launch point in the backward direction (opposite to B, or toward decreasing radius), stores the backward end
points, enables the three ``slice_output_file_backward_*`` files, adds the backward arc length to the length
array and enables the backward per-line trace files.

The key has no effect when ``compute_q_on_slice_`` is true. The mapflpy default differs from the MAPFL
default. If both direction flags are false while ``map_slice`` runs, the Python process ends; see
``trace_from_slice_forward_``.

.. _param-slice_output_file_backward_r_:

``slice_output_file_backward_r_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'rb.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_output_file_backward%r``
:Applies to: file-driven modes only

Output file for the r (or x) component of the backward end point of the trace launched from each slice
point. Contents and layout are as for the forward files, for the backward end point. ``map_slice`` writes it
only when ``trace_from_slice_backward_`` is true and the name is not blank; a blank name skips the file. The
key has no effect when ``compute_q_on_slice_`` is true. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written, so a slice run that leaves it unchanged ends the
   Python process when it tries to write. A name that does not follow the file-name rule in the
   introduction, or a file that cannot be written (for example because the directory does not exist), ends
   the Python process.

.. _param-slice_output_file_backward_t_:

``slice_output_file_backward_t_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'tb.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_output_file_backward%t``
:Applies to: file-driven modes only

Output file for the theta (or y) component of the backward end point of the trace launched from each slice
point. Contents and layout are as for the forward files, for the backward end point. ``map_slice`` writes it
only when ``trace_from_slice_backward_`` is true and the name is not blank; a blank name skips the file. The
key has no effect when ``compute_q_on_slice_`` is true. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written, so a slice run that leaves it unchanged ends the
   Python process when it tries to write. A name that does not follow the file-name rule in the
   introduction, or a file that cannot be written (for example because the directory does not exist), ends
   the Python process.

.. _param-slice_output_file_backward_p_:

``slice_output_file_backward_p_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'pb.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_output_file_backward%p``
:Applies to: file-driven modes only

Output file for the phi (or z) component of the backward end point of the trace launched from each slice
point. Contents and layout are as for the forward files, for the backward end point. ``map_slice`` writes it
only when ``trace_from_slice_backward_`` is true and the name is not blank; a blank name skips the file. The
key has no effect when ``compute_q_on_slice_`` is true. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written, so a slice run that leaves it unchanged ends the
   Python process when it tries to write. A name that does not follow the file-name rule in the
   introduction, or a file that cannot be written (for example because the directory does not exist), ends
   the Python process.

.. _param-slice_q_output_file_:

``slice_q_output_file_``
~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'q_output.hdf'`` (MAPFL: ``' '``)
:MAPFL variable: ``slice_q_output_file``
:Applies to: file-driven modes only

Output file for Q on the slice. It is written only by ``get_q_on_slice``, so it requires ``trace_slice_``
and ``compute_q_on_slice_``; ``map_slice`` does not write it. The data set has the shape, scales and
precision of the ``%r`` slice input and holds Q at each point, or ``0`` where Q could not be obtained. The
``slogq`` transformation is not applied here, and MAPFL does not state units for Q.

A blank name means Q is computed for the whole slice and not written. The name is limited to 512 characters.

.. warning::

   The default name ends in ``.hdf`` and cannot be written. With ``compute_q_on_slice_`` true and this name
   unchanged, the Python process ends when the Q file is written (observed). A name that does not follow the
   file-name rule in the introduction, or a file that cannot be written (for example because the directory
   does not exist), ends the Python process.

.. _param-slice_length_output_file_:

``slice_length_output_file_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``slice_length_output_file``
:Applies to: file-driven modes only

Output file for a per-point length. A non-blank name enables the length array in whichever slice routine
runs; the default blank name means no length array is allocated or written. The data set has the shape,
scales and precision of the ``%r`` slice input.

In ``map_slice`` the value is the forward ``s`` when only forward tracing is on, the backward ``s`` when
only backward tracing is on, and their sum when both are on. It is stored whether or not the trace reached a
boundary. In ``get_q_on_slice`` the value is the length ``lfl`` of the central line of ``getq``: ``0`` when
the point is outside the domain or the forward central trace fails, the forward ``s`` alone when the
backward central trace fails, and forward plus backward otherwise. It is kept even if Q later turns out to
be invalid.

``s`` is the arc length in the coordinate units of the field. When ``integrate_along_fl_`` or
``max_along_fl_`` is active, ``s`` is instead the integral (divided by :math:`|\mathbf{B}|` when ``weight_integral_by_area_`` is
set) or the maximum of the scalar field along the line, and this file holds that quantity, not a length. The name is limited to 512 characters.

.. warning::

   A name that does not follow the file-name rule in the introduction, or a file that cannot be written (for
   example because the directory does not exist), ends the Python process.

.. _param-compute_ch_map_:

``compute_ch_map_``
~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``compute_ch_map`` (a local variable of the wrapper)
:Applies to: file-driven modes only

Requests the 2D coronal hole map. ``get_ch_map`` launches a trace from ``(ch_map_r_, tss(j), pss(k))`` for
every point of the theta-phi output mesh: one along B and one opposite to B (``direction_is_along_b`` true).
The r output mesh is not used by this routine. The code written for each point is determined as listed in
the introduction, and the result goes to :ref:`ch_map_output_file_ <param-ch_map_output_file_>`.

For each trace that reached a radial boundary, the routine records whether the end radius equals the lower
radial domain limit R0 or the upper limit R1, and whether the radial field at the end point is greater than
or equal to zero. The tests are exact floating-point equalities with the domain limits.

The codes are not the values of ``mapflpy.globals.Polarity``, which belongs to a Python utility of mapflpy
(see the introduction). Setting the key makes mapflpy run the modes on ``run()`` and on the next ``trace*``
call (observed: a ``trace_fwd`` call wrote the map file).

.. warning::

   ``get_ch_map`` ends the Python process, with no exception, when ``ch_map_r_`` is outside the radial
   domain or when ``ch_map_output_file_`` is blank. mapflpy checks neither.

.. _param-ch_map_r_:

``ch_map_r_``
~~~~~~~~~~~~~

:Type: float
:Default: ``1.0``
:MAPFL variable: ``ch_map_r`` (a local variable of the wrapper)
:Applies to: file-driven modes only

The radius ``rv`` of every launch point of the 2D coronal hole map (``xfl0(1)=rv`` in ``get_ch_map``). It is
used only when ``compute_ch_map_`` is true. It is not used by ``compute_ch_map_3d_``, which launches from
the r output mesh. MAPFL does not state the unit of radius; mapflpy's own documentation treats radius as
solar radii. mapflpy does not validate the value.

``get_ch_map`` first tests ``rv`` against the lower and upper radial limits of the field (the r extent of
the field clipped by ``domain_r_min_`` and ``domain_r_max_``). Observed: with a domain from 1 to 10,
``ch_map_r_=0.5`` printed "Invalid radius specified. The radius is outside the domain limits" with both
limits and the specified radius, and the process ended; ``ch_map_r_=5`` ran normally.

.. warning::

   A value outside the radial domain ends the Python process. No exception is raised.

.. _param-ch_map_output_file_:

``ch_map_output_file_``
~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'ch_output.hdf'`` (MAPFL: ``'ch.h5'``)
:MAPFL variable: ``ch_map_output_file``
:Applies to: file-driven modes only

Output file for the 2D coronal hole map. ``get_ch_map`` writes it with ``wrhdf_2d`` after the whole map has
been traced. The data set holds the codes listed in the introduction in dimensions ``(npss, ntss)`` in
Fortran order, with scales ``pss`` and ``tss``, as 32-bit reals. Seen from h5py the shape is ``(ntss,
npss)``, ``dim1`` is the phi scale and ``dim2`` is the theta scale. The name is limited to 512 characters.
With ``compute_ch_map_`` false the name causes no file access.

Unlike the volume and slice outputs, a blank name is an error here and not a skip.

.. warning::

   A blank name ends the Python process ("A coronal hole map was requested, yet the output file name is
   blank"), before any tracing. The default name ends in ``.hdf`` and cannot be written: with
   ``compute_ch_map_`` true and this name unchanged, the map is traced and then the Python process ends
   without writing a file (observed). A name that does not follow the file-name rule in the introduction, or
   a file that cannot be written (for example because the directory does not exist), ends the Python
   process.

.. _param-compute_ch_map_3d_:

``compute_ch_map_3d_``
~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``compute_ch_map_3d`` (a local variable of the wrapper)
:Applies to: file-driven modes only

Requests the 3D coronal hole map. ``get_ch_map_3d`` uses the same logic and the same codes as
``get_ch_map``, but launches from every point ``(rss(i), tss(j), pss(k))`` of the 3D output mesh, with one
trace along B and one opposite to B per point. ``ch_map_r_`` is not used. The result goes to
:ref:`ch_map_3d_output_file_ <param-ch_map_3d_output_file_>`.

.. warning::

   With the default blank ``ch_map_3d_output_file_``, setting this key to true ends the Python process ("A
   coronal hole map was requested, yet the output file name is blank"), before any tracing (observed). The
   default name cannot work: a name must be given.

.. _param-ch_map_3d_output_file_:

``ch_map_3d_output_file_``
~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '`` (MAPFL: ``'ch3d.h5'``)
:MAPFL variable: ``ch_map_3d_output_file``
:Applies to: file-driven modes only

Output file for the 3D coronal hole map, written by ``get_ch_map_3d`` with ``wrhdf_3d``. The data set holds
the codes listed in the introduction in dimensions ``(nrss, ntss, npss)`` in Fortran order, with scales
``rss``, ``tss`` and ``pss``, as 32-bit reals. Seen from h5py the shape is ``(npss, ntss, nrss)`` with
``dim1`` the r scale, ``dim2`` the theta scale and ``dim3`` the phi scale. The dimension order differs from
the 2D map. The name is limited to 512 characters and is used only when ``compute_ch_map_3d_`` is true.

.. warning::

   A blank name ends the Python process when ``compute_ch_map_3d_`` is true, and the default is blank. A
   name that does not follow the file-name rule in the introduction, or a file that cannot be written (for
   example because the directory does not exist), ends the Python process.

.. _param-write_traces_to_hdf_:

``write_traces_to_hdf_``
~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``write_traces_to_hdf``
:Applies to: file-driven modes only

Requests one file per traced line from ``map_slice``. It is honored only by ``map_slice``: not by
``trace_3d_``, the coronal hole maps, the forward and backward maps or ``compute_q_on_slice_``. It needs
``trace_slice_`` true, ``compute_q_on_slice_`` false and at least one of ``trace_from_slice_forward_`` and
``trace_from_slice_backward_``. The ``trace*`` calls return their trajectories in memory and ignore this
key.

When true, ``map_slice`` stores every point of every line and, after the mapping, writes one file per slice
point and direction. The name is ``<root>_f_NNNN.<ext>`` for forward and ``<root>_b_NNNN.<ext>`` for
backward, where ``<root>`` is :ref:`write_traces_root_ <param-write_traces_root_>`, ``NNNN`` is a counter
and ``<ext>`` comes from :ref:`bfile_r_ <param-bfile_r_>`. The counter starts at 1 for each direction and
runs with the first index of the Fortran slice array fastest (``i`` innermost, ``k`` outermost).

Each file holds one 2D data set of dimensions ``(3, npts)`` in Fortran order, without scales, with the
precision of the ``%r`` slice input. Seen from h5py the shape is ``(npts, 3)``. Each row of that shape is
one point of the line, as ``(r, t, p)`` or ``(x, y, z)`` according to :ref:`write_traces_as_xyz_
<param-write_traces_as_xyz_>`. One file is written per slice point per direction, which can be many files.

The counter format is four digits. Observed with gfortran on arm64 macOS, with 10001 launch points and forward tracing
only: files ``fl_f_0001.h5`` to ``fl_f_9999.h5`` and one file named ``fl_f_****.h5``, to which lines 10000
and 10001 both map, so the later overwrites the earlier.

.. warning::

   The extension ``<ext>`` is ``h5`` only when ``bfile_r_`` follows the rule in the introduction (the
   default ``'br002.h5'`` does) and ``hdf`` otherwise. A trace file with extension ``hdf`` cannot be
   written, so the Python process ends (observed with ``bfile_r_='br002.hdf'``, after the six mapping files
   had been written). A name that does not follow the file-name rule in the introduction, or a file that
   cannot be written (for example because the directory does not exist), ends the Python process.

.. _param-write_traces_root_:

``write_traces_root_``
~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``'fl'``
:MAPFL variable: ``write_traces_root``
:Applies to: file-driven modes only

Prefix of the per-line trace file names written by ``map_slice``: ``<root>_f_NNNN.<ext>`` and
``<root>_b_NNNN.<ext>``. It is used only when ``write_traces_to_hdf_`` is effective, as described there. It
may contain a directory part, since it is concatenated unchanged; trailing blanks are trimmed. The file-name
rule in the introduction applies to the complete trace file name, including the root.

mapflpy raises ``ValueError`` when the value is longer than 64 characters (the Fortran length is
``character(64)``). This is a different limit from the 512 characters of the file-name keys.

.. _param-write_traces_as_xyz_:

``write_traces_as_xyz_``
~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True`` (MAPFL: ``.false.``)
:MAPFL variable: ``write_traces_as_xyz``
:Applies to: file-driven modes only

Selects the coordinates of the points in the per-line trace files of ``map_slice``. When true, each stored
point ``(r, t, p)`` is converted with ``s2c`` and written as ``(x, y, z)``, where :math:`x =
r\sin\theta\cos\phi`, :math:`y = r\sin\theta\sin\phi` and :math:`z = r\cos\theta`. When false, it is written
as ``(r, t, p)``.

The key is used only together with ``write_traces_to_hdf_`` and its prerequisites, and is independent of
``slice_coords_are_xyz_``. The trajectories that the ``trace*`` calls return are always ``(r, t, p)``. The
mapflpy default differs from the MAPFL default.


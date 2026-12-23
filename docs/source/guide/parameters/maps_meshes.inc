Forward and Backward Maps and Output Meshes
-------------------------------------------

The 29 parameters in this group configure the forward and backward mapping modes of MAPFL (the
routines ``map_forward`` and ``map_backward``) and the meshes on which those maps, and some other
modes, are computed. None of them changes the lines returned by the tracing methods (``trace*``). They are passed
to MAPFL only when a file-driven mode is requested, that is, by ``run()`` and by implicit runs in
which a mode is requested. A change to any of them marks the tracer stale, and the next run executes
every requested mode again.

.. rubric:: The map modes

A forward map runs only when ``trace_fwd_`` is true **and** at least one of the seven forward file
names (``rffile_``, ``tffile_``, ``pffile_``, ``effile_``, ``kffile_``, ``qffile_``, ``lffile_``) is
non-blank. A backward map runs only when ``trace_bwd_`` is true and at least one of the seven
backward file names (``rbfile_``, ``tbfile_``, ``pbfile_``, ``ebfile_``, ``kbfile_``, ``qbfile_``,
``lbfile_``) is non-blank. A name is blank when it is empty after stripping white space, so ``''``
and ``' '`` both count as blank. The directional trace methods set the two flags: ``trace_fwd()``
sets ``trace_fwd_`` to true and ``trace_bwd_`` to false, and ``trace_bwd()`` does the opposite.
Consequently, a non-blank forward file name makes a ``trace_fwd()`` call write the forward map files
before it traces, and a non-blank backward file name does the same for ``trace_bwd()``. With a
forward file name set, a ``trace_bwd()`` call makes the next ``trace_fwd()`` write the forward map
again (observed with gfortran on arm64 macOS). A call to ``run()`` with a file name set but the
matching flag false writes nothing. When both directions are requested in one run, the forward map
is computed first.

Both map routines trace one field line from every point of the output theta and phi meshes (see
``ntss_`` and ``npss_`` below); the radial mesh is not used. The forward map launches from the lower
radial boundary of the field (``b%lim0(1)``) with ``ds%direction = 1``; the backward map launches
from the upper radial boundary (``b%lim1(1)``) with ``ds%direction = -1``. Both boundaries are the
limits of the field after clipping to ``domain_r_min_`` and ``domain_r_max_``. The lines follow
the field, with the sign of the step chosen at the launch point so that the first step goes toward
increasing radius (forward) or decreasing radius (backward). The routine traces every point of the t and p meshes whichever
subset of the seven files is requested.

Write :math:`\mathbf{x}_0 = (r_0, \theta_0, \phi_0)` for the launch point and
:math:`\mathbf{x}_1 = (r_1, \theta_1, \phi_1)` for the end point of a line that reaches a radial
boundary, and :math:`B_{r,0}` and :math:`B_{r,1}` for the radial component of the field at those
points. Each map holds one value per launch point:

- The end point coordinates :math:`r_1`, :math:`\theta_1` and :math:`\phi_1`, the length (the value
  returned by ``tracefl`` as ``s``), the expansion factor, and the K factor.
- The expansion factor. Forward: :math:`e = \left| \dfrac{B_{r,0}\, r_0^2}{B_{r,1}\, r_1^2} \right|`,
  and 0 when :math:`B_{r,1} = 0`. Backward:
  :math:`e = \left| \dfrac{B_{r,1}\, r_1^2}{B_{r,0}\, r_0^2} \right|`, and 0 when
  :math:`B_{r,0} = 0`. The backward expression is the end point over the launch point, the inverse
  arrangement of the forward one.
- The K factor, with the same expression in both directions:
  :math:`K = \log_{10} \max\left( \left| B_{r,0} / B_{r,1} \right|,\ \mathrm{tiny} \right)`, where
  ``tiny`` is the Fortran intrinsic ``tiny(bs0(1))``, and :math:`K = -50` when :math:`B_{r,1} = 0`.
  In the backward map :math:`B_{r,0}` is the field at the launch point on the upper boundary.
- The Q factor, which is defined on the half meshes (the midpoints of neighboring mesh points) and
  therefore has one point fewer than the mesh in each direction. For the cell between mesh points
  :math:`j, j+1` in theta and :math:`k, k+1` in phi, let :math:`\theta_h` be the midpoint of the two
  launch thetas, :math:`\theta_m` the mean of the four corner end-point thetas, :math:`\bar{e}` the
  mean of the four corner expansion factors, and let the derivatives
  :math:`\partial\theta_1/\partial\theta_0`, :math:`\partial\theta_1/\partial\phi_0`,
  :math:`\partial\phi_1/\partial\theta_0` and :math:`\partial\phi_1/\partial\phi_0` be the averages of
  the two one-sided finite differences of the end-point angles over the mesh spacing (phi differences
  are first wrapped to the one of :math:`x-2\pi`, :math:`x`, :math:`x+2\pi` with the smallest
  magnitude). With

  .. math::

     a = \frac{\sin\theta_m}{\sin\theta_h}\,\frac{\partial\phi_1}{\partial\phi_0}, \qquad
     b = \sin\theta_m\,\frac{\partial\phi_1}{\partial\theta_0}, \qquad
     c = \frac{1}{\sin\theta_h}\,\frac{\partial\theta_1}{\partial\phi_0}, \qquad
     d = \frac{\partial\theta_1}{\partial\theta_0},

  the forward map holds :math:`Q = (a^2 + b^2 + c^2 + d^2)/\bar{e}` and the backward map holds
  :math:`Q = (a^2 + b^2 + c^2 + d^2)\,\bar{e}`. :math:`Q` is 0 in a cell where any of the four corner
  expansion factors is 0. The expansion factor is computed whether or not an expansion factor file
  is requested, because Q uses it.

A line that does not reach a radial boundary is recorded as failed: the end point coordinates are
:math:`-1`, the length is 0, the expansion factor is 0 and the K factor is :math:`-50`. MAPFL prints
the warning "A field line did not reach R0 or R1." for each such line, regardless of ``verbose_``.
A launch theta outside the field's theta limits, or a launch phi outside the phi limits after folding
into :math:`[0, 2\pi]`, gives a failed line. A line that takes no step is not recorded as failed: its files hold the launch
radius and a length of 0.

The settings of other groups change the maps, because the map routines call the same ``tracefl``
with the field and the step structure of the tracer. The step-size parameters, ``cubic_``,
``domain_r_min_`` and ``domain_r_max_`` all change the result (for example, observed with gfortran on
arm64 macOS with ``ds_lmax_=0.5``: 28 of 30 lines failed). With ``integrate_along_fl_`` or ``max_along_fl_`` set, the
length files hold the scalar integral or the maximum of the scalar along the line instead of the
length (from the MAPFL source; not tested).

Every map is written as a 2D HDF5 file. The data set is named ``Data`` and the two scales are named
``dim1`` (theta) and ``dim2`` (phi). In h5py the attached scales are in Fortran order, so use ``dim1``
and ``dim2`` by name, not ``Data.dims[i]`` by axis. Data and scales are 32-bit floating point (the module variable
``hdf32`` is true and is not settable). An existing file with the same name is replaced. In Fortran
the data set has shape (``ntss_``, ``npss_``); read with h5py it has shape ``(n_p, n_t)``, with
``dim1`` of length ``n_t`` and ``dim2`` of length ``n_p``. The Q files have shape
``(n_p - 1, n_t - 1)`` and their scales are the half meshes. A relative file name was created in the
process working directory in every test (observed with h5py 3.16.0, gfortran, arm64 macOS). Python
converts ``os.PathLike`` values with ``os.fspath`` and raises ``ValueError`` for a name longer than
512 characters. Python does not check the extension.

The file-name rule is exact. The writer (and the reader for mesh files) accepts a name only if the
**first occurrence of** ``.h`` **anywhere in the whole path string** is followed by ``5``. If the
name contains no ``.h``, the name is accepted only if its first two characters are ``h5``. The
rule is not "the extension is ``.h5``", with these consequences, all observed: ``rf.h5.bak`` is
accepted and written as HDF5; ``rf.hdf5`` and ``rf.hdf`` are rejected; a directory in the path whose
name contains ``.h`` (for example ``out.hidden/rf.h5`` or ``/home/user/.hpc/run/rf.h5``) causes the
name to be rejected, because that ``.h`` comes first. HDF4 output is disabled in the MAPFL source
vendored by mapflpy, so there is no HDF4 alternative. A rejected output name is not reported to
Python: MAPFL prints "HDF4 has been disabled." and an error message, calls ``exit(1)``, and the
Python process ends after the lines have been traced, with nothing after the call executed; the
rejected file is not written, and files written before it remain.

.. warning::

   An output file name that does not satisfy the rule above ends the Python process (a Fortran
   ``exit(1)``). No Python exception is raised.

The signed-log Q outputs of upstream MAPFL (``slogqffile`` and ``slogqbfile``) are never set by
mapflpy and stay blank, so they cannot be produced through mapflpy.

The map loops are OpenMP parallel regions with no ``num_threads`` clause, and ``run_modes`` has no
thread argument. Neither ``Tracer.num_threads`` nor a ``num_threads`` argument of a trace call
changes the maps; the thread count is the OpenMP runtime default, which ``OMP_NUM_THREADS``
controls (observed: ``OMP_NUM_THREADS`` of 3, 6 and 1 gave 3, 6 and 1 threads whatever
``num_threads`` was).

.. rubric:: The output meshes

The 15 mesh parameters describe three one-dimensional meshes, :math:`r`, :math:`\theta` and
:math:`\phi`, with five parameters each. MAPFL builds all three meshes whenever any file-driven mode
is requested, with identical rules for each:

- ``new_?_mesh_`` false: the mesh is the field's own mesh for that coordinate (the scale chosen for
  the field components), and the file name, the point count and both limits are ignored.
- ``new_?_mesh_`` true and ``mesh_file_?_`` non-blank: the mesh is read from a file. MAPFL reads the
  values of the file's one-dimensional data set (not its scale) and takes the number of points from
  the file; the point count and both limits are ignored. A data set with an attached scale works
  (the scale's values are ignored), as does a single data set with any name and either 32-bit or
  64-bit values. The file name must satisfy the file-name rule above. MAPFL does not check the
  order or the range of the values.
- ``new_?_mesh_`` true and ``mesh_file_?_`` blank: MAPFL builds a uniform mesh of :math:`N` points
  (the point count parameter) between two limits :math:`x_a` and :math:`x_b` (the two limit
  parameters),

  .. math::

     x_i = x_a + (i - 1)\,\frac{x_b - x_a}{N - 1}, \qquad i = 1, \dots, N,

  where the first point is exactly :math:`x_a` and the last point is exactly :math:`x_b`, so both end
  points are included. For :math:`N = 1` the mesh is the single point :math:`x_a`, and :math:`x_b` is
  not used. When both limits are 0, MAPFL replaces them with the first and last values of the field's
  mesh in that coordinate (the radial limits clipped to ``domain_r_min_`` and ``domain_r_max_``), the
  "full domain". MAPFL does not check that :math:`x_a < x_b` or that the limits lie inside the
  domain. When the last theta (or phi) value of the field is within a tolerance of
  :math:`\pi` (or :math:`2\pi`), the field setup replaces it with a value slightly larger than
  :math:`\pi` (or :math:`2\pi`), so the linked mesh and the full-domain limits end at that value
  (observed: a full-domain phi mesh ended at 6.2831869 instead of 6.2831853).

Python checks only part of this before anything is passed to MAPFL, whenever a mode is requested,
for all three coordinates: a point count below 1 with ``new_?_mesh_`` true and a blank mesh file
raises ``ValueError``, and a non-blank mesh file with ``new_?_mesh_`` true that does not exist raises
``FileNotFoundError``. The check on the radial point count applies even to modes that do not use the
radial mesh. Python does not check the types, the limits, or the contents of the mesh files.

The mapflpy defaults differ from the MAPFL defaults. ``new_?_mesh_`` is true (MAPFL: false), and the
mesh sizes are 1, 2 and 2 points (MAPFL: 54, 181 and 361). The default theta mesh is the two points
0.5 and 0.6 radians and the default phi mesh is the two points 0.1 and 0.2 radians. With the
default meshes, a forward or backward map therefore traces only 2 x 2 = 4 field lines, and a Q file
is a 1 x 1 array. Applying the formula above, the default radial mesh is the single point at the
lower radial boundary of the clipped domain. To get a map on the field's own mesh, set
``new_t_mesh_=False`` and ``new_p_mesh_=False``. To get a uniform mesh over the full domain, set the
point counts and set both limits to 0.

The theta and phi meshes are used by both maps (and by the 3D trace and the coronal hole map modes);
the radial mesh is used by neither map. ``compute_ch_map_`` uses the theta and phi meshes,
``trace_3d_`` and ``compute_ch_map_3d_`` use all three, and the slice modes show no use of these
meshes in the MAPFL source.

.. _param-rffile_:

``rffile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``rffile``
:Applies to: file-driven modes only

Name of the forward map file for the end-point radius. When ``trace_fwd_`` is true and the name is
non-blank, ``map_forward`` writes :math:`r_1` for the line launched from each (theta, phi) point of
the output meshes at the lower radial boundary, and :math:`-1` for a line that did not reach a radial
boundary. A non-blank name alone makes ``trace_fwd()`` write the map. The radius is in the units of
the field's radial scale; the MAPFL source does not state a length unit.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-tffile_:

``tffile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``tffile``
:Applies to: file-driven modes only

Name of the forward map file for the end-point theta. ``map_forward`` writes :math:`\theta_1` in
radians, and :math:`-1` for a failed line. Otherwise as ``rffile_``.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-pffile_:

``pffile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``pffile``
:Applies to: file-driven modes only

Name of the forward map file for the end-point phi. ``map_forward`` writes :math:`\phi_1` in radians,
and :math:`-1` for a failed line. The values are in :math:`[0, 2\pi]`, because ``tracefl`` returns
the end point from a conversion that folds phi into that range (observed range 2.4e-17 to
6.2831855); a line that takes no step keeps its unfolded launch phi. Otherwise as ``rffile_``.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-effile_:

``effile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``effile``
:Applies to: file-driven modes only

Name of the forward map file for the expansion factor. ``map_forward`` writes
:math:`e = \left| B_{r,0}\, r_0^2 / (B_{r,1}\, r_1^2) \right|` (launch point over end point), and 0
when :math:`B_{r,1} = 0` or the line failed. The values are dimensionless. The expansion factor is
computed whether or not this file is requested, because the forward Q factor uses it. The backward
file ``ebfile_`` uses the inverse arrangement.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-kffile_:

``kffile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``kffile``
:Applies to: file-driven modes only

Name of the forward map file for the K factor. ``map_forward`` writes
:math:`K = \log_{10} \max(|B_{r,0}/B_{r,1}|, \mathrm{tiny})`, with :math:`B_{r,0}` the field at the
launch point on the lower boundary, and :math:`-50` when :math:`B_{r,1} = 0` or the line failed. The
values are the base-10 logarithm of a dimensionless ratio. The MAPFL source gives no name or physical
interpretation of the K factor beyond this expression.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-qffile_:

``qffile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``qffile``
:Applies to: file-driven modes only

Name of the forward map file for the Q factor. When non-blank, ``map_forward`` computes
:math:`Q = (a^2 + b^2 + c^2 + d^2)/\bar{e}` on the half meshes, as defined in the introduction, and
writes it with ``n_t - 1`` and ``n_p - 1`` points and the half meshes as scales. Q requires more than
one theta point and more than one phi point; otherwise MAPFL prints "Could not compute the Q factor"
and writes no Q file, while the other requested files are still written. Q is 0 in a cell where any
corner expansion factor is 0, for example next to a failed line. With the mapflpy default meshes the
Q file is a 1 x 1 array. The values are dimensionless. The signed-log variant is not reachable
through mapflpy.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-lffile_:

``lffile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``lffile``
:Applies to: file-driven modes only

Name of the forward map file for the field line length. ``map_forward`` writes the value ``s``
returned by ``tracefl``, and 0 for a failed line. Without a scalar option, ``s`` is the arc length of
the line, in the units of the field's radial scale. With ``integrate_along_fl_`` or ``max_along_fl_``
set, it is the scalar integral or the scalar maximum along the line instead (from the MAPFL source;
not tested).

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-rbfile_:

``rbfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``rbfile``
:Applies to: file-driven modes only

Name of the backward map file for the end-point radius. When ``trace_bwd_`` is true and the name is
non-blank, ``map_backward`` writes :math:`r_1` for the line launched from each (theta, phi) point at
the upper radial boundary with ``ds%direction = -1``, and :math:`-1` for a failed line. A non-blank
name alone makes ``trace_bwd()`` write the map. Otherwise as ``rffile_``.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-tbfile_:

``tbfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``tbfile``
:Applies to: file-driven modes only

Name of the backward map file for the end-point theta. ``map_backward`` writes :math:`\theta_1` in
radians for the lines launched from the upper boundary, and :math:`-1` for a failed line.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-pbfile_:

``pbfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``pbfile``
:Applies to: file-driven modes only

Name of the backward map file for the end-point phi. ``map_backward`` writes :math:`\phi_1` in
radians for the lines launched from the upper boundary, and :math:`-1` for a failed line. The
folding of phi into :math:`[0, 2\pi]` is as for ``pffile_``.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-ebfile_:

``ebfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``ebfile``
:Applies to: file-driven modes only

Name of the backward map file for the expansion factor. ``map_backward`` writes
:math:`e = \left| B_{r,1}\, r_1^2 / (B_{r,0}\, r_0^2) \right|` (end point over launch point), and 0
when :math:`B_{r,0} = 0` or the line failed. Both the arrangement and the zero test differ from the
forward file ``effile_``. The values are dimensionless.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-kbfile_:

``kbfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``kbfile``
:Applies to: file-driven modes only

Name of the backward map file for the K factor. ``map_backward`` writes the same expression as the
forward file, :math:`K = \log_{10} \max(|B_{r,0}/B_{r,1}|, \mathrm{tiny})`, and :math:`-50` when
:math:`B_{r,1} = 0` or the line failed. Here :math:`B_{r,0}` is the field at the launch point on the
upper boundary. In contrast to the expansion factor, the K factor is not inverted between the
directions.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-qbfile_:

``qbfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``qbfile``
:Applies to: file-driven modes only

Name of the backward map file for the Q factor. When non-blank, ``map_backward`` computes
:math:`Q = (a^2 + b^2 + c^2 + d^2)\,\bar{e}` on the half meshes, with the same derivative terms as
the forward map but multiplied by, rather than divided by, the mean expansion factor. The shape, the
requirement of more than one point in each direction, the value 0 next to a zero expansion factor,
and the unreachable signed-log variant are as for ``qffile_``.

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-lbfile_:

``lbfile_``
~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``lbfile``
:Applies to: file-driven modes only

Name of the backward map file for the field line length. ``map_backward`` writes the value ``s``
returned by ``tracefl`` for the lines launched from the upper boundary, and 0 for a failed line. As
for ``lffile_``, the value is the scalar integral or maximum when ``integrate_along_fl_`` or
``max_along_fl_`` is set (from the MAPFL source; not tested).

.. warning::

   A name that does not satisfy the file-name rule in the introduction ends the Python process.

.. _param-new_r_mesh_:

``new_r_mesh_``
~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True`` (MAPFL: ``.false.``)
:MAPFL variable: ``new_r_mesh``
:Applies to: file-driven modes only

Selects the output radial mesh. False links the mesh to the field's radial mesh and ignores
``mesh_file_r_``, ``nrss_``, ``r0_`` and ``r1_``. True reads the mesh from ``mesh_file_r_`` if that
is non-blank, and otherwise builds a uniform mesh from ``nrss_``, ``r0_`` and ``r1_``. The radial
mesh is not used by the forward and backward maps; ``trace_3d_`` and ``compute_ch_map_3d_`` use it.
Python's checks of ``nrss_`` and of ``mesh_file_r_`` apply only when this is true.

.. _param-mesh_file_r_:

``mesh_file_r_``
~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``mesh_file_r``
:Applies to: file-driven modes only

Name of a file holding the radial mesh, read when ``new_r_mesh_`` is true and the name is non-blank.
MAPFL reads the values of the file's one-dimensional data set, takes the number of points from the
file, and ignores ``nrss_``, ``r0_`` and ``r1_``. A blank name selects the uniform mesh. When
``new_r_mesh_`` is true, Python raises ``FileNotFoundError`` if the file does not exist.

.. warning::

   A file that exists but fails any of these conditions ends the Python process: the name does not
   satisfy the file-name rule in the introduction; the file is not readable as HDF5; its first root
   object is a dimension scale; the data set is not one-dimensional; or the file has more than four
   root objects (observed with gfortran on arm64 macOS: exit status 1). Observed with gfortran on
   arm64 macOS: a file holding two plain one-dimensional data sets aborts the process with signal 6
   (SIGABRT). Python checks only that the file exists.

.. _param-nrss_:

``nrss_``
~~~~~~~~~

:Type: int
:Default: ``1`` (MAPFL: ``54``)
:MAPFL variable: ``nrss``
:Applies to: file-driven modes only

Number of points :math:`N` of the uniform radial mesh. It is used only when ``new_r_mesh_`` is true
and ``mesh_file_r_`` is blank, and is otherwise overwritten by the size of the file or of the field's
mesh. With 1, the mesh is the single point ``r0_``. When a uniform mesh is requested, Python raises
``ValueError`` for a value below 1. This check runs even when the requested mode (a forward or
backward map) does not use the radial mesh. With the default values the radial mesh is one point at
the lower radial boundary of the clipped domain.

.. _param-r0_:

``r0_``
~~~~~~~

:Type: float
:Default: ``0.0``
:MAPFL variable: ``r0``
:Applies to: file-driven modes only

Lower limit of the uniform radial mesh, an end point that is included. It is used only when
``new_r_mesh_`` is true and ``mesh_file_r_`` is blank. When ``r0_`` and ``r1_`` are both 0, the
limits are the lower and upper radial limits of the field after clipping to ``domain_r_min_`` and
``domain_r_max_``. The radius is in the field's radial units; the MAPFL source does not state a
length unit, and mapflpy's documentation treats radius as solar radii. Neither Python nor MAPFL
checks that the value is below ``r1_`` or inside the domain.

.. _param-r1_:

``r1_``
~~~~~~~

:Type: float
:Default: ``0.0``
:MAPFL variable: ``r1``
:Applies to: file-driven modes only

Upper limit of the uniform radial mesh, an end point that is included (unused when ``nrss_`` is 1).
Otherwise as ``r0_``: both limits 0 selects the full clipped radial domain, and no check is made on
the value.

.. _param-new_t_mesh_:

``new_t_mesh_``
~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True`` (MAPFL: ``.false.``)
:MAPFL variable: ``new_t_mesh``
:Applies to: file-driven modes only

Selects the output theta mesh. False links the mesh to the field's theta mesh and ignores
``mesh_file_t_``, ``ntss_``, ``t0_`` and ``t1_``. True reads the mesh from ``mesh_file_t_`` if that
is non-blank, and otherwise builds a uniform mesh from ``ntss_``, ``t0_`` and ``t1_``. The theta mesh
gives the launch thetas of the forward and backward maps and is the first scale (``dim1``) of every
map file.

.. warning::

   With ``cubic_=True``, a forward map whose theta mesh is the field's own mesh
   (``new_t_mesh_=False``) or the full-domain uniform mesh (``t0_ = t1_ = 0``) ends the Python
   process when the field's theta scale ends at :math:`\pi` (observed with gfortran on arm64 macOS;
   the backward map and the other modes were not tested). Observed: exit status 1 and the message
   "The value requested was not found in the table" from ``locate_interval``, because the field setup
   moves the last theta value slightly above :math:`\pi`. The same runs with ``cubic_=False``, and
   ``cubic_=True`` with an interior uniform theta mesh (0.5 to 2.5), succeeded. Whether upstream MAPFL
   behaves the same was not tested.

.. _param-mesh_file_t_:

``mesh_file_t_``
~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``mesh_file_t``
:Applies to: file-driven modes only

Name of a file holding the theta mesh, read when ``new_t_mesh_`` is true and the name is non-blank.
The rules are those of ``mesh_file_r_``, with ``ntss_``, ``t0_`` and ``t1_`` ignored; the values are
in radians. When ``new_t_mesh_`` is true, Python raises ``FileNotFoundError`` if the file does not
exist.

.. warning::

   A file that exists but fails any of these conditions ends the Python process: the name does not
   satisfy the file-name rule in the introduction; the file is not readable as HDF5; its first root
   object is a dimension scale; the data set is not one-dimensional; or the file has more than four
   root objects (observed with gfortran on arm64 macOS: exit status 1). Observed with gfortran on
   arm64 macOS: a file holding two plain one-dimensional data sets aborts the process with signal 6
   (SIGABRT). Python checks only that the file exists.

.. _param-ntss_:

``ntss_``
~~~~~~~~~

:Type: int
:Default: ``2`` (MAPFL: ``181``)
:MAPFL variable: ``ntss``
:Applies to: file-driven modes only

Number of points :math:`N` of the uniform theta mesh, used only when ``new_t_mesh_`` is true and
``mesh_file_t_`` is blank. With 1, the mesh is the single point ``t0_`` and no Q file is written
(Q needs more than one theta point and more than one phi point). When a uniform mesh is requested,
Python raises ``ValueError`` for a value below 1. The default of 2 gives a 2 x 2 map together with
the default phi mesh.

.. _param-t0_:

``t0_``
~~~~~~~

:Type: float
:Default: ``0.5`` (MAPFL: ``0.0``)
:MAPFL variable: ``t0``
:Applies to: file-driven modes only

Lower limit of the uniform theta mesh in radians, an end point that is included. Used only when
``new_t_mesh_`` is true and ``mesh_file_t_`` is blank. When ``t0_`` and ``t1_`` are both 0, the
limits are the first and last theta values of the field (the last value is the one described in the
introduction). No check is made on the values.

.. warning::

   With ``cubic_=True``, setting ``t0_`` and ``t1_`` both to 0 in a forward map ends the Python
   process when the field's theta scale ends at :math:`\pi`; see ``new_t_mesh_``.

.. _param-t1_:

``t1_``
~~~~~~~

:Type: float
:Default: ``0.6`` (MAPFL: ``0.0``)
:MAPFL variable: ``t1``
:Applies to: file-driven modes only

Upper limit of the uniform theta mesh in radians, an end point that is included (unused when
``ntss_`` is 1). Otherwise as ``t0_``.

.. warning::

   With ``cubic_=True``, setting ``t0_`` and ``t1_`` both to 0 in a forward map ends the Python
   process when the field's theta scale ends at :math:`\pi`; see ``new_t_mesh_``.

.. _param-new_p_mesh_:

``new_p_mesh_``
~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True`` (MAPFL: ``.false.``)
:MAPFL variable: ``new_p_mesh``
:Applies to: file-driven modes only

Selects the output phi mesh. False links the mesh to the field's phi mesh and ignores
``mesh_file_p_``, ``npss_``, ``p0_`` and ``p1_``. True reads the mesh from ``mesh_file_p_`` if that
is non-blank, and otherwise builds a uniform mesh from ``npss_``, ``p0_`` and ``p1_``. The phi mesh
gives the launch phis of the forward and backward maps and is the second scale (``dim2``) of every
map file.

.. _param-mesh_file_p_:

``mesh_file_p_``
~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '``
:MAPFL variable: ``mesh_file_p``
:Applies to: file-driven modes only

Name of a file holding the phi mesh, read when ``new_p_mesh_`` is true and the name is non-blank.
The rules are those of ``mesh_file_r_``, with ``npss_``, ``p0_`` and ``p1_`` ignored; the values are
in radians. When ``new_p_mesh_`` is true, Python raises ``FileNotFoundError`` if the file does not
exist.

.. warning::

   A file that exists but fails any of these conditions ends the Python process: the name does not
   satisfy the file-name rule in the introduction; the file is not readable as HDF5; its first root
   object is a dimension scale; the data set is not one-dimensional; or the file has more than four
   root objects (observed with gfortran on arm64 macOS: exit status 1). Observed with gfortran on
   arm64 macOS: a file holding two plain one-dimensional data sets aborts the process with signal 6
   (SIGABRT). Python checks only that the file exists.

.. _param-npss_:

``npss_``
~~~~~~~~~

:Type: int
:Default: ``2`` (MAPFL: ``361``)
:MAPFL variable: ``npss``
:Applies to: file-driven modes only

Number of points :math:`N` of the uniform phi mesh, used only when ``new_p_mesh_`` is true and
``mesh_file_p_`` is blank. With 1, the mesh is the single point ``p0_`` and no Q file is written. When
a uniform mesh is requested, Python raises ``ValueError`` for a value below 1. The default of 2 gives
a 2 x 2 map together with the default theta mesh.

.. _param-p0_:

``p0_``
~~~~~~~

:Type: float
:Default: ``0.1`` (MAPFL: ``0.0``)
:MAPFL variable: ``p0``
:Applies to: file-driven modes only

Lower limit of the uniform phi mesh in radians, an end point that is included. Used only when
``new_p_mesh_`` is true and ``mesh_file_p_`` is blank. When ``p0_`` and ``p1_`` are both 0, the
limits are the first and last phi values of the field, the last of which is the value described in
the introduction (observed: a full-domain mesh ended at 6.2831869). No check is made on the values.

.. _param-p1_:

``p1_``
~~~~~~~

:Type: float
:Default: ``0.2`` (MAPFL: ``0.0``)
:MAPFL variable: ``p1``
:Applies to: file-driven modes only

Upper limit of the uniform phi mesh in radians, an end point that is included (unused when
``npss_`` is 1). Otherwise as ``p0_``.

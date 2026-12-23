Field Line Integrals and Direction
----------------------------------

Six parameters belong to this group. Four choose what a traced line returns in ``Traces.integral``
(``integrate_along_fl_``, ``scalar_input_file_``, ``weight_integral_by_area_``, ``max_along_fl_``). Two
(``trace_fwd_``, ``trace_bwd_``) choose the direction of plain ``trace()`` and also act as switches of the
forward and backward map modes.

.. rubric:: What ``Traces.integral`` holds

The value ``s`` that MAPFL's ``tracefl`` returns for each line is exposed as ``Traces.integral``. It has
four meanings, selected by the flags of this group. At each accepted step, with step length :math:`\Delta
s`, ``tracefl`` evaluates the scalar at the start and at the end of the step and uses the average
:math:`\bar f = \tfrac{1}{2}(f_1 + f_2)` of the two values.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Flags
     - ``Traces.integral``
   * - none set (default)
     - Arc length: :math:`s = \sum \lvert\Delta s\rvert`.
   * - ``integrate_along_fl_``
     - Trapezoid-rule integral of the scalar over arc length:
       :math:`s = \sum \lvert\Delta s\rvert\,\bar f`.
   * - ``integrate_along_fl_`` and ``weight_integral_by_area_``
     - Integral of the scalar over field strength. Each end value is divided by
       :math:`\lvert\mathbf{B}\rvert` before averaging:
       :math:`s = \sum \lvert\Delta s\rvert\,\tfrac{1}{2}\left(f_1/\lvert\mathbf{B}_1\rvert +
       f_2/\lvert\mathbf{B}_2\rvert\right)`. The sum is not normalized.
   * - ``max_along_fl_``
     - Maximum over the steps of the two-point average: :math:`s = \max \bar f`. This is the maximum of
       the step averages, not of the point samples, and the step length does not enter.

The step length enters as an absolute value, so the sign of ``integral`` does not depend on the direction of
the trace. The arc length is the sum of Cartesian step lengths in the length unit of the radial coordinate.
The MAPFL source does not state that unit; mapflpy's own documentation treats radius as solar radii. The
MAPFL source does not state units for the scalar either.

``trace_fbwd`` returns the sum ``fwd.integral + bwd.integral``; see the warning on ``max_along_fl_`` for
what that means for a maximum.

.. rubric:: The scalar file

mapflpy does not call MAPFL's ``set_up_scalar_field``. The wrapper reads the file itself (with MAPFL's
``rdhdf``), keeps the scalar field in the per-tracer state, and copies it into MAPFL's ``integrate_fl``
module variables around each trace batch. The same variables are loaded for the file-driven modes.

.. rubric:: Format

The content must be HDF5. The name test is not "ends in ``.h5``": ``rdhdf`` takes the first
occurrence of ``.h`` in the whole path and requires the next character to be ``5``. A path with no
``.h`` at all is treated as HDF5 when its first two characters are ``h5``. Observed with gfortran
on arm64 macOS: a file at ``dir.h5x/twos.dat`` with valid HDF5 content was accepted; ``dir.hx/twos.h5`` was
rejected; HDF5 content in files named ``.hdf`` or ``.h4`` was rejected, with the message "HDF4 has been
disabled". Both 32-bit and 64-bit data are accepted and converted to 64-bit.

.. rubric:: Datasets and scales

The file holds one 3D dataset and three dimension scales. Scale 1 is :math:`r`,
scale 2 is :math:`\theta`, and scale 3 is :math:`\phi`. Each dimension needs at least two points, and each
scale must increase (its last value must exceed its first).

.. rubric:: On-disk layout

In NumPy order the array has shape ``(n_p, n_t, n_r)``, the same as the field arrays
(Fortran order ``(i_r, i_t, i_p)``). A file written with ``psi_io.wrhdf_3d(path, r, t, p, f)`` for ``f`` of
that shape was read correctly; its members are ``Data``, ``dim1``, ``dim2`` and ``dim3``. The exact member
names that ``rdh5`` requires are not established: it takes the first root member as the data and the next
three as the scales.

.. rubric:: Interpolation

The scalar mesh does not need to match the mesh of :math:`\mathbf{B}`. ``getsf`` uses
only the scales read from the scalar file. It folds :math:`\phi` into :math:`[0, 2\pi)` and interpolates
trilinearly (``interp_3d``). A scalar :math:`\phi` scale that does not span the folded range leaves a gap in
which the scalar reads as 0.

.. rubric:: Value outside the mesh

For a point outside the scalar's own mesh the value is 0, silently. A segment of
the line outside that mesh adds nothing to an integral and counts as 0 in a maximum.

.. rubric:: When the file is read again

mapflpy compares a key made of the path string, the three flags, and the
file size and modification time. The file is read again when that key differs from the one last pushed, and
always on ``run()``. The comparison happens only when the tracer pushes its state: on ``run()``, and on a
trace call while the tracer is marked stale. Observed: after ``run()``, rewriting the file on disk did not
change the results of ``trace()``; after ``set_tracing_direction('b')`` the next ``trace()`` read the new
file. ``trace_fwd()`` and ``trace_bwd()`` always mark the tracer stale, so they always compare the key.

.. rubric:: Failures

A blank or non-existent path raises ``FileNotFoundError``. A path longer than 512 characters
raises ``ValueError``. A file the wrapper cannot read (more than four root members, no scales, a 2D dataset,
a decreasing scale, a dimension with fewer than two points) raises ``ValueError`` with a message containing "the
scalar field file cannot be read".

.. warning::

   A scalar file with a 3D data set and three other root data sets, any of which is not an HDF5
   dimension scale, is not rejected by ``rdh5``. Observed with gfortran on arm64 macOS (all three plain
   data sets): it prints "Scale is not a scale." and the Python process ends with a segmentation fault.

.. rubric:: Tracers that integrate a scalar trace one at a time

MAPFL keeps the scalar field and its flags in
process-wide module variables. A tracer with ``integrate_along_fl_`` or ``max_along_fl_`` set therefore runs
its trace batches under the exclusive lock, one at a time across all tracers. Traces of all other tracers
from different threads run concurrently. Inside one batch the OpenMP threads still trace in parallel.

.. rubric:: Direction: what "forward" and "backward" mean

For traces from mapflpy, "forward" is not "along :math:`\mathbf{B}`". The wrapper always sets
``direction_is_along_b`` to ``.false.``, and in that case ``tracefl`` defines the direction at the launch
point:

- forward (``+1``) starts in the direction of increasing :math:`r`;
- backward (``-1``) starts in the direction of decreasing :math:`r`.

``tracefl`` fixes the sign once, from :math:`B_r` at the launch point, and keeps it for the whole line.
Forward follows :math:`+\mathbf{B}` if :math:`B_r \ge 0` at the launch point and :math:`-\mathbf{B}` if
:math:`B_r < 0`; backward is the opposite. The words therefore describe only the initial sense: a closed
loop traced forward turns around and comes back down (observed: forward lines on closed loops ended at
:math:`r = 1`). If :math:`B_r` is exactly 0 at the launch point, forward follows :math:`+\mathbf{B}`. No
mapflpy parameter makes the ``trace*`` methods trace along :math:`\mathbf{B}` regardless of polarity.

The two mapping modes use the same meaning. ``map_forward`` sets direction ``+1`` and launches from the
lower radial limit; ``map_backward`` sets direction ``-1`` and launches from the upper radial limit.

.. rubric:: Plain ``trace()``

It picks the direction from the two flags with ``+1 if trace_fwd_ and not trace_bwd_
else -1``:

.. list-table::
   :header-rows: 1

   * - ``trace_fwd_``
     - ``trace_bwd_``
     - Direction of ``trace()``
   * - ``False``
     - ``False`` (default)
     - backward
   * - ``True``
     - ``False``
     - forward
   * - ``False``
     - ``True``
     - backward
   * - ``True``
     - ``True``
     - backward

.. rubric:: Methods that set the flags

``set_tracing_direction('f')`` sets ``trace_fwd_`` to true and
``trace_bwd_`` to false; ``set_tracing_direction('b')`` sets the reverse. Any other value raises
``ValueError``. It always leaves exactly one flag true and marks the tracer stale. ``trace_fwd()`` calls
``set_tracing_direction('f')`` and then traces forward; ``trace_bwd()`` calls ``set_tracing_direction('b')``
and then traces backward. Both pass the direction explicitly, so the trace itself does not depend on the
stored flags, but both overwrite the stored flags. ``trace_fbwd()`` calls ``trace_fwd`` and then
``trace_bwd``, and leaves the flags at backward. Both flags true can be reached only by setting the
parameters directly, for example ``tracer['trace_bwd_'] = True`` while ``trace_fwd_`` is true.

.. rubric:: The second role: switches of the map modes

Both flags are passed on to MAPFL's file-driven modes.
``trace_fwd_`` enables ``map_forward`` and ``trace_bwd_`` enables ``map_backward``. A map runs only when its
flag is true and at least one of the seven output file names of that direction is non-blank (see
:ref:`param-rffile_` for the map files). All fourteen file names default to ``' '``, so setting a direction
alone runs no map. mapflpy must also push the modes (see "When the file is read again" above for when the
tracer pushes its state), and the mode settings must pass validation.

.. rubric:: Integral and maximum in the file-driven modes

The mode routines call ``tracefl`` the same way. With a
flag of this group set, the "length" outputs hold the integral or the maximum instead of the arc length: the
length maps of ``map_forward`` and ``map_backward`` (``lffile_``, ``lbfile_``) and the length output of
``map_slice``, which adds the two directions.

.. _param-integrate_along_fl_:

``integrate_along_fl_``
~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``integrate_along_fl`` (becomes ``do_integral_along_fl`` while tracing)
:Applies to: tracing and file-driven modes

When true, ``Traces.integral`` and the "length" outputs hold the trapezoid-rule integral of the scalar over
arc length (see the table above) instead of the arc length. The scalar is read from ``scalar_input_file_``,
which must then name an existing file. mapflpy coerces the value with ``bool()``.

A line that takes no step returns an integral of 0. This happens, for example, when the launch point is
outside the domain, and when the launch point lies on a radial boundary and the first step would leave the domain
(``traced_to_boundary`` is true in the second case).

.. warning::

   Setting both ``integrate_along_fl_`` and ``max_along_fl_`` raises ``ValueError``
   (``'integrate_along_fl_' and 'max_along_fl_' cannot both be set.``) before any call to Fortran.

.. _param-scalar_input_file_:

``scalar_input_file_``
~~~~~~~~~~~~~~~~~~~~~~

:Type: str (path-like objects are accepted; ``os.fspath`` is applied)
:Default: ``''`` (MAPFL: ``' '``)
:MAPFL variable: ``scalar_input_file`` (a ``character(512)``; mapflpy does not set it,
    the wrapper reads the file itself)
:Applies to: tracing and file-driven modes

The path of the scalar file for ``integrate_along_fl_`` or ``max_along_fl_``. The file requirements, the
interpolation, the value outside the mesh and the rule for when the file is read again are in the
introduction of this group.

The parameter is read only when ``integrate_along_fl_`` or ``max_along_fl_`` is true. With neither set it is
not checked, the file need not exist, and an empty string is passed to Fortran. With one of them set, a
blank or non-existent path raises ``FileNotFoundError`` ("Scalar field file '<value>' does not exist.") and
a path longer than 512 characters raises ``ValueError``
(``'scalar_input_file_' is longer than 512 characters.``).

.. warning::

   The name rule is applied to the first ``.h`` in the whole path. A directory name that contains ``.h`` not
   followed by ``5`` makes a valid HDF5 file fail with ``ValueError``.

.. warning::

   A scalar file with a 3D data set and three other root data sets, any of which is not an HDF5 dimension
   scale, is not rejected by ``rdh5``; observed with gfortran on arm64 macOS (all three plain data sets),
   the Python process ends with a segmentation fault (see the warning in the introduction).

.. _param-weight_integral_by_area_:

``weight_integral_by_area_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``weight_integral_by_area`` (becomes ``do_weight_by_area`` while tracing)
:Applies to: tracing and file-driven modes

With ``integrate_along_fl_`` true, each end value of the scalar in a step is divided by
:math:`\lvert\mathbf{B}\rvert` at that point before the two are averaged, so ``Traces.integral`` is the
trapezoid-rule integral of the scalar over field strength along the line. No normalization is applied: the
sum is not divided by the integral of :math:`1/\lvert\mathbf{B}\rvert`. The MAPFL source describes the
option only as "Weight the scalar field integral by area". The code divides by
:math:`\lvert\mathbf{B}\rvert`; the source does not state a physical meaning of "by area", and this page
does not assign one. The value is not validated beyond ``bool()``.

The option has an effect only with ``integrate_along_fl_`` true. With neither flag it is ignored.

.. note::

   With ``max_along_fl_`` set, the weighting is off: the wrapper sets the effective weighting to
   ``integrate_along_fl_ and weight_integral_by_area_``. Observed with a constant scalar of 2.0:
   ``max_along_fl_`` with ``weight_integral_by_area_`` returned 2.0, the same as ``max_along_fl_`` alone.

.. warning::

   There is no guard against :math:`\lvert\mathbf{B}\rvert = 0` in the division: ``tracefl`` does not test
   the null flag returned by ``magnitude_v`` at this point.

.. _param-max_along_fl_:

``max_along_fl_``
~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``max_along_fl`` (becomes ``do_max_along_fl`` while tracing)
:Applies to: tracing and file-driven modes

When true, ``Traces.integral`` holds the maximum over the steps of the two-point average of the scalar. The
running maximum starts at ``-huge`` (the most negative finite double), not at 0, so negative scalars are
handled. The scalar is read from ``scalar_input_file_``, and the result is in the units of the scalar. In
the file-driven modes the "length" outputs hold the maximum.

.. warning::

   ``trace_fbwd`` under ``max_along_fl_`` returns the sum ``fwd.integral + bwd.integral``: the sum of the
   forward maximum and the backward maximum, not the maximum over the whole line. With a constant scalar of
   2.0 the observed ``trace_fbwd`` integral was 4.0.

.. warning::

   A line that takes no step returns ``-huge`` (about -1.8e308) as its integral. This happens, for
   example, when the launch point is outside the domain, and when the launch point lies exactly on a radial boundary and the
   first step would leave the domain; in the second case ``traced_to_boundary`` is true. Observed:
   ``trace_bwd`` from :math:`r = 1.0` (the inner boundary) returned ``-1.79769313e+308`` with
   ``traced_to_boundary = True``. The same launch gives 0 without ``max_along_fl_`` and under
   ``integrate_along_fl_``. By arithmetic, ``trace_fbwd`` from a boundary launch point under
   ``max_along_fl_`` returns about -1.8e308.

.. warning::

   Setting both ``integrate_along_fl_`` and ``max_along_fl_`` raises ``ValueError`` before any call to
   Fortran.

.. note::

   ``weight_integral_by_area_`` has no effect together with ``max_along_fl_``.

.. _param-trace_fwd_:

``trace_fwd_``
~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``trace_fwd`` (a local variable of MAPFL's standalone program;
    mapflpy passes it to ``run_modes``)
:Applies to: tracing direction and file-driven modes

Two roles. In the tracing path it is read to choose the direction of plain ``trace()`` (see the table in the
introduction): ``trace()`` goes forward only when ``trace_fwd_`` is true and ``trace_bwd_`` is false. In the
file-driven modes it enables ``map_forward``, which launches from the lower radial limit with direction
``+1``, but only when at least one of the seven forward map file names is non-blank (see
:ref:`param-rffile_`). The value is used in a boolean context and is not validated.
``set_tracing_direction('f')`` and ``trace_fwd()`` set it to true and ``trace_bwd_`` to false.

.. warning::

   Plain ``trace()`` goes backward with the default flags, because both flags are false by default.

.. warning::

   Setting the direction alone runs no map with the default parameters, because all fourteen map file names
   are blank. With a forward map file set, the map runs only on a call that pushes the modes. Observed: with
   ``lffile_`` set, the first ``trace_fwd()`` wrote the file, a second consecutive ``trace_fwd()`` did not
   rewrite it, and ``trace_bwd()`` followed by ``trace_fwd()`` did. Alternating directional calls therefore
   rewrite a requested map.

.. _param-trace_bwd_:

``trace_bwd_``
~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``trace_bwd`` (a local variable of MAPFL's standalone program;
    mapflpy passes it to ``run_modes``)
:Applies to: tracing direction and file-driven modes

Two roles, the mirror of ``trace_fwd_``. In the tracing path, any combination other than ``trace_fwd_`` true
with ``trace_bwd_`` false gives a backward plain ``trace()``, including both flags true. In the file-driven
modes it enables ``map_backward``, which launches from the upper radial limit with direction ``-1``, but
only when at least one of the seven backward map file names is non-blank (see :ref:`param-rffile_`). The
value is used in a boolean context and is not validated. ``set_tracing_direction('b')`` and ``trace_bwd()``
set it to true and ``trace_fwd_`` to false. With both a forward and a backward map file set, each change of
direction changes the pushed modes and runs the map of the current direction.

.. warning::

   Backward in MAPFL means toward decreasing :math:`r` at the launch point, not against :math:`\mathbf{B}`.
   Where :math:`B_r < 0` at the launch point, a backward line follows :math:`+\mathbf{B}`.

.. warning::

   As for ``trace_fwd_``, setting this flag alone runs no map with the default parameters, because all
   fourteen map file names are blank.


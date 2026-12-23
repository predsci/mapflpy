Field, Domain and Diagnostics
-----------------------------

These ten parameters cover the interpolation of the magnetic field, the radial limits of the domain, the
diagnostic output and the field-file names of MAPFL's namelist.

.. rubric:: How the field reaches MAPFL

In mapflpy the magnetic field is never read from the ``bfile_*`` file names.
The three components and their scales are given to ``Tracer`` as arrays (or as files that mapflpy itself reads
into arrays). ``Tracer`` validates them and copies them into per-tracer Fortran storage. During that copy it
calls the MAPFL setup routines ``set_btype``, ``build_inverse_tables`` (once each for the r, t and p
components) and, when ``cubic_`` is true, ``compute_spline_3d`` (once for each component). MAPFL's own
``readb`` routine, which reads the ``bfile%r``, ``bfile%t`` and ``bfile%p`` files, is never called, so
none of the messages that ``readb`` prints appear. The ``br_nr``-style entries of ``DEFAULT_FIELDS`` (the
``*_nr``, ``*_nt`` and ``*_np`` counts) are not read when the field is pushed; they are informational only.

The field is copied again when any of ``cubic_``, ``domain_r_min_``, ``domain_r_max_`` or ``verbose_``
changes, or when a field array or scale is replaced by a different object. An in-place edit of a stored array
is not detected; ``run()`` always copies again.

.. rubric:: Array ordering

MAPFL receives each component with shape :math:`(n_r, n_\theta, n_\phi)` in Fortran order.
``Tracer`` accepts an array of shape :math:`(n_\phi, n_\theta, n_r)` (the order of PSI's HDF readers) and
transposes it, or an array already of shape :math:`(n_r, n_\theta, n_\phi)`. The first shape is tested
first, so when :math:`n_r = n_\phi` the array is always treated as :math:`(n_\phi, n_\theta, n_r)` and
transposed. Each scale must be one-dimensional, finite, strictly increasing and have at least two points,
and the field must contain no NaN or infinite value; otherwise ``ValueError`` is raised before MAPFL is
called.

.. rubric:: Mesh staggerings

``set_btype`` classifies the three shapes (dimensions in the order r, t, p). A set of
shapes that matches none of the six cases is rejected with ``ValueError`` ("the staggering of the field
components is unsupported"); MAPFL itself would end the process on it. The main mesh (``b%rs``, ``b%ts``,
``b%ps``) is taken from the scales named in the last three columns:

.. list-table::
   :header-rows: 1
   :widths: 18 40 14 14 14

   * - ``set_btype`` case
     - Shape relation
     - Main r scale
     - Main t scale
     - Main p scale
   * - new MAS code type
     - ``br`` r = ``bt`` r + 1 = ``bp`` r + 1; ``br`` t = ``bt`` t - 1 = ``bp`` t; ``br`` p = ``bt`` p =
       ``bp`` p - 1
     - ``bt`` r
     - ``br`` t
     - ``br`` p
   * - old MAS code type
     - as new MAS, but ``br`` p = ``bp`` p
     - ``bt`` r
     - ``br`` t
     - ``br`` p
   * - POT3D code type
     - ``br`` r = ``bt`` r - 1 = ``bp`` r - 1; ``br`` t = ``bt`` t + 1 = ``bp`` t; ``br`` p = ``bt`` p =
       ``bp`` p + 1
     - ``br`` r
     - ``bt`` t
     - ``bp`` p
   * - new-old POT3D type
     - as POT3D, but ``br`` p = ``bp`` p - 1
     - ``br`` r
     - ``bt`` t
     - ``br`` p
   * - old POT3D code type
     - as POT3D, but ``br`` p = ``bp`` p
     - ``br`` r
     - ``bt`` t
     - ``br`` p
   * - non-staggered type
     - all three shapes equal
     - ``br`` r
     - ``br`` t
     - ``br`` p

.. rubric:: Phi seam and snapping

For the old MAS, old POT3D and non-staggered cases, ``set_btype`` adds one phi point
unless the main p scale already spans :math:`2\pi` (its last value minus its first differs from
:math:`2\pi` by less than ``2e-6``). The added plane equals the first plane and its scale value is the first
value plus :math:`2\pi`. The other three cases add no point. ``set_btype`` also snaps the last value of the
main t scale to a value just above :math:`\pi` when it lies within ``2e-6`` of :math:`\pi`, and the last value
of the main p scale to a value just above :math:`2\pi` when it lies within ``2e-6`` of :math:`2\pi`. These
changes apply to MAPFL's copy; the Python arrays are not modified. The domain limits ``b%lim0`` and ``b%lim1``
are the first and last values of the main r, t and p scales. A field line that leaves the domain in
:math:`\theta` or :math:`\phi` stops with ``traced_to_r_boundary`` false.

.. rubric:: Coordinates

MAPFL converts between Cartesian and spherical coordinates :math:`(r, \theta, \phi)` in
radians, with :math:`\theta = \arccos(z/r)` measured from the +z axis and :math:`\phi =
\operatorname{atan2}(y, x)` folded into :math:`[0, 2\pi)`. The field components are the spherical components
:math:`B_r`, :math:`B_\theta` and :math:`B_\phi`. The MAPFL source does not state a unit for the radius or
for the field. mapflpy's own documentation treats the radius as solar radii (:math:`R_\odot`).

.. _param-verbose_:

``verbose_``
~~~~~~~~~~~~

:Type: bool (MAPFL holds an integer; mapflpy passes 1 or 0)
:Default: ``False``
:MAPFL variable: ``verbose``
:Applies to: tracing and file-driven modes

Enables MAPFL's progress messages. mapflpy converts the value with ``bool()``, so MAPFL only ever sees ``0``
or ``1``, and every MAPFL test of this variable is ``verbose > 0``. The value is pushed twice: with the field
(it is one of the four field-push settings) and with the file-driven modes. It is a process-wide MAPFL
variable shared by every ``Tracer``; the last push of any tracer sets it for all of them.

During a field push, ``set_btype`` prints messages such as
"SET_BTYPE: Checking type of magnetic field files.",
"Phi already wrapped!", "Adding phi point.", "Snapping t.", "Snapping p." and "Set domain limits." The step
push that follows prints the block "### Field line integration parameters:" from ``set_ds``; because the
variable is shared, that block follows whichever tracer set ``verbose`` last. ``tracefl`` never reads
``verbose``, so no message is printed while lines are traced. The warnings of ``tracefl`` (for example the
null point warning "The trace encountered a null pnt (B = 0)") are printed regardless of this setting. In the
file-driven modes the mode routines (``make_new_meshes``, ``map_forward``, ``map_backward``, ``map_3d``,
``read_slice_coordinates``, ``map_slice``, ``get_ch_map``, ``get_ch_map_3d`` and ``get_q_on_slice``) print
progress and file-name messages inside ``verbose > 0`` blocks. The step-size statistics that standalone MAPFL
ties to ``verbose`` are disabled by mapflpy (it sets ``gather_stats`` to 0).

The messages are Fortran ``write (*,*)`` output and go to the process's standard output file descriptor, not
through Python's ``sys.stdout``: observed with gfortran on arm64 macOS, ``contextlib.redirect_stdout``
captured none of it. Behavior in notebooks was not tested.

.. _param-cubic_:

``cubic_``
~~~~~~~~~~

:Type: bool (any value is passed through ``bool()``)
:Default: ``False``
:MAPFL variable: ``cubic`` (``vec%cubic`` for the field copy)
:Applies to: tracing and file-driven modes

Selects the interpolation of :math:`\mathbf{B}` between mesh points: tri-cubic when true, trilinear in the
enclosing cell when false. ``getb`` branches on the field's own ``cubic`` flag. When true, the field push
calls
``compute_spline_3d`` for each component on that component's own scales, and ``getb`` calls
``evaluate_spline_3d``. ``compute_spline_3d`` allocates, for each component, copies of the three scales plus
eight arrays of the full component size (``f``, ``fxx``, ``fyy``, ``fzz``, ``fxxyy``, ``fxxzz``, ``fyyzz`` and
``fxxyyzz``), and runs one-dimensional spline fits along every grid line inside OpenMP parallel regions. This
is done at every field push; the source gives no timing figure. Changing ``cubic_`` re-copies the field.

In the file-driven modes the same ``getb`` is used on the field that mapflpy loads into MAPFL's global
``b``. The scalar field used by ``integrate_along_fl_`` and ``max_along_fl_`` is always interpolated
linearly, whatever ``cubic_`` is.

.. warning::

   With ``cubic_=True``, a point outside a component's own scale range ends the Python process (no exception
   is raised): ``evaluate_spline_3d`` calls ``locate_interval`` without its error argument, and
   ``locate_interval`` prints "### ERROR in LOCATE_INTERVAL" and executes ``exit (1)``. The linear path
   returns 0 for such a point instead. Observed with gfortran on arm64 macOS, this occurs for an accepted
   input with a point inside the main-mesh domain: a new-MAS-type field whose ``br`` r scale starts at 1.5
   while the main r mesh starts at 1 (launch at r = 1.2), and a non-staggered field whose t scale ends at
   :math:`\pi - 10^{-6}` (launch at :math:`\theta = \pi - 5\times10^{-7}`). In both cases the linear
   interpolation traced normally. In the file-driven modes, a forward map with ``cubic_=True`` whose theta mesh
   is the field's own mesh (``new_t_mesh_=False``) or the full-domain uniform mesh (``t0_ = t1_ = 0``) ends
   the Python process when the field's theta scale ends at :math:`\pi` (observed with gfortran on arm64
   macOS; the backward map and the other modes were not tested); see
   :ref:`new_t_mesh_ <param-new_t_mesh_>`.

.. _param-debug_level_:

``debug_level_``
~~~~~~~~~~~~~~~~

:Type: int
:Default: ``0``
:MAPFL variable: ``debug_level``
:Applies to: tracing and file-driven modes

Sets MAPFL's debug print level. The value is pushed only by ``run_modes``, and only when a file-driven mode
is requested; with no mode requested it is never pushed and has no effect. The variable is a process-wide
MAPFL global that mapflpy never resets, and ``tracefl`` reads it. So once any tracer has run a mode with a
non-zero level, later traces of every tracer in the process print debug output as well; observed with
gfortran on arm64 macOS, after one tracer ran a forward map with ``debug_level_=4``, a different tracer
with the default level printed the full ``tracefl`` output. A level of ``5`` with no mode requested printed
nothing.

The thresholds in MAPFL are:

- ``>= 2`` in ``getq`` (computation of Q on a slice, reached with ``trace_slice_`` and
  ``compute_q_on_slice_``): saves trace points, prints the Q diagnostics, the Jacobian coefficients and the
  "Div B conservation check", and writes trace files such as ``fl_00_f_*.dat``.
- ``>= 3`` in ``getq``: traces and prints additional neighboring lines (for example ``fl_p0_f_*.dat``).
- ``>= 4`` in ``tracefl``: prints "### COMMENT from TRACEFL: Starting a new trace", the predictor and
  corrector positions and step sizes, clip fractions and short-field-line information. In one test (gfortran
  on arm64 macOS, a dipole field, default step) this was about 3,800 lines per traced line.
- ``>= 5`` in ``expand_trajectory_buffer``: prints "Expanded a trajectory buffer to".

Levels ``0`` and ``1`` trigger nothing. Debug output from many threads is not serialized except where the
source marks a critical section. The changelog remark in the MAPFL source that debug level 2 produces HDF
files describes an older version; in the pinned commit HDF traces are controlled by
``write_traces_to_hdf_``.

.. _param-use_analytic_function_:

``use_analytic_function_``
~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``False``
:MAPFL variable: ``use_analytic_function``
:Applies to: Python only

Not supported by ``Tracer``. If the value is truthy, ``Tracer`` raises ``NotImplementedError`` at the next
push, which is ``run()`` or the implicit update before a trace, not when the value is set. The value is
never sent to MAPFL, so MAPFL's ``use_analytic_function`` keeps its default ``.false.`` and ``getb`` always
interpolates the supplied arrays.

In standalone MAPFL, a true value replaces the field by an analytic function (a dipole or a PFSS background,
selected by ``function_index``), skips ``readb`` and sets the domain limits to
:math:`[r_{min}, r_{max}] \times [0, \pi] \times [0, 2\pi]` from ``domain_r_min`` and ``domain_r_max``.
``function_index``, ``function_b0`` and ``function_mu`` are not parameters of mapflpy.

.. _param-function_params_file_:

``function_params_file_``
~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: str
:Default: ``' '`` (MAPFL: ``'magfield_function_params.dat'``)
:MAPFL variable: ``function_params_file``
:Applies to: not used by mapflpy

Never read. mapflpy does not use this key and no wrapper routine receives it. In MAPFL the variable occurs
only in its declaration and in the namelist; no routine opens or reads the file. The comments of MAPFL's
example input file state that the analytic field parameters, formerly in ``magfield_function_params.dat``,
are now namelist entries.

.. _param-domain_r_min_:

``domain_r_min_``
~~~~~~~~~~~~~~~~~

:Type: float (the default is an ``int``; mapflpy converts the value with ``float()``)
:Default: ``1``
:MAPFL variable: ``domain_r_min`` (applied to ``b%lim0(1)``)
:Applies to: tracing and file-driven modes

Lower limit of the radial domain (MAPFL does not state the unit; see the group introduction). The field push
sets ``b%lim0(1)`` to the larger of the main r mesh's first value and ``domain_r_min_``. A value below the
first main-mesh radius therefore has no effect. The limit is not snapped to a mesh point (observed: with
``domain_r_max_=5.123456`` the end point was at r = 5.123456 exactly). The field arrays and the mesh are not
cropped; only ``b%lim0(1)`` changes. Changing the value re-copies the field and forces a new step push.

*Tracing.* ``b%lim0(1)`` is the inner limit tested by ``outside_domain``. A launch point below it ends the
trace immediately with ``traced_to_r_boundary`` false; observed, the end position equals the launch position
and the length is 0. When a step crosses the limit, the end point is clipped onto it, its radius is set
exactly to ``b%lim0(1)`` and ``traced_to_r_boundary`` is true. With ``set_ds_automatically_`` true,
``set_ds`` also derives ``ds%min`` from ``b%lim0(1)`` and ``b%lim1(1)``.

*File-driven modes.* Forward maps launch from :math:`r =` ``b%lim0(1)``. A new uniform r mesh with
``r0_`` and ``r1_`` both ``0`` spans ``b%lim0(1)`` to ``b%lim1(1)``. The coronal hole maps test whether a
field line ends at ``b%lim0(1)``. When ``new_r_mesh_`` is false the modes use the full main r mesh, which the
limits do not clip.

.. warning::

   ``get_ch_map`` ends the Python process if ``ch_map_r_`` is outside ``[b%lim0(1), b%lim1(1)]``; see
   :ref:`param-ch_map_r_`.

An empty domain is rejected before the field is stored. Let ``rs_first`` and ``rs_last`` be the first and
last values of the main r scale (``bt``'s r scale for the two MAS staggerings, ``br``'s otherwise). The push
raises ``ValueError`` ("the radial domain is empty after applying the limits") if either limit is not finite
or if ``max(rs_first, domain_r_min_)`` is greater than or equal to ``min(rs_last, domain_r_max_)``. This
includes a ``domain_r_min_`` equal to the last main-mesh radius. A failed validation leaves the previous
field in place. mapflpy's inter-domain script sets this key on its two tracers to split the coronal and
heliospheric domains at an interface radius.

.. _param-domain_r_max_:

``domain_r_max_``
~~~~~~~~~~~~~~~~~

:Type: float (the default is an ``int``; mapflpy converts the value with ``float()``)
:Default: ``300``
:MAPFL variable: ``domain_r_max`` (applied to ``b%lim1(1)``)
:Applies to: tracing and file-driven modes

Upper limit of the radial domain (unit as for ``domain_r_min_``). The field push sets ``b%lim1(1)`` to the
smaller of the main r mesh's last value and ``domain_r_max_``, so a value above the last main-mesh radius
has no effect. Like ``domain_r_min_``, it does not crop the arrays, it is not snapped to a mesh point, it is
part of the field push, and it is checked by the same empty-domain test (see ``domain_r_min_``); a value
equal to or below the first main-mesh radius raises ``ValueError``.

*Tracing.* ``b%lim1(1)`` is the outer limit tested by ``outside_domain``, with the behavior described under
``domain_r_min_`` for launch points outside it and for clipping at the boundary (observed: with
``domain_r_max_=5.0`` an open line ended at r = 5 and the maximum r along it was exactly 5). With
``set_ds_automatically_`` true, ``set_ds`` uses ``b%lim1(1)`` for ``ds%max`` and for its radial mesh-size
estimate.

*File-driven modes.* Backward maps launch from :math:`r =` ``b%lim1(1)``. The upper end of a new uniform r
mesh with ``r0_`` and ``r1_`` both ``0`` is ``b%lim1(1)``. The coronal hole maps test whether a field line
ends at ``b%lim1(1)``, and ``get_ch_map`` checks ``ch_map_r_`` against ``[b%lim0(1), b%lim1(1)]``
(see the warning under ``domain_r_min_``).

.. _param-bfile_r_:

``bfile_r_``
~~~~~~~~~~~~

:Type: str (``os.PathLike`` values are converted; at most 512 characters)
:Default: ``'br002.h5'`` (MAPFL: ``' '``)
:MAPFL variable: ``bfile%r``
:Applies to: file-driven modes only

Does not name the field that is traced. The file is never opened, even when the field was loaded from a file
through ``Tracer``, and its existence is not checked. When a file-driven mode runs, mapflpy stores the value
in
``bfile%r`` and uses it for one purpose: choosing ``fmt``, the extension of the per-field-line trace files
that ``map_slice`` writes. ``fmt`` is ``'h5'`` if the first ``.h`` in the value is followed by ``5`` (so ``br002.h5`` gives ``h5`` and ``br.hdf`` gives ``hdf``). If the value contains no ``.h``, the first
two characters of the whole value are tested instead (observed: ``'h5file'`` gives ``h5``, ``'noextension'``
gives ``hdf``). MAPFL's own default for ``fmt`` is ``'hdf'``.

``fmt`` is used only in ``map_slice``, in the file names ``<write_traces_root_>_f_NNNN.<fmt>`` and
``<write_traces_root_>_b_NNNN.<fmt>`` of the traces written when ``trace_slice_``, ``write_traces_to_hdf_``
and ``trace_from_slice_forward_`` (or ``trace_from_slice_backward_``) are true. mapflpy calls ``map_slice``
only when ``compute_q_on_slice_`` is false (otherwise it calls ``get_q_on_slice``), so with
``compute_q_on_slice_`` true this key has no effect. On the tracing path it has no effect.

.. warning::

   When slice traces are written (the conditions above), a ``bfile_r_`` that does not resolve to ``h5``
   ends the Python process (no exception is raised). The traces are written with ``wrhdf_2d`` and ``wrhdf``
   chooses the format from the file name; for any extension other than ``h5`` it prints "HDF4 has been
   disabled." and returns an error, and ``map_slice`` then prints "### ERROR in MAP_SLICE: Could not write a
   forward field line trace to HDF file" and executes ``exit (1)``. Observed with gfortran on arm64 macOS:
   ``'br.hdf'``, ``'noextension'`` and ``'a.hdf.h5'`` (whose first ``.h`` is followed by ``d``) all
   ended the process, and ``'whatever.h5'`` and ``'h5file'`` wrote ``.h5`` files.

.. _param-bfile_t_:

``bfile_t_``
~~~~~~~~~~~~

:Type: str
:Default: ``'bt002.h5'`` (MAPFL: ``' '``)
:MAPFL variable: ``bfile%t``
:Applies to: not used by mapflpy

Never read by mapflpy and not passed to MAPFL. In MAPFL, ``bfile%t`` is read only by ``readb``, which mapflpy
never calls. It has no effect on tracing or on the file-driven modes.

.. _param-bfile_p_:

``bfile_p_``
~~~~~~~~~~~~

:Type: str
:Default: ``'bp002.h5'`` (MAPFL: ``' '``)
:MAPFL variable: ``bfile%p``
:Applies to: not used by mapflpy

Never read by mapflpy and not passed to MAPFL. In MAPFL, ``bfile%p`` is read only by ``readb``, which mapflpy
never calls. It has no effect on tracing or on the file-driven modes.

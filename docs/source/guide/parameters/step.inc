Step Size
---------

The nine step parameters control how ``tracefl``, the MAPFL field line integrator, advances along a
line. They are pushed to MAPFL as one group, by way of ``tracer_set_step`` and ``state_set_step``.
The wrapper does not reimplement the step logic: it builds a fresh MAPFL ``flparam`` structure from
the raw parameter values, copies it into the MAPFL globals ``ds``, ``set_ds_automatically`` and
``dsmult``, calls the MAPFL routine ``set_ds``, and stores the result for the tracer. The step
settings are therefore per tracer, and they are rebuilt from the raw values on every push.

MAPFL does not state a unit for any step quantity. What the code establishes is that a step is a
length in the same units as the radial coordinate of the field scales, and that ``ds_over_rc_``,
``ds_local_mesh_factor_`` and ``dsmult_`` are dimensionless.

.. rubric:: Integration scheme

``tracefl`` is a predictor/corrector scheme. The predictor advances half a
step along the unit vector of the magnetic field :math:`\mathbf{B}`. The corrector re-evaluates
:math:`\mathbf{B}` at the predicted point and takes the full step from the original point along that
direction. The MAPFL source calls the scheme second-order. The position is advanced in Cartesian
coordinates and converted back to spherical coordinates.

.. rubric:: Choosing the step

The first step of every line is ``ds%min`` (on a retry, the reduced minimum). When ``ds%variable`` is true, every
later step is chosen by the MAPFL routine ``get_ds`` (except on a short-line retry, see below, where
``get_ds`` is not called for the first 10 steps), in these stages:

1. The present step is multiplied by a factor, so that the step is the specified fraction ``ds%over_rc``
   of the radius of curvature. With :math:`\Delta s` the length of the previous step and
   :math:`\Delta\hat{\mathbf{B}}` the magnitude of the difference of the unit :math:`\mathbf{B}`
   vectors at the previous and the current point, the uncapped new step is
   :math:`\Delta s \cdot \mathrm{over\_rc} / |\Delta\hat{\mathbf{B}}|`. The source never forms a
   radius of curvature explicitly. If the difference is zero, the factor is ``huge``. The factor is
   then clipped to the range 0.1 to 1.5, so the step shrinks by at most a factor of 10 and grows by
   at most a factor of 1.5 per step.
2. If the step is larger than ``ds%min`` and ``ds%limit_by_local_mesh`` is true, the step is limited
   to ``ds%local_mesh_factor`` times the local mesh size. The local mesh size is
   :math:`\min(\Delta r,\; r\,\Delta\theta,\; r \sin\theta\,\Delta\phi)`, interpolated from the cell
   sizes of the main magnetic field mesh at the current position.
3. The step is clamped, in this order: first it is raised to at least ``ds%min``, then it is lowered
   to at most ``ds%max``. As a consequence, ``ds%min`` overrides the local mesh limit, and if
   ``ds%min`` is larger than ``ds%max`` the result is ``ds%max``.

When ``ds%variable`` is false, ``get_ds`` is never called and every step is ``ds%min``.

.. rubric:: Automatic step range

Each time the step settings are pushed, ``set_ds`` runs. If
``set_ds_automatically`` is true, it replaces ``ds%min`` and ``ds%max`` with values computed from the
magnetic field mesh:

.. math::

   \Delta s_{\min} = \min\left(\Delta r_{\min},\; r_0\,\Delta\theta_{\min},\;
   r_0\,\Delta\theta_{\min}\,\Delta\phi_{\min}\right), \qquad
   \Delta s_{\max} = \max\left(\Delta r_{\max},\; r_1\,\Delta\theta_{\max},\;
   r_1\,\Delta\phi_{\max}\right)

Here :math:`\Delta r`, :math:`\Delta\theta` and :math:`\Delta\phi` are the spacings between
consecutive points of the radial, colatitude and longitude scales of the main magnetic field mesh,
with the subscripts :math:`\min` and :math:`\max` marking the smallest and largest spacing. The
spacings are taken over the whole mesh, not only over the clipped radial range. The symbols
:math:`r_0` and :math:`r_1` are the lower and upper radial limits of the domain (``b%lim0(1)`` and
``b%lim1(1)``); they start as the first and last radial scale values and are clipped by
``domain_r_min_`` and ``domain_r_max_``. The third term of :math:`\Delta s_{\min}` contains the
product :math:`\Delta\theta_{\min}\,\Delta\phi_{\min}`; this is the code as written, and it is the
expression that runs. In :math:`\Delta s_{\min}`, :math:`\Delta r_{\min}` is the smaller of the
smallest radial spacing and :math:`r_1 - r_0`. In automatic and manual mode alike, ``set_ds`` then multiplies ``ds%over_rc``,
``ds%min`` and ``ds%max`` by ``dsmult``. It changes nothing else. Because every push starts again from
the raw values, ``dsmult_`` is applied once per push and never compounds.

.. rubric:: Lengths and step counts

``ds%lmax`` is the maximum arc length of one line. It is applied per
call to ``tracefl``, so once per direction. ``tracefl`` also limits the number of steps to
``floor(ds%lmax / ds%min)``, using ``ds%min`` as it is after ``set_ds``. When the next step would
reach the remaining length, the step is shortened to the remainder and the line ends after it. For an
ordinary variable-step line every step is at least ``ds%min``, so the arc length limit is the one that
applies. The step count limit applies first when steps are not longer than ``ds%min``: with a fixed step,
after a short-line retry, or when ``ds%max`` is smaller than ``ds%min``.

.. rubric:: Short lines

When a line ends normally (at the radial boundary, at ``ds%lmax`` or by exhausting the
step count) after fewer than 10 steps, ``tracefl`` retraces it with ``ds%over_rc``, ``ds%min`` and
``ds%max`` multiplied by 0.1, up to 5 tries in total. The shrink is applied to a local copy and does
not persist. The step count limit is not recomputed for a retry. At most 4 shrinks take effect, so the
smallest effective minimum step is :math:`10^{-4}` times ``ds%min``. Lines that end by a theta or phi
boundary exit, a null of :math:`\mathbf{B}` at the start of a step, or a launch point outside the domain
are not retried; a null found in the corrector is retried.

.. rubric:: Ending without the boundary

``Traces.traced_to_boundary`` is false for a line that ends by the
arc length limit, by exhausting the step count, by crossing a theta or phi boundary, at a null of
:math:`\mathbf{B}`, or because the launch point is outside the domain. The status alone therefore does
not say which of these happened. The MAPFL header notes that in such a case the integral and the end
point do not necessarily have valid values. The end point reported by mapflpy is the last position
reached.

.. rubric:: Relation to ``buffer_size``

The ``buffer_size`` setting never truncates the integration. MAPFL
collects every accepted point in a buffer that grows as needed, and mapflpy then thins the finished
trajectory to at most ``buffer_size`` points, always keeping the first and the last point. This changes
only the returned geometry. The end point, the integral and ``traced_to_boundary`` come from
``tracefl`` and are unaffected.

.. rubric:: File-driven modes

All nine parameters reach the file-driven modes as well, because ``run()``
loads the stored step settings into the MAPFL global ``ds`` and the mode routines pass them to
``tracefl``, changing only the direction. A step-only change made after an implicit run re-pushes the
step for the next trace but does not rerun file-driven modes that have already run (observed with
gfortran on arm64 macOS: a changed ``ds_lmax_`` changed the traces but did not rewrite the map file).
An explicit ``run()`` applies it.

.. _param-ds_variable_:

``ds_variable_``
~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True``
:MAPFL variable: ``ds%variable``
:Applies to: tracing and file-driven modes

Selects between a variable and a fixed step. When true, every step after the first is chosen by
``get_ds`` from the curvature of the field line, the local mesh and the clamp to ``ds%min`` and
``ds%max``. When false, ``get_ds`` is never called and every step equals ``ds%min`` as it is after
``set_ds``: the automatic or user value, multiplied by ``dsmult``. With a fixed step, ``ds_over_rc_``,
``ds_max_``, ``ds_limit_by_local_mesh_`` and ``ds_local_mesh_factor_`` have no effect on the stepping
(observed with gfortran on arm64 macOS: changing them leaves the geometry bit-identical). The last step
is still shortened to the radial boundary. mapflpy does not validate the value. Passing a non-bool
value is not rejected; the f2py layer converts it by Python truthiness (observed with gfortran on arm64
macOS: ``0``, ``None`` and ``''`` act as false, and ``1`` and the strings ``'False'`` and ``'no'`` act
as true).

.. note::

   With a fixed step, the limit ``ds_lmax_`` is reached by the step count, not by the arc length.
   After ``floor(ds_lmax_ / ds%min)`` steps of exactly ``ds%min``, the line ends below ``ds_lmax_`` by
   up to one step. No step is shortened to the remainder; the line ends exactly at ``ds_lmax_`` only when
   ``ds_lmax_`` / ``ds%min`` is an exact integer. A line with fewer than 10 steps is still retraced with the step shrunk by 0.1.

.. _param-ds_over_rc_:

``ds_over_rc_``
~~~~~~~~~~~~~~~

:Type: float
:Default: ``0.0025``
:MAPFL variable: ``ds%over_rc``
:Applies to: tracing and file-driven modes

The target ratio of step size to radius of curvature of the field line, used only by ``get_ds`` when
``ds_variable_`` is true and from the second step on. It is dimensionless. ``set_ds`` multiplies it by
``dsmult_``, so the effective value is ``ds_over_rc_ * dsmult_``; on a short-line retry it is multiplied
by a further 0.1 per retry. A smaller value gives shorter steps on curved field lines. After the factor
is computed, the step is also limited by the local mesh (if enabled) and clamped to the range ``ds%min``
to ``ds%max``. With a fixed step, ``ds_over_rc_`` has no effect. mapflpy does not validate it in
Python; the wrapper requires it to be finite, so ``nan`` or ``inf`` raises ``ValueError``.

.. warning::

   Zero and negative values are accepted. Where consecutive unit :math:`\mathbf{B}` vectors differ,
   the factor is not positive, is raised to 0.1 by the clip, and the step shrinks by a factor of 10
   per step until it reaches ``ds%min`` (observed with gfortran on arm64 macOS: with ``0.0`` and
   ``-1.0`` the curved line is bit-identical to the fixed-step result). Where consecutive unit
   :math:`\mathbf{B}` vectors are identical, the factor is ``huge`` and the step grows by 1.5 per step
   regardless of this value, which includes the straight radial line of a dipole.

.. _param-ds_min_:

``ds_min_``
~~~~~~~~~~~

:Type: float
:Default: ``5e-05`` (MAPFL: ``0.001``)
:MAPFL variable: ``ds%min``
:Applies to: tracing and file-driven modes

The minimum step. It is the first step of every line (on a retry, the reduced minimum), the lower clamp of the variable step, the whole
step when ``ds_variable_`` is false, and the threshold above which the local mesh limit is evaluated.
It also sets the step count limit ``floor(ds_lmax_ / ds%min)``. It is a length in the units of the
radial coordinate; MAPFL does not state them. ``set_ds`` multiplies it by ``dsmult_``. When
``set_ds_automatically_`` is true, the value is replaced by the automatic minimum given in the
introduction, and the supplied value has no effect on the result. With the mapflpy defaults
(``set_ds_automatically_`` true), the default ``ds_min_`` is therefore not used.

mapflpy requires the value to be finite and greater than zero, otherwise it raises ``ValueError``
(``TypeError`` for a non-numeric value). The wrapper also rejects a resulting ``ds%min`` that is not
finite and positive.

.. warning::

   The check is unconditional. A ``ds_min_`` that is zero, negative or not finite raises
   ``ValueError`` even when ``set_ds_automatically_`` is true and the value would be overwritten.

.. note::

   MAPFL does not guard the integer ``floor(ds%lmax / ds%min)``. Observed with gfortran on arm64
   macOS, quotients up to ``8e32`` gave results identical to the default and no crash. The behavior
   on other compilers and processors is not established.

.. _param-ds_max_:

``ds_max_``
~~~~~~~~~~~

:Type: float
:Default: ``10.0`` (MAPFL: ``0.1``)
:MAPFL variable: ``ds%max``
:Applies to: tracing and file-driven modes

The maximum step: the final upper clamp in ``get_ds``, applied after the lower clamp to ``ds%min``. It
is therefore used only when ``ds_variable_`` is true. It is a length in the units of the radial
coordinate; MAPFL does not state them. ``set_ds`` multiplies it by ``dsmult_``. When
``set_ds_automatically_`` is true, the value is replaced by the automatic maximum given in the
introduction. MAPFL's own sample input file shows ``.01``, which differs from the MAPFL default of
``0.1``. mapflpy has no check in Python; the wrapper requires the value to be finite, so ``nan`` or
``inf`` raises ``ValueError``. There is no check that it is positive or at least ``ds_min_``.

.. warning::

   With a variable step in manual mode (``ds_variable_=True``, ``set_ds_automatically_=False``), if the
   effective ``ds%max`` is positive but smaller than ``ds%min``, the first step is ``ds%min`` and every
   later step is ``ds%max`` (observed with gfortran on arm64 macOS).

.. warning::

   With a variable step in manual mode (``ds_variable_=True``, ``set_ds_automatically_=False``), a value
   of zero or less is accepted, but the
   second step is then not positive, and the line ends after one step with ``traced_to_boundary``
   false, no error and no warning (observed with gfortran on arm64 macOS: ``0.0`` and ``-1.0`` give two
   points). In automatic mode the value is overwritten, so a negative ``ds_max_`` is harmless.

.. _param-ds_limit_by_local_mesh_:

``ds_limit_by_local_mesh_``
~~~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True``
:MAPFL variable: ``ds%limit_by_local_mesh``
:Applies to: tracing and file-driven modes

When true, ``get_ds`` limits a step larger than ``ds%min`` to ``ds_local_mesh_factor_`` times the local
mesh size, :math:`\min(\Delta r,\; r\,\Delta\theta,\; r \sin\theta\,\Delta\phi)`, of the main magnetic
field mesh at the current point. The limit is applied before the clamp to the range ``ds%min`` to
``ds%max``, so ``ds%min`` wins over it. It has no effect when ``ds_variable_`` is false. ``set_ds`` does
not modify it. mapflpy does not validate the value; the same truthiness conversion as for
``ds_variable_`` applies.

.. _param-ds_local_mesh_factor_:

``ds_local_mesh_factor_``
~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: float
:Default: ``1.0``
:MAPFL variable: ``ds%local_mesh_factor``
:Applies to: tracing and file-driven modes

The fraction of the local mesh size by which the step is limited: ``deltas = min(deltas,
ds%local_mesh_factor * ds_mesh)``. It is dimensionless. It is used only when ``ds_variable_`` and
``ds_limit_by_local_mesh_`` are both true, and only for steps larger than ``ds%min``; the result is
still clamped to the range ``ds%min`` to ``ds%max``. ``dsmult_`` does not multiply it. mapflpy has no
check in Python; the wrapper requires the value to be finite, so ``nan`` or ``inf`` raises
``ValueError``.

.. warning::

   Zero and negative values are accepted. The limit then forces the step down and the clamp raises it
   to ``ds%min`` (observed with gfortran on arm64 macOS: ``0.0`` and ``-1.0`` give a trace
   bit-identical to the fixed-step trace).

.. _param-ds_lmax_:

``ds_lmax_``
~~~~~~~~~~~~

:Type: float
:Default: ``5000.0`` (MAPFL: ``100.0``)
:MAPFL variable: ``ds%lmax``
:Applies to: tracing and file-driven modes

The maximum arc length of a field line, in the units of the radial coordinate; MAPFL does not state
them. It applies per call to ``tracefl``, so once for each direction. It acts through two limits: the
arc length limit, where the step that would reach the remaining length is shortened to the remainder
and the line ends after it, and the step count limit ``floor(ds_lmax_ / ds%min)``. Neither ``set_ds``
nor ``dsmult_`` changes it, but the step count limit depends on ``ds%min`` after ``set_ds``.

A line ended by either limit has ``traced_to_boundary`` false unless its last step itself reached the
radial boundary. The reported end point is the last position reached, and the integral is the
accumulated arc length or scalar integral or maximum. Observed with gfortran on arm64 macOS: with variable steps,
``ds_lmax_`` of 5.0, 1.0 and 0.5 give an ``integral`` of exactly 5, 1 and 0.5, unless the radial boundary ends the line first. A false
``traced_to_boundary`` does not mean that ``ds_lmax_`` was reached; see the introduction for the other
causes. mapflpy requires the value to be finite and greater than zero, otherwise it raises
``ValueError`` (``TypeError`` for a non-numeric value).

.. warning::

   With a fixed step (``ds_variable_=False``), the step count limit is reached first. Unless the
   radial boundary ends it first, the line ends at ``floor(ds_lmax_ / ds%min)`` times ``ds%min``, which is below ``ds_lmax_`` by up to one step
   (observed with gfortran on arm64 macOS: ``ds_lmax_=5.0`` with an automatic ``ds%min`` of
   ``0.0012184697`` gives an ``integral`` of ``4.999381094``, not 5.0).

.. warning::

   A very small ``ds_lmax_`` returns a line much shorter than ``ds_lmax_``. If a line ends in fewer than
   10 steps, the short-line retry shrinks the step by 0.1 per retry, but the step count limit is not
   recomputed, so the retraced line is cut by the step count long before ``ds_lmax_``. Observed with
   gfortran on arm64 macOS: manual ``ds_min_=0.01`` with ``ds_lmax_=0.05`` gives 6 points, steps of
   ``1e-06`` and an ``integral`` of ``5e-06``, with the message "Short field line after max tries" on
   standard output; with the default parameters, ``ds_lmax_=0.02`` gives an ``integral`` of
   ``0.003451528564`` and ``ds_lmax_=0.005`` gives ``4.87e-07``. Lengths come out near ``ds_lmax_``
   only if ``ds_lmax_`` is about ten or more times the effective ``ds%min``.

.. _param-set_ds_automatically_:

``set_ds_automatically_``
~~~~~~~~~~~~~~~~~~~~~~~~~

:Type: bool
:Default: ``True``
:MAPFL variable: ``set_ds_automatically``
:Applies to: tracing and file-driven modes

When true, ``set_ds`` replaces ``ds%min`` and ``ds%max`` with the values computed from the tracer's own
magnetic field mesh (the formulas in the introduction), and ``ds_min_`` and ``ds_max_`` are ignored.
When false, the supplied values are kept. In both cases ``dsmult_`` is applied afterwards. It does not
change ``ds%over_rc`` (other than through ``dsmult_``), ``ds%lmax``, ``ds%variable`` or the local mesh
settings. The automatic values depend on the field mesh and on ``domain_r_min_`` and
``domain_r_max_``, and a new field forces a new step push. The value is not validated by mapflpy; the
same truthiness conversion as for ``ds_variable_`` applies.

.. note::

   Even in automatic mode, ``ds_min_`` must be finite and greater than zero, and ``ds_max_`` must be
   finite, although both are overwritten.

.. _param-dsmult_:

``dsmult_``
~~~~~~~~~~~

:Type: float
:Default: ``1.0``
:MAPFL variable: ``dsmult``
:Applies to: tracing and file-driven modes

The step size multiplier. In ``set_ds``, after the automatic or supplied minimum and maximum are in
place, it multiplies ``ds%over_rc``, ``ds%min`` and ``ds%max``, in both automatic and manual mode. It
does not multiply ``ds%lmax`` or ``ds%local_mesh_factor``. Because ``ds%min`` changes, the step count
limit ``floor(ds_lmax_ / ds%min)`` changes too. It is dimensionless. It is applied once per push and
never compounds. The local variable ``dsmult_corrector`` in ``tracefl`` is unrelated to this parameter.
Observed with gfortran on arm64 macOS: a ``dsmult_`` of 2 with ``ds_over_rc_=0.01`` is bit-identical
to a ``dsmult_`` of 1 with ``ds_over_rc_=0.02``, with the minimum and maximum compensated.

mapflpy requires the value to be finite and greater than zero, otherwise it raises ``ValueError``
(``TypeError`` for a non-numeric value). A value of ``True`` passes and is treated as 1.

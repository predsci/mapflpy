.. _overview:

Overview
========

``mapflpy`` centers around the :class:`~mapflpy.tracer.Tracer` class, which implements the
:class:`~collections.abc.MutableMapping` interface. Any number of :class:`~mapflpy.tracer.Tracer` objects can
exist in one process, and each traces many field lines at once on several cores.

The ``mapflpy_fortran`` shared-object is built from ``mapfl`` Fortran source code using
:mod:`numpy.f2py` and `Meson <https://mesonbuild.com/>`_. The Fortran routines are not
intended to be called directly by end-users, but rather through the :class:`~mapflpy.tracer.Tracer` class.

``mapfl`` itself is not designed for object-oriented programming; rather, it is generally
called from the command line using a ``.in`` file to specify input arguments, and relies
on global variables to hold state information.

This package wraps the Fortran routines in a "pythonic" interface, allowing for a
more flexible approach to tracing fieldlines. The wrapper gives every
:class:`~mapflpy.tracer.Tracer` its own Fortran state (the field, the step parameters, and the
scalar field), so the global variables of ``mapfl`` no longer limit how many tracers a process can hold.

Multiple Tracers and Threads
----------------------------

Every :class:`~mapflpy.tracer.Tracer` owns an independent Fortran tracer, so several instances (with
different fields and parameters) can coexist in one process, and can be used from several Python
threads. Use ``with Tracer(...) as tracer:`` (or call :meth:`~mapflpy.tracer.Tracer.close`) to release the
Fortran memory as soon as a tracer is no longer needed. :attr:`~mapflpy.tracer.Tracer.closed` tells
whether a tracer has been closed; using a closed tracer raises a :py:class:`RuntimeError`.

One :meth:`~mapflpy.tracer.Tracer.trace` call traces all launch points at once, in parallel with OpenMP,
and releases the Python GIL while it runs. The ``num_threads`` keyword (``None``, the default, uses
all cores or ``OMP_NUM_THREADS``; otherwise an integer between 1 and 512) sets how many OpenMP threads
one trace call uses. The traces do not depend on it.

``num_threads`` and ``buffer_size`` can each be set in three ways: at instantiation
(``Tracer(..., num_threads=4, buffer_size=1000)``), as an attribute
(``tracer.num_threads = 2``), or for a single trace call
(``tracer.trace(lps, buffer_size=500, num_threads=1)``). A value given to a trace call takes
precedence over the attribute for that call only and leaves the attribute unchanged; ``None`` in a
call means "use the attribute". Otherwise the attribute applies, and its default is ``None`` (the
OpenMP default) for ``num_threads`` and 2000 for ``buffer_size``. Neither is a ``mapfl`` parameter,
so changing them does not mark the tracer stale.

.. code-block:: python
   :linenos:

   from concurrent.futures import ThreadPoolExecutor
   from mapflpy.tracer import Tracer

   with Tracer(*coronal_files, num_threads=4) as cor, Tracer(*helio_files, num_threads=4) as hel:
       cor_traces = cor.trace_fwd(lps_cor)   # two tracers alive at once
       hel_traces = hel.trace_fwd(lps_hel)

       # different tracers can also be driven from different Python threads
       with ThreadPoolExecutor(max_workers=2) as pool:
           futures = [pool.submit(cor.trace_fwd, lps_cor), pool.submit(hel.trace_fwd, lps_hel)]
           results = [f.result() for f in futures]

A few rules keep this safe:

- Different instances can be used from different threads freely. One instance must not be reconfigured
  (parameters, fields, :meth:`~mapflpy.tracer.Tracer.run`, :meth:`~mapflpy.tracer.Tracer.close`) from one
  thread while another thread is tracing with it. The directional methods
  (:meth:`~mapflpy.tracer.Tracer.trace_fwd`, :meth:`~mapflpy.tracer.Tracer.trace_bwd`,
  :meth:`~mapflpy.tracer.Tracer.trace_fbwd`) may be called on one instance from several threads and each
  returns the direction it was asked for. Plain :meth:`~mapflpy.tracer.Tracer.trace` follows the stored
  direction, so do not mix it with directional calls from other threads.
- When several Python threads trace at once, give each tracer a small ``num_threads`` (for example ``1``)
  so the threads do not oversubscribe the cores. When threads share one tracer, pass ``num_threads``
  (and ``buffer_size``) to each trace call instead of assigning the attributes, so the calls do not
  interfere with one another.
- Tracers that integrate a scalar field (``integrate_along_fl_`` or ``max_along_fl_``) use process-wide
  ``mapfl`` state, so their traces run one at a time (each still uses OpenMP).

Tracer as Dictionary
--------------------

The :class:`~mapflpy.tracer.Tracer` class implements the :class:`~collections.abc.MutableMapping` interface,
allowing **Tracer** instances to behave like dictionaries. Under the hood,
the "mapfl.in" parameters are stored in a :class:`~collections.ChainMap` which contains a set of default
parameters, as well as any user-specified changes (or additions) to the parameters.

Every parameter, with its type, default and effect in MAPFL, is documented in :ref:`parameters`.

.. code-block:: python
   :linenos:

    from mapflpy.tracer import Tracer

    tracer = Tracer()
    current_params = dict(tracer)                 # get current parameters as a dictionary

    tracer['verbose_'] = True                     # set verbose_ parameter to True
    tracer.update(ds_min_=0.00001, ds_max_=10.1)  # update multiple parameters at once
    updated_params = dict(tracer)                 # get updated parameters as a dictionary

    tracer.clear()                                # reset parameters to defaults

The one exception to this is the magnetic field data itself, which should be set using the
:attr:`~mapflpy.tracer.Tracer.br`, :attr:`~mapflpy.tracer.Tracer.bt`, and
:attr:`~mapflpy.tracer.Tracer.bp` properties (or, alternatively, the
:meth:`~mapflpy.tracer.Tracer.load_fields` method).

.. code-block:: python
   :linenos:

   from mapflpy.tracer import Tracer
   from psi_io import read_hdf_by_value

   # load magnetic field data from HDF files
   # read_hdf_by_value returns the data array followed by any scale arrays
   # e.g. values, r_scale, t_scale, p_scale
   br, *br_scales = read_hdf_by_value("br_file.h5")
   bt, *bt_scales = read_hdf_by_value("bt_file.h5")
   bp = "bp_file.h5"

   tracer = Tracer()
   tracer.br = br, *br_scales
   tracer.bt = bt, *bt_scales
   tracer.bp = bp  # can be a filepath

Tracing Fieldlines
------------------

Once a :class:`~mapflpy.tracer.Tracer` instance has been created, and the magnetic field data has
been set, field lines can be traced using the :meth:`~mapflpy.tracer.Tracer.trace` method.

.. note::
   *Changes made to the input params or magnetic field data are pushed to the Fortran tracer by*
   :meth:`~mapflpy.tracer.Tracer.trace` *itself, so calling* :meth:`~mapflpy.tracer.Tracer.run`
   *first is optional.* Only what changed is pushed: the field is copied again when a field array (or
   its scales, ``cubic_``, ``domain_r_min_``, ``domain_r_max_`` or ``verbose_``) was replaced, and the
   step parameters and scalar field when they changed. Changing the tracing direction pushes nothing.

   The current "staleness" of the tracer instance can be checked using
   the :attr:`~mapflpy.tracer.Tracer.stale` property *i.e.* whether there have been
   any changes to the input parameters or magnetic field data since the last time the
   last :meth:`~mapflpy.tracer.Tracer.run` method was called.

   An explicit :meth:`~mapflpy.tracer.Tracer.run` always pushes everything again. Call it after
   editing a stored field array in place, since arrays are compared by identity. File-driven modes
   (mesh, slice, and other output files) run when their inputs change or on an explicit
   :meth:`~mapflpy.tracer.Tracer.run`, not on every implicit trace.

.. code-block:: python
   :linenos:

   from mapflpy.tracer import Tracer

   tracer = Tracer("br_file.h5", "bt_file.h5", "bp_file.h5")
   print(tracer.stale)         # True, since nothing has been run yet
   tracer.run()                # push the fields and parameters (needs all three fields)
   print(tracer.stale)         # False, since tracer is up-to-date
   tracer['ds_min_'] = 0.0001  # change a parameter
   print(tracer.stale)         # True, since a parameter has changed

.. note::
   If :meth:`~mapflpy.tracer.Tracer.trace` is called while the tracer is stale, the changed state is
   pushed automatically (see above). :attr:`~mapflpy.tracer.Tracer.stale` stays ``True`` until
   :meth:`~mapflpy.tracer.Tracer.run` is called.

.. code-block:: python
   :linenos:

   from mapflpy.tracer import Tracer
   import numpy as np

   lps = [
       np.full(10, 1.01),              # r launch points [R_sun]
       np.linspace(0, np.pi, 10),      # theta launch points [rad]
       np.zeros(10)                    # phi launch points [rad]
   ]

   tracer = Tracer()
   tracer.load_fields( ... )            # load magnetic field data
   tracer.trace(lps, buffer_size=1000)  # pushes any changed state first

   tracer.buffer_size = 1000            # or set the default for later calls
   tracer.trace(lps)

The direction of a trace can be chosen per call with :meth:`~mapflpy.tracer.Tracer.trace_fwd`
(forward), :meth:`~mapflpy.tracer.Tracer.trace_bwd` (backward) and
:meth:`~mapflpy.tracer.Tracer.trace_fbwd` (both directions, combined into one
:class:`~mapflpy.globals.Traces` object).

.. code-block:: python
   :linenos:

   from mapflpy.tracer import Tracer

   tracer = Tracer()
   lps = [ ... ]                           # launch points
   tracer.load_fields( ... )               # load magnetic field data
   fwd_traces = tracer.trace_fwd(lps)
   bwd_traces = tracer.trace_bwd(lps)
   combined = tracer.trace_fbwd(lps)       # forward and backward, correctly ordered

Plain :meth:`~mapflpy.tracer.Tracer.trace` follows the direction stored on the tracer, which is set
with :meth:`~mapflpy.tracer.Tracer.set_tracing_direction` using either ``'f'`` (forward) or ``'b'``
(backward). Two traces made this way can be joined with
:func:`~mapflpy.utils.combine_fwd_bwd_traces`.

.. code-block:: python
   :linenos:

   from mapflpy.utils import combine_fwd_bwd_traces

   tracer.set_tracing_direction('f')       # set to forward tracing
   fwd_traces = tracer.trace(lps)
   tracer.set_tracing_direction('b')       # set to backward tracing
   bwd_traces = tracer.trace(lps)

   # combine the two traces into one, correctly ordered
   combined = combine_fwd_bwd_traces(fwd_traces, bwd_traces)

Example of iterating through a series of states within a time-dependent run:

.. code-block:: python
   :linenos:

   from mapflpy.tracer import Tracer
   import numpy as np

   traces =[]
   states = range(10, 20)

   lps = [
       np.full(10, 1.01),              # r launch points [R_sun]
       np.linspace(0, np.pi, 10),      # theta launch points [rad]
       np.zeros(10)                    # phi launch points [rad]
   ]

   tracer = Tracer()
   for state in states:
       tracer.load_fields(
           br=f"br_0000{state}.h5",
           bt=f"bt_0000{state}.h5",
           bp=f"bp_0000{state}.h5"
       )
       traces.append(tracer.trace(lps, buffer_size=1000))  # pushes the new fields first

The result of :meth:`~mapflpy.tracer.Tracer.trace` is a :class:`~mapflpy.globals.Traces` object –
a named-tuple-like container for the traced fieldlines. This structure contains the following attributes:

- ``geometry`` : an **N x 3 x M** array of the traced fieldline coordinates, *i.e.* the
  radial-theta-phi coordinates of the traces where **N** is the buffer size, and **M** is
  the number of fieldlines. *(Note, to preserve a homogeneous array, field lines shorter
  than **N** are NaN padded).*
- ``start_pos`` : a **3 x M** array of the starting positions of each fieldline.
- ``end_pos`` : a **3 x M** array of the ending positions of each fieldline.
- ``traced_to_boundary`` : a boolean array of length **M** indicating whether each fieldline
  traced to a boundary (True) or stopped before reaching one (False), for example because the
  buffer was too small.
- ``integral`` : an array of length **M** with the integral along each fieldline. By default this
  is the fieldline length; ``integrate_along_fl_``, ``scalar_input_file_``,
  ``weight_integral_by_area_`` and ``max_along_fl_`` change what is integrated.

Using Scripts
-------------

Several scripts are provided in the :mod:`~mapflpy.scripts` module. These standalone functions
are used to perform common "one-off" tracing tasks (similar, in many respects, to how ``mapfl``
itself is used from the command line).

Any additional keyword arguments (see function signature) provided within the calls
to these scripts are passed to the instantiation of the :class:`~mapflpy.tracer.Tracer` class,
*i.e.* arguments used to set the mapfl parameters (or ``num_threads``).

.. note::
   The ``timeout`` and ``context`` options were used by the multiprocessing tracer and were
   removed in 2.0.0. They are no longer named parameters; if passed by keyword, they reach
   :class:`~mapflpy.tracer.Tracer` as unrecognized parameters and are ignored.

.. code-block:: python
   :linenos:

   from mapflpy.scripts import run_forward_tracing

   lps = [...]
   bfiles = {
       'br': 'br_file.h5',
       'bt': 'bt_file.h5',
       'bp': 'bp_file.h5'
   }
   traces = run_forward_tracing(
       **bfiles,
       launch_points=lps,  # <-- passed to trace() method
       buffer_size=1000,   # <-- passed to trace() method
       domain_r_max_=100   # <-- example of passing mapfl parameter
   )

or

.. code-block:: python
   :linenos:

   from mapflpy.scripts import run_fwdbwd_tracing

   lps = [ ... ]
   bfiles = {
       'br': 'br_file.h5',
       'bt': 'bt_file.h5',
       'bp': 'bp_file.h5'
   }
   traces = run_fwdbwd_tracing(
       **bfiles,
       launch_points=lps,  # <-- passed to trace() method
       buffer_size=1000,   # <-- passed to trace() method
   )

To map the end points of field lines launched from a phi, theta grid at constant radius, use
:func:`~mapflpy.scripts.map_pt_forward` or :func:`~mapflpy.scripts.map_pt_backward`. Each creates one
:class:`~mapflpy.tracer.Tracer` and traces the whole grid in a single multi-threaded call (``nproc``
sets the number of OpenMP threads).

This module also contains a script for performing interdomain tracing between
two different magnetic field domains (*e.g.* coronal to heliospheric). A more
comprehensive explanation of the function signature can be found in the documentation
for :func:`~mapflpy.scripts.inter_domain_tracing`.

A few general notes about this function:

- requires 6 magnetic field files: 3 for the inner domain, and 3 for the outer domain.
- the ``r_interface`` parameter must be specified to indicate the radial location of the
  recross boundary between the two domains.
- the ``helio_shift`` parameter can be used to account for the longitudinal shift angle
  between the heliospheric domain and the coronal domain.

.. code-block:: python
   :linenos:

   from mapflpy.scripts import inter_domain_tracing
   from math import pi
   lps = [ ... ]
   coronal_bfiles = {
       'br_cor': 'br_coronal.h5',
       'bt_cor': 'bt_coronal.h5',
       'bp_cor': 'bp_coronal.h5'
   }
   heliospheric_bfiles = {
       'br_hel': 'br_helio.h5',
       'bt_hel': 'bt_helio.h5',
       'bp_hel': 'bp_helio.h5'
   }
   traces = inter_domain_tracing(
       **coronal_bfiles,
       **heliospheric_bfiles,
       launch_points=lps,
       r_interface=30.0,         # <-- radial location of domain interface [R_sun]
       helio_shift=pi/6,         # <-- longitudinal shift between domains [rad]
       rtol=1e-6,                # <-- relative tolerance used to determine when
                                 #     a fieldline has crossed the interface boundary
   )

Utilities
---------

A few utility functions are provided in the :mod:`~mapflpy.utils` module.
:func:`~mapflpy.utils.get_fieldline_endpoints`, :func:`~mapflpy.utils.get_fieldline_npoints`,
and :func:`~mapflpy.utils.trim_fieldline_nan_buffer` can be used on raw fieldline geometry
(numpy arrays) or on :class:`~mapflpy.globals.Traces` objects to extract information about the
traced field lines, or (in the case of :func:`~mapflpy.utils.trim_fieldline_nan_buffer`)
to remove the NaN padding from field lines – returning a list of heterogeneously sized
field lines.

Lastly, :func:`~mapflpy.utils.get_fieldline_polarity` can be used to determine and classify
field lines as:

+-------------------+---------------+------------------------------------------------------------+
| Enum Value        | Integer Value | Description                                                |
+===================+===============+============================================================+
| :data:`R0_R1_NEG` | -2            | Open field line with negative polarity at inner boundary   |
+-------------------+---------------+------------------------------------------------------------+
| :data:`R0_R0`     | -1            | Closed field line                                          |
+-------------------+---------------+------------------------------------------------------------+
| :data:`ERROR`     | 0             | Field line that failed to resolve within the buffer size   |
+-------------------+---------------+------------------------------------------------------------+
| :data:`R1_R1`     | 1             | Disconnected field line                                    |
+-------------------+---------------+------------------------------------------------------------+
| :data:`R0_R1_POS` | 2             | Open field line with positive polarity at inner boundary   |
+-------------------+---------------+------------------------------------------------------------+

The result of this function is an array of type :class:`~mapflpy.globals.Polarity` (an :py:class:`~enum.IntEnum` class)
which provides a mapping between integer codes and string labels for each fieldline.
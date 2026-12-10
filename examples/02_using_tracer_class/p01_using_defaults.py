"""
Using Tracer Defaults
=====================

Perform simple tracing using the Tracer class.

This example demonstrates how to use the :class:`~mapflpy.tracer.Tracer` class to perform
forward tracing of magnetic field lines from a set of default starting points.

.. attention::
    Any number of :class:`~mapflpy.tracer.Tracer` objects can exist in one process at the same time,
    each with its own fields and parameters (see :ref:`sphx_glr_gallery_02_using_tracer_class_p05_multiple_tracers.py`).
    Use the class as a context manager (``with Tracer(...) as tracer:``) or call
    :meth:`~mapflpy.tracer.Tracer.close` to release a tracer's Fortran memory when you are done with it.
"""
# sphinx_gallery_start_ignore
import os
if 'SPHINX_GALLERY_BUILD' not in os.environ:
    import matplotlib
    matplotlib.use('TkAgg')
# sphinx_gallery_end_ignore

import matplotlib.pyplot as plt

from mapflpy.tracer import Tracer
from mapflpy.utils import plot_traces
from psi_data import fetch_mas_data

# %%
# Load in the magnetic field files
#
# The :func:`~psi_data.fetch_mas_data` function returns a named tuple of file paths
# corresponding to the radial, theta, and phi components of the magnetic field data
# (with fields like ``cor_br``, ``cor_bt``, ``cor_bp``).

magnetic_field_files = fetch_mas_data(domains="cor", variables="br,bt,bp")

# %%
# The :class:`~mapflpy.tracer.Tracer` class can be instantiated directly with the magnetic
# field file paths (along with any additional "mapfl params" as keyword arguments).
#
# For now, the default ``mapfl`` configuration is used *i.e.*
# :data:`~mapflpy.globals.DEFAULT_PARAMS`.

tracer = Tracer(*magnetic_field_files)

# %%
# Each :class:`~mapflpy.tracer.Tracer` owns an independent Fortran tracer, so a second instance
# can be created while the first one is still in scope. When a tracer is no longer needed,
# :meth:`~mapflpy.tracer.Tracer.close` releases its Fortran memory.

tracer2 = Tracer()
tracer2.close()

# %%
# The :meth:`~mapflpy.tracer.Tracer.trace_fwd` method sets the tracing direction and
# performs forward tracing of magnetic field lines from a set of default launch points.

traces = tracer.trace_fwd()

# %%
# The shape of the resulting traces geometry is an **M x 3 x N** array, where **M** is the
# field line length (*i.e.* the ``buffer_size``), **N** is the number of launch points
# (here 128), and the second dimension corresponds to the radial-theta-phi coordinates.
#
# The utility functions provided in :mod:`~mapflpy.utils` are designed to work with this
# contiguous memory layout for efficient processing and visualization.

# %%
# Plot traces using the :func:`~mapflpy.utils.plot_traces` utility function and adjust
# the field of view to be 4 Solar Radii in each direction

ax = plt.figure().add_subplot(projection='3d')
plot_traces(traces, ax=ax)

FOV = 4.0  # Rsun
for dim in 'xyz':
    getattr(ax, f'set_{dim}lim3d')((-FOV, FOV))
ax.set_box_aspect([1, 1, 1])

plt.show()
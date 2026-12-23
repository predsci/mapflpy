"""
Multiple Tracers and Threads
============================

Hold several Tracer objects at once, and trace with OpenMP and Python threads.

This example demonstrates that any number of :class:`~mapflpy.tracer.Tracer` objects (here, one for
the coronal and one for the heliospheric domain) can be alive in the same process, each with its own
magnetic field. It also shows the ``num_threads`` option, and how different tracers can be driven
from different Python threads.

.. attention::
    Different :class:`~mapflpy.tracer.Tracer` instances can be used from different threads freely.
    One instance must not be reconfigured (parameters, fields, :meth:`~mapflpy.tracer.Tracer.run`,
    :meth:`~mapflpy.tracer.Tracer.close`) while another thread is tracing with it.
"""
# sphinx_gallery_start_ignore
import os
if 'SPHINX_GALLERY_BUILD' not in os.environ:
    import matplotlib
    matplotlib.use('TkAgg')
# sphinx_gallery_end_ignore

from concurrent.futures import ThreadPoolExecutor

import matplotlib.pyplot as plt
import numpy as np

from mapflpy.tracer import Tracer
from mapflpy.utils import plot_traces, fetch_default_launch_points
from psi_data import fetch_mas_data

# %%
# Load in the magnetic field files of both domains
#
# The :func:`~psi_data.fetch_mas_data` function returns a named tuple of file paths
# corresponding to the radial, theta, and phi components of the magnetic field data.

cor_files = fetch_mas_data(domains="cor", variables="br,bt,bp")
hel_files = fetch_mas_data(domains="hel", variables="br,bt,bp")

# %%
# Create two tracers that are alive at the same time. Each owns an independent Fortran tracer, so
# they do not interfere with one another. The ``num_threads`` keyword sets the number of OpenMP
# threads one trace call uses (the default, ``None``, uses all cores). The traces do not depend
# on it.

tracer_cor = Tracer(*cor_files, num_threads=2)
tracer_hel = Tracer(*hel_files, num_threads=2)
print(tracer_cor.num_threads, tracer_hel.num_threads, tracer_cor.mapfl_id != tracer_hel.mapfl_id)

# %%
# Trace from the corona with one tracer, then from the heliosphere with the other.
# Each call traces all of its launch points at once.

cor_launch_points = fetch_default_launch_points(n=64, r=1.01)
hel_launch_points = fetch_default_launch_points(n=64, r=50.0)

traces_cor = tracer_cor.trace_fwd(cor_launch_points)
traces_hel = tracer_hel.trace_bwd(hel_launch_points)

# %%
# ``num_threads`` and ``buffer_size`` are attributes of the tracer, and either can be passed to a
# single trace call instead. A value passed to a call applies to that call only and leaves the
# attribute unchanged.

short_traces = tracer_cor.trace_fwd(cor_launch_points, buffer_size=500, num_threads=1)
print(short_traces.geometry.shape, tracer_cor.buffer_size, tracer_cor.num_threads)

# %%
# Different tracers can also be driven from different Python threads. Each trace call
# releases the GIL while it runs, so the two calls overlap. When several Python threads trace
# at once, a small ``num_threads`` per tracer avoids oversubscribing the cores.

with ThreadPoolExecutor(max_workers=2) as pool:
    future_cor = pool.submit(tracer_cor.trace_fwd, cor_launch_points)
    future_hel = pool.submit(tracer_hel.trace_bwd, hel_launch_points)
    threaded_cor = future_cor.result()
    threaded_hel = future_hel.result()

print(np.array_equal(threaded_cor.geometry, traces_cor.geometry, equal_nan=True),
      np.array_equal(threaded_hel.geometry, traces_hel.geometry, equal_nan=True))

# %%
# The tracers are no longer needed, so release their Fortran memory. (Using a tracer as a
# context manager, ``with Tracer(...) as tracer:``, does this when the block ends.)

tracer_cor.close()
tracer_hel.close()

# %%
# Plot the coronal traces (blue) and the heliospheric traces (red) together, with a field of view
# of 60 Solar Radii in each direction.

FOV = 60.0  # Rsun

ax = plt.figure().add_subplot(projection='3d')
plot_traces(traces_cor, ax=ax, color='b')
plot_traces(traces_hel, ax=ax, color='r')

for dim in 'xyz':
    getattr(ax, f'set_{dim}lim3d')((-FOV, FOV))
ax.set_box_aspect([1, 1, 1])

plt.show()

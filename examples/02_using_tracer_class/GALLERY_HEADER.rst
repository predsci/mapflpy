Using the Tracer Class
======================

If you need more control over the tracing process, you can use the :class:`~mapflpy.tracer.Tracer`
class directly. Every :class:`~mapflpy.tracer.Tracer` owns an independent Fortran tracer, so any number
of instances (each with its own magnetic field and ``mapfl`` parameters) can exist in the same process
at the same time, and they can be used from different Python threads.

One :meth:`~mapflpy.tracer._Tracer.trace` call traces all launch points at once, in parallel with OpenMP
and with the Python GIL released. The ``num_threads`` keyword sets how many OpenMP threads one trace call
uses (the default is all cores). Use a ``with`` block (or :meth:`~mapflpy.tracer.Tracer.close`) to release
a tracer's Fortran memory when you are done with it.

The :class:`~mapflpy.tracer.TracerMP` class, which spawns one subprocess per instance, is deprecated: it
is no longer needed to hold several tracers or to trace on several cores.

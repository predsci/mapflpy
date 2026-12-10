Using the TracerMP Class
========================

.. deprecated:: 1.4.0
    The :class:`~mapflpy.tracer.TracerMP` class is deprecated and emits a :py:class:`DeprecationWarning`
    when created. Use :class:`~mapflpy.tracer.Tracer`, which supports any number of instances in one
    process and OpenMP threading (see :ref:`sphx_glr_gallery_02_using_tracer_class_p05_multiple_tracers.py`).
    The examples below still run, and are kept for users of the old interface.

The :class:`~mapflpy.tracer.TracerMP` class is a multi-processing, thread-safe variant of the
:class:`~mapflpy.tracer.Tracer` class. It enables users to create multiple (distinct) instances of the
:mod:`mapflpy_fortran` object in separate processes, allowing for concurrent tracing operations
across multiple threads. the :class:`~mapflpy.tracer.TracerMP` branches new instances of the
:mod:`mapflpy_fortran` object into discrete processes and communicates with these instances through
python's :py:func:`~multiprocessing.Pipe` protocol.

The :py:func:`~multiprocessing.Pipe` protocol requires that
the :py:class:`multiprocessing.connection.Connection` is properly opened and closed to
avoid resource leaks. Therefore, it is recommended to use the :class:`~mapflpy.tracer.TracerMP`
class within a context manager (the ``with`` statement) to ensure that resources are
properly managed (or, alternatively, one can explicitly open and close the connection using the
:meth:`~mapflpy.tracer.TracerMP.connect` and :meth:`~mapflpy.tracer.TracerMP.disconnect` methods).
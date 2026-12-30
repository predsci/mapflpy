.. _openmp:

OpenMP Runtimes on macOS
========================

``mapflpy`` traces in parallel with OpenMP, so its compiled extension needs an OpenMP runtime
library. On macOS that library is LLVM's ``libomp``, and the wheels bundle a copy of it.


The Conflict
------------

Many packages use ``libomp`` on macOS, and some bring their own copy of it. ``libomp`` does not
allow a second copy of itself in one process. When it finds one, it stops the interpreter with::

    OMP: Error #15: Initializing libomp.dylib, but found libomp.dylib already initialized.

Turning the check off with ``KMP_DUPLICATE_LIB_OK=TRUE`` is not a fix: the trace can then crash or
hang.


What 2.0.1 Does
---------------

The extension asks for ``@rpath/libomp.dylib``. If a library with that name is already loaded, as
``conda``'s ``libomp`` is, the extension reuses it. Otherwise it uses the copy bundled in the wheel.

A package that carries its own ``libomp`` under another name is not covered: the process then holds
two copies.


Compatibility
-------------

Measured on macOS 27.2, Apple silicon, Python 3.13. "Both orders" means the trace ran before and
after the other package did parallel work. LightGBM imports scikit-learn when it is installed, and
scikit-learn sets ``KMP_DUPLICATE_LIB_OK=True``, which turns the abort into a crash or hang.

.. list-table::
   :header-rows: 1
   :widths: 40 20 40

   * - In the same process
     - 2.0.0
     - 2.0.1
   * - conda-forge numpy 2.5.5 (OpenMP OpenBLAS), ``mapflpy`` from pip
     - aborts
     - works
   * - conda-forge PyTorch 2.15.0, ``mapflpy`` from pip
     - aborts
     - works, both orders
   * - PyTorch 2.16.0 from pip
     - aborts
     - aborts
   * - FAISS (``faiss-cpu`` 1.16.1) from pip
     - aborts
     - aborts
   * - LightGBM 4.7.0 from pip, without scikit-learn
     - aborts
     - aborts when LightGBM runs first; works when ``mapflpy`` traces first
   * - LightGBM 4.7.0 from pip, with scikit-learn installed
     - crashes or hangs
     - crashes when LightGBM runs first; works when ``mapflpy`` traces first
   * - XGBoost 3.5.0 from pip
     - works
     - works
   * - scikit-learn 1.10.0 from pip
     - works
     - works


What to Do
----------

In a ``conda`` environment, install the other package from ``conda-forge`` instead of with ``pip``,
so that all packages share one ``libomp``. This was measured for PyTorch only. In an environment
that uses only ``pip``, run the other package in a separate process.


Conflicts Between Other Packages
--------------------------------

Some packages conflict with each other whether or not ``mapflpy`` is loaded. On the machine above,
PyTorch and FAISS, both from pip, stopped with ``OMP: Error #15``, and PyTorch with LightGBM, both
from pip, hung. ``mapflpy`` cannot prevent this.

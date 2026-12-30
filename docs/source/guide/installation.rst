.. _installation:

Installation
============

.. attention::

    We highly recommend using a virtual environment to manage your Python packages and avoid conflicts with other
    projects. For the best results, we recommend using ``conda`` – *via* Miniforge (preferred), Miniconda, or Anaconda
    – to create and manage your virtual environments.

To get started with **mapflpy**, you can install it directly from PyPI:

.. code-block:: bash

    pip install mapflpy

.. note::

    On macOS, some packages installed with ``pip`` cannot be used in the same process as
    ``mapflpy``. In a ``conda`` environment, installing them from ``conda-forge`` can avoid this (see
    :ref:`openmp`).


Required Dependencies
----------------------
- `Python >= 3.10 <https://www.python.org/>`_
- `numpy <https://numpy.org/>`_
- `psi-io <https://pypi.org/project/psi-io/>`_

Optional Dependencies
----------------------
- `matplotlib <https://matplotlib.org/>`_
- `psi-data-utils <https://pypi.org/project/psi-data-utils/>`_

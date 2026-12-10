"""Fixtures shared by the multi-instance, thread-safety and validation tests of ``Tracer``."""
from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray
from psi_io import wrhdf_3d
import pytest

from tests.utils import _BASE_MESH_PARAMS, dipole_field

FieldTuple = tuple[NDArray, NDArray, NDArray, NDArray, NDArray, NDArray]


class CallLog:
    """
    Wrap the compiled ``mapfl`` module and record the name of every routine called.

    Parameters
    ----------
    module : Any
        The wrapped module.

    Attributes
    ----------
    calls : list[str]
        Routine names in call order.
    """

    def __init__(self, module: Any) -> None:
        self._module = module
        self.calls: list[str] = []

    def __getattr__(self, name: str) -> Callable[..., Any]:
        attr = getattr(self._module, name)
        if not callable(attr):
            return attr

        def logged(*args: Any, **kwargs: Any) -> Any:
            self.calls.append(name)
            return attr(*args, **kwargs)

        return logged


@pytest.fixture(scope="session")
def coarse_fields() -> FieldTuple:
    """Return a coarse dipole field (pointing at latitude 45) as ``(br, bt, bp, r, t, p)``."""
    return dipole_field(**{**_BASE_MESH_PARAMS, "resfac": 0.5})


@pytest.fixture(scope="session")
def tilted_fields() -> FieldTuple:
    """Return a coarse dipole field pointing at latitude -60 and longitude 40."""
    return dipole_field(**{**_BASE_MESH_PARAMS, "resfac": 0.5, "lat": -60.0, "lon": 40.0})


@pytest.fixture(scope="session")
def lps() -> NDArray:
    """Return a ``(3, N)`` grid of launch points at two radii."""
    mesh = np.meshgrid(np.array([2.0, 6.0]), np.linspace(0.2, 3.0, 4), np.linspace(0, 6, 6),
                       indexing="ij")
    return np.stack([m.ravel() for m in mesh])


@pytest.fixture
def make_tracer(Tracer: type) -> Callable[..., Any]:
    """
    Return a factory for tracers that closes everything it created.

    Parameters
    ----------
    Tracer : type
        The :class:`~mapflpy.tracer.Tracer` class.

    Returns
    -------
    Callable
        ``make(fields, **params)`` returns a :class:`~mapflpy.tracer.Tracer` with ``fields`` loaded.
    """
    created: list[Any] = []

    def make(fields: FieldTuple, *, num_threads: int | None = 2, **params: Any) -> Any:
        br, bt, bp, r, t, p = fields
        tracer = Tracer(num_threads=num_threads, **params)
        tracer.load_fields((br, r, t, p), (bt, r, t, p), (bp, r, t, p))
        created.append(tracer)
        return tracer

    yield make
    for tracer in created:
        tracer.close()


@pytest.fixture
def scalar_files(tmp_path: Path, coarse_fields: FieldTuple) -> tuple[Path, Path]:
    """Write two constant scalar fields (2.0 and 3.0) on the grid of ``coarse_fields``."""
    br, _, _, r, t, p = coarse_fields
    paths = (tmp_path / "twos.h5", tmp_path / "threes.h5")
    for path, value in zip(paths, (2.0, 3.0)):
        wrhdf_3d(str(path), r, t, p, np.full_like(br, value))
    return paths

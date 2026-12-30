"""Tests for ``tools/relink_libomp.py``, which relinks ``libomp`` in repaired macOS wheels."""

from __future__ import annotations

import base64
import csv
import hashlib
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
from types import ModuleType
import zipfile

import pytest

_ROOT = Path(__file__).resolve().parents[2]
_LIBOMP = "mapflpy/.dylibs/libomp.dylib"
_EXTENSION = "mapflpy/fortran/mapflpy_fortran.so"
_RECORD = "mapflpy-0.0.0.dist-info/RECORD"

pytestmark = pytest.mark.skipif(sys.platform != "darwin", reason="Mach-O tools are macOS only")


def _load_module() -> ModuleType:
    """
    Import ``tools/relink_libomp.py`` by path.

    Returns
    -------
    out : ModuleType
        The imported module.
    """
    spec = importlib.util.spec_from_file_location(
        "relink_libomp", _ROOT / "tools" / "relink_libomp.py",
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _output(*command: str) -> str:
    """
    Run a command that must succeed.

    Parameters
    ----------
    *command : str
        The program and its arguments.

    Returns
    -------
    out : str
        The standard output of the program.
    """
    return subprocess.run(command, capture_output=True, text=True, check=True).stdout


def _write_wheel(path: Path, files: dict[str, bytes]) -> Path:
    """
    Write a minimal wheel with a ``RECORD`` of the given files.

    Parameters
    ----------
    path : Path
        The wheel to write.
    files : dict[str, bytes]
        The file contents, keyed by archive name.

    Returns
    -------
    out : Path
        The written wheel.
    """
    rows = []
    for name, data in files.items():
        digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
        rows.append(f"{name},sha256={digest},{len(data)}\n")
    rows.append(f"{_RECORD},,\n")
    with zipfile.ZipFile(path, "w") as wheel:
        for name, data in files.items():
            wheel.writestr(name, data)
        wheel.writestr(_RECORD, "".join(rows))
    return path


@pytest.fixture
def delocated_wheel(tmp_path: Path) -> Path:
    """Build a wheel whose extension loads a bundled ``libomp`` as ``delocate-wheel`` leaves it."""
    compiler = shutil.which("cc")
    if compiler is None:
        pytest.skip("no C compiler")

    libomp = tmp_path / _LIBOMP
    extension = tmp_path / _EXTENSION
    libomp.parent.mkdir(parents=True)
    extension.parent.mkdir(parents=True)
    (tmp_path / "omp.c").write_text("int omp_stub(void) { return 1; }\n", encoding="utf-8")
    (tmp_path / "ext.c").write_text(
        "int omp_stub(void);\nint ext(void) { return omp_stub(); }\n", encoding="utf-8",
    )

    _output(
        compiler,
        "-dynamiclib",
        str(tmp_path / "omp.c"),
        "-install_name",
        "@loader_path/../.dylibs/libomp.dylib",
        "-o",
        str(libomp),
    )
    _output(
        compiler,
        "-dynamiclib",
        str(tmp_path / "ext.c"),
        str(libomp),
        "-Wl,-headerpad_max_install_names",
        "-o",
        str(extension),
    )
    _output("install_name_tool", "-id", "/DLC/mapflpy/.dylibs/libomp.dylib", str(libomp))

    files = {_LIBOMP: libomp.read_bytes(), _EXTENSION: extension.read_bytes()}
    return _write_wheel(tmp_path / "mapflpy-0.0.0-py3-none-any.whl", files)


def _extract(wheel: Path, directory: Path) -> Path:
    """
    Extract a wheel.

    Parameters
    ----------
    wheel : Path
        The wheel to extract.
    directory : Path
        Where to extract it.

    Returns
    -------
    out : Path
        The directory.
    """
    with zipfile.ZipFile(wheel) as archive:
        archive.extractall(directory)
    return directory


def test_relink_changes_the_reference_and_the_id(delocated_wheel: Path, tmp_path: Path) -> None:
    """The extension asks for ``@rpath/libomp.dylib`` and can find the bundled copy."""
    changed = _load_module().relink_wheel(delocated_wheel)

    out = _extract(delocated_wheel, tmp_path / "out")
    assert changed == [_LIBOMP, _EXTENSION]
    references = _output("otool", "-L", str(out / _EXTENSION))
    assert "@rpath/libomp.dylib" in references
    assert "@loader_path/../.dylibs/libomp.dylib" not in references
    assert _output("otool", "-D", str(out / _LIBOMP)).split()[-1] == "@rpath/libomp.dylib"
    assert "path @loader_path/../.dylibs " in _output("otool", "-l", str(out / _EXTENSION))


def test_relinked_wheel_has_a_valid_record(delocated_wheel: Path) -> None:
    """Every hashed ``RECORD`` entry matches the file in the rewritten wheel."""
    _load_module().relink_wheel(delocated_wheel)

    with zipfile.ZipFile(delocated_wheel) as wheel:
        rows = list(csv.reader(wheel.read(_RECORD).decode().splitlines()))
        hashed = [row for row in rows if row[1]]
        assert {row[0] for row in hashed} == {_LIBOMP, _EXTENSION}
        for name, recorded, size in hashed:
            data = wheel.read(name)
            digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
            assert recorded == f"sha256={digest}"
            assert int(size) == len(data)


def test_relinked_files_are_signed(delocated_wheel: Path, tmp_path: Path) -> None:
    """Each changed file carries a valid ad hoc signature."""
    changed = _load_module().relink_wheel(delocated_wheel)

    out = _extract(delocated_wheel, tmp_path / "out")
    for name in changed:
        _output("codesign", "--verify", str(out / name))


def test_wheel_without_bundled_libomp_raises(tmp_path: Path) -> None:
    """A wheel that bundles no ``libomp`` is reported and left as it was."""
    wheel = _write_wheel(tmp_path / "mapflpy-0.0.0-py3-none-any.whl", {"mapflpy/__init__.py": b""})
    before = wheel.read_bytes()

    with pytest.raises(ValueError, match=r"has no mapflpy/\.dylibs/libomp\.dylib"):
        _load_module().relink_wheel(wheel)
    assert wheel.read_bytes() == before

#!/usr/bin/env python3
"""
Relink the bundled OpenMP runtime of repaired macOS wheels.

``delocate-wheel`` gives the bundled ``libomp.dylib`` a private install name and loads it through
``@loader_path``, so a process that already holds another ``libomp`` (conda-forge numpy) loads a
second copy and aborts. After relinking, the wheel asks for ``@rpath/libomp.dylib``: dyld reuses a
loaded runtime with that name and otherwise falls back to the bundled copy.

Key interfaces are :func:`relink_wheel` and :func:`main`.

Examples
--------
.. code-block:: bash

    python tools/relink_libomp.py wheelhouse/mapflpy-*.whl
"""

from __future__ import annotations

import argparse
import base64
from collections.abc import Sequence
import csv
import hashlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

_BUNDLED_LIBOMP = "mapflpy/.dylibs/libomp.dylib"
"""Archive name of the OpenMP runtime that ``delocate-wheel`` bundles."""

_DELOCATED_REFERENCE = "@loader_path/../.dylibs/libomp.dylib"
"""Reference to the bundled runtime as ``delocate-wheel`` writes it."""

_RPATH_REFERENCE = "@rpath/libomp.dylib"
"""Reference, and install name, after relinking."""

_RPATH = "@loader_path/../.dylibs"
"""Search path that resolves ``_RPATH_REFERENCE`` to the bundled runtime."""

_MACHO_MAGIC = frozenset(
    {
        b"\xce\xfa\xed\xfe",
        b"\xcf\xfa\xed\xfe",
        b"\xca\xfe\xba\xbe",
        b"\xca\xfe\xba\xbf",
    },
)
"""First four bytes of thin and universal Mach-O files."""


def _run(*command: str) -> str:
    """
    Run a macOS binary tool.

    Parameters
    ----------
    *command : str
        The program and its arguments.

    Returns
    -------
    out : str
        The standard output of the program.

    Raises
    ------
    RuntimeError
        If the program exits with a non-zero status.
    """
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        msg = f"{' '.join(command)} failed: {result.stderr.strip()}"
        raise RuntimeError(msg)
    return result.stdout


def _references(path: Path) -> set[str]:
    """
    List the libraries a Mach-O file refers to.

    Parameters
    ----------
    path : Path
        The Mach-O file.

    Returns
    -------
    out : set[str]
        The install names listed by ``otool -L``.
    """
    lines = _run("otool", "-L", str(path)).splitlines()
    return {line.split(" (")[0].strip() for line in lines if line.startswith("\t")}


def _rpaths(path: Path) -> set[str]:
    """
    List the run path search paths of a Mach-O file.

    Parameters
    ----------
    path : Path
        The Mach-O file.

    Returns
    -------
    out : set[str]
        The paths of the ``LC_RPATH`` load commands.
    """
    lines = [line.strip() for line in _run("otool", "-l", str(path)).splitlines()]
    return {
        line.removeprefix("path ").rsplit(" (offset", 1)[0]
        for index, line in enumerate(lines)
        if line.startswith("path ") and "cmd LC_RPATH" in lines[max(index - 2, 0) : index]
    }


def _relink_files(archive: zipfile.ZipFile, directory: Path) -> dict[str, bytes]:
    """
    Relink and re-sign the Mach-O files of a wheel in a scratch directory.

    Parameters
    ----------
    archive : zipfile.ZipFile
        The open wheel.
    directory : Path
        An empty directory for the extracted files.

    Returns
    -------
    out : dict[str, bytes]
        The new contents of the changed files, keyed by archive name.

    Raises
    ------
    ValueError
        If the wheel has no bundled ``libomp.dylib`` or no file refers to it.
    """
    names = archive.namelist()
    if _BUNDLED_LIBOMP not in names:
        msg = f"{archive.filename} has no {_BUNDLED_LIBOMP}"
        raise ValueError(msg)

    referrers = {}
    for name in names:
        with archive.open(name) as member:
            if member.read(4) not in _MACHO_MAGIC:
                continue
        path = Path(archive.extract(name, directory))
        if _DELOCATED_REFERENCE in _references(path):
            referrers[name] = path
    if not referrers:
        msg = f"no file in {archive.filename} refers to {_DELOCATED_REFERENCE}"
        raise ValueError(msg)

    libomp = Path(archive.extract(_BUNDLED_LIBOMP, directory))
    _run("install_name_tool", "-id", _RPATH_REFERENCE, str(libomp))
    for path in referrers.values():
        arguments = ["-change", _DELOCATED_REFERENCE, _RPATH_REFERENCE]
        if _RPATH not in _rpaths(path):
            arguments += ["-add_rpath", _RPATH]
        _run("install_name_tool", *arguments, str(path))

    changed = {_BUNDLED_LIBOMP: libomp, **referrers}
    for path in changed.values():
        _run("codesign", "--force", "--sign", "-", str(path))
    return {name: path.read_bytes() for name, path in changed.items()}


def _updated_record(record: str, changed: dict[str, bytes]) -> str:
    """
    Recompute the ``RECORD`` rows of changed files.

    Parameters
    ----------
    record : str
        The contents of the wheel's ``RECORD`` file.
    changed : dict[str, bytes]
        The new contents of the changed files, keyed by archive name.

    Returns
    -------
    out : str
        The new contents of ``RECORD``.
    """
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    for row in csv.reader(io.StringIO(record)):
        if row and row[0] in changed:
            data = changed[row[0]]
            digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=")
            writer.writerow([row[0], f"sha256={digest.decode()}", len(data)])
        else:
            writer.writerow(row)
    return output.getvalue()


def relink_wheel(wheel: Path) -> list[str]:
    """
    Make a repaired macOS wheel share the OpenMP runtime of its environment.

    Parameters
    ----------
    wheel : Path
        A wheel written by ``delocate-wheel``. It is rewritten in place.

    Returns
    -------
    out : list[str]
        The archive names of the relinked and re-signed files, sorted.

    Raises
    ------
    ValueError
        If the wheel has no ``mapflpy/.dylibs/libomp.dylib`` or no file refers to it.
    RuntimeError
        If ``otool``, ``install_name_tool`` or ``codesign`` fails.

    Notes
    -----
    A second call on the same wheel raises ``ValueError``, because no file holds the
    ``delocate-wheel`` reference any more. A wheel that raises is left untouched.

    Examples
    --------
    >>> relink_wheel(Path("mapflpy-2.0.1-cp313-cp313-macosx_11_0_arm64.whl"))  # doctest: +SKIP
    ['mapflpy/.dylibs/libomp.dylib', 'mapflpy/fortran/mapflpy_fortran.cpython-313-darwin.so']
    """
    with tempfile.TemporaryDirectory(dir=wheel.parent) as scratch:
        rewritten = Path(scratch) / wheel.name
        with zipfile.ZipFile(wheel) as source:
            changed = _relink_files(source, Path(scratch) / "files")
            with zipfile.ZipFile(rewritten, "w", zipfile.ZIP_DEFLATED) as target:
                for info in source.infolist():
                    if info.filename in changed:
                        data = changed[info.filename]
                    elif info.filename.endswith(".dist-info/RECORD"):
                        data = _updated_record(source.read(info).decode(), changed).encode()
                    else:
                        data = source.read(info)
                    target.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED)
        rewritten.replace(wheel)
    return sorted(changed)


def main(argv: Sequence[str] | None = None) -> int:
    """
    Relink every wheel named on the command line.

    Parameters
    ----------
    argv : Sequence[str] | None, optional
        The command line arguments. Default is ``None``, which uses ``sys.argv``.

    Returns
    -------
    out : int
        The exit status, ``0`` on success and ``1`` on failure.

    Examples
    --------
    >>> main(["mapflpy-2.0.1-cp313-cp313-macosx_11_0_arm64.whl"])  # doctest: +SKIP
    0
    """
    parser = argparse.ArgumentParser(description="Relink libomp in repaired macOS wheels.")
    parser.add_argument("wheels", nargs="+", type=Path, metavar="WHEEL")
    for wheel in parser.parse_args(argv).wheels:
        try:
            changed = relink_wheel(wheel)
        except (OSError, RuntimeError, ValueError, zipfile.BadZipFile) as e:
            sys.stderr.write(f"relink_libomp: {e}\n")
            return 1
        sys.stdout.write(f"{wheel.name}: relinked {', '.join(changed)}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

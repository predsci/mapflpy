"""
Compare the tracing performance of mapflpy between git refs.

For each ref the tool makes a private copy of the repository at that commit (with the
``extern/MapFL`` submodule when the ref has one), builds a wheel, installs it into a private
folder and runs one fixed set of tracing jobs against that build. The timings of all refs are
printed side by side. Only committed code is measured: uncommitted changes are ignored.

Key interfaces
--------------
:func:`main`
    Command-line driver.
:func:`format_table`
    Render the timings of all refs as one table.
:func:`describe_identity`
    Report whether the traced end positions agree across refs.
:func:`lattice`
    Launch points on a sphere.

Examples
--------
Run from the repository root::

    python tools/compare_performance.py main HEAD --repeats 3
"""

from __future__ import annotations

import argparse
from collections.abc import Callable
from collections.abc import Mapping
from collections.abc import Sequence
from functools import partial
import gc
import inspect
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any
import warnings

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REFS = ("main", "HEAD")
SUBMODULE_PATH = "extern/MapFL"
CHECKED_ARRAYS = {
    "fwd_end_pos": "trace_fwd",
    "mp_end_pos": "TracerMP",
}


Recorder = Callable[[str, Callable[[], object]], None]
"""Callback that times a job under a name."""


class CompareError(RuntimeError):
    """A ref could not be resolved, copied, built or run."""


def _say(text: str = "") -> None:
    """
    Write one line to standard output.

    Parameters
    ----------
    text : str, optional
        The line to write. Default is the empty string.
    """
    sys.stdout.write(text + "\n")
    sys.stdout.flush()


def lattice(n: int, r: float) -> np.ndarray:
    """
    Return roughly uniform launch points on a sphere.

    Parameters
    ----------
    n : int
        Number of points.
    r : float
        Radius of the sphere.

    Returns
    -------
    out : np.ndarray
        Array of shape ``(3, n)`` holding ``(r, t, p)`` with colatitude ``t`` and longitude ``p``
        in radians.

    Notes
    -----
    The points follow a Fibonacci lattice.
    """
    i = np.arange(n) + 0.5
    t = np.arccos(1.0 - 2.0 * i / n)
    p = np.mod(np.pi * (1.0 + 5.0**0.5) * i, 2.0 * np.pi)
    return np.vstack([np.full(n, r), t, p])


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    """
    Parse the command line.

    Parameters
    ----------
    argv : Sequence[str] | None, optional
        Arguments without the program name. Default is ``None`` (use ``sys.argv``).

    Returns
    -------
    out : argparse.Namespace
        Attributes ``refs``, ``repeats``, ``inter_domain``, ``keep`` and the hidden ``run_jobs``.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Build each git ref, run one fixed set of tracing jobs on it and print the timings "
            "side by side. The first ref is the baseline. Only committed code is measured."
        ),
    )
    parser.add_argument("refs", nargs="*", metavar="REF", help="commit-ish; default: main HEAD")
    parser.add_argument("--repeats", type=int, default=3, help="timed calls per job (default 3)")
    parser.add_argument(
        "--inter-domain",
        action="store_true",
        help="also time inter_domain_tracing (fetches the heliospheric files)",
    )
    parser.add_argument("--keep", action="store_true", help="keep the temporary build folder")
    parser.add_argument("--run-jobs", metavar="OUT_DIR", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if not args.refs:
        args.refs = list(DEFAULT_REFS)
    if args.repeats < 1:
        parser.error("--repeats must be at least 1")
    return args


def _run(
    cmd: Sequence[object], cwd: Path | None = None, env: Mapping[str, str] | None = None,
) -> str:
    """
    Run a command and return its combined output.

    Parameters
    ----------
    cmd : Sequence[object]
        Command and arguments.
    cwd : Path | None, optional
        Working directory. Default is ``None``.
    env : Mapping[str, str] | None, optional
        Environment. Default is ``None`` (inherit).

    Returns
    -------
    out : str
        Standard output and standard error.

    Raises
    ------
    CompareError
        If the command fails; the message holds the tail of its output.
    """
    proc = subprocess.run(  # noqa: S603
        [str(c) for c in cmd],
        cwd=cwd,
        env=None if env is None else dict(env),
        capture_output=True,
        text=True,
        check=False,
    )
    output = proc.stdout + proc.stderr
    if proc.returncode != 0:
        tail = "\n".join(output.strip().splitlines()[-40:])
        msg = f"command failed ({proc.returncode}): {' '.join(str(c) for c in cmd)}\n{tail}"
        raise CompareError(msg)
    return output


def resolve_ref(ref: str, repo: Path = ROOT) -> str:
    """
    Resolve a commit-ish to a full SHA.

    Parameters
    ----------
    ref : str
        Tag, branch, SHA or ``HEAD``.
    repo : Path, optional
        Repository to resolve in. Default is the repository holding this tool.

    Returns
    -------
    out : str
        The commit SHA.

    Raises
    ------
    CompareError
        If the ref does not name a commit.
    """
    try:
        return _run(
            ["git", "-C", repo, "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}"],
        ).strip()
    except CompareError as e:
        msg = f"unknown ref: {ref}"
        raise CompareError(msg) from e


def copy_repository(sha: str, dest: Path, repo: Path = ROOT) -> None:
    """
    Make a private checkout of ``sha`` with its submodule, leaving ``repo`` untouched.

    Parameters
    ----------
    sha : str
        Commit to check out.
    dest : Path
        Folder to create.
    repo : Path, optional
        Source repository. Default is the repository holding this tool.

    Raises
    ------
    CompareError
        If a git command fails.

    Notes
    -----
    The copy is a local clone. The submodule, when the commit has one, is taken from the module
    folder of ``repo`` and only fetched from its public URL when that folder lacks the commit.
    """
    _run(["git", "clone", "--quiet", "--no-checkout", repo, dest])
    try:
        _run(["git", "-C", dest, "checkout", "--quiet", "--detach", sha])
    except CompareError:
        _run(["git", "-C", dest, "fetch", "--quiet", "origin", sha])
        _run(["git", "-C", dest, "checkout", "--quiet", "--detach", sha])
    if SUBMODULE_PATH not in _run(
        ["git", "-C", dest, "ls-tree", "-r", "-d", "HEAD", SUBMODULE_PATH],
    ):
        return
    key = f"submodule.{SUBMODULE_PATH}.url"
    _run(["git", "-C", dest, "submodule", "init", "--quiet"])
    local = Path(_run(["git", "-C", repo, "rev-parse", "--absolute-git-dir"]).strip())
    local = local / "modules" / SUBMODULE_PATH
    update = [
        "git",
        "-C",
        dest,
        "-c",
        "protocol.file.allow=always",
        "submodule",
        "update",
        "--quiet",
    ]
    if local.is_dir():
        original = _run(["git", "-C", dest, "config", key]).strip()
        _run(["git", "-C", dest, "config", key, local])
        try:
            _run(update)
        except CompareError:
            _run(["git", "-C", dest, "config", key, original])
            _run(update)
    else:
        _run(update)


def build_ref(sha: str, work: Path) -> Path:
    """
    Build and install one ref into a private folder.

    Parameters
    ----------
    sha : str
        Commit to build.
    work : Path
        Temporary folder that holds all builds.

    Returns
    -------
    out : Path
        Folder with the installed package, ready for ``PYTHONPATH``.

    Raises
    ------
    CompareError
        If the copy, the build or the installation fails.
    """
    stem = f"{len(list(work.iterdir()))}-{sha[:7]}"
    source = work / f"{stem}-src"
    wheels = work / f"{stem}-wheel"
    target = work / f"{stem}-site"
    copy_repository(sha, source)
    _run([sys.executable, "-m", "build", "--wheel", "--outdir", wheels, source])
    wheel = next(wheels.glob("*.whl"))
    _run(
        [sys.executable, "-m", "pip", "install", "--quiet", "--no-deps", "--target", target, wheel],
    )
    return target


def _best_of(fn: Callable[[], object], repeats: int) -> float:
    """
    Return the minimum wall time of ``fn`` after one warm-up call.

    Parameters
    ----------
    fn : Callable[[], object]
        The job.
    repeats : int
        Number of timed calls.

    Returns
    -------
    out : float
        Seconds.
    """
    fn()
    best = float("inf")
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t0)
    return best


def _dispose(tracer: object) -> None:
    """
    Release a tracer of any mapflpy version.

    Parameters
    ----------
    tracer : object
        A ``Tracer``; released with ``close()`` when it has one, else by dropping the reference.
    """
    close = getattr(tracer, "close", None)
    if close is not None:
        close()


def _jobs_warm_tracer(record: Recorder, tracer_cls: Any, cor: tuple[str, str, str]) -> np.ndarray:  # noqa: ANN401
    """
    Time the warm in-process ``Tracer`` jobs.

    Parameters
    ----------
    record : Recorder
        Callback that times a job under a name.
    tracer_cls : Any
        The ``Tracer`` class of the mapflpy under test (version-dependent, hence untyped).
    cor : tuple[str, str, str]
        The coronal ``br``, ``bt`` and ``bp`` file paths.

    Returns
    -------
    out : np.ndarray
        The ``trace_fwd`` end positions.
    """
    lps_4096 = lattice(4096, 1.01)
    lps_2048 = lattice(2048, 2.5)
    tracer = tracer_cls(*cor)
    end_pos = np.asarray(tracer.trace_fwd(lps_4096).end_pos)
    record("Tracer warm trace_fwd 4096", lambda: tracer.trace_fwd(lps_4096))
    record("Tracer warm trace_fbwd 2048", lambda: tracer.trace_fbwd(lps_2048))
    if "num_threads" in inspect.signature(tracer_cls.__init__).parameters:
        tracer.num_threads = 1
        record("Tracer warm trace_fwd 4096 (1 thread)", lambda: tracer.trace_fwd(lps_4096))
    _dispose(tracer)
    return end_pos


def _jobs_cold(
    record: Recorder,
    tracer_cls: Any,  # noqa: ANN401
    mp_cls: Any,  # noqa: ANN401
    cor: tuple[str, str, str],
) -> np.ndarray | None:
    """
    Time the ``Tracer`` cold-start job and, when the ref has ``TracerMP``, the ``TracerMP`` jobs.

    Parameters
    ----------
    record : Recorder
        Callback that times a job under a name.
    tracer_cls : Any
        The ``Tracer`` class of the mapflpy under test.
    mp_cls : Any
        The ``TracerMP`` class of the mapflpy under test, or ``None`` if it has none.
    cor : tuple[str, str, str]
        The coronal ``br``, ``bt`` and ``bp`` file paths.

    Returns
    -------
    out : np.ndarray | None
        The ``TracerMP`` ``trace_fwd`` end positions, or ``None`` if there is no ``TracerMP``.
    """
    lps_1024 = lattice(1024, 1.01)

    def cold_tracer() -> None:
        t = tracer_cls(*cor)
        t.trace_fwd(lps_1024)
        _dispose(t)
        gc.collect()

    record("Tracer cold start + trace_fwd 1024", cold_tracer)
    if mp_cls is None:
        return None

    def cold_mp() -> None:
        with mp_cls(*cor) as t:
            t.trace_fwd(lps_1024)

    record("TracerMP cold start + trace_fwd 1024", cold_mp)
    with mp_cls(*cor) as mp:
        end_pos = np.asarray(mp.trace_fwd(lps_1024).end_pos)
        record("TracerMP warm trace_fwd 1024", lambda: mp.trace_fwd(lps_1024))
    return end_pos


def _jobs_scripts(
    record: Recorder,
    scripts: Any,  # noqa: ANN401
    cor: tuple[str, str, str],
    hel: tuple[str, str, str] | None,
) -> None:
    """
    Time the ``mapflpy.scripts`` jobs the importable version provides.

    Parameters
    ----------
    record : Recorder
        Callback that times a job under a name.
    scripts : Any
        The ``mapflpy.scripts`` module under test.
    cor : tuple[str, str, str]
        The coronal ``br``, ``bt`` and ``bp`` file paths.
    hel : tuple[str, str, str] | None
        The heliospheric file paths, or ``None`` to skip ``inter_domain_tracing``.
    """
    lps_1024 = lattice(1024, 1.01)
    record(
        "run_forward_tracing 1024",
        lambda: scripts.run_forward_tracing(*cor, launch_points=lps_1024),
    )
    if hasattr(scripts, "map_pt_forward"):
        t1d = np.linspace(0.05, np.pi - 0.05, 64)
        p1d = np.linspace(0.0, 2.0 * np.pi, 128, endpoint=False)
        for nproc in (1, os.cpu_count() or 1):
            record(
                f"map_pt_forward 64x128 nproc={nproc}",
                partial(scripts.map_pt_forward, *cor, p1d, t1d, nproc=nproc),
            )
    if hel is not None and hasattr(scripts, "inter_domain_tracing"):
        lps_idt = lattice(128, 1.0)
        record(
            "inter_domain_tracing 128",
            lambda: scripts.inter_domain_tracing(*cor, *hel, launch_points=lps_idt),
        )


def run_jobs(out_dir: Path, repeats: int, *, inter_domain: bool) -> None:
    """
    Time the fixed set of jobs on the importable mapflpy and write the results.

    Parameters
    ----------
    out_dir : Path
        Folder that receives ``timings.json`` and ``arrays.npz``.
    repeats : int
        Timed calls per job after one warm-up call.
    inter_domain : bool
        Also time ``inter_domain_tracing``.

    Notes
    -----
    A job is skipped when the importable version lacks the API it needs. ``timings.json`` holds
    ``version``, ``file`` and ``seconds`` (job name to seconds); ``arrays.npz`` holds the
    ``trace_fwd`` end positions and, for a version that has ``TracerMP``, its end positions.
    """
    warnings.simplefilter("ignore")
    from psi_data import fetch_mas_data  # noqa: PLC0415

    import mapflpy  # noqa: PLC0415
    from mapflpy import scripts  # noqa: PLC0415
    from mapflpy import tracer as tracer_module  # noqa: PLC0415

    Tracer = tracer_module.Tracer  # noqa: N806
    TracerMP = getattr(tracer_module, "TracerMP", None)  # noqa: N806

    files = fetch_mas_data(domains="cor,hel" if inter_domain else "cor", variables="br,bt,bp")
    cor = (str(files.cor_br), str(files.cor_bt), str(files.cor_bp))
    hel = (str(files.hel_br), str(files.hel_bt), str(files.hel_bp)) if inter_domain else None
    seconds: dict[str, float] = {}

    def record(job: str, fn: Callable[[], object]) -> None:
        seconds[job] = _best_of(fn, repeats)
        sys.stderr.write(f"  {job:<44} {seconds[job]:9.4f} s\n")

    arrays = {"fwd_end_pos": _jobs_warm_tracer(record, Tracer, cor)}
    gc.collect()
    mp_end_pos = _jobs_cold(record, Tracer, TracerMP, cor)
    if mp_end_pos is not None:
        arrays["mp_end_pos"] = mp_end_pos
    _jobs_scripts(record, scripts, cor, hel)

    version = getattr(mapflpy, "__version__", None)
    if version is None:
        from importlib import metadata  # noqa: PLC0415

        version = metadata.version("mapflpy")
    info = {"version": str(version), "file": str(mapflpy.__file__), "seconds": seconds}
    (out_dir / "timings.json").write_text(json.dumps(info), encoding="utf-8")
    np.savez(out_dir / "arrays.npz", **arrays)  # type: ignore[arg-type]


def run_ref(
    site: Path, work: Path, repeats: int, *, inter_domain: bool,
) -> tuple[dict[str, object], dict[str, np.ndarray]]:
    """
    Run the jobs in a child process that imports mapflpy from ``site``.

    Parameters
    ----------
    site : Path
        Folder with the installed package.
    work : Path
        Temporary folder; a clean working directory for the child is made inside it.
    repeats : int
        Timed calls per job.
    inter_domain : bool
        Also time ``inter_domain_tracing``.

    Returns
    -------
    info : dict[str, object]
        ``version``, ``file`` and ``seconds`` as written by :func:`run_jobs`.
    arrays : dict[str, np.ndarray]
        The checked end positions.

    Raises
    ------
    CompareError
        If the child fails or imported ``mapflpy`` from outside ``site``.
    """
    out_dir = Path(tempfile.mkdtemp(prefix="run-", dir=work))
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(site), *filter(None, [env.get("PYTHONPATH")])])
    cmd = [
        sys.executable,
        Path(__file__).resolve(),
        "--run-jobs",
        out_dir,
        "--repeats",
        str(repeats),
    ]
    if inter_domain:
        cmd.append("--inter-domain")
    proc = subprocess.run(  # noqa: S603
        [str(c) for c in cmd], cwd=out_dir, env=env, stdout=subprocess.PIPE, text=True, check=False,
    )
    if proc.returncode != 0:
        msg = f"job run failed ({proc.returncode})\n" + "\n".join(proc.stdout.splitlines()[-40:])
        raise CompareError(msg)
    info: dict[str, object] = json.loads((out_dir / "timings.json").read_text(encoding="utf-8"))
    if not Path(str(info["file"])).resolve().is_relative_to(site.resolve()):
        msg = f"mapflpy was imported from {info['file']}, not from {site}"
        raise CompareError(msg)
    with np.load(out_dir / "arrays.npz") as npz:
        arrays = {k: npz[k] for k in npz.files}
    return info, arrays


def format_table(refs: Sequence[str], timings: Sequence[Mapping[str, float]]) -> str:
    """
    Render the timings of all refs as one table.

    Parameters
    ----------
    refs : Sequence[str]
        Ref names; the first is the baseline.
    timings : Sequence[Mapping[str, float]]
        One mapping of job name to seconds per ref, in the order of ``refs``.

    Returns
    -------
    out : str
        A row per job with a seconds column per ref and a ratio column per non-baseline ref.
        The ratio is ``baseline seconds / ref seconds``, so above 1 means faster than the
        baseline. A job a ref lacks shows ``-``.
    """
    jobs: list[str] = []
    for t in timings:
        jobs.extend(j for j in t if j not in jobs)
    header = ["job", *(f"{r} (s)" for r in refs), *(f"{r} ratio" for r in refs[1:])]
    rows = [header]
    for job in jobs:
        base = timings[0].get(job)
        seconds = [t.get(job) for t in timings]
        ratios = [None if base is None or s is None else base / s for s in seconds[1:]]
        rows.append(
            [
                job,
                *("-" if s is None else f"{s:.4f}" for s in seconds),
                *("-" if x is None else f"{x:.2f}" for x in ratios),
            ],
        )
    widths = [max(len(row[i]) for row in rows) for i in range(len(header))]
    lines = [
        "  ".join(c.ljust(w) if i == 0 else c.rjust(w) for i, (c, w) in enumerate(zip(row, widths)))
        for row in rows
    ]
    return "\n".join(lines)


def describe_identity(refs: Sequence[str], arrays: Sequence[Mapping[str, np.ndarray]]) -> str:
    """
    Report whether the traced end positions agree with the baseline.

    Parameters
    ----------
    refs : Sequence[str]
        Ref names; the first is the baseline.
    arrays : Sequence[Mapping[str, np.ndarray]]
        The checked arrays per ref, in the order of ``refs``. A ref without an array is ignored
        for that array, and an array present in fewer than two refs is not compared.

    Returns
    -------
    out : str
        One line: for ``trace_fwd`` and ``TracerMP`` either ``identical`` or ``differ`` followed
        by the refs that differ from the baseline. Comparison is NaN-aware. An array that fewer
        than two refs have is left out.
    """
    parts = []
    for key, label in CHECKED_ARRAYS.items():
        present = [(r, a[key]) for r, a in zip(refs, arrays) if key in a]
        if len(present) < 2:
            continue
        base = present[0][1]
        differing = [
            r
            for r, a in present[1:]
            if a.shape != base.shape or not np.array_equal(a, base, equal_nan=True)
        ]
        if differing:
            parts.append(f"{label} end positions differ in {', '.join(differing)}")
        else:
            parts.append(f"{label} end positions identical")
    return "Results: " + ("; ".join(parts) if parts else "n/a")


def main(argv: Sequence[str] | None = None) -> int:
    """
    Run the comparison, or the jobs of a single build in the hidden ``--run-jobs`` mode.

    Parameters
    ----------
    argv : Sequence[str] | None, optional
        Arguments without the program name. Default is ``None`` (use ``sys.argv``).

    Returns
    -------
    out : int
        Exit status: 0 on success, 1 when a ref cannot be resolved, built or run.
    """
    args = parse_args(argv)
    if args.run_jobs:
        run_jobs(Path(args.run_jobs), args.repeats, inter_domain=args.inter_domain)
        return 0
    work: Path | None = None
    try:
        shas = [resolve_ref(r) for r in args.refs]
        work = Path(tempfile.mkdtemp(prefix="compare_performance_"))
        infos = []
        arrays = []
        for ref, sha in zip(args.refs, shas):
            _say(f"Building {ref} ({sha[:7]})")
            site = build_ref(sha, work)
            _say(f"Running jobs on {ref}")
            info, arrs = run_ref(site, work, args.repeats, inter_domain=args.inter_domain)
            infos.append(info)
            arrays.append(arrs)
    except CompareError as e:
        sys.stderr.write(f"error: {e}\n")
        return 1
    finally:
        if work is not None:
            if args.keep:
                _say(f"Kept build folder: {work}")
            else:
                shutil.rmtree(work, ignore_errors=True)
    _say()
    for ref, sha, info in zip(args.refs, shas, infos):
        _say(f"{ref}  {sha[:7]}  mapflpy {info['version']}")
    _say()
    _say(format_table(args.refs, [info["seconds"] for info in infos]))  # type: ignore[misc]
    _say()
    _say(describe_identity(args.refs, arrays))
    return 0


if __name__ == "__main__":
    sys.exit(main())

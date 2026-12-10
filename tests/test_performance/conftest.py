"""Fixtures and the report table shared by the performance tests."""
from __future__ import annotations

from collections.abc import Callable
import time
from typing import Protocol

import pytest

BestOf = Callable[[Callable[[], object]], float]
"""Signature of the ``best_of`` fixture (the ``repeats`` argument is optional)."""


class MasFiles(Protocol):
    """Paths of the MAS field files returned by ``psi_data.fetch_mas_data``."""

    cor_br: str
    cor_bt: str
    cor_bp: str
    hel_br: str
    hel_bt: str
    hel_bp: str


_ROWS: list[tuple[str, str, float, int | None]] = []


def _best_of(fn: Callable[[], object], repeats: int = 3) -> float:
    """Return the minimum wall time of ``fn`` over ``repeats`` calls after one untimed warm-up.

    Parameters
    ----------
    fn : Callable[[], object]
        The callable to time.
    repeats : int, optional
        Number of timed calls. Default is ``3``.

    Returns
    -------
    seconds : float
        The shortest wall time [s].
    """
    fn()
    best = float("inf")
    for _ in range(repeats):
        start = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - start)
    return best


class PerfReport:
    """Collector of timing rows that are printed at the end of the session."""

    def record(self, group: str, case: str, seconds: float, *, lines: int | None = None) -> None:
        """Record one timing row.

        Parameters
        ----------
        group : str
            Name of the table the row belongs to.
        case : str
            Label of the row.
        seconds : float
            Wall time [s].
        lines : int | None, optional
            Number of field lines traced; adds a lines-per-second column.
        """
        _ROWS.append((group, case, seconds, lines))


@pytest.fixture(scope="session")
def mas_files() -> MasFiles:
    """Paths of the cached MAS ``cor`` and ``hel`` field files.

    Returns
    -------
    files : MasFiles
        Named tuple of the six field file paths; the test is skipped if they are unavailable.
    """
    psi_data = pytest.importorskip("psi_data")
    try:
        files: MasFiles = psi_data.fetch_mas_data(domains="cor,hel", variables="br,bt,bp")
    except Exception as err:  # noqa: BLE001
        pytest.skip(f"MAS data unavailable: {err}")
    return files


@pytest.fixture(scope="session")
def perf_report() -> PerfReport:
    """Collector whose rows print as the ``mapflpy performance`` section.

    Returns
    -------
    report : PerfReport
        The session-wide collector.
    """
    return PerfReport()


@pytest.fixture(scope="session")
def best_of() -> BestOf:
    """Return the :func:`_best_of` timing helper.

    Returns
    -------
    timer : BestOf
        Function returning the best wall time of a callable.
    """
    return _best_of


def pytest_terminal_summary(terminalreporter: pytest.TerminalReporter) -> None:
    """Print one table per group of recorded rows."""
    if not _ROWS:
        return
    terminalreporter.section("mapflpy performance")
    groups: dict[str, list[tuple[str, float, int | None]]] = {}
    for group, case, seconds, lines in _ROWS:
        groups.setdefault(group, []).append((case, seconds, lines))
    for group, rows in groups.items():
        width = max(len(case) for case, _, _ in rows)
        base = rows[0][1]
        terminalreporter.write_line(group)
        header = f"  {'case':<{width}}  {'seconds':>9}  {'lines/s':>10}  {'speedup':>8}"
        terminalreporter.write_line(header)
        for case, seconds, lines in rows:
            rate = f"{lines / seconds:10.0f}" if lines else f"{'-':>10}"
            terminalreporter.write_line(
                f"  {case:<{width}}  {seconds:9.4f}  {rate}  {base / seconds:7.2f}x")
        terminalreporter.write_line("")

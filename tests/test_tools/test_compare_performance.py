"""
Tests for ``tools/compare_performance.py``, the commit-to-commit performance comparison.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path
from types import ModuleType

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[2]


def _load_module() -> ModuleType:
    """
    Import ``tools/compare_performance.py`` by path.

    Returns
    -------
    ModuleType
        The loaded module.
    """
    spec = importlib.util.spec_from_file_location(
        "compare_performance", _ROOT / "tools" / "compare_performance.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


compare = _load_module()


def _rows(table: str) -> list[list[str]]:
    """
    Split a rendered table into whitespace-separated cells per line.

    Parameters
    ----------
    table : str
        Output of ``format_table``.

    Returns
    -------
    list[list[str]]
        One list per line.
    """
    return [line.split() for line in table.splitlines()]


def test_table_has_one_seconds_column_per_ref_and_ratio_against_the_first() -> None:
    """Columns are job, one seconds column per ref, one ratio column per non-baseline ref."""
    table = compare.format_table(
        ["a", "b", "c"],
        [{"job": 4.0}, {"job": 2.0}, {"job": 8.0}],
    )
    header, row = table.splitlines()
    assert header.split() == ["job", "a", "(s)", "b", "(s)", "c", "(s)", "b", "ratio", "c", "ratio"]
    assert row.split() == ["job", "4.0000", "2.0000", "8.0000", "2.00", "0.50"]


def test_job_missing_in_a_ref_is_shown_as_a_dash() -> None:
    """A job a ref lacks shows ``-`` in its seconds and ratio cells."""
    table = compare.format_table(["a", "b"], [{"x": 1.0, "y": 1.0}, {"x": 0.5}])
    rows = _rows(table)
    assert rows[1] == ["x", "1.0000", "0.5000", "2.00"]
    assert rows[2] == ["y", "1.0000", "-", "-"]


def test_identical_and_differing_results_are_reported() -> None:
    """Equal arrays (NaN-aware) are identical; a changed value names the differing ref."""
    base = np.array([1.0, np.nan, 3.0])
    same = {"fwd_end_pos": base.copy(), "mp_end_pos": base.copy()}
    assert compare.describe_identity(["a", "b"], [same, same]).count("identical") == 2
    changed = {"fwd_end_pos": np.array([1.0, np.nan, 3.5]), "mp_end_pos": base.copy()}
    line = compare.describe_identity(["a", "b", "c"], [same, same, changed])
    assert "trace_fwd end positions differ in c" in line
    assert "TracerMP end positions identical" in line


def test_identity_skips_array_missing_in_a_ref() -> None:
    """A ref without ``mp_end_pos`` causes no error and is not reported as differing."""
    base = np.array([1.0, 2.0])
    with_mp = {"fwd_end_pos": base.copy(), "mp_end_pos": base.copy()}
    without_mp = {"fwd_end_pos": base.copy()}
    line = compare.describe_identity(["a", "b", "c"], [with_mp, without_mp, with_mp])
    assert "trace_fwd end positions identical" in line
    assert "TracerMP end positions identical" in line
    assert "differ" not in line
    line = compare.describe_identity(["a", "b"], [with_mp, without_mp])
    assert "TracerMP" not in line
    assert "trace_fwd end positions identical" in line


def test_unknown_ref_fails_before_any_build(monkeypatch: pytest.MonkeyPatch) -> None:
    """An unresolvable ref gives a non-zero exit and no build is started."""
    started = []
    monkeypatch.setattr(compare, "build_ref", lambda *a, **k: started.append(a))
    assert compare.main(["HEAD", "no-such-ref-for-compare-performance"]) != 0
    assert started == []


def test_default_refs_are_main_and_head() -> None:
    """Without positional refs the comparison is ``main`` against ``HEAD``."""
    assert compare.parse_args([]).refs == ["main", "HEAD"]
    assert compare.parse_args(["v1.3.0"]).refs == ["v1.3.0"]


def test_lattice_points_have_shape_3_n_and_lie_on_the_sphere() -> None:
    """The lattice is ``(3, n)`` with radius ``r`` and angles inside their ranges."""
    pts = compare.lattice(500, 2.5)
    assert pts.shape == (3, 500)
    assert np.all(pts[0] == 2.5)
    assert np.all((pts[1] > 0.0) & (pts[1] < np.pi))
    assert np.all((pts[2] >= 0.0) & (pts[2] < 2.0 * np.pi))

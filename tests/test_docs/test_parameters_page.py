"""
Guard tests for the MAPFL parameters page (``docs/source/guide/parameters.rst``).

The page is assembled from ``docs/source/guide/parameters/*.inc``. These tests keep it exhaustive
and keep the documented defaults in step with :data:`mapflpy.globals.DEFAULT_PARAMS`.
"""

from __future__ import annotations

import ast
from pathlib import Path
import re

import pytest

from mapflpy.globals import DEFAULT_PARAMS

_GUIDE = Path(__file__).resolve().parents[2] / "docs" / "source" / "guide"
_PAGE = _GUIDE / "parameters.rst"
_FRAGMENTS = sorted((_GUIDE / "parameters").glob("*.inc"))

_APPLIES_TO = {
    "tracing and file-driven modes",
    "file-driven modes only",
    "tracing direction and file-driven modes",
    "not used by mapflpy",
    "Python only",
}
_REQUIRED_FIELDS = (":Type:", ":Default:", ":MAPFL variable:", ":Applies to:")
_LABEL = re.compile(r"^\.\. _param-(?P<key>[^:]+):\s*$", re.MULTILINE)
_LITERAL = re.compile(r"``((?:[^`]|`(?!`))*)``")
_ROW = re.compile(
    r"^   \* - :ref:`[^`<]*<param-(?P<key>[^>]+)>`\n"
    r"     - ``(?P<type>[^`]+)``\n"
    r"     - (?P<default>``(?:[^`]|`(?!`))*``)\n"
    r"     - (?P<applies>.+)$",
    re.MULTILINE,
)

pytestmark = pytest.mark.skipif(
    not (_PAGE.is_file() and _FRAGMENTS),
    reason="documentation sources are not present (for example when testing an installed wheel)",
)


def _entries() -> list[tuple[str, str]]:
    """Return ``(key, text)`` for every parameter entry, in file order."""
    entries = []
    for fragment in _FRAGMENTS:
        text = fragment.read_text(encoding="utf-8")
        labels = list(_LABEL.finditer(text))
        for label, following in zip(labels, [*labels[1:], None]):
            end = following.start() if following else len(text)
            entries.append((label.group("key"), text[label.start() : end]))
    return entries


def _field(entry: str, name: str) -> str:
    """Return the value of the ``:name:`` field of an entry."""
    match = re.search(rf"^{re.escape(name)}\s*(.*)$", entry, re.MULTILINE)
    assert match, f"missing {name}"
    return match.group(1)


def _summary() -> str:
    """Return the text of the summary section of the page."""
    page = _PAGE.read_text(encoding="utf-8")
    return page.split("\nSummary\n-------\n", 1)[1].split("\nKnown Hazards\n", 1)[0]


def test_every_default_param_has_exactly_one_entry() -> None:
    """Every key of ``DEFAULT_PARAMS`` has one entry and no entry is extra."""
    keys = [key for key, _ in _entries()]
    duplicates = sorted({key for key in keys if keys.count(key) > 1})
    assert not duplicates, f"duplicate entries: {duplicates}"
    assert set(keys) == set(DEFAULT_PARAMS)


def test_entry_defaults_match_default_params() -> None:
    """Each entry documents the value and type found in ``DEFAULT_PARAMS``."""
    mismatches: dict[str, str] = {}
    for key, entry in _entries():
        literal = _LITERAL.match(_field(entry, ":Default:"))
        assert literal, f"{key}: :Default: does not start with a literal"
        documented = ast.literal_eval(literal.group(1))
        actual = DEFAULT_PARAMS[key]
        if documented != actual or type(documented) is not type(actual):
            mismatches[key] = f"documented {documented!r}, actual {actual!r}"
    assert not mismatches


def test_every_entry_has_the_required_fields() -> None:
    """Each entry has the four fields and an allowed ``:Applies to:`` value."""
    for key, entry in _entries():
        for name in _REQUIRED_FIELDS:
            assert re.search(rf"^{re.escape(name)}", entry, re.MULTILINE), f"{key}: missing {name}"
        applies = _field(entry, ":Applies to:").strip()
        assert applies in _APPLIES_TO, f"{key}: unexpected :Applies to: {applies!r}"


def test_summary_table_lists_every_key() -> None:
    """The summary table links every key."""
    linked = set(re.findall(r":ref:`[^`<]*<param-([^>]+)>`", _summary()))
    assert linked == set(DEFAULT_PARAMS)


def test_summary_table_matches_default_params() -> None:
    """The summary rows agree with ``DEFAULT_PARAMS`` and with the entries."""
    rows = {match.group("key"): match for match in _ROW.finditer(_summary())}
    assert set(rows) == set(DEFAULT_PARAMS)
    entries = dict(_entries())
    mismatches: dict[str, str] = {}
    for key, row in rows.items():
        actual = DEFAULT_PARAMS[key]
        literal = _LITERAL.match(row.group("default"))
        assert literal, f"{key}: the default cell does not start with a literal"
        documented = ast.literal_eval(literal.group(1))
        entry = entries[key]
        if documented != actual or type(documented) is not type(actual):
            mismatches[key] = f"default {documented!r}, actual {actual!r}"
        elif row.group("type") != _field(entry, ":Type:").split()[0]:
            mismatches[key] = f"type {row.group('type')} differs from the entry"
        elif row.group("applies").strip() != _field(entry, ":Applies to:").strip():
            mismatches[key] = "applies to differs from the entry"
    assert not mismatches

"""Small, paged text projections of local records. The saved evidence is never shortened."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, TypeVar

_T = TypeVar("_T")
_MAX_ROWS = 50
_MAX_CELL = 180


def get_row(rows: Sequence[_T], row_id: int) -> _T:
    """Get one item by its displayed one-based number in this sequence."""
    if not rows:
        raise ValueError("This selection is empty. There are no row IDs.")
    if type(row_id) is not int or not 1 <= row_id <= len(rows):
        raise ValueError(f"Expected a row id between 1 and {len(rows)}")
    return rows[row_id - 1]


def select_columns(
    columns: Sequence[str] | None, default: Sequence[str], available: Sequence[str],
) -> tuple[str, ...]:
    """Validate a projection and keep row handles and caution flags visible."""
    choice = default if columns is None else columns
    if (not isinstance(choice, Sequence) or isinstance(choice, (str, bytes)) or not choice
            or any(not isinstance(key, str) or key not in available for key in choice)
            or len(set(choice)) != len(choice)):
        raise ValueError(f"Choose distinct columns from {', '.join(available)}")
    keys = [key for key in choice if key not in {"id", "flags"}]
    if "id" in available:
        keys.insert(0, "id")
    if "flags" in available:
        keys.append("flags")
    return tuple(keys)


def table_page(rows: Sequence[_T], limit: int, offset: int) -> Sequence[_T]:
    """Validate the displayed window before computing page-specific summaries."""
    if type(limit) is not int or not 1 <= limit <= _MAX_ROWS:
        raise ValueError(f"limit must be an integer between 1 and {_MAX_ROWS}")
    if type(offset) is not int or offset < 0:
        raise ValueError("offset must be a nonnegative integer")
    return rows[offset:offset + limit]


def render_table(
    rows: Sequence[Mapping[str, Any]], *, title: str, columns: Sequence[str] | None = None,
    default: Sequence[str], available: Sequence[str], limit: int = 10, offset: int = 0,
    notes: Sequence[str] = (),
) -> str:
    """Show at most 50 rows, using zero-based offsets into the current selection."""
    page = table_page(rows, limit, offset)
    keys = select_columns(columns, default, available)
    span = f"{offset + 1}-{offset + len(page)}" if page else "0"
    clipped = False

    def cell(value: Any) -> str:
        nonlocal clipped
        if isinstance(value, (tuple, list)):
            value = ", ".join(str(item) for item in value)
        if value is None or value == "":
            return "-"
        text = " ".join(str(value).split()).replace("|", r"\|")
        if len(text) > _MAX_CELL:
            clipped = True
            return text[:_MAX_CELL - 1] + "…"
        return text or "-"

    summary = [cell(title), f"{span} of {len(rows)}", *(cell(note) for note in notes if note)]
    lines = [" | ".join(keys)]
    lines.extend(" | ".join(cell(row.get(key)) for key in keys) for row in page)
    if clipped:
        summary.append("… truncated, inspect full record")
    return "\n".join([" · ".join(summary), *lines])

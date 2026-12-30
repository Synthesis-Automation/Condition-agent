"""An advisory review order that does not alter candidate generation or eligibility."""

from __future__ import annotations

from collections.abc import Sequence

PRIORITIES = ("direct_positive", "both_sides", "one_side")


def review_order(
    tiers: Sequence[str], eligible: Sequence[bool], *, conservative: bool = False
) -> list[int]:
    """Only reorder eligible slots. Preserve all original ties and unresolved slots."""
    if len(eligible) != len(tiers):
        raise ValueError("Missing validation information")
    levels = PRIORITIES[:-1] if conservative else PRIORITIES
    order = list(range(len(tiers)))
    slots = [i for i in order if eligible[i] and tiers[i] != "unresolved"]

    def key(i: int) -> int:
        return levels.index(tiers[i]) if tiers[i] in levels else len(levels)

    for slot, i in zip(slots, sorted(slots, key=key), strict=True):
        order[slot] = i
    return order

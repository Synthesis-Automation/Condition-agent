"""An extra training witness can change retrieval but never creates a template."""

from dataclasses import dataclass
from typing import Any

import pytest

from retro_poc.early import NearestExample
from retro_poc.expanded_results import _summary


@dataclass(frozen=True)
class _Witness:
    reaction_id: str
    product_smiles: str
    precursor_smiles: str = "CO"
    reference_id: str = "ref"


@dataclass(frozen=True)
class _Template:
    template_id: str
    precedents: tuple[_Witness, ...]


@dataclass(frozen=True)
class _Library:
    templates: tuple[_Template, ...]


def test_closer_template_witness_requires_link_and_beats_retained_similarity() -> None:
    records = {"seen": "CCO", "extra": "CCc1ccccc1", "other": "CCc1ccccc1",
               "blocked": "CCOc1ccccc1"}
    witnesses = {k: _Witness(k, v) for k, v in records.items()}
    library = _Library((_Template("T", (witnesses["seen"],)),))
    rows: dict[str, Any] = {
        k: dict(precursors="CO", reference="ref", product=v, templates=["U" if k == "other" else "T"],
                source_transfer_blocked=k == "blocked") for k, v in records.items()
    }
    proposals = NearestExample(library, witnesses, rows)
    first, added = proposals.for_product("CCc1ccccc1")
    assert added == {"T": "extra"}
    assert first.templates[0].precedents == (witnesses["seen"], witnesses["extra"])
    assert proposals.for_product("CCO") == (library, {})
    assert len(library.templates[0].precedents) == 1
    assert proposals.for_product("CCOc1ccccc1")[1].get("T") != "blocked"
    rows["extra"]["reference"] = "different"
    with pytest.raises(ValueError, match="Mismatched"):
        NearestExample(library, witnesses, rows)


def test_separate_candidate_coverage_changes_from_ordering() -> None:
    rows = [
        dict(original_attempts=1, early_attempts=1,
             ranks=dict(original=a, late=a, early=b, both=b))
        for a, b in ((None, 2), (4, None), (1, 2), (None, 1))
    ]
    report = _summary(rows)
    assert report["entered"] == 2 and report["left"] == 1
    assert report["coverage_change"]["gains"] == 2
    assert report["early_vs_original"]["gains"] == report["early_vs_original"]["losses"] == 1

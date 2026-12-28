"""Verify offline recovery reports with a case and a missed target."""

from pathlib import Path

import pytest

from condition_recommender.corpus_io import file_sha256
from retro_poc.benchmark import summarize
from retro_poc.comparison import ARMS, RULE
from retro_poc.panel import save
from retro_poc.report import render


def test_offline_review_uses_matching_inputs_and_escapes_text(tmp_path: Path) -> None:
    observation = dict(product="CCCO", precursors="CCC=O", citation="A</script>B")
    save(tmp_path / "evidence.json", {
        "record": observation, "other": dict(product="CCCCO", precursors="CCCCBr.O")
    })
    options = [dict(template_id="T1", precursors="CCBr.O"), dict(template_id="T2", precursors="CC=O")]
    cases = [
        dict(id="case", reference="ref1", source="patent", target="CCO",
             expected="CC=O", candidates=options),
        dict(id="empty", source="literature", target="CO", candidates=[]),
    ]
    save(tmp_path / "cases.json", cases)
    match = dict(reaction_id="record", score=0.5, product_similarity=0.4,
                 partner_similarities=[0.625])
    previous = dict(reaction_id="other", score=0.4, product_similarity=0.4,
                    partner_similarities=[0.16, 1.0])
    details = [
        dict(linked=1, compared=1, eligible=True, full=previous, retained=previous),
        dict(linked=1, compared=1, eligible=True, full=match, retained=None),
    ]
    results = [
        dict(id="case", source="patent", details=details,
             orders={a: [1, 0] if a == "full" else [0, 1] for a in ARMS},
             ranks={a: 1 if a == "full" else 2 for a in ARMS}),
        dict(id="empty", source="literature", details=[], orders={a: [] for a in ARMS},
             ranks={a: None for a in ARMS}),
    ]
    save(tmp_path / "comparison.json", results)
    save(tmp_path / "summary.json", {
        "rule": RULE,
        "inputs": {name: file_sha256(tmp_path / name) for name in ("cases.json", "evidence.json")},
        "all": summarize(results),
        "by_source": {r["source"]: summarize([r]) for r in results},
    })
    page = render(tmp_path).read_text(encoding="utf-8")
    assert page.count('data-kind="gain"') == 2
    assert "A&lt;/script&gt;B" in page and "A</script>B" not in page
    assert "data:image/svg+xml;base64," in page and "0.625" in page
    assert "out of all 2 targets" in page
    save(tmp_path / "cases.json", [])
    with pytest.raises(ValueError, match="Changed report input"):
        render(tmp_path)

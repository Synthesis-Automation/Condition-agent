"""Offline multistep review uses blinded files only and preserves unparsed evidence."""

import csv
from pathlib import Path

import pytest

from examples.ai_native.route_review import FIELDS
from examples.ai_native.route_review_html import render_review

pytest.importorskip("markdown_it")

ABSENT = "No submission by the deadline."
PROPOSAL = """## Route 1
C.O>>CO | example conditions
\x60CO.C>>CCO\x60 | second step

[Reported source](https://example.org/ref).

## Route 2
\x60O.CC>>CCO | another proposal\x60

## Route 3
C>>invalid | unresolved
"""


def _packet(folder: Path, sides: str = "ZX", answer: str = PROPOSAL) -> Path:
    review = folder / "review"
    review.mkdir()
    (folder / "review_key.json").write_text("private assignments", "utf-8")
    (review / "answers.md").write_text(
        f"# Review\n\n## R01\n\nTarget \x60CCO\x60\n\n"
        f"### R01 · X\n\n{answer}\n\n### R01 · Y\n\n{ABSENT}\n\n### R01 · Z\n\nPartial idea",
        "utf-8",
    )
    with (review / "form.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, FIELDS)
        writer.writeheader()
        for side in sides:
            writer.writerow({"packet": "b724", "case_id": "R01", "side": side})
    return review


def test_three_sides_only_delivered_rows_and_unparseable_step(tmp_path):
    directory = _packet(tmp_path)
    render_review(directory)
    html = (directory / "review.html").read_text("utf-8")
    assert html.count("<article>") == 3 and html.count("<fieldset ") == 2
    assert html.index('data-index="1"') < html.index('data-index="0"')  # CSV order differs
    assert html.count("<svg ") == 4  # target plus three valid transformations
    assert html.count("data-rank=") == 3
    assert html.count("<figure>") == 4 and "Unable to draw" in html
    assert "another proposal" in html and "C&gt;&gt;invalid" in html
    assert ABSENT in html and "private assignments" not in html
    assert 'href="https://example.org/ref"' in html
    assert all(html.count(f'name="{name}"') == 2 for name in FIELDS[3:])


def test_disables_remote_assets_and_active_markup(tmp_path):
    directory = _packet(
        tmp_path, answer='<script>alert("bad")</script>\n'
        '![external](https://example.org/bad.png)\n[private](file:///secret)',
    )
    render_review(directory)
    html = (directory / "review.html").read_text("utf-8")
    assert "<img " not in html and "<script>alert" not in html and 'href="file:' not in html
    assert "default-src 'none'" in html


@pytest.mark.parametrize("sides", ["Z", "ZYX", "ZZX", "ZXW"])
def test_mismatched_review_rows_rejected(tmp_path, sides):
    directory = _packet(tmp_path, sides)
    with pytest.raises(ValueError, match="review form"):
        render_review(directory)
    assert not (directory / "review.html").exists()


def test_no_delivery_still_inspectable(tmp_path):
    directory = _packet(tmp_path, sides="", answer=ABSENT)
    path = directory / "answers.md"
    path.write_text(path.read_text("utf-8").replace("Partial idea", ABSENT), "utf-8")
    render_review(directory)
    html = (directory / "review.html").read_text("utf-8")
    assert "<fieldset " not in html and html.count("<article>") == 3

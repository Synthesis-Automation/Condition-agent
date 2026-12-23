"""Read proposed forward steps and present the taxonomy's structural checks."""

from __future__ import annotations

import re
from typing import Any

from reactive_taxonomy.route_consistency import check_route_consistency
from reactive_taxonomy.step_stereo import assess_step_stereo

from .draw import draw, product_molecule

_HEADING = re.compile(r"^#{1,6}\s+(.+)$")
_PREFIX = re.compile(r"^(?:[-*+]\s+|(?:step\s*)?\d+[.):]\s*)", re.I)
_MAX_STEPS = 48


def _plans(text: str, *, pasted: bool) -> list[tuple[str, list[tuple[str, str]]]]:
    """Read fenced route blocks, or the plain forward lines used by saved studies."""
    fenced = any(line.strip().lower() == "```route" for line in text.splitlines())
    title = ""
    inside = False
    plans = []
    steps: list[tuple[str, str]] = []
    count = 0
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        heading = _HEADING.match(line)
        if heading and not inside:
            if steps:
                plans.append((title, steps))
                steps = []
            title = heading.group(1)
            continue
        if fenced:
            if line.lower() == "```route" and not inside:
                inside = True
                continue
            if line == "```" and inside:
                if steps:
                    plans.append((title, steps))
                title, steps, inside = "", [], False
                continue
            if not inside:
                continue
        elif line.count(">") < 2 and (
            not pasted or line.startswith(("```", "Pivot:", "Risk:", "Evidence:"))
        ):
            continue
        rx, _, conditions = _PREFIX.sub("", line, count=1).partition("|")
        rx = rx.strip().strip("`")
        count += 1
        if count > _MAX_STEPS or len(rx) > 12000:
            raise ValueError("Check up to 48 steps with up to 12,000 characters per reaction.")
        steps.append((rx, conditions.strip()))
    if steps:
        plans.append((title, steps))
    if inside:
        raise ValueError("Close the route block with three backticks before checking it.")
    return plans


def diagrams(product: str, text: str, *, pasted: bool = False) -> list[dict[str, Any]]:
    """Check each alternative independently. Keep invalid lines and their diagnostics."""
    product_molecule(product)
    result = []
    for index, (title, steps) in enumerate(_plans(text, pasted=pasted), 1):
        report = check_route_consistency([rx for rx, _ in steps], target_smiles=product)
        drawings = []
        for step, (rx, conditions) in zip(report.steps, steps):
            svg = ""
            error = ""
            stereo = None
            if step.products:
                try:
                    svg = draw(rx)
                except (ValueError, RuntimeError) as exc:
                    error = str(exc)
                if svg and "@" in rx and step.mapping_status == "absent":
                    # The route check uses supplied maps. Keep the optional inferred
                    # geometry assessment separate and expose its uncertainty.
                    try:
                        stereo = assess_step_stereo(rx).to_dict()
                    except (ValueError, RuntimeError):
                        stereo = {"status": "unresolved", "correspondence": "unavailable"}
            drawings.append({
                "smiles": rx, "conditions": conditions, "svg": svg,
                "drawing_error": error, "depends_on": step.depends_on,
                "mapping": step.mapping_status, "stereo": stereo,
            })
        result.append({
            "title": title or f"Route {index}",
            "steps": drawings,
            "report": report.to_dict(),
        })
    return result

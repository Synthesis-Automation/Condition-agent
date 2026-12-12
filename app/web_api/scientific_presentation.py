"""Read-only Markdown and molecular drawing views of saved scientific messages."""

from __future__ import annotations

import base64
from functools import lru_cache
import json
import re
from typing import Any, Iterable
from urllib.parse import quote, urlsplit
import xml.etree.ElementTree as ET

from markdown_it import MarkdownIt
from markdown_it.token import Token
from rdkit import rdBase
from reactive_taxonomy.chemistry.molecule_components import join_molecule_components

from visualization import (
    SchemeAnnotation, SchemeMolecule, render_annotated_scheme_svg,
    render_molecule_image_bytes, render_reaction_image_bytes,
    RouteSchemeStep, render_route_scheme_svg,
    BranchedRouteStep, render_branched_route_scheme_svg,
)

from chem_coworker.scientific_workspace.answers.answer_contracts import ScientificAnswer
from chem_coworker.scientific_workspace.runtime.activity import activity_detail


_SMILES_TOKEN = re.compile(r"[A-Za-z0-9@+\[\]()=#$%./\\*:\-]+")
_SMILES_ALPHABET = re.compile(r"(?:Br|Cl|[BCNOPSFIbcnops]|\[[^\]\s]+\]|[0-9@+()=#$%./\\*:\-])+")
_REFERENCE = re.compile(r"sha256:[0-9a-f]{64}")
_MAX_CANDIDATES = 48
_MAX_STRUCTURES = 12


def _walk(tokens: Iterable[Token]) -> Iterable[Token]:
    for token in tokens:
        yield token
        if token.children:
            yield from _walk(token.children)


def _candidates(tokens: list[Token]) -> Iterable[str]:
    """Find possible notation, leaving molecular validity to the existing renderer."""
    seen: set[str] = set()
    for token in _walk(tokens):
        explicit = token.type == "code_inline" or (
            token.type == "fence" and token.info.strip().lower() in {"smiles", "smi"}
        )
        if not explicit and token.type != "text":
            continue
        # URLs, artifact hashes and reaction SMILES are not individual molecules.
        for word in token.content.split():
            if "://" in word or "sha256:" in word or ">" in word:
                continue
            for match in _SMILES_TOKEN.finditer(word):
                candidate = match.group().strip(".,;:")
                if not candidate or len(candidate) > 2000 or candidate in seen:
                    continue
                if not _SMILES_ALPHABET.fullmatch(candidate):
                    continue
                if not explicit and not (
                    re.search(r"[=#[\]()0-9]", candidate)
                    or re.fullmatch(r"(?:Br|Cl|[BCNOPSFI]){2,}", candidate)
                ):
                    continue
                seen.add(candidate)
                yield candidate
                if len(seen) >= _MAX_CANDIDATES:
                    return


@lru_cache(maxsize=64)
def present_message(
    text: str, conversation_id: str,
    references: tuple[tuple[str, str, str], ...] = (),
) -> dict[str, Any]:
    """Render untrusted Markdown safely and depict explicit parseable SMILES.

    This is a disposable view, not scientific evidence. Original messages and
    artifacts are unchanged. Cache work across progress polls and page reloads.
    """
    if not re.fullmatch(r"[0-9a-f]{32}", conversation_id):
        raise ValueError("Invalid conversation identifier")
    markdown = MarkdownIt("commonmark", {"html": False}).enable(["table", "strikethrough"])
    # Generated answers cannot cause external image loads or inject raw HTML.
    markdown.disable("image")
    tokens = markdown.parse(text)
    citations = {ref: (title, url) for ref, title, url in references}

    def citation(reference: str) -> tuple[str, str]:
        if reference not in citations:
            citations[reference] = (
                f"Saved evidence {len(citations) + 1}",
                f"/api/v1/scientific/conversations/{conversation_id}/artifacts/{reference}",
            )
        return citations[reference]

    # Hashes in prose or inline code become readable links. Keep fenced code
    # literal and never nest generated links inside existing Markdown links.
    for token in tokens:
        if not token.children:
            continue
        children = []
        current_reference = None
        in_link = False
        for child in token.children:
            if child.type == "link_open":
                in_link = True
                href = child.attrGet("href") or ""
                current_reference = href if _REFERENCE.fullmatch(href) else None
            elif child.type == "link_close":
                in_link = False
                current_reference = None
            if child.type not in {"text", "code_inline"}:
                children.append(child)
                continue
            if in_link:
                if current_reference and _REFERENCE.fullmatch(child.content):
                    child.type, child.tag = "text", ""
                    child.content = citation(current_reference)[0]
                children.append(child)
                continue
            cursor = 0
            for match in _REFERENCE.finditer(child.content):
                if match.start() > cursor:
                    fragment = Token(child.type, child.tag, 0)
                    fragment.content = child.content[cursor:match.start()]
                    children.append(fragment)
                title, _ = citation(match.group())
                opening = Token("link_open", "a", 1)
                opening.attrSet("href", match.group())
                label = Token("text", "", 0)
                label.content = title
                children.extend((opening, label, Token("link_close", "a", -1)))
                cursor = match.end()
            if cursor == 0:
                children.append(child)
            elif cursor < len(child.content):
                fragment = Token(child.type, child.tag, 0)
                fragment.content = child.content[cursor:]
                children.append(fragment)
        token.children = children
    for token in _walk(tokens):
        if token.type != "link_open":
            continue
        href = token.attrGet("href") or ""
        if _REFERENCE.fullmatch(href):
            _, url = citation(href)
            # Only validated source web URLs or our own scoped artifact path.
            artifact = f"/api/v1/scientific/conversations/{conversation_id}/artifacts/{href}"
            token.attrSet("href", url if urlsplit(url).scheme.lower() in {"http", "https"} else artifact)
        elif urlsplit(href).scheme.lower() not in {"https", "http"}:
            token.attrSet("href", "#")
        token.attrSet("target", "_blank")
        token.attrSet("rel", "noopener noreferrer")
    drawings = []
    for smiles in _candidates(tokens):
        try:
            # Invalid candidates remain in the text, without noisy parser logs.
            with rdBase.BlockLogs():
                svg = render_molecule_image_bytes(
                    smiles, size=(260, 180), image_format="svg",
                    render_preset="web_consistent", expand_canvas=True,
                )
        except (ValueError, RuntimeError):
            continue
        drawings.append({
            "smiles": smiles,
            "image_url": "data:image/svg+xml;base64," + base64.b64encode(svg).decode("ascii"),
        })
        if len(drawings) == _MAX_STRUCTURES:
            break
    return {
        "html": markdown.renderer.render(tokens, markdown.options, {}),
        "structures": drawings,
    }


def present_conversation(conversation: dict[str, Any]) -> dict[str, Any]:
    """Add presentation fields without mutating saved turns or agent answers."""
    identity = conversation["id"]
    turns = []
    for turn in conversation["turns"]:
        view = {**turn, "question_presentation": present_message(turn["question"], identity)}
        if comparison := turn.get("route_comparison"):
            view["route_comparison"] = _comparison_view(comparison)
        if turn.get("answer"):
            # Some CLI versions omit the final message's phase, so its text is
            # also saved as an agent_update. Render the answer once, keeping
            # genuine commentary and the original runtime history intact.
            answer_preview = activity_detail({
                "type": "agent_message", "text": turn["answer"]["answer_markdown"],
            })
            if answer_preview and "progress" in turn:
                view["progress"] = [
                    row for row in turn["progress"]
                    if row.get("kind") != "agent_update" or row.get("detail") != answer_preview
                ]
            references = ()
            if turn["answer"].get("schema_version") == "scientific_answer.v2":
                view["structured_presentation"] = _structured_view(
                    json.dumps(turn["answer"], sort_keys=True), identity,
                    json.dumps(turn.get("step_precedent_evidence", {}), sort_keys=True),
                    json.dumps(turn.get("step_assessment_evidence", {}), sort_keys=True),
                    json.dumps(turn.get("literature_image_evidence", {}), sort_keys=True),
                )
                references = tuple(
                    (source["artifact_ref"], source["title"], source["url"] or source["artifact_url"])
                    for source in view["structured_presentation"].get("sources", [])
                )
            view["answer_presentation"] = present_message(turn["answer"]["answer_markdown"], identity, references)
        turns.append(view)
    return {**conversation, "turns": turns}


@lru_cache(maxsize=64)
def _source_scheme(reaction_smiles: str) -> tuple[str, float] | None:
    """Render a recorded example once, retaining unsupported reactions as text."""
    try:
        with rdBase.BlockLogs():
            svg = render_reaction_image_bytes(reaction_smiles, image_format="svg",
                                              render_preset="web_consistent")
        return _svg_url(svg), float(ET.fromstring(svg).get("width").removesuffix("px"))
    except (ValueError, RuntimeError):
        return None


def _comparison_step(step: dict[str, Any]) -> dict[str, Any]:
    """Draw source reactions separately from the step under consideration."""
    view = dict(step)
    for key in ("closest_supporting_match", "closest_adverse_match", "closest_match"):
        match = step.get(key)
        if not match or not match.get("reaction_smiles"):
            continue
        if key == "closest_match" and match in (step.get("closest_supporting_match"), step.get("closest_adverse_match")):
            continue
        if scheme := _source_scheme(match["reaction_smiles"]):
            view[key] = {**match, "image_url": scheme[0], "scheme_width": scheme[1]}
    return view


def _comparison_view(comparison: dict[str, Any]) -> dict[str, Any]:
    """Draw only unambiguous endpoints on the exact canonical target used for tracing."""
    alternatives = []
    for item in comparison.get("alternatives", []):
        row = dict(item)
        row["steps"] = {key: _comparison_step(step) for key, step in item.get("steps", {}).items()}
        alternatives.append(row)
        colors = {tuple(bond["pairs"][0]): ((1.0, 0.63, 0.18) if bond["shared"] else (0.25, 0.79, 0.74))
                  for bond in item["bonds"] if len(bond["pairs"]) == 1}
        if colors:
            try:
                row["image_url"] = _svg_url(render_molecule_image_bytes(
                    comparison["target_smiles"], size=(350, 190), image_format="svg",
                    highlight_bond_colors=colors,
                ))
            except (ValueError, RuntimeError):
                row["drawing_warning"] = "Could not draw the traced target bonds."
    return {**comparison, "alternatives": alternatives}


def _svg_url(svg: bytes) -> str:
    return "data:image/svg+xml;base64," + base64.b64encode(svg).decode("ascii")


def _route_overview(steps: list[dict[str, Any]]) -> str:
    """Draw declared step dependencies, without asserting chemical feasibility."""
    root = ET.Element("svg", {
        "xmlns": "http://www.w3.org/2000/svg", "viewBox": f"0 0 660 {len(steps) * 90 + 20}",
        "role": "img", "aria-label": "Declared route step dependencies",
    })
    ET.SubElement(root, "title").text = "Declared route dependencies; not a feasibility assessment"
    positions = {step["id"]: index for index, step in enumerate(steps)}
    for index, step in enumerate(steps):
        y = 15 + index * 90
        for parent in step["after_step_ids"]:
            parent_y = 15 + positions[parent] * 90 + 48
            lane = 12 + (index % 3) * 8
            ET.SubElement(root, "path", {
                "d": f"M 40 {parent_y} H {lane} V {y + 24} H 37",
                "fill": "none", "stroke": "#668477", "stroke-width": "2",
            })
            ET.SubElement(root, "path", {"d": f"M 32 {y + 19} L 40 {y + 24} L 32 {y + 29}", "fill": "#668477"})
        ET.SubElement(root, "rect", {"x": "40", "y": str(y), "width": "600", "height": "48", "rx": "7", "fill": "#edf3eb", "stroke": "#a8bfae"})
        ET.SubElement(root, "text", {"x": "55", "y": str(y + 29), "font-family": "sans-serif", "font-size": "15", "fill": "#16342f"}).text = f"Step {index + 1} · {step['title'][:55]} · {step['basis']}"
    return _svg_url(ET.tostring(root, encoding="utf-8"))


@lru_cache(maxsize=32)
def _structured_view(
    payload: str, identity: str, precedent_payload: str = "{}", assessment_payload: str = "{}",
    literature_image_payload: str = "{}",
) -> dict[str, Any]:
    """Produce disposable structure/route SVGs from explicit answer objects."""
    raw = json.loads(payload)
    try:
        answer = ScientificAnswer.model_validate({key: raw[key] for key in ScientificAnswer.model_fields if key in raw})
    except ValueError:
        return {"error": "The saved structured answer does not satisfy its schema. Its original explanation remains below."}
    view = answer.model_dump()
    molecules = {item["id"]: item for item in view["molecules"]}
    for molecule in molecules.values():
        try:
            with rdBase.BlockLogs():
                molecule["image_url"] = _svg_url(render_molecule_image_bytes(
                    molecule["smiles"], size=(260, 180), image_format="svg",
                    render_preset="web_consistent", expand_canvas=True,
                ))
            molecule["drawing_status"] = "drawn"
        except (ValueError, RuntimeError):
            molecule["drawing_status"] = "invalid_or_unsupported_notation"
    steps = {item["id"]: item for item in view["steps"]}
    precedent_evidence = json.loads(precedent_payload)
    assessment_evidence = json.loads(assessment_payload)
    literature_image_evidence = json.loads(literature_image_payload)
    for step in steps.values():
        step["assessment_evidence"] = assessment_evidence.get(step["id"], {})
        for section in ("structural_assessments", "recipe_assessments"):
            for record in step["assessment_evidence"].get(section, []):
                record["artifact_url"] = (
                    f"/api/v1/scientific/conversations/{identity}/artifacts/{record['artifact_ref']}"
                )
        step["supporting_evidence"] = _supporting_evidence(precedent_evidence.get(step["id"], []), identity)
        step["reaction_smiles"] = (
            join_molecule_components(molecules[key]["smiles"] for key in step["reactant_ids"])
            + ">>" + join_molecule_components(molecules[key]["smiles"] for key in step["product_ids"])
        )
        try:
            with rdBase.BlockLogs():
                svg = render_annotated_scheme_svg(
                    tuple(SchemeMolecule(molecules[key]["name"], molecules[key]["smiles"], key)
                          for key in step["reactant_ids"]),
                    tuple(SchemeMolecule(molecules[key]["name"], molecules[key]["smiles"]) for key in step["product_ids"]),
                    title=step["title"], basis=step["basis"],
                    conditions=tuple(SchemeAnnotation(item["text"], item["basis"]) for item in step["conditions"]),
                    yield_info=SchemeAnnotation(step["yield_info"]["text"], step["yield_info"]["basis"]) if step["yield_info"] else None,
                )
                step["image_url"] = _svg_url(svg)
                step["scheme_width"] = float(ET.fromstring(svg).get("width"))
            step["drawing_status"] = "drawn"
        except (ValueError, RuntimeError):
            step["drawing_status"] = "invalid_or_unsupported_notation"
        step["literature_reactions"] = [
            _literature_reaction_view(item) for item in step["literature_reactions"]
        ]
        for reaction in step["literature_reactions"]:
            prefix = f"/api/v1/scientific/conversations/{identity}/artifacts/"
            if reaction.get("preparation_ref"):
                reaction["preparation_artifact_url"] = prefix + reaction["preparation_ref"]
                image_evidence = literature_image_evidence.get(reaction["preparation_ref"], {})
                reaction["captured_images"] = image_evidence.get("images", [])
                reaction["captured_images_omitted"] = image_evidence.get("omitted_count", 0)
                reaction["captured_image_status"] = image_evidence.get("status", "not_recorded")
            for participant in [*reaction["reactants"], *reaction["products"]]:
                if participant.get("evidence_ref"):
                    participant["evidence_artifact_url"] = prefix + participant["evidence_ref"]
    answer_steps = {step.id: step for step in answer.steps}
    for route, declared in zip(view["routes"], answer.routes):
        route["operation_counts"] = declared.operation_counts(answer_steps)
        route_steps = [steps[key] for key in route["step_ids"]]
        try:
            linear = all(
                set(step["after_step_ids"]) == (
                    {route_steps[index - 1]["id"]} if index else set()
                ) for index, step in enumerate(route_steps)
            )
            with rdBase.BlockLogs():
                if linear:
                    svg = render_route_scheme_svg(tuple(RouteSchemeStep(
                        step["reaction_smiles"], basis=step["basis"],
                        above=tuple(SchemeAnnotation(item["text"], item["basis"]) for item in step["conditions"]),
                        reagents=tuple(SchemeAnnotation(item["text"], item["basis"]) for item in step["reagents"]),
                        yield_info=SchemeAnnotation(step["yield_info"]["text"], step["yield_info"]["basis"]) if step["yield_info"] else None,
                    ) for step in route_steps), title=route["title"], compact_conditions=True)
                else:
                    svg = render_branched_route_scheme_svg(tuple(BranchedRouteStep(
                        id=step["id"], title=step["title"], basis=step["basis"],
                        after_step_ids=tuple(step["after_step_ids"]),
                        reactants=tuple(SchemeMolecule(
                            molecules[key]["name"], molecules[key]["smiles"], key,
                        ) for key in step["reactant_ids"]),
                        products=tuple(SchemeMolecule(
                            molecules[key]["name"], molecules[key]["smiles"], key,
                        ) for key in step["product_ids"]),
                        conditions=tuple(SchemeAnnotation(item["text"], item["basis"]) for item in step["conditions"]),
                        reagents=tuple(SchemeAnnotation(item["text"], item["basis"]) for item in step["reagents"]),
                        yield_info=SchemeAnnotation(step["yield_info"]["text"], step["yield_info"]["basis"]) if step["yield_info"] else None,
                    ) for step in route_steps), title=route["title"], compact_conditions=True)
            route["image_url"] = _svg_url(svg)
            route["scheme_width"] = float(ET.fromstring(svg).get("width"))
            route["drawing_status"] = "linear_scheme" if linear else "branched_scheme"
        except (ValueError, RuntimeError) as exc:
            route["image_url"] = _route_overview(route_steps)
            route["drawing_status"] = "dependency_overview"
            route["drawing_warning"] = str(exc)
        produced = {key for step in route_steps for key in step["product_ids"]}
        consumed = {key for step in route_steps for key in step["reactant_ids"]}
        route["unreached_target_ids"] = sorted(set(answer.target_molecule_ids) - (produced - consumed))
    for source in view["sources"]:
        source["artifact_url"] = f"/api/v1/scientific/conversations/{identity}/artifacts/{source['artifact_ref']}"
    return view


def _literature_reaction_view(reaction: dict[str, Any]) -> dict[str, Any]:
    """Draw supplied source structures without copying the proposed step graph."""
    view = json.loads(json.dumps(reaction))
    view["reaction_smiles"] = (
        ".".join(item["smiles"] for item in view["reactants"])
        + ">>" + ".".join(item["smiles"] for item in view["products"])
    )
    reconstructed = view["structure_origin"] == "reconstructed_from_description"
    try:
        with rdBase.BlockLogs():
            svg = render_annotated_scheme_svg(
                tuple(SchemeMolecule(item["name"], item["smiles"]) for item in view["reactants"]),
                tuple(SchemeMolecule(item["name"], item["smiles"]) for item in view["products"]),
                title=view["title"], basis="proposed" if reconstructed else "reported",
                conditions=tuple(SchemeAnnotation(item["text"], item["basis"]) for item in view["conditions"]),
                yield_info=SchemeAnnotation(view["yield_info"]["text"], "reported") if view["yield_info"] else None,
            )
        view["image_url"] = _svg_url(svg)
        view["scheme_width"] = float(ET.fromstring(svg).get("width"))
        view["drawing_status"] = "drawn"
    except (ValueError, RuntimeError):
        view["drawing_status"] = "invalid_or_unsupported_notation"
    return view


def _supporting_evidence(records: list[dict[str, Any]], identity: str) -> list[dict[str, Any]]:
    """Render server-resolved inspection records; never accept agent-authored source cards."""
    output = json.loads(json.dumps(records))
    for record in output:
        if record.get("artifact_ref"):
            record["artifact_url"] = f"/api/v1/scientific/conversations/{identity}/artifacts/{record['artifact_ref']}"
        for precedent in record.get("precedents", []):
            if scheme := _source_scheme(precedent["reaction_smiles"]):
                precedent["image_url"], precedent["scheme_width"] = scheme
                precedent["drawing_status"] = "drawn"
            else:
                precedent["drawing_status"] = "invalid_or_unsupported_notation"
            reference = precedent.get("reference_record") or {}
            precedent["reference_title"] = (reference.get("normalized_citation") or reference.get("raw_reference")
                                             or reference.get("patent_number") or reference.get("doi")
                                             or ("Saved reference reaction" if record.get("evidence_origin") == "saved_assessment" else None)
                                             or "Publication details unavailable")
            precedent["reference_url"] = None
            if reference.get("doi"):
                precedent["reference_url"] = "https://doi.org/" + quote(reference["doi"], safe="/")
            elif reference.get("patent_number"):
                precedent["reference_url"] = "https://patents.google.com/patent/" + quote(reference["patent_number"], safe="")
    return output

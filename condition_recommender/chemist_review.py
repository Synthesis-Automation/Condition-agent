"""Blind, chemistry-readable review packets for generic recommendations."""

from __future__ import annotations

import csv
import hashlib
import html
import json
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence

from rdkit import Chem
from rdkit.Chem import Draw
from condition_registry import CONDITION_RECIPE_COMPONENT_BUCKETS

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from .compatibility import assess_recipe_compatibility
from .evaluation import grouped_holdout_split
from .evaluation_identity import evaluation_identity, file_sha256
from .generic_api import recommend_indexed_signature
from .generic_indexing import (
    GenericIndexedReaction,
    build_generic_index_from_rows,
    load_generic_index,
)

CHEMIST_REVIEW_PACKET_SCHEMA_VERSION = "1.2"


def _digest(*values: str) -> str:
    return hashlib.sha256("\0".join(values).encode("utf-8")).hexdigest()


def _reaction_center_atoms(
    signature: Mapping[str, Any],
) -> dict[tuple[str, int], set[int]]:
    values: dict[tuple[str, int], set[int]] = {}
    for edit in signature.get("edits") or ():
        if not isinstance(edit, Mapping):
            continue
        for key in ("atom_1", "atom_2"):
            atom = edit.get(key)
            if not isinstance(atom, Mapping) or atom.get("side") not in {"reactant", "product"}:
                continue
            if atom.get("component_index") is None or atom.get("atom_index") is None:
                continue
            position = (atom["side"], int(atom["component_index"]))
            values.setdefault(position, set()).add(int(atom["atom_index"]))
    return values


def _write_structure_svg(row: GenericIndexedReaction, path: Path) -> bool:
    """Draw the complete recorded reaction, with edit references local to each side."""
    fields = split_reaction_fields(row.reaction_smiles)
    if len(fields) != 3:
        return False
    panel_width, cell_height, arrow_width, header_height = 420, 200, 72, 38
    width = 2 * panel_width + arrow_width
    center_atoms = _reaction_center_atoms(row.signature)
    panels = []
    for side, field in (("reactant", fields[0]), ("product", fields[2])):
        molecules = []
        highlights = []
        for index, smiles in enumerate(field.split(".")):
            if not smiles.strip():
                return False
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None or not molecule.GetNumAtoms():
                return False
            for atom in molecule.GetAtoms():
                atom.SetAtomMapNum(0)
            molecules.append(molecule)
            indices = center_atoms.get((side, index), set())
            highlights.append(sorted(i for i in indices if 0 <= i < molecule.GetNumAtoms()))
        grid = Draw.MolsToGridImage(
            molecules, molsPerRow=1, subImgSize=(panel_width, cell_height),
            highlightAtomLists=highlights, highlightBondLists=[[] for _ in molecules],
            useSVG=True,
        )
        # The RDKit SVG is embedded as a viewport, so omit its XML declaration.
        panels.append((len(molecules), str(grid).split("?>")[-1].strip()))

    rows = max(count for count, _ in panels)
    height = header_height + rows * cell_height
    center_y = header_height + rows * cell_height // 2
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img">',
        '<title>Reactants and recorded products</title>',
        '<rect width="100%" height="100%" fill="white"/>',
    ]
    for (count, grid), side, x in zip(panels, ("reactants", "products"), (0, panel_width + arrow_width)):
        label = ("Reactant" if side == "reactants" else "Recorded product") + ("s" if count > 1 else "")
        top = header_height + (rows - count) * cell_height // 2
        svg.extend((
            f'<g id="{side}" transform="translate({x} 0)">',
            f'<text x="{panel_width // 2}" y="24" text-anchor="middle" '
            f'font-family="sans-serif" font-size="18" fill="#17212b">{label}</text>',
            f'<g transform="translate(0 {top})">{grid}</g>',
        ))
        for i in range(1, count):
            svg.append(f'<text x="{panel_width // 2}" y="{top + i * cell_height + 5}" '
                       'text-anchor="middle" font-family="sans-serif" font-size="18">+</text>')
        svg.append('</g>')
    svg.append(
        f'<path transform="translate({panel_width} {center_y})" d="M 6 0 H 65 M 55 -6 L 65 0 L 55 6" '
        'fill="none" stroke="#17212b" stroke-width="2.5"/></svg>'
    )
    path.write_text("".join(svg), encoding="utf-8")
    return True


def _negative_control(
    query: GenericIndexedReaction,
    train_rows: Sequence[GenericIndexedReaction],
    excluded_core_ids: set[str],
) -> tuple[Optional[GenericIndexedReaction], str]:
    ordered = sorted(
        train_rows,
        key=lambda row: (
            _digest(query.observation_id, row.observation_id),
            row.observation_id,
        ),
    )
    structural_mismatch = None
    query_bond_key = str(query.signature.get("bond_edit_signature_key") or "")
    for row in ordered:
        if row.recipe_core_id in excluded_core_ids:
            continue
        assessment = assess_recipe_compatibility(
            query.signature,
            row.resolved_recipe,
        )
        if not assessment.compatible:
            return row, "hard_recipe_compatibility_conflict"
        if (
            structural_mismatch is None
            and str(row.signature.get("bond_edit_signature_key") or "")
            != query_bond_key
        ):
            structural_mismatch = row
    if structural_mismatch is not None:
        return structural_mismatch, "incompatible_bond_edit_precedent"
    return None, ""


def _blind_recipe(recipe: Mapping[str, Any]) -> dict[str, Any]:
    """Show the same experiment fields for every candidate and withhold their origins."""
    result = {key: recipe.get(key) for key in ("temperature_c", "time_h", "pressure_bar",
              "atmosphere", "concentration_m", "declared_absences") if recipe.get(key) is not None}
    for bucket in CONDITION_RECIPE_COMPONENT_BUCKETS:
        if recipe.get(bucket):
            result[bucket] = [{key: item[key] for key in ("canonical_name", "raw_identifier", "cas",
                              "amount", "amount_unit", "quantity_status") if item.get(key) is not None}
                              for item in recipe[bucket]]
    result["stages"] = [{key: value for key, value in stage.items() if key in {"stage_index", "temperature_c", "time_h", "atmosphere"}}
                        for stage in recipe.get("stages", ())]
    return result


def _review_packet_html(packet_rows: Sequence[Mapping[str, Any]]) -> str:
    cases = []
    for case in packet_rows:
        candidates = []
        for candidate in case.get("candidates") or ():
            recipe = json.dumps(
                candidate.get("resolved_recipe") or {},
                ensure_ascii=False,
                indent=2,
                sort_keys=True,
            )
            candidates.append(
                "<article class=\"candidate\">"
                f"<h3>{html.escape(str(candidate['candidate_id']))}</h3>"
                "<h4>Canonical condition recipe</h4>"
                f"<pre>{html.escape(recipe)}</pre>"
                "</article>"
            )
        transformation = json.dumps(
            case.get("observed_transformation") or {},
            ensure_ascii=False,
            indent=2,
            sort_keys=True,
        )
        structure = case.get("structure_svg")
        image = (
            f'<img src="{html.escape(str(structure))}" '
            'alt="Reactants on the left and recorded products on the right">'
            if structure
            else '<p class="muted">The full reaction could not be drawn. See the reaction SMILES below.</p>'
        )
        cases.append(
            "<section class=\"case\">"
            f"<h2>{html.escape(str(case['case_id']))}</h2>"
            f"{image}"
            "<h3>Reaction SMILES</h3>"
            f"<code>{html.escape(str(case['query_reaction_smiles']))}</code>"
            "<h3>Observed structural transformation</h3>"
            f"<pre>{html.escape(transformation)}</pre>"
            f"<div class=\"candidate-grid\">{''.join(candidates)}</div>"
            "</section>"
        )
    return """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Blind generic-condition chemist review</title>
<style>
body { font-family: system-ui, sans-serif; margin: 2rem auto; max-width: 1200px;
       color: #17212b; line-height: 1.45; }
.notice { background: #eef6ff; border-left: 5px solid #356da8; padding: 1rem; }
.case { border-top: 3px solid #27384a; margin-top: 2.5rem; padding-top: 1rem; }
.candidate-grid { display: grid; gap: 1rem;
                  grid-template-columns: repeat(auto-fit, minmax(300px, 1fr)); }
.candidate { border: 1px solid #b7c2cc; border-radius: 6px; padding: 1rem; }
img { max-width: 100%; background: white; }
pre, code { background: #f4f6f8; overflow-wrap: anywhere; white-space: pre-wrap; }
pre { padding: .75rem; }
.muted { color: #65717d; }
@media print { .case { break-before: page; } }
</style>
</head>
<body>
<h1>Blind generic-condition chemist review</h1>
<div class="notice">
For each candidate, judge whether its conditions are compatible with converting the
reactants on the left into the recorded product or products on the right. Consider
the reacting site, stereochemistry when specified, and other groups that must survive.
Record one decision per candidate in <b>review_form.csv</b> using
compatible, compatible_with_caution, incompatible, or uncertain.
</div>
""" + "".join(cases) + """
</body>
</html>
"""


def generate_chemist_review_packet(
    index_path: str | Path,
    output_dir: str | Path,
    *,
    max_cases: int = 300,
    seed: int = 17,
    top_k: int = 3,
    minimum_pool_size: int | None = None,
    experimental_shared_core: bool = True,
    purpose: str = "development",
) -> Dict[str, Any]:
    """Generate randomized review candidates and a separate answer key."""
    if max_cases < 1 or top_k < 1:
        raise ValueError("review case and candidate limits must be positive")
    if purpose not in {"development", "release_review"}:
        raise ValueError("Unknown chemist review purpose")
    index = load_generic_index(index_path)
    identity = evaluation_identity(index, shared=experimental_shared_core, minimum_pool_size=minimum_pool_size)
    split = grouped_holdout_split(index.rows, test_fraction=0.2, seed=seed)
    train_index = build_generic_index_from_rows(split.train_rows)
    selected_queries = sorted(
        split.test_rows,
        key=lambda row: (
            _digest(str(seed), row.canonical_reaction_id, row.observation_id),
            row.observation_id,
        ),
    )[:max_cases]
    destination = Path(output_dir)
    existing_form = destination / "review_form.csv"
    if existing_form.is_file():
        with existing_form.open(encoding="utf-8-sig", newline="") as handle:
            if any(any(row.get(field) for field in ("chemist_decision", "chemist_confidence", "chemist_comments"))
                   for row in csv.DictReader(handle)):
                raise FileExistsError("A chemist has started this form. Use a new packet directory.")
    structures = destination / "structures"
    structures.mkdir(parents=True, exist_ok=True)
    shared_index = None
    shared_manifest = None
    if experimental_shared_core:
        from .shared_core_index import build_shared_core_index, load_shared_core_index

        shared_path = destination / "train.shared_core.sqlite"
        shared_manifest = build_shared_core_index(train_index, shared_path)
        shared_index = load_shared_core_index(shared_path, train_index)
    packet_rows = []
    answer_rows = []
    form_rows = []
    control_count = 0
    for case_number, row in enumerate(selected_queries, start=1):
        case_id = f"REVIEW-{case_number:04d}"
        structure_path = structures / f"{case_id}.svg"
        has_structure = _write_structure_svg(row, structure_path)
        result = recommend_indexed_signature(
            row.signature,
            train_index,
            molecular_features=row.molecular_features,
            reaction_core=row.reaction_core,
            query_reaction_smiles=row.reaction_smiles,
            top_k=top_k,
            minimum_pool_size=minimum_pool_size,
            shared_core_index=shared_index,
        )
        candidates = []
        answers = {}
        recommended_cores = {
            recommendation.recipe_core_id for recommendation in result.recommendations
        }
        for recommendation in result.recommendations:
            candidate_id = "CAND1:" + _digest(
                case_id,
                recommendation.recipe_core_id,
                *( (json.dumps(recommendation.source_input_requirements, sort_keys=True),)
                   if experimental_shared_core else ()),
            )[:20]
            candidates.append(
                {
                    "candidate_id": candidate_id,
                    "recipe_core_id": recommendation.recipe_core_id,
                    "recipe_variant_ids": recommendation.recipe_variant_ids,
                    "resolved_recipe": recommendation.resolved_recipe,
                    "matching_chemistry": recommendation.explanation,
                    "cautions": recommendation.cautions,
                    "precedent_reaction_ids": (
                        recommendation.precedent_reaction_ids
                    ),
                    "precedent_reaction_smiles": (
                        recommendation.precedent_reaction_smiles
                    ),
                    "precedent_reference_ids": (
                        recommendation.precedent_reference_ids
                    ),
                }
            )
            answers[candidate_id] = {
                "source_kind": "recommendation",
                "model_rank": recommendation.rank,
                "reason": recommendation.retrieval_level,
            }
        negative, negative_reason = _negative_control(
            row,
            split.train_rows,
            recommended_cores,
        )
        if negative is not None:
            candidate_id = "CAND1:" + _digest(
                case_id,
                negative.recipe_core_id,
                "negative",
            )[:20]
            candidates.append(
                {
                    "candidate_id": candidate_id,
                    "recipe_core_id": negative.recipe_core_id,
                    "recipe_variant_ids": (negative.recipe_id,),
                    "resolved_recipe": negative.resolved_recipe,
                    "matching_chemistry": (),
                    "cautions": (
                        "Assess compatibility with the query transformation",
                    ),
                    "precedent_reaction_ids": (negative.reaction_id,),
                    "precedent_reaction_smiles": (negative.reaction_smiles,),
                    "precedent_reference_ids": (
                        (negative.reference_id,) if negative.reference_id else ()
                    ),
                }
            )
            answers[candidate_id] = {
                "source_kind": "negative_control",
                "model_rank": None,
                "reason": negative_reason,
            }
            control_count += 1
        candidates.sort(
            key=lambda candidate: (
                _digest(str(seed), case_id, candidate["candidate_id"]),
                candidate["candidate_id"],
            )
        )
        # Origins, scores, explanations and evidence counts reveal the treatment.
        # Keep them in the key while the reviewer sees the same fields for every option.
        for position, candidate in enumerate(candidates, 1):
            old_id = candidate["candidate_id"]
            anonymous_id = f"{case_id}-{position:02d}"
            answers[anonymous_id] = {**answers.pop(old_id), "candidate_details": candidate}
            recipe = candidate["resolved_recipe"]
            candidates[position - 1] = {"candidate_id": anonymous_id, "resolved_recipe": _blind_recipe(recipe)}
        packet_rows.append(
            {
                "case_id": case_id,
                "query_reaction_smiles": row.reaction_smiles,
                "structure_svg": (
                    structure_path.relative_to(destination).as_posix()
                    if has_structure
                    else None
                ),
                "observed_transformation": {
                    "transformation_class": row.transformation_class,
                    "named_family": row.named_family or None,
                    "formed_bond_types": row.signature.get("formed_bond_types") or (),
                    "broken_bond_types": row.signature.get("broken_bond_types") or (),
                    "order_changes": row.signature.get("order_changes") or (),
                    "hydrogen_changes": row.signature.get("hydrogen_changes") or (),
                    "reaction_scope": (
                        (row.signature.get("topology") or {}).get(
                            "reaction_scope"
                        )
                    ),
                },
                "candidates": candidates,
                "reviewer_decision": "",
                "reviewer_comments": "",
            }
        )
        for candidate in candidates:
            answer_rows.append(
                {
                    "case_id": case_id,
                    "candidate_id": candidate["candidate_id"],
                    **answers[candidate["candidate_id"]],
                }
            )
            form_rows.append(
                {
                    "case_id": case_id,
                    "candidate_id": candidate["candidate_id"],
                    "structure_svg": (
                        structure_path.relative_to(destination).as_posix()
                        if has_structure
                        else ""
                    ),
                    "chemist_decision": "",
                    "chemist_confidence": "",
                    "chemist_comments": "",
                }
            )
    (destination / "review_packet.jsonl").write_text(
        "".join(
            json.dumps(value, ensure_ascii=False, sort_keys=True) + "\n"
            for value in packet_rows
        ),
        encoding="utf-8",
    )
    (destination / "review_packet.html").write_text(
        _review_packet_html(packet_rows),
        encoding="utf-8",
    )
    (destination / "answer_key.jsonl").write_text(
        "".join(
            json.dumps(value, ensure_ascii=False, sort_keys=True) + "\n"
            for value in answer_rows
        ),
        encoding="utf-8",
    )
    with (destination / "review_form.csv").open(
        "w",
        encoding="utf-8-sig",
        newline="",
    ) as handle:
        fields = (
            "case_id",
            "candidate_id",
            "structure_svg",
            "chemist_decision",
            "chemist_confidence",
            "chemist_comments",
        )
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(form_rows)
    report = {
        "schema_version": CHEMIST_REVIEW_PACKET_SCHEMA_VERSION,
        "artifact_type": "generic_chemist_review_packet",
        "index_path": str(Path(index_path)),
        "index_sha256": file_sha256(Path(index_path)),
        "evaluation_identity": identity,
        "purpose": purpose,
        "immutable_files": {name: file_sha256(destination / name)
                            for name in ("review_packet.jsonl", "review_packet.html", "answer_key.jsonl")},
        "structure_sha256": {path.name: file_sha256(path) for path in sorted(structures.glob("*.svg"))},
        "seed": seed,
        "max_cases": max_cases,
        "top_k": top_k,
        "minimum_pool_size": minimum_pool_size,
        "case_count": len(packet_rows),
        "candidate_count": len(answer_rows),
        "negative_control_count": control_count,
        "experimental_shared_core": experimental_shared_core,
        "shared_core_manifest": shared_manifest,
        "shared_core_artifact_sha256": (
            file_sha256(destination / "train.shared_core.sqlite") if experimental_shared_core else None
        ),
        "split": {
            "train_row_count": len(split.train_rows),
            "test_row_count": len(split.test_rows),
            "leakage_group_count": len(
                set(split.train_group_ids) & set(split.test_group_ids)
            ),
        },
        "files": {
            "packet": "review_packet.jsonl",
            "html_packet": "review_packet.html",
            "answer_key": "answer_key.jsonl",
            "review_form": "review_form.csv",
            "structures": "structures/",
        },
    }
    (destination / "review_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return report


__all__ = [
    "CHEMIST_REVIEW_PACKET_SCHEMA_VERSION",
    "generate_chemist_review_packet",
]

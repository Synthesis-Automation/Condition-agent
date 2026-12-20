"""Compact read-only views of recorded science calls and captured passages."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from itertools import chain
from typing import Any

from .tables import render_table


_Row = Mapping[str, Any]


def _text(value: Any, width: int = 160) -> str:
    """Keep scalar text or collection sizes, never a representation of a nested object."""
    if value is None:
        return ""
    if isinstance(value, Mapping):
        value = value.get("code") or value.get("message") or value.get("status") or f"{len(value)} fields"
    if isinstance(value, (tuple, list)):
        value = ", ".join(_text(item) for item in value[:5]) + (f" +{len(value) - 5}" if len(value) > 5 else "")
    text = " ".join(str(value).split())
    return text if len(text) <= width else text[:width - 3] + "..."


def _fields(row: _Row, *keys: str) -> str:
    return " ".join(f"{key}={_text(row[key])}" for key in keys if row.get(key) is not None)


def _flags(*values: Any) -> str:
    flat = chain.from_iterable(v if isinstance(v, (list, tuple)) else (v,) for v in values)
    return _text(tuple(dict.fromkeys(_text(v) for v in flat if v)))


def _error(value: Any) -> str:
    if isinstance(value, Mapping):
        return _fields(value, "type", "code", "message") or "error details in artifact"
    return _text(value)


def _atom(value: _Row | None) -> str:
    if not value:
        return ""
    return (f"{value.get('element', '?')} {value.get('side', '?')}."
            f"{value.get('component_index', '?')}.{value.get('atom_index', '?')}")


def _snippet(row: _Row) -> str:
    """Center the text window at the literal match, before whitespace normalization."""
    text = row.get("text") or ""
    position = (row.get("match_start") or 0) - (row.get("start") or 0)
    start = max(0, position - 22)
    end = start + 120
    return ("..." if start else "") + _text(text[start:end]) + ("..." if end < len(text) else "")


def _strategy(row: _Row) -> dict[str, Any]:
    rep = row.get("representative") or {}
    geometry = rep.get("migration_geometry") or {}
    total, shown = row.get("total_realization_count"), row.get("returned_realization_count")
    return {
        "rank": row.get("strategy_rank"), "strategy_id": row.get("strategy_id"),
        "precursors": rep.get("precursor_smiles"), "forward": rep.get("forward_validation_status"),
        "template_refs": rep.get("independent_reference_support"),
        "strategy_refs": row.get("independent_reference_support"), "class": rep.get("strategic_class"),
        "realization_id": rep.get("realization_id"), "template_id": rep.get("template_id"),
        "flags": _flags(
            row.get("warnings"), rep.get("warnings"), rep.get("selectivity_warnings"),
            (rep.get("strategic_complexity") or {}).get("warnings"),
            _fields(geometry, "status"), f"{shown}/{total} realizations" if total and shown is not None
            and shown < total else "",
        ),
    }


def render_call(
    payload: Mapping[str, Any], *, columns: Sequence[str] | None = None,
    limit: int = 10, offset: int = 0,
) -> str:
    """Preview a saved result without re-running chemistry or claiming verification."""
    schema = payload.get("schema_version")
    capture = schema in ("literature_source.v1", "literature_excerpt.v1")
    operation = str(payload.get("operation") or schema or "artifact")
    execution = payload.get("execution_status")
    result = payload if capture else payload.get("result")
    notes: list[str] = []

    def table(rows: list[dict[str, Any]], default: tuple[str, ...], extra: tuple[str, ...] = ()) -> str:
        return render_table(
            [{"id": i, **row} for i, row in enumerate(rows, 1)],
            title=operation, columns=columns, default=default, available=("id", *default, *extra, "flags"),
            limit=limit, offset=offset, notes=tuple(dict.fromkeys(note for note in notes if note)),
        )

    if execution and execution != "completed":
        notes.append(f"execution_status={execution} {_error(payload.get('error'))}".strip())
        if not isinstance(result, Mapping) or not result:
            notes.append("No completed result.")
            return table([], ("status", "error"))
    if not isinstance(result, Mapping):
        notes.append("No structured result." if result is None else _text(result))
        return table([], ("field", "value"))

    notes.extend((
        _fields(result, "status", "valid", "search_status", "experimental_feasibility"),
        _error(result.get("error")),
        _flags(result.get("warnings"), result.get("limitations")),
        _flags(*(k for k in ("candidate_truncated", "truncated", "output_truncated", "has_more")
                 if result.get(k)), "incomplete source coverage" if result.get("source_coverage_complete") is False else ""),
    ))
    if operation == "recommend_conditions":
        from condition_registry import CONDITION_RECIPE_COMPONENT_BUCKETS

        from .condition_tables import recipe_fields

        notes.extend((_fields(result, "search_scope", "candidate_count", "retrieval_level"),
                      "Ranked candidates only. Inspect precedents before transfer."))
        projected = []
        for item in result.get("recommendations", ()):
            recipe = item.get("resolved_recipe") or {}
            fields = recipe_fields(recipe)
            projected.append({
                **fields, "ingredients": tuple(name for key in CONDITION_RECIPE_COMPONENT_BUCKETS
                                               for name in fields[key]),
                "rank": item.get("rank"), "level": item.get("retrieval_level"),
                "references": item.get("reference_support"), "observations": item.get("observation_support"),
                "screen": item.get("compatibility_status"), "recipe_id": item.get("recipe_id"),
                "precedents": item.get("precedent_reaction_ids"),
                "flags": _flags(item.get("cautions"), item.get("warnings"), recipe.get("warnings"),
                                "stages" if recipe.get("stages") else ""),
            })
        return table(projected, ("rank", "ingredients", "references", "level", "screen"),
                     ("observations", "recipe_id", "precedents", *CONDITION_RECIPE_COMPONENT_BUCKETS,
                      "temperature_c", "time_h", "substance_ids", "roles"))
    if operation == "disconnect_target":
        diagnostics = result.get("search_diagnostics") or {}
        notes.extend((
            _fields(result, "canonical_target_smiles", "selection_mode"),
            _fields(diagnostics, "budget_limited", "strategy_target_met", "validation_attempt_count"),
            "Representative proposals only. Template refs describe template support. Strategy refs are maxima.",
        ))
        if result.get("displaced_baseline"):
            notes.append(f"{len(result['displaced_baseline'])} displaced strategies omitted.")
        return table([_strategy(s) for s in result.get("strategies", ())],
                     ("rank", "precursors", "forward", "template_refs"),
                     ("strategy_id", "realization_id", "template_id", "class", "strategy_refs"))

    if operation == "predict_retrochimera":
        notes.append("Model proposals. Scores do not establish feasibility.")
        return table([{
            "rank": row.get("supplier_rank"), "reaction": row.get("proposed_reaction_smiles"),
            "score": row.get("model_score"), "validation": row.get("validation_status"),
            "candidate_id": row.get("candidate_id"), "flags": _flags(row.get("warnings")),
        } for row in result.get("candidates", ())], ("rank", "reaction", "score", "validation"), ("candidate_id",))

    if operation == "assess_retro_validity":
        validity = result.get("validity") or {}
        notes.extend((_flags(result.get("artifact_warnings")), _fields(validity, "forward_execution_status")))
        return table([{
            "structure": validity.get("structural_status"), "precedent": validity.get("precedent_grade"),
            "forward": validity.get("forward_status"), "action": validity.get("suggested_action"),
            "flags": _flags(validity.get("status"), validity.get("warnings"), validity.get("cautions"),
                            validity.get("unresolved_checks")),
        }], ("structure", "precedent", "forward", "action"))

    if operation == "analyze_reaction":
        observation = result.get("observation") or {}
        completeness = result.get("reaction_completeness") or {}
        notes.extend((
            _fields(result, "input_reaction_smiles", "evidence_quality", "named_family"),
            "Observation " + _fields(observation, "valid", "evidence_quality") if observation and any(
                observation.get(key) != result.get(key) for key in ("valid", "evidence_quality")
            ) else "",
            "Completeness " + _fields(completeness, "status") if completeness else "",
            _flags(observation.get("warnings"), observation.get("error"), completeness.get("warnings"),
                   (result.get("interpretation") or {}).get("warnings")),
            "Atom references use side.component.atom with zero-based input indices.",
        ))
        return table([{
            "edit": edit["edit_type"], "first": _atom(edit.get("atom_1")), "second": _atom(edit.get("atom_2")),
            "before": edit.get("old_order"), "after": edit.get("new_order"), "evidence": edit.get("evidence"),
            "confidence": edit.get("confidence"), "flags": _flags(edit.get("warnings")),
        } for edit in observation.get("edits", ())],
            ("edit", "first", "second", "before", "after"), ("evidence", "confidence"))

    if operation in ("analyze_molecule", "inspect_reactive_sites"):
        molecule = result.get("molecule") or result
        notes.extend((
            _fields(molecule, "canonical_smiles", "molecular_formula", "formal_charge"),
            _fields(molecule, "motif_site_index_scope", "atom_id_scope"),
            _fields(result, "selected_atom_ids", "radius"),
        ))
        if molecule.get("stereocenters"):
            centers = [f"{s['atom_index']}={s.get('assignment') or '?'}" for s in molecule["stereocenters"]]
            notes.append(f"Stereo ({molecule.get('atom_index_scope', 'atom indices')}) {_text(centers)}")
        groups = ("sites", "other_sites", "reactive_sites", "motifs")
        return table([{
            "kind": group, "label": item.get("chemist_label"), "component": item.get("component_index"),
            "atoms": _text(item.get("atom_indices")), "availability": item.get("availability"),
            "type": item.get("site_type") or item.get("motif_id"), "flags": _flags(item.get("warnings")),
        } for group in groups for item in result.get(group, ())],
            ("kind", "label", "component", "atoms", "availability"), ("type",))

    if operation == "compare_molecules":
        notes.extend((
            _fields(result, "same_constitution", "stereo_relationship", "core_atom_count"),
            _fields(result, "left_coverage", "right_coverage", "alignment_count_observed"),
            _fields(result, "alignment_ambiguous", "alignments_truncated", "embeddings_truncated", "search_timed_out"),
        ))
        for side in ("left", "right"):
            mol = result.get(side) or {}
            notes.append(f"{side} {_fields(mol, 'canonical_smiles', 'atom_id_scope')} {_flags(mol.get('warnings'))}".strip())
        return table([{
            "left_only": _text(row.get("left_only_atom_ids")), "right_only": _text(row.get("right_only_atom_ids")),
            "pairs": _text([f"{a}->{b}" for a, b in row.get("atom_pairs", ())]),
            "flags": _flags(row.get("warnings")),
        } for row in result.get("alignments", ())], ("left_only", "right_only"), ("pairs",))

    if capture:
        extraction = result.get("extraction") or {}
        notes.extend((
            _fields(result, "acquisition", "retrieval_status", "verification", "text_characters"),
            _fields(result, "claim_support", "review_status", "experimental_verification"),
            _fields(result, "source_url", "reported_locator"),
            _fields(result.get("location") or {}, "start", "end", "pages"),
            _error(extraction.get("error")), _flags(extraction.get("limitations")),
            "Text excerpt truncated." if len((extraction or result).get("text") or "") > 120 else "",
        ))
        return table([{
            "title": result.get("title"), "extraction": extraction.get("status"),
            "text": _snippet(result) if not extraction else _snippet(extraction),
            "source_ref": result.get("source_ref"), "flags": _flags(result.get("claim_support")),
        }], ("title", "extraction", "text"), ("source_ref",))

    if operation == "search_captured_sources":
        notes.extend((
            _fields(result, "scope", "total", "offset", "next_offset"),
            "Literal matches in captured text. Character positions are zero-based. Claim support unverified.",
        ))
        return table([{
            "query": row.get("query"), "position": row.get("match_start"), "text": _snippet(row),
            "source_ref": row.get("source_ref"), "url": row.get("source_url"),
            "start": row.get("start"), "end": row.get("end"), "flags": _flags(row.get("claim_support")),
        } for row in result.get("matches", ())], ("query", "position", "text", "source_ref"), ("url", "start", "end"))

    notes.append("Overview only. Nested results are shown as counts.")
    return table([{
        "field": name, "value": f"{len(value)} items" if isinstance(value, (list, tuple, Mapping)) else _text(value),
        "flags": "",
    } for name, value in result.items() if name not in ("warnings", "limitations", "error", "schema_version")],
        ("field", "value"))

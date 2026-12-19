"""Choose exact draft intermediates and replace only their exclusive upstream steps."""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any

from rdkit import Chem

from condition_recommender.route_distinctions import validate_draft_routes, validate_draft_target
from reactive_taxonomy.construction_sites import construction_sites
from reactive_taxonomy.fragment_search import indexed_product
from reactive_taxonomy.route_consistency import RouteConsistencyReport, check_route_consistency
from reactive_taxonomy.route_joins import trace_route_joins

from .experimental_branches import _INTERMEDIATES, _molecule
from .route_examples import _connectivity


def _closure(report: RouteConsistencyReport, roots: set[int]) -> set[int]:
    """Collect all prerequisites of the given steps in reverse topological order."""
    required = roots.copy()
    for step in reversed(report.steps):
        if step.step in required:
            required.update(step.depends_on)
    return required


def _audit(reactions: list[str], target: str) -> RouteConsistencyReport:
    report = check_route_consistency(reactions, target_smiles=target)
    if report.status == "invalid":
        raise ValueError("INVALID_REACTION")
    if report.target_match != "exact":
        raise ValueError("TARGET_MISMATCH")
    if any(f.code == "UNLINKED_INTERMEDIATE" for f in report.findings):
        raise ValueError("UNLINKED_INTERMEDIATE")
    return report


def _issues(report: RouteConsistencyReport) -> dict[int, str]:
    """Reject ambiguous producer assignments before using a greedy handoff graph."""
    produced = Counter(p for s in report.steps for p in s.products)
    available = set()
    issues = {}
    for step in report.steps:
        if len(step.products) != 1:
            issues[step.step] = "SINGLE_PRODUCT_REQUIRED"
        elif produced[step.products[0]] > 1:
            issues[step.step] = "REPEATED_PRODUCT"
        elif step.mapping_status not in {"absent", "product_origins_checked"}:
            issues[step.step] = "MAP_UNRESOLVED"
        elif any(r in produced and r not in available for r in step.reactants):
            issues[step.step] = "NON_FORWARD_DEPENDENCY"
        available.update(step.products)
    return issues


def _position(
    report: RouteConsistencyReport, route_id: str, step: int,
) -> dict[str, Any]:
    prefix = sorted(_closure(report, {step}))
    return {
        "route_id": route_id, "step": step,
        "product_smiles": ".".join(report.steps[step - 1].products),
        "prefix_steps": prefix,
        "prefix_reactions": [report.steps[i - 1].reaction_smiles for i in prefix],
    }


def _focus(intermediates: list[str] | None) -> list[str] | None:
    if intermediates is None:
        return None
    if not isinstance(intermediates, list) or not 1 <= len(intermediates) <= _INTERMEDIATES:
        raise ValueError(f"Supply one to {_INTERMEDIATES} intermediate SMILES or omit the list")
    return list(dict.fromkeys(Chem.MolToSmiles(_molecule(value)) for value in intermediates))


def prepare_intermediates(
    target_smiles: str, routes: list[dict[str, Any]], intermediates: list[str] | None = None,
) -> dict[str, Any]:
    """Find nonfinal materials with exact isomeric identity in each validated draft.

    Prefer a prefix with a retained strategic target join, then wider draft
    coverage, then more such joins. These are lookup priorities only. The
    bounded join trace includes graph hypotheses for unmapped reactions.
    """
    validate_draft_routes(routes, minimum=1)
    validate_draft_target(target_smiles)
    target, _ = indexed_product(target_smiles)
    strategic = construction_sites(target).strategic
    connectivity = _connectivity(Chem.MolFromSmiles(target))
    focus = _focus(intermediates)
    candidates = defaultdict(list)
    warnings, omitted = [], []
    for route in routes:
        report = _audit(route["reactions"], target)
        warnings.extend(f.code for f in report.findings)
        issues = _issues(report)
        trace = trace_route_joins(route["reactions"], target)
        joins = {
            s.step: strategic.intersection(b for join in s.joins for b in join.target_bonds)
            for s in trace.steps
        }
        for step in report.steps[:-1]:
            row = _position(report, route["route_id"], step.step)
            product = row["product_smiles"]
            reason = issues.get(step.step)
            if not reason and issues.keys() & set(row["prefix_steps"]):
                reason = "UNRESOLVED_PREFIX"
            if not reason and _connectivity(Chem.MolFromSmiles(product)) == connectivity:
                reason = "TARGET_AS_INTERMEDIATE"
            if reason:
                omitted.append({
                    "route_id": route["route_id"], "step": step.step,
                    "product_smiles": product, "reason": reason,
                })
                continue
            row["strategic_join_count"] = len({
                b for i in row["prefix_steps"] for b in joins.get(i, ())
            })
            candidates[product].append(row)

    def priority(product: str) -> tuple:
        rows = candidates[product]
        retained = max(row["strategic_join_count"] for row in rows)
        return (not retained, -len(rows), -retained, product)

    if focus is not None and not set(focus) <= candidates.keys():
        raise ValueError("Each requested intermediate must be an eligible product in a draft route")
    selected = focus if focus is not None else sorted(candidates, key=priority)[:_INTERMEDIATES]
    for product in sorted(candidates.keys() - set(selected)):
        for row in candidates[product]:
            omitted.append({
                "route_id": row["route_id"], "step": row["step"], "product_smiles": product,
                "reason": "NOT_REQUESTED" if focus is not None else "INTERMEDIATE_LIMIT",
            })
    return {
        "intermediates": selected, "positions": [row for p in selected for row in candidates[p]],
        "omitted": omitted, "warnings": list(dict.fromkeys(warnings)),
    }


def _splice(
    original: RouteConsistencyReport, focal: int, branch: RouteConsistencyReport,
) -> dict[str, Any]:
    """Retain shared predecessors and verify the identity of every downstream link."""
    prefix = _closure(original, {focal})
    # Stop traversal at the focal step. Shared ancestors may themselves
    # depend on nodes inside the old prefix, which must also be retained.
    kept = {s.step for s in original.steps if s.step not in prefix}
    shared = {
        parent for s in original.steps if s.step in kept
        for parent in s.depends_on if parent in prefix and parent != focal
    }
    # The replacement can still consume an original precursor. Keep its
    # preparation unless the replacement supplies that material itself.
    inputs = {r for s in branch.steps for r in s.reactants} - {
        p for s in branch.steps for p in s.products
    }
    shared.update(s.step for s in original.steps if inputs.intersection(s.products))
    kept.update(_closure(original, shared))
    if focal in kept:
        raise ValueError("NON_FORWARD_DEPENDENCY")
    if len(kept) + branch.step_count > 20:
        raise ValueError("COMBINED_STEP_LIMIT")
    retained_products = {p for s in original.steps if s.step in kept for p in s.products}
    if any(retained_products.intersection(s.products) for s in branch.steps):
        raise ValueError("REPEATED_PRODUCT")

    combined, inserted, renumber = [], [], {}
    for step in original.steps:
        if step.step == focal:
            for new in branch.steps:
                combined.append(new.reaction_smiles)
                inserted.append(len(combined))
        elif step.step in kept:
            combined.append(step.reaction_smiles)
        else:
            continue
        renumber[step.step] = len(combined)

    report = _audit(combined, original.target_smiles)
    issues = _issues(report)
    if issues:
        raise ValueError(next(iter(issues.values())))
    for number in kept:
        expected = {renumber[i] for i in original.steps[number - 1].depends_on}
        if set(report.steps[renumber[number] - 1].depends_on) != expected:
            raise ValueError("CHANGED_HANDOFF")
    return {
        "reactions": combined, "status": "review" if report.findings else "connected",
        "warnings": list(dict.fromkeys(f.code for f in report.findings)),
        "inserted_steps": inserted, "removed_steps": sorted(prefix - kept), "kept_steps": sorted(kept),
        "combined_prefix_steps": sorted(_closure(report, {inserted[-1]})),
    }


def substitute_intermediate(
    target_smiles: str, route: dict[str, Any], position: dict[str, Any], reactions: list[str],
) -> dict[str, Any]:
    """Return a graph-checked proposal without inheriting support for the revised route.

    Kept and removed numbers refer to the draft. Insertions refer to the
    combined list. Every step number is one-based. Connectivity alone says
    nothing about experimental feasibility or the provenance of any step.
    """
    try:
        validate_draft_target(target_smiles)
        validate_draft_routes([route], minimum=1)
        original = _audit(route["reactions"], target_smiles)
        focal = position.get("step") if isinstance(position, dict) else None
        if type(focal) is not int or not 1 <= focal < original.step_count:
            raise ValueError("INVALID_POSITION")
        expected = _position(original, route["route_id"], focal)
        if any(position.get(k) != v for k, v in expected.items()):
            raise ValueError("STALE_POSITION")
        if not isinstance(reactions, list) or not 1 <= len(reactions) <= 20:
            raise ValueError("INVALID_REPLACEMENT_LENGTH")
        branch = _audit(reactions, expected["product_smiles"])
        issues = _issues(original) or _issues(branch)
        if issues:
            raise ValueError(next(iter(issues.values())))
        return _splice(original, focal, branch)
    except ValueError as exc:
        return {
            "status": "invalid", "warnings": [str(exc)], "reactions": [],
            "inserted_steps": [], "removed_steps": [], "kept_steps": [],
        }

"""Hold incomplete or disputed registry structures out of commercial matches."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import json
from pathlib import Path

from rdkit import Chem

from condition_registry.normalization import normalize_smiles


@dataclass(frozen=True)
class SourceGraphReview:
    """Why a reported structure cannot establish a commercial identity."""

    title: str
    reason: str
    sources: tuple[str, ...]


@lru_cache(maxsize=1)
def _holds() -> tuple[
    dict[tuple[str, str], dict],
    dict[tuple[str, str], dict],
    dict[tuple[str, str], SourceGraphReview],
]:
    data = json.loads(
        Path(__file__).with_name("graph_checks.v1.json").read_text("utf-8")
    )
    if data["version"] != "graph_checks.1":
        raise ValueError("Unsupported graph checks")
    holds = {}
    for entry in data["missing_graphs"]:
        key = entry["sid"], ""
        if (
            key in holds or not entry["sid"] or not entry["reason"].strip()
            or not entry["source"].startswith("https://")
        ):
            raise ValueError("Invalid or repeated missing graph caution")
        holds[key] = entry
    for entry in data["checks"]:
        molecule = Chem.MolFromSmiles(entry["held_smiles"])
        if (
            not molecule
            or not entry["reason"]
            or not entry["source"].startswith("https://")
        ):
            raise ValueError("Incomplete graph hold")
        key = entry["sid"], Chem.MolToSmiles(molecule)
        if key in holds:
            raise ValueError("Repeated graph hold")
        holds[key] = entry
    names = {}
    for row in data["identity_holds"]:
        key = row["sid"], row["name"]
        if key in names or not row["conflict"] or not row["url"].startswith("https://"):
            raise ValueError("Invalid identity hold")
        names[key] = row
    reviews = {}
    for row in data["source_reviews"]:
        graph = normalize_smiles(row["smiles"])
        scopes = row.get("single_claim_scopes")
        if (
            not graph
            or not row["title"].strip()
            or not row["reason"].strip()
            or not row["sources"]
            or not all(url.startswith("https://") for url in row["sources"])
            or (
                "single_claim_scopes" in row
                and (
                    not isinstance(scopes, list) or not scopes
                    or not all(isinstance(s, str) and s and s == s.strip() for s in scopes)
                )
            )
        ):
            raise ValueError("Invalid or repeated source graph review")
        review = SourceGraphReview(
            row["title"], row["reason"], tuple(row["sources"])
        )
        for scope in scopes or ("",):
            if (scope, graph) in reviews:
                raise ValueError("Repeated source graph review")
            reviews[scope, graph] = review
    return holds, names, reviews


@lru_cache(maxsize=16384)
def source_graph_review(
    smiles: str, *, single_claim_scope: str = "",
) -> SourceGraphReview | None:
    """Apply whole-graph holds and, for bare source drawings, dataset cautions."""
    graph = normalize_smiles(smiles)
    if not graph:
        return None
    reviews = _holds()[2]
    return reviews.get(("", graph)) or reviews.get((single_claim_scope, graph))


def identity_conflict(sid: str, name: str) -> dict | None:
    """Keep adverse supplier evidence scoped to the conflicting name and ID."""
    hold = _holds()[1].get((sid, name))
    return dict(hold) if hold else None


@lru_cache(maxsize=16384)
def hold_evidence(
    sid: str, name: str, smiles: str | None
) -> tuple[str, tuple[str, ...]]:
    """Expose the specific conflicting record and its cited evidence to reviewers."""
    hold = identity_conflict(sid, name)
    if hold:
        return hold["conflict"], tuple(
            hold[k] for k in ("url", "conflict_url") if k in hold
        )
    if not smiles and (sid, "") in _holds()[0]:
        entry = _holds()[0][sid, ""]
        return entry["reason"], (entry["source"],)
    if smiles and graph_warning(sid, smiles) == "DISPUTED_REGISTRY_GRAPH":
        entry = _holds()[0][sid, Chem.MolToSmiles(Chem.MolFromSmiles(smiles))]
        return entry["reason"], (entry["source"],)
    return "", ()


@lru_cache(maxsize=16384)
def graph_warning(sid: str, smiles: str | None) -> str:
    """Check only the supplied record, allowing a later corrected graph to be used."""
    if not smiles:
        return "INCOMPLETE_REGISTRY_GRAPH" if (sid, "") in _holds()[0] else ""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or Chem.GetFormalCharge(mol) != 0:
        return "INCOMPLETE_REGISTRY_GRAPH"
    if (sid, Chem.MolToSmiles(mol)) in _holds()[0]:
        return "DISPUTED_REGISTRY_GRAPH"
    return ""

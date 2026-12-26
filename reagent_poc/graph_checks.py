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
    dict[str, SourceGraphReview],
]:
    data = json.loads(
        Path(__file__).with_name("graph_checks.v1.json").read_text("utf-8")
    )
    if data["version"] != "graph_checks.1":
        raise ValueError("Unsupported graph checks")
    holds = {}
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
        if (
            not graph
            or graph in reviews
            or not row["title"].strip()
            or not row["reason"].strip()
            or not row["sources"]
            or not all(url.startswith("https://") for url in row["sources"])
        ):
            raise ValueError("Invalid or repeated source graph review")
        reviews[graph] = SourceGraphReview(
            row["title"], row["reason"], tuple(row["sources"])
        )
    return holds, names, reviews


@lru_cache(maxsize=16384)
def source_graph_review(smiles: str) -> SourceGraphReview | None:
    """Match only the entire reported graph, preserving connectivity and ions."""
    graph = normalize_smiles(smiles)
    return _holds()[2].get(graph) if graph else None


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
    if smiles and graph_warning(sid, smiles) == "DISPUTED_REGISTRY_GRAPH":
        entry = _holds()[0][sid, Chem.MolToSmiles(Chem.MolFromSmiles(smiles))]
        return entry["reason"], (entry["source"],)
    return "", ()


@lru_cache(maxsize=16384)
def graph_warning(sid: str, smiles: str | None) -> str:
    """Check only the supplied record, allowing a later corrected graph to be used."""
    if not smiles:
        return ""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or Chem.GetFormalCharge(mol) != 0:
        return "INCOMPLETE_REGISTRY_GRAPH"
    if (sid, Chem.MolToSmiles(mol)) in _holds()[0]:
        return "DISPUTED_REGISTRY_GRAPH"
    return ""

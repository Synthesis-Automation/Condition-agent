"""Validate external CAS search results as review evidence, never as assignments."""

from __future__ import annotations

from collections import defaultdict
from datetime import date
import json
from pathlib import Path
from urllib.parse import urlsplit

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from condition_registry import get_registry
from condition_registry.normalization import normalize_cas, normalize_smiles

from .graph_checks import graph_warning, identity_conflict, source_graph_review

SCHEMA = "reagent_reference.v1"
_FIELDS = {
    "schema_version", "source", "record_id", "url", "as_of", "query_cas",
    "name", "smiles", "formula",
}


def _comparison(cas: str, smiles: str, formula: str) -> dict:
    """Compare a whole drawing to the registry without inferring CAS from a search."""
    graph = normalize_smiles(smiles)
    if not graph:
        return {"comparison": "invalid_graph" if smiles else "missing_graph"}
    mol = Chem.MolFromSmiles(graph)
    result = {"canonical_smiles": graph, "calculated_formula": CalcMolFormula(mol)}
    if formula and result["calculated_formula"] != formula:
        return dict(result, comparison="formula_mismatch")
    if Chem.GetFormalCharge(mol) or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        return dict(result, comparison="incomplete_graph")
    if source_graph_review(graph):
        return dict(result, comparison="held_graph")
    registry = get_registry()
    match = registry.resolve_identifier(graph, identifier_type="smiles")
    registered = registry.resolve(cas=cas).substance
    if match.status == "ambiguous":
        return dict(result, comparison="ambiguous_graph", alternatives=sorted(match.candidates))
    hit = match.substance
    if hit:
        sid = hit.substance_id
        if graph_warning(sid, hit.smiles) or identity_conflict(sid, hit.canonical_name):
            return dict(result, comparison="held_identity")
        agrees = hit.cas == cas
        return dict(
            result,
            comparison="agrees" if agrees else "different_cas" if hit.cas else "check_cas",
            graph_id=sid,
        )
    comparison = "check_structure" if registered and registered.smiles else "unverified"
    return dict(result, comparison=comparison)


def load_references(path: Path) -> dict[str, list[dict]]:
    """Read versioned local JSONL. The query CAS is the search key, not proof.

    Multiple returned records for the same query are intentionally retained.
    A record returned for two CAS queries remains visible under both keys.
    """
    refs = defaultdict(list)
    seen = set()
    with path.open(encoding="utf-8-sig") as handle:
        for i, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                row = json.loads(line)
                if (
                    not isinstance(row, dict) or set(row) != _FIELDS
                    or row["schema_version"] != SCHEMA
                    or any(
                        not isinstance(v, str) or v != v.strip()
                        or (not v and k not in {"smiles", "formula"})
                        for k, v in row.items()
                    )
                ):
                    raise ValueError("Invalid reference fields or version")
                cas = normalize_cas(row["query_cas"])
                url = urlsplit(row["url"])
                if not cas or not cas.isascii() or url.scheme != "https" or not url.hostname:
                    raise ValueError("Expected a valid CAS and HTTPS source")
                date.fromisoformat(row["as_of"])
                key = cas, row["source"], row["record_id"]
                if key in seen:
                    raise ValueError("Repeated reference for CAS")
                seen.add(key)
            except ValueError as exc:
                raise ValueError(f"{path}:{i} invalid reference: {exc}") from exc
            refs[cas].append({**row, **_comparison(cas, row["smiles"], row["formula"])})
    return {
        cas: sorted(values, key=lambda x: (x["source"], x["record_id"]))
        for cas, values in sorted(refs.items())
    }

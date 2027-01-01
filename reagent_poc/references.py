"""Validate external CAS and MDL search results as review evidence only."""

from __future__ import annotations

from collections import Counter, defaultdict
from datetime import date
import json
from pathlib import Path
import re
from urllib.parse import urlsplit

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from condition_registry import get_registry
from condition_registry.normalization import normalize_cas, normalize_smiles

from .graph_checks import graph_warning, identity_conflict, source_graph_review

SCHEMA = "reagent_reference.v1"
MFCD_SCHEMA = "reagent_mfcd_reference.v1"
_QUERY = {SCHEMA: "query_cas", MFCD_SCHEMA: "query_mfcd"}
_FIELDS = {
    "schema_version", "source", "record_id", "url", "as_of",
    "name", "smiles", "formula",
}
_MFCD = re.compile(r"MFCD[0-9]{8}")
_ELEMENT = re.compile(r"([A-Z][a-z]?)([1-9][0-9]*)?")


def _composition(formula: str) -> dict[str, str] | None:
    """Compare flat formulas irrespective of element order, retaining every count.

    RDKit puts H first in some formulas without carbon. Reject unsupported
    syntax here rather than dropping part of a salt, isotope or charge.
    """
    counts = {}
    offset = 0
    for token in _ELEMENT.finditer(formula):
        symbol, number = token.groups()
        if token.start() != offset or symbol in counts:
            return None
        counts[symbol] = number or "1"
        offset = token.end()
    return counts if counts and offset == len(formula) else None


def reference_key(row: dict) -> str:
    """Return a validated query key. CAS and MDL numbers have disjoint syntax."""
    field = _QUERY[row["schema_version"]]
    key = row[field]
    if field == "query_mfcd":
        if not _MFCD.fullmatch(key):
            raise ValueError("Expected MFCD followed by eight ASCII digits")
    elif not key.isascii() or not normalize_cas(key):
        raise ValueError("Expected a valid CAS")
    return key


def _atoms(molecule: Chem.Mol) -> Counter[str]:
    """Count every atom including implicit H and retain explicit isotope labels."""
    return Counter(
        (f"{atom.GetIsotope()}{atom.GetSymbol()}" if atom.GetIsotope() else atom.GetSymbol())
        for atom in Chem.AddHs(molecule).GetAtoms()
    )


def _difference(
    registered_id: str, registered_graph: str, reference: Chem.Mol,
) -> dict:
    """Explain a graph disagreement without proposing an ion or a structure edit."""
    catalog = Chem.MolFromSmiles(registered_graph)
    if not catalog or Chem.MolToSmiles(catalog) == Chem.MolToSmiles(reference):
        return {}
    left = _atoms(catalog)
    right = _atoms(reference)
    charges = Chem.GetFormalCharge(catalog), Chem.GetFormalCharge(reference)
    if left != right:
        reason = "atom_counts"
    elif charges[0] != charges[1]:
        reason = "charge"
    else:
        reason = "same_composition_different_graph"
    return {
        "graph_difference": {
            "registry_id": registered_id,
            "kind": reason,
            "registry_smiles": registered_graph,
            "registry_formula": CalcMolFormula(catalog),
            "registry_charge": charges[0],
            "reference_charge": charges[1],
            "excess_in_registry": dict(sorted((left - right).items())),
            "excess_in_reference": dict(sorted((right - left).items())),
        },
    }


def _comparison(query: str, smiles: str, formula: str) -> dict:
    """Compare a whole drawing without treating a search result as an assignment."""
    graph = normalize_smiles(smiles)
    if not graph:
        return {"comparison": "invalid_graph" if smiles else "missing_graph"}
    mol = Chem.MolFromSmiles(graph)
    result = {"canonical_smiles": graph, "calculated_formula": CalcMolFormula(mol)}
    registry = get_registry()
    mdl = bool(_MFCD.fullmatch(query))
    identifier = registry.resolve_identifier(
        query, identifier_type="database_id" if mdl else "cas"
    )
    registered = identifier.substance
    if registered and registered.smiles:
        result.update(_difference(registered.substance_id, registered.smiles, mol))
    if formula and result["calculated_formula"] != formula:
        supplied = _composition(formula)
        if not supplied or supplied != _composition(result["calculated_formula"]):
            return dict(result, comparison="formula_mismatch")
    if Chem.GetFormalCharge(mol) or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        return dict(result, comparison="incomplete_graph")
    if source_graph_review(graph):
        return dict(result, comparison="held_graph")
    match = registry.resolve_identifier(graph, identifier_type="smiles")
    if match.status == "ambiguous":
        return dict(result, comparison="ambiguous_graph", alternatives=sorted(match.candidates))
    hit = match.substance
    if hit:
        sid = hit.substance_id
        if graph_warning(sid, hit.smiles) or identity_conflict(sid, hit.canonical_name):
            return dict(result, comparison="held_identity")
        if mdl:
            if identifier.status == "ambiguous":
                return dict(
                    result, comparison="ambiguous_mfcd", graph_id=sid,
                    alternatives=sorted(identifier.candidates),
                )
            if not registered:
                return dict(result, comparison="check_mfcd", graph_id=sid)
            if registered.substance_id != sid:
                return dict(
                    result, comparison="different_mfcd", graph_id=sid,
                    registered_id=registered.substance_id,
                )
            return dict(result, comparison="agrees", graph_id=sid)
        agrees = hit.cas == query
        return dict(
            result,
            comparison="agrees" if agrees else "different_cas" if hit.cas else "check_cas",
            graph_id=sid,
        )
    comparison = "check_structure" if registered and registered.smiles else "unverified"
    return dict(result, comparison=comparison)


def load_references(path: Path) -> dict[str, list[dict]]:
    """Read versioned local JSONL. The supplied query is only a search key.

    Multiple returned records for the same query are intentionally retained.
    A record returned for two queries remains visible under both keys.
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
                    not isinstance(row, dict)
                    or not isinstance(row.get("schema_version"), str)
                    or row["schema_version"] not in _QUERY
                    or set(row) != _FIELDS | {_QUERY[row["schema_version"]]}
                    or any(
                        not isinstance(v, str) or v != v.strip()
                        or (not v and k not in {"smiles", "formula"})
                        for k, v in row.items()
                    )
                ):
                    raise ValueError("Invalid reference fields or version")
                query = reference_key(row)
                url = urlsplit(row["url"])
                if (
                    url.scheme != "https" or not url.hostname or url.port == 0
                    or url.username is not None or any(c.isspace() for c in row["url"])
                ):
                    raise ValueError("Expected an HTTPS source")
                if date.fromisoformat(row["as_of"]).isoformat() != row["as_of"]:
                    raise ValueError("Expected an ISO date in YYYY-MM-DD format")
                key = query, row["source"], row["record_id"]
                if key in seen:
                    raise ValueError("Repeated reference for query")
                seen.add(key)
            except ValueError as exc:
                raise ValueError(f"{path}:{i} invalid reference: {exc}") from exc
            refs[query].append({**row, **_comparison(query, row["smiles"], row["formula"])})
    return {
        key: sorted(values, key=lambda x: (x["source"], x["record_id"]))
        for key, values in sorted(refs.items())
    }

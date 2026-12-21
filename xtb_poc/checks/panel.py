"""Reconstruct local mono-substitutions and export a substrate-only challenge.

The outcome is a reported product site. No inference about competing yields,
mechanism, or selectivity follows from an omitted alternative product.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from collections.abc import Iterable
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from rdkit import Chem

from condition_registry import resolve_identifier
from precedent_poc import Database
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from reactive_taxonomy.reaction_graph import ReactionGraph

_ARYL_BROMIDE = "c-Br"
_PRIMARY = "C-C (C-B cleavage)"
_MIN_YIELD = 5.0
_DATABASE = Path("precedent_poc/data/full/precedents.sqlite")


class _Exclude(ValueError):
    """Reason for holding an observation out of this development panel."""


def _unmapped(mol: Chem.Mol) -> Chem.Mol:
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def _rebuild(
    substrate: Chem.Mol,
    site: tuple[int, int],
    donor: Chem.Mol,
    anchor: int,
    boron: int | None,
) -> str:
    """Join one carbon to the partner, removing the bromine and B fragment."""
    carbon, bromine = site
    offset = substrate.GetNumAtoms()
    trial = Chem.RWMol(Chem.CombineMols(substrate, donor))
    atom = trial.GetAtomWithIdx(offset + anchor)
    if boron is not None:
        trial.RemoveBond(offset + anchor, offset + boron)
    elif not atom.GetTotalNumHs():
        # Tautomer shifts or loss of an isotopically labelled atom require
        # additional edits outside this single-site reconstruction.
        raise _Exclude("invalid_reconstruction")
    elif atom.GetNumExplicitHs():
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
    trial.AddBond(carbon, offset + anchor, Chem.BondType.SINGLE)
    trial.RemoveAtom(bromine)
    # Keep only the component containing the substrate. The detached boron
    # residue may be valence-incomplete and isn't a reported byproduct.
    mapping = []
    fragments = Chem.GetMolFrags(
        trial, asMols=True, sanitizeFrags=False, fragsMolAtomMapping=mapping
    )
    index = carbon - int(bromine < carbon)
    product = next(m for m, ids in zip(fragments, mapping) if index in ids)
    if Chem.SanitizeMol(product, catchErrors=True):
        raise _Exclude("invalid_reconstruction")
    return Chem.MolToSmiles(_unmapped(product))


def _identify(graph: ReactionGraph) -> tuple[str, int, str]:
    """Require the indexed edits and unique reconstruction to agree exactly."""
    if graph.status != "resolved" or len(graph.products) != 1:
        raise _Exclude("unresolved_or_multiple_products")
    formed = [e for e in graph.edits if e.edit_type == "formed"]
    broken = [e for e in graph.edits if e.edit_type == "broken"]
    if len(formed) != 1 or any(
        e.edit_type not in {"formed", "broken", "hydrogen_change"} for e in graph.edits
    ):
        raise _Exclude("other_edits")
    endpoints = (formed[0].atom_1, formed[0].atom_2)
    if endpoints[1] is None or endpoints[0].component_index == endpoints[1].component_index:
        raise _Exclude("intramolecular")
    pairs = [(e.atom_1, e.atom_2) for e in broken if e.atom_2 is not None]
    cleaved = [
        (c, br)
        for a, b in pairs
        for c, br in ((a, b), (b, a))
        if br.element == "Br" and c in endpoints and c.aromatic and c.element == "C"
    ]
    if len(cleaved) != 1:
        raise _Exclude("no_unique_aryl_cleavage")
    c, br = cleaved[0]
    anchor = next(a for a in endpoints if a != c)
    boron = None
    if anchor.element == "C" and anchor.aromatic and len(broken) == 2:
        leaving = [
            b for x, y in pairs for a, b in ((x, y), (y, x)) if a == anchor and b.element == "B"
        ]
        if len(leaving) != 1:
            raise _Exclude("other_carbon_partner")
        boron = leaving[0].atom_index
        stratum = _PRIMARY
    elif anchor.element in {"N", "O", "S"} and len(broken) == 1:
        stratum = f"C-{anchor.element}"
    else:
        raise _Exclude("other_partner")

    reactants = {r.component_index: _unmapped(r.mol()) for r in graph.reactants}
    substrate, donor = reactants[c.component_index], reactants[anchor.component_index]
    product = _unmapped(graph.products[0].mol())
    query = compile_smarts(_ARYL_BROMIDE, validate=True)
    sites = substrate.GetSubstructMatches(query)
    if (
        len(sites) != 2
        or (c.atom_index, br.atom_index) not in sites
        or sum(a.GetAtomicNum() == 35 for a in substrate.GetAtoms()) != 2
        or len(product.GetSubstructMatches(query)) != 1
    ):
        raise _Exclude("wrong_site_count")
    if (
        Chem.GetFormalCharge(substrate)
        or len(Chem.GetMolFrags(substrate)) != 1
        or any(a.GetNumRadicalElectrons() for a in substrate.GetAtoms())
    ):
        raise _Exclude("unsupported_substrate")
    ranks = Chem.CanonicalRankAtoms(substrate, breakTies=False)
    if ranks[sites[0][0]] == ranks[sites[1][0]]:
        raise _Exclude("equivalent_sites")
    expected = Chem.MolToSmiles(product)
    matches = [
        site[0]
        for site in sites
        if _rebuild(substrate, site, donor, anchor.atom_index, boron) == expected
    ]
    if matches != [c.atom_index]:
        raise _Exclude("reconstruction_disagreement")
    smiles = Chem.MolToSmiles(substrate)
    canonical = Chem.MolFromSmiles(smiles)
    indices = canonical.GetSubstructMatch(substrate, useChirality=True)
    if not indices:
        raise _Exclude("canonicalization_failed")
    return smiles, indices[c.atom_index], stratum


@lru_cache(maxsize=1024)
def _pd_id(kind: str, value: str) -> str | None:
    """Require a resolved condition structure containing a Pd atom."""
    result = resolve_identifier(value, identifier_type=kind)
    sub = result.substance
    if result.status == "resolved" and sub and sub.smiles and not result.warnings:
        mol = Chem.MolFromSmiles(sub.smiles)
        if mol and any(a.GetAtomicNum() == 46 for a in mol.GetAtoms()):
            return sub.substance_id
    return None


def _yield(outcomes: list[dict]) -> float:
    values = {
        o["value"]
        for o in outcomes
        if o["outcome_type"] in {"reported_yield_pct", "reported_product_yield_pct"}
        and o.get("unit") == "percent"
        and o.get("value") is not None
    }
    if not values:
        raise _Exclude("missing_yield")
    if len(values) != 1 or not 0 <= (value := values.pop()) <= 100:
        raise _Exclude("inconsistent_yield")
    if not value:
        raise _Exclude("zero_yield")
    return float(value)


def _group(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """Quarantine conflicts before filtering low positive yields."""
    groups = defaultdict(list)
    for row in rows:
        groups[row["smiles"]].append(row)
    labels, review = [], []
    for smiles, group in sorted(groups.items()):
        if len({r["carbon_index"] for r in group}) > 1:
            review.extend(dict(r, reason="conflicting_sites") for r in group)
            continue
        keep = []
        for r in group:
            if r["yield_pct"] <= _MIN_YIELD:
                review.append(dict(r, reason="low_yield"))
            else:
                keep.append(r)
        if keep:
            strata = sorted({r["stratum"] for r in keep})
            labels.append(
                {
                    "id": sha256(smiles.encode()).hexdigest()[:16],
                    "smiles": smiles,
                    "carbon_index": keep[0]["carbon_index"],
                    "stratum": _PRIMARY
                    if _PRIMARY in strata
                    else (strata[0] if len(strata) == 1 else "mixed"),
                    "strata": strata,
                    "refs": [r["ref"] for r in keep],
                    "observations": keep,
                }
            )
    return labels, review


def _write(path: Path, rows: Iterable[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as out:
        for row in rows:
            print(json.dumps(row, ensure_ascii=False, sort_keys=True), file=out)


def extract(database: Path, out: Path) -> dict:
    """Build the panel and write a separate key, exclusion ledger and manifest."""
    rows, review = [], []
    with Database(database) as db:
        candidates = db.reactions(broken_bond="C-Br") & db.substructure(
            f"{_ARYL_BROMIDE}.{_ARYL_BROMIDE}", side="reactant"
        )
        for row in candidates:
            record = {"ref": row.ref, "observation_id": row.observation_id}
            try:
                if row.stage_count != 1:
                    raise _Exclude("not_single_stage")
                smiles, index, stratum = _identify(row.graph)
                raw = row.raw
                pd_ids = sorted(
                    {
                        sub
                        for c in raw["conditions"]["components"]
                        for i in c["identifiers"]
                        if (sub := _pd_id(i["identifier_type"], i["value"]))
                    }
                )
                record.update(
                    smiles=smiles,
                    carbon_index=index,
                    stratum=stratum,
                    reference=row.reference,
                    reaction_smiles=row.reaction_smiles,
                    pd_ids=pd_ids,
                    graph_warnings=row.graph.warnings,
                )
                if stratum == _PRIMARY and not pd_ids:
                    raise _Exclude("no_confirmed_pd")
                record["yield_pct"] = _yield(raw["outcomes"])
                rows.append(record)
            except _Exclude as exc:
                review.append(dict(record, reason=str(exc)))
        metadata = db.metadata
    labels, excluded = _group(rows)
    review.extend(excluded)
    out.mkdir(parents=True, exist_ok=True)
    _write(out / "inputs.jsonl", ({"id": r["id"], "smiles": r["smiles"]} for r in labels))
    _write(out / "labels.jsonl", labels)
    _write(out / "review.jsonl", review)
    summary = {
        "schema": "xtb_poc.panel.v1",
        "snapshot": metadata,
        "minimum_yield_exclusive_pct": _MIN_YIELD,
        "candidate_rows": len(candidates),
        "retained_rows": sum(len(r["refs"]) for r in labels),
        "excluded_rows": Counter(r["reason"] for r in review),
        "conflicting_substrates": len(
            {r["smiles"] for r in excluded if r["reason"] == "conflicting_sites"}
        ),
        "unique_substrates": len(labels),
        "by_stratum": Counter(r["stratum"] for r in labels),
        "sha256": {
            name: sha256((out / name).read_bytes()).hexdigest()
            for name in ("inputs.jsonl", "labels.jsonl", "review.jsonl")
        },
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--database", type=Path, default=_DATABASE)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(extract(args.database, args.out), indent=2))

"""Resolve the pilot Pd panel and compare the structures of its free ligands."""

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from condition_registry import resolve_identifier, resolve_substance_id

from .graph_checks import graph_warning, identity_conflict
from .products import Product, load_products


@dataclass(frozen=True)
class Ligand:
    """Free ligand identity and allowed (precatalyst form, source label) pairs."""

    name: str
    substance_id: str
    smiles: str | None
    forms: tuple[tuple[str, str], ...]


@dataclass(frozen=True)
class Catalog:
    """Versioned panel linked to the condition registry."""

    version: str
    ligands: tuple[Ligand, ...]
    products: tuple[Product, ...]

    def product_for(self, catalyst: str) -> Product | None:
        """Return the checked listing for this exact source material, if available."""
        matches = [p for p in self.products if p.name == catalyst]
        return matches[0] if len(matches) == 1 else None

    def get(self, query: str) -> Ligand:
        """Resolve a panel name or stable ID."""
        found = resolve_identifier(query)
        for item in self.ligands:
            if (
                query.strip().casefold() == item.name.casefold()
                or query.strip() == item.substance_id
                or (
                    found.substance
                    and found.substance.substance_id == item.substance_id
                )
            ):
                return item
        raise ValueError(
            f"Unknown panel ligand {query!r}. Use 'panel' to see the list."
        )


@lru_cache(maxsize=1)
def load_catalog() -> Catalog:
    """Validate the source-label mapping and resolve every free ligand by ID."""
    data = json.loads(Path(__file__).with_name("pd_ligands.v1.json").read_text("utf-8"))
    ligands = []
    names, identities, catalysts = set(), set(), set()
    for row in data["ligands"]:
        name, identity = row["name"], row["id"]
        substance = resolve_substance_id(identity).substance
        if substance is None or name.casefold() in names or identity in identities:
            raise ValueError(f"Unresolved or repeated ligand definition: {name}")
        if identity_conflict(identity, substance.canonical_name) or graph_warning(
            identity, substance.smiles
        ):
            raise ValueError(f"Disputed ligand definition: {name}")
        forms = tuple(row["forms"].items())
        for form, label in forms:
            if not form or not label or label in catalysts:
                raise ValueError(
                    f"Missing or ambiguous precatalyst definition for {name}"
                )
            catalysts.add(label)
        names.add(name.casefold())
        identities.add(identity)
        ligands.append(Ligand(name, identity, substance.smiles, forms))
    products = tuple(
        entry.product
        for entry in load_products()
        if entry.status == "linked" and entry.product.name in catalysts
    )
    return Catalog(data["version"], tuple(ligands), products)


@dataclass(frozen=True)
class StructuralNeighbor:
    """Tanimoto similarity of chiral Morgan radius-2 free-ligand fingerprints."""

    name: str
    substance_id: str
    tanimoto: float | None


def structural_neighbors(ligand: str) -> tuple[StructuralNeighbor, ...]:
    """Compare all other panel members, retaining missing structures explicitly."""
    catalog = load_catalog()
    anchor = catalog.get(ligand)
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048, includeChirality=True
    )
    fingerprints = {}
    for item in catalog.ligands:
        mol = Chem.MolFromSmiles(item.smiles) if item.smiles else None
        if mol is not None:
            fingerprints[item.name] = generator.GetFingerprint(mol)
    result = []
    for item in catalog.ligands:
        if item == anchor:
            continue
        score = None
        if anchor.name in fingerprints and item.name in fingerprints:
            score = DataStructs.TanimotoSimilarity(
                fingerprints[anchor.name], fingerprints[item.name]
            )
        result.append(StructuralNeighbor(item.name, item.substance_id, score))
    return tuple(
        sorted(result, key=lambda r: (r.tanimoto is None, -(r.tanimoto or 0), r.name))
    )

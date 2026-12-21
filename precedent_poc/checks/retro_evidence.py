"""Trace one reported product bond and separately check its two input forms.

With an open pilot database `db` and scientific workspace `w`, try the
following on the 100k sample. The other edits and graph warnings remain
available for deciding whether this bond alone explains the transformation.

    product = "CC(C)(C)OC(=O)NCCCCN1CCc2cc(Cl)nnc21"
    sites = reported_sites(db, product, "[c:1]Cl.[NH2:2]C>>[c:1][N:2]")
    for site in sites:
        row = site.observation
        print(site, row.reference, row.graph.warnings)
        checks = check_precursors(site, w.materials())
        print(row.observation_id, checks.artifact_ref, checks.unpinned_indexes)
        for atom, check in zip(site.reactant_atoms, checks, strict=True):
            print(atom.component_index, atom.atom_index, check.identity.query,
                  check.identity.status, check.local.status, check.suppliers.status)

Inspect check.suppliers.records for dated offers. A local list entry and a
supplier snapshot each leave physical inventory unverified. Keep unknown
or ambiguous identities and their warnings alongside the source evidence.
"""

from __future__ import annotations

from collections.abc import Iterator
from typing import TYPE_CHECKING

from precedent_poc import Database, SiteMatch
from precedent_poc.database import components

if TYPE_CHECKING:
    from chem_coworker.scientific_workspace.materials import (
        MaterialBatch,
        MaterialLibrary,
    )


def reported_sites(db: Database, product: str, smarts: str) -> Iterator[SiteMatch]:
    """Yield only bonds formed in the exact requested product, excluding co-products."""
    hits = db.reactions(product=product)
    target = components(product)
    for site in hits.site_matches(smarts):
        index = site.product_atoms[0].component_index
        products = site.observation.graph.products
        matched = next(part for part in products if part.component_index == index)
        if components(matched.smiles) == target:
            yield site


def check_precursors(site: SiteMatch, materials: MaterialLibrary) -> MaterialBatch:
    """Record both endpoint components in query order under one workspace receipt.

    Inspect the source graph for inferred copies, additional partners and
    separate counterions. These exact component checks do not assign salt forms.
    """
    reactants = {c.component_index: c.smiles for c in site.observation.graph.reactants}
    inputs = [reactants[atom.component_index] for atom in site.reactant_atoms]
    return materials.check_many(inputs, kind="smiles")

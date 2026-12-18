"""Trace proposed construction sites through exact material handoffs.

For unmapped drafts the minimum number of product edges whose removal
embeds the remaining skeleton in the inputs is a graph hypothesis. It
does not establish an atom mapping, mechanism, or experimental precedent.
Only jointly agreed sets of surviving bonds are exposed.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from typing import Any

from rdkit import Chem

from .chemistry.mapping_agreement import _skeleton
from .chemistry.reaction_smiles import split_reaction_fields
from .route_consistency import StepConsistency, check_route_consistency


_Bond = tuple[int, int]
_Edges = tuple[_Bond, ...]
_Fit = tuple[int, ...]  # Candidate embedding, canonical product -> concatenated input.
_Path = tuple[tuple[_Bond, _Bond], ...]  # Originating step edge -> current edge.
_MAX_FITS = 512
_MAX_BONDS = 64
_MAX_INPUT_ATOMS = 144
_MAX_CUTS = 2
_COVALENT = frozenset((
    Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE, Chem.BondType.AROMATIC,
))


@dataclass(frozen=True)
class RouteJoin:
    """Surviving joins of a single step on the product and target drawings.

    If pairing_ambiguous, compare only the two sets. The graphs do not
    identify which individual product edge persists at which target edge.
    """

    product_bonds: _Edges
    target_bonds: _Edges
    basis: str
    pairing_ambiguous: bool


@dataclass(frozen=True)
class RouteJoinStep:
    """Resolution within the bounded model is separate from supplied map evidence."""

    step: int
    product_smiles: str
    status: str
    resolved: bool
    joins: tuple[RouteJoin, ...]
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class RouteJoinTrace:
    """Indices are zero-based in the returned canonical isomeric SMILES."""

    status: str
    target_smiles: str | None
    steps: tuple[RouteJoinStep, ...]
    warnings: tuple[str, ...]
    schema_version: str = "route_joins.v1"
    definition_version: str = "route_join_rules.v1"

    def to_dict(self) -> dict[str, Any]:
        """Serialize bond pairs as JSON arrays in canonical coordinates."""
        return {
            "schema_version": self.schema_version, "definition_version": self.definition_version,
            "status": self.status, "target_smiles": self.target_smiles,
            "warnings": list(self.warnings),
            "steps": [{
                "step": step.step, "product_smiles": step.product_smiles,
                "status": step.status, "resolved": step.resolved,
                "warnings": list(step.warnings),
                "joins": [{
                    "product_bonds": [list(bond) for bond in join.product_bonds],
                    "target_bonds": [list(bond) for bond in join.target_bonds],
                    "basis": join.basis, "pairing_ambiguous": join.pairing_ambiguous,
                } for join in step.joins],
            } for step in self.steps],
        }


@dataclass(frozen=True)
class _Step:
    number: int
    smiles: str
    product: Chem.Mol
    inputs: tuple[tuple[str, int], ...]
    origins: tuple[_Fit, ...]
    formed: _Edges | None
    mapped: bool
    warnings: tuple[str, ...]


class _Overflow(Exception):
    """Truncation cannot be used to establish consensus."""


def _embeddings(source: Chem.Mol, query: Chem.Mol, *, exact: bool = False) -> tuple[_Fit, ...]:
    matches = source.GetSubstructMatches(
        query, uniquify=False, useChirality=exact, maxMatches=_MAX_FITS + 1,
    )
    if len(matches) > _MAX_FITS:
        raise _Overflow
    # In a substructure query an unlabeled atom also matches a labeled one.
    isotopes = tuple(atom.GetIsotope() for atom in query.GetAtoms())
    return tuple(m for m in matches if all(
        source.GetAtomWithIdx(i).GetIsotope() == iso for i, iso in zip(m, isotopes)
    ))


def _mapped_fits(step: StepConsistency, source: Chem.Mol, result: Chem.Mol) -> tuple[_Fit, ...]:
    """Use only previously checked maps. Enumerate equivalent serializations on both sides."""
    left, _, right = split_reaction_fields(step.reaction_smiles.strip())
    before, after = Chem.MolFromSmiles(left), Chem.MolFromSmiles(right)
    inputs = _embeddings(before, source, exact=True)
    outputs = _embeddings(after, result, exact=True)
    if len(inputs) * len(outputs) > _MAX_FITS:
        raise _Overflow
    source_maps = tuple(a.GetAtomMapNum() for a in before.GetAtoms())
    product_maps = tuple(a.GetAtomMapNum() for a in after.GetAtoms())
    if not all(product_maps) or not set(product_maps) <= set(source_maps):
        return ()
    by_map = [{source_maps[i]: pos for pos, i in enumerate(ids)} for ids in inputs]
    return tuple(sorted({
        tuple(order[product_maps[i]] for i in ids) for order, ids in product(by_map, outputs)
    }))


def _terminal_retention(source: Chem.Mol, result: Chem.Mol) -> tuple[_Fit, ...]:
    """Bridge a missing terminal heteroatom only if the rest embeds without cuts.

    For example a terminal halide may be omitted on the input side of an
    activation. Never assign its origin or infer a new bond in that step.
    """
    present = {a.GetAtomicNum() for a in source.GetAtoms()}
    absent = [a for a in result.GetAtoms() if a.GetAtomicNum() not in present]
    if len(absent) != 1 or absent[0].GetDegree() != 1 or absent[0].GetAtomicNum() == 6:
        return ()
    i = absent[0].GetIdx()
    fragment = Chem.RWMol(result)
    fragment.RemoveAtom(i)
    return tuple(match[:i] + (-1,) + match[i:] for match in _embeddings(source, fragment))


def _edges(molecule: Chem.Mol) -> _Edges:
    return tuple(sorted(
        tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in molecule.GetBonds()
    ))


def _graph_fits(source: Chem.Mol, result: Chem.Mol) -> tuple[_Fit, ...]:
    """Retain all minimum cut covers of one product by the written reactants.

    A cover is injective across fragments. No cut may already be present in
    the matched inputs. Bond orders and aromaticity are ignored to keep
    order changes separate from construction. Missing or excess symmetry
    cannot be resolved by selecting the first embedding.
    """
    a, b = _skeleton(source), _skeleton(result)
    available = Counter(x.GetAtomicNum() for x in a.GetAtoms())
    if not Counter(x.GetAtomicNum() for x in b.GetAtoms()) <= available:
        return _terminal_retention(a, b)
    # Each cut in a connected product can add at most one component. An
    # injective skeleton cover cannot draw atoms from more inputs than that.
    capacities = sorted((len(c) for c in Chem.GetMolFrags(a)), reverse=True)
    if sum(capacities[:_MAX_CUTS + 1]) < b.GetNumAtoms():
        return ()
    edges = _edges(b)
    for count in range(_MAX_CUTS + 1):
        solutions = []
        for cuts in combinations(edges, count):
            query = Chem.RWMol(b)
            for pair in cuts:
                query.RemoveBond(*pair)
            for fit in _embeddings(a, query):
                if all(a.GetBondBetweenAtoms(fit[i], fit[j]) is None for i, j in cuts):
                    solutions.append(fit)
                    if len(solutions) > _MAX_FITS:
                        raise _Overflow
        if solutions:
            return tuple(solutions)
    return ()


def _changes_aromaticity(source: Chem.Mol, result: Chem.Mol, fits: tuple[_Fit, ...]) -> bool:
    return any(
        origin >= 0 and source.GetAtomWithIdx(origin).GetIsAromatic() != atom.GetIsAromatic()
        for fit in fits for atom, origin in zip(result.GetAtoms(), fit)
    )


def _analyze(step: StepConsistency) -> _Step:
    source = Chem.MolFromSmiles(".".join(step.reactants))
    result = Chem.MolFromSmiles(step.products[0])
    inputs = tuple((name, ids[0]) for name, ids in zip(step.reactants, Chem.GetMolFrags(source)))
    mapped = step.mapping_status == "product_origins_checked"
    origins: tuple[_Fit, ...] = ()
    formed = None
    warnings = []
    if not mapped and step.mapping_status != "absent":
        warnings.append("MAP_UNRESOLVED")
    elif source.GetNumAtoms() > _MAX_INPUT_ATOMS or result.GetNumBonds() > _MAX_BONDS:
        warnings.append("JOIN_SIZE_LIMIT")
    elif any(b.GetBondType() not in _COVALENT for mol in (source, result) for b in mol.GetBonds()):
        warnings.append("UNSUPPORTED_BOND_TYPE")
    else:
        try:
            origins = _mapped_fits(step, source, result) if mapped else _graph_fits(source, result)
        except _Overflow:
            warnings.append("JOIN_EMBEDDING_LIMIT")
        if not origins and not warnings:
            warnings.append("NO_SKELETON_COVER")
        elif origins and -1 in origins[0]:
            warnings.append("TERMINAL_ATOM_ORIGIN_UNKNOWN")
        elif origins:
            edges = _edges(result)
            edits = {
                tuple((i, j) for i, j in edges if source.GetBondBetweenAtoms(fit[i], fit[j]) is None)
                for fit in origins
            }
            if len(edits) == 1:
                formed = edits.pop()
            else:
                warnings.append("AMBIGUOUS_FORMATION_SITES")
    if origins and not mapped:
        warnings.append("SKELETON_HYPOTHESIS_ONLY")
        if _changes_aromaticity(source, result, origins):
            warnings.append("AROMATICITY_CHANGE_IN_HYPOTHESIS")
    return _Step(step.step, step.products[0], result, inputs, origins, formed, mapped, tuple(warnings))


def _advance(path: _Path, parent: _Step, offset: int, fit: _Fit) -> _Path:
    """Drop a proposed bond only when its atoms separate or its adjacency is lost."""
    indices = {i - offset: pos for pos, i in enumerate(fit) if i >= offset}
    retained = []
    for initial, (i, j) in path:
        if i not in indices or j not in indices:
            continue
        a, b = sorted((indices[i], indices[j]))
        if parent.product.GetBondBetweenAtoms(a, b) is not None:
            retained.append((initial, (a, b)))
    return tuple(retained)


def _survivors(
    step: _Step, parents: dict[int, list[tuple[_Step, int]]], final: int,
) -> tuple[set[_Path], bool]:
    """Follow all exact intermediate uses and preserve joint placement across symmetry."""
    paths = {step.number: {tuple((edge, edge) for edge in step.formed)}}
    mapped = step.mapped
    for number in range(step.number, final):
        if number not in paths:
            continue
        current = paths.pop(number)
        for parent, offset in parents[number]:
            if not parent.origins:
                return set(), False
            mapped = mapped and parent.mapped
            destinations = paths.setdefault(parent.number, set())
            if len(current) * len(parent.origins) > _MAX_FITS * 16:
                raise _Overflow
            for path, fit in product(current, parent.origins):
                destinations.add(_advance(path, parent, offset, fit))
                if len(destinations) > _MAX_FITS:
                    raise _Overflow
    return paths.get(final, set()), mapped


def _project(step: _Step, parents: dict[int, list[tuple[_Step, int]]], final: int) -> RouteJoinStep:
    warnings = list(step.warnings)
    joins: tuple[RouteJoin, ...] = ()
    resolved = step.formed is not None
    mapped = step.mapped
    if step.formed:
        try:
            choices, mapped = _survivors(step, parents, final)
        except _Overflow:
            choices = set()
            warnings.append("JOIN_PROJECTION_LIMIT")
        sets = {(tuple(a for a, _ in path), tuple(sorted(b for _, b in path))) for path in choices}
        if len(sets) != 1:
            resolved = False
            warnings.append("AMBIGUOUS_TARGET_PROJECTION" if choices else "UNRESOLVED_TARGET_PROJECTION")
        elif choices != {()}:
            pairs = min(choices)
            joins = (RouteJoin(
                tuple(a for a, _ in pairs), tuple(b for _, b in pairs),
                "supplied_mapping" if mapped else "graph_hypothesis", len(choices) > 1,
            ),)
            if len(choices) > 1:
                warnings.append("AMBIGUOUS_BOND_PAIRING")
    status = "complete" if mapped and resolved else "partial" if resolved else "indeterminate"
    return RouteJoinStep(step.number, step.smiles, status, resolved, joins, tuple(warnings))


def trace_route_joins(reactions: list[str], target_smiles: str) -> RouteJoinTrace:
    """Return site sets supported by maps or an explicit minimum-cut graph hypothesis.

    Step numbers start at one. Only single-product drafts with exact isomeric
    handoffs and a matching target are comparable. The `resolved` flag means
    consensus within the declared model. Only mapped paths can be complete.
    Unmapped cuts compare element, isotope and adjacency, ignoring bond
    orders, aromaticity, charges and stereochemistry within transformations.
    The route audit still checks exact isomeric handoffs and reports alerts.
    """
    audit = check_route_consistency(reactions, target_smiles=target_smiles)
    warnings = list(dict.fromkeys(f.code for f in audit.findings))
    if any(len(step.products) != 1 for step in audit.steps):
        warnings.append("SINGLE_PRODUCT_REQUIRED")
    if (audit.status == "invalid" or audit.target_match != "exact"
            or "UNLINKED_INTERMEDIATE" in warnings or "SINGLE_PRODUCT_REQUIRED" in warnings):
        return RouteJoinTrace("invalid", None, (), tuple(warnings))
    steps = [_analyze(step) for step in audit.steps]
    parents: dict[int, list[tuple[_Step, int]]] = {step.number: [] for step in steps}
    for incoming, step in zip(audit.steps, steps):
        for number in incoming.depends_on:
            for name, offset in step.inputs:
                if name == steps[number - 1].smiles:
                    parents[number].append((step, offset))
    results = tuple(_project(step, parents, len(steps)) for step in steps)
    if all(s.status == "complete" for s in results):
        status = "complete"
    elif any(s.resolved for s in results):
        status = "partial"
    else:
        status = "indeterminate"
    return RouteJoinTrace(status, steps[-1].smiles, results, tuple(warnings))

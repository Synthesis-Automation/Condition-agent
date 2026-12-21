"""Local SMARTS constraints on both ends of a retained, newly formed bond."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import rdqueries

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from reactive_taxonomy.reaction_graph import ReactionGraph, ReactionGraphEdit
from reactive_taxonomy.reaction_models import ReactionAtomReference

_Pair = tuple[ReactionAtomReference, ReactionAtomReference]
_Site = tuple[ReactionGraphEdit, _Pair, _Pair]


def _eligible_sites(graph: ReactionGraph) -> Iterator[_Site]:
    """Only newly formed bonds joining distinct inputs with both ends retained."""
    if graph.status != "resolved":
        return
    for edit in graph.edits:
        if edit.edit_type != "formed":
            continue
        x, y = edit.atom_1, edit.atom_2
        p, q = edit.product_atom_1, edit.product_atom_2
        if (
            y and p and q
            and x.side == y.side == "reactant"
            and p.side == q.side == "product"
            and x.component_index != y.component_index
            and p.component_index == q.component_index
            and p.atom_index != q.atom_index
        ):
            yield edit, (x, y), (p, q)


@dataclass(frozen=True)
class _Pattern:
    text: str
    mol: Chem.Mol
    positions: dict[int, int]

    @classmethod
    def parse(cls, text: str, expected: int) -> _Pattern:
        if not text or any(c.isspace() for c in text):
            raise ValueError("Provide connected SMARTS without names or whitespace")
        mol = compile_smarts(text, validate=True)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError("Each motif must be connected")
        mapped = [(a.GetAtomMapNum(), a.GetIdx()) for a in mol.GetAtoms() if a.GetAtomMapNum()]
        if len(mapped) != expected or len(dict(mapped)) != expected:
            raise ValueError("Map one endpoint per reactant and the same two endpoints on the product")
        return cls(text, mol, dict(mapped))

    def matches(self, mol: Chem.Mol, anchors: dict[int, int]) -> bool:
        # Like the component index, judge stereochemistry without atom-map
        # numbers. Otherwise equivalent substituents with different source
        # maps can create a false stereocenter. This is a fresh component
        # molecule, so the recorded maps and endpoint indices stay intact.
        if "@" in self.text or "/" in self.text or "\\" in self.text:
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        # Apply the constraints before deduplication so symmetric sites remain visible.
        indices = tuple((self.positions[label], index) for label, index in anchors.items())
        if "$(" in self.text:
            # RDKit also invokes extraFinalCheck for recursive subqueries.
            # Their atom positions are unrelated to the outer SMARTS, even
            # when the two patterns happen to have the same size. Constrain
            # only the outer query atoms, leaving the cached SMARTS intact.
            anchored = Chem.Mol(self.mol)
            for atom in mol.GetAtoms():
                atom.SetIntProp("_siteIndex", atom.GetIdx())
            for position, index in indices:
                anchored.GetAtomWithIdx(position).ExpandQuery(
                    rdqueries.HasIntPropWithValueQueryAtom("_siteIndex", index)
                )
            return mol.HasSubstructMatch(anchored, useChirality=True)
        opts = Chem.SubstructMatchParameters()
        opts.useChirality = True
        opts.setExtraFinalCheck(lambda _, match: all(match[i] == j for i, j in indices))
        return mol.HasSubstructMatch(self.mol, opts)


@dataclass(frozen=True)
class _SiteQuery:
    left: _Pattern
    right: _Pattern
    product: _Pattern
    a: int
    b: int

    @classmethod
    def parse(cls, smarts: str) -> _SiteQuery:
        fields = split_reaction_fields(smarts)
        if len(fields) != 3 or fields[1] or fields[0].count(".") != 1:
            raise ValueError("Expected two reactant motifs and one product, e.g. [c:1]Cl.[NH2:2]>>[c:1][NH:2]")
        left, right = (_Pattern.parse(part, 1) for part in fields[0].split("."))
        product = _Pattern.parse(fields[2], 2)
        a, b = next(iter(left.positions)), next(iter(right.positions))
        if {a, b} != product.positions.keys():
            raise ValueError("Use the same two distinct map labels on both sides")
        pos = product.positions
        if product.mol.GetBondBetweenAtoms(pos[a], pos[b]) is None:
            raise ValueError("The mapped product atoms must be directly bonded")
        return cls(left, right, product, a, b)

    def matches(self, graph: ReactionGraph) -> bool:
        return next(self.iter_matches(graph), None) is not None

    def iter_matches(self, graph: ReactionGraph) -> Iterator[_Site]:
        """Yield distinct query-oriented endpoints, retaining the graph's own objects."""
        inputs = {c.component_index: c for c in graph.reactants}
        outputs = {c.component_index: c for c in graph.products}
        seen: set[tuple[_Pair, _Pair]] = set()
        for edit, (x, y), (p, q) in _eligible_sites(graph):
            # The map labels orient our query only. The graph supplies correspondence.
            for left, right, u, v in ((x, y, p, q), (y, x, q, p)):
                if not self.left.matches(inputs[left.component_index].mol(), {self.a: left.atom_index}):
                    continue
                if not self.right.matches(inputs[right.component_index].mol(), {self.b: right.atom_index}):
                    continue
                pair = ((left, right), (u, v))
                if pair not in seen and self.product.matches(
                    outputs[u.component_index].mol(), {self.a: u.atom_index, self.b: v.atom_index}
                ):
                    seen.add(pair)
                    yield edit, pair[0], pair[1]

"""Local SMARTS constraints on both ends of a retained, newly formed bond."""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem

from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts
from reactive_taxonomy.reaction_graph import ReactionGraph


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
        # Apply the constraints before deduplication so symmetric sites remain visible.
        indices = tuple((self.positions[label], index) for label, index in anchors.items())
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
        if graph.status != "resolved":
            return False
        inputs = {c.component_index: c for c in graph.reactants}
        outputs = {c.component_index: c for c in graph.products}
        for e in graph.edits:
            if e.edit_type != "formed":
                continue
            x, y = e.atom_1, e.atom_2
            p, q = e.product_atom_1, e.product_atom_2
            if not (y and p and q and x.side == y.side == "reactant"
                    and p.side == q.side == "product" and p.component_index == q.component_index
                    and x.component_index != y.component_index and p.atom_index != q.atom_index):
                continue
            # The map labels orient our query only. The graph supplies correspondence.
            for left, right, u, v in ((x, y, p, q), (y, x, q, p)):
                if not self.left.matches(inputs[left.component_index].mol(), {self.a: left.atom_index}):
                    continue
                if not self.right.matches(inputs[right.component_index].mol(), {self.b: right.atom_index}):
                    continue
                if self.product.matches(outputs[u.component_index].mol(),
                                        {self.a: u.atom_index, self.b: v.atom_index}):
                    return True
        return False

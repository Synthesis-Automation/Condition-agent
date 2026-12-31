"""Compare verified graph edits for one-variable reagent proposals."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

from reactive_taxonomy.reaction_graph import ReactionGraph

RULES_PATH = Path(__file__).parent / "definitions" / "reagent_analogs.v1.json"
RULES = json.loads(RULES_PATH.read_text("utf8"))
VERSION = "reagent_analogs.v1@1.1"
if (
    RULES.get("version") != VERSION
    or RULES.get("schema_version") != "reagent_analogs.v1"
    or type(RULES.get("radius")) is not int
    or not 1 <= RULES["radius"] <= 4
    or type(RULES.get("near_threshold")) not in (float, int)
    or not 0 < RULES["near_threshold"] < 1
):
    raise ValueError("Invalid reagent analogue definitions")
DEFINITION_SHA = sha256(RULES_PATH.read_bytes()).hexdigest()
_MORGAN = rdFingerprintGenerator.GetMorganGenerator(
    radius=RULES["radius"], includeChirality=True
)


@dataclass(frozen=True)
class EditContext:
    """One order-independent transfer class and the environments of edited partners."""

    signature: str
    reaction: str
    features: tuple[int, ...]
    anchors: tuple[str, ...]
    warnings: tuple[str, ...]
    version: str = VERSION


def _digest(value: object) -> str:
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def _shell(atom: Chem.Atom) -> tuple:
    """Retain carbonyls, halogen identity, aromaticity and protic leaving groups."""
    return (
        atom.GetSymbol(),
        atom.GetFormalCharge(),
        atom.GetIsAromatic(),
        str(atom.GetHybridization()),
        atom.GetTotalNumHs(),
        sorted(
            (
                str(b.GetBondType()),
                n.GetSymbol(),
                n.GetIsAromatic(),
                n.GetFormalCharge(),
                n.GetTotalNumHs() if n.GetSymbol() in {"N", "O", "S"} else None,
            )
            for b in atom.GetBonds()
            for n in (b.GetOtherAtom(atom),)
        ),
    )


def edit_context(graph: ReactionGraph) -> EditContext:
    """Require the complete verified edit pattern and first-shell partner chemistry."""
    if graph.status != "resolved" or not graph.partners or not graph.edits:
        raise ValueError(
            "Cannot verify reaction edits. Check structures, atom maps and competing sites."
        )
    if any("CONFLICT" in w for w in graph.warnings):
        raise ValueError("Conflicting atom or edit evidence.")
    partners = {p.component_index: p for p in graph.partners}
    signatures = []
    features = set()
    sides = []
    for components in (graph.reactants, graph.products):
        side = []
        for component in components:
            mol = component.mol()
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            side.append(Chem.MolToSmiles(mol))
            if components is graph.reactants and component.component_index in partners:
                partner = partners[component.component_index]
                shells = sorted(
                    _shell(mol.GetAtomWithIdx(i)) for i in partner.atom_indices
                )
                signatures.append((partner.anchor, shells))
                # Include the anchor so that partners cannot trade environments.
                prefix = int(_digest(partner.anchor)[:8], 16) << 32
                fp = _MORGAN.GetSparseCountFingerprint(
                    mol, fromAtoms=list(partner.atom_indices)
                )
                features.update(prefix | bit for bit in fp.GetNonzeroElements())
        sides.append(sorted(side))
    edits = sorted(
        (
            e.edit_type,
            e.old_order or "",
            e.new_order or "",
            sorted(
                (a.element, a.aromatic, a.formal_charge)
                for a in (e.atom_1, e.atom_2)
                if a
            ),
        )
        for e in graph.edits
    )
    signature = _digest(
        (
            VERSION,
            graph.schema_version,
            graph.definition_version,
            sorted(signatures),
            edits,
            acid_amine_coupling(graph),
        )
    )
    return EditContext(
        signature,
        _digest(sides),
        tuple(sorted(features)),
        tuple(sorted(p.anchor for p in graph.partners)),
        graph.warnings,
    )


@dataclass(frozen=True)
class Analogue:
    """One reported use with its source group and verified reaction context."""

    sid: str
    field: str
    corpus: str
    scope: str
    oid: str
    parent: str
    signature: str
    reaction: str
    features: frozenset[int]


@dataclass(frozen=True)
class Support:
    """Distinct parent groups and their most similar examples for a candidate."""

    sid: str
    parents: int
    exact_parents: int
    near_parents: int
    score: float
    examples: tuple[tuple[float, Analogue], ...]


def rank_analogues(
    query: EditContext, observations: Iterable[Analogue], *, example_limit: int = 3
) -> tuple[Support, ...]:
    """Use at most one vote per source group, without pooling reported outcomes."""
    groups: dict[str, dict[str, tuple[float, Analogue]]] = {}
    features = frozenset(query.features)

    def order(pair: tuple[float, Analogue]) -> tuple:
        similarity, row = pair
        return row.reaction != query.reaction, -similarity, row.oid, row.field

    for row in observations:
        if row.signature != query.signature or not row.features or not features:
            continue
        value = len(features & row.features) / len(features | row.features)
        group = groups.setdefault(row.sid, {})
        prior = group.get(row.parent)
        if prior is None or order((value, row)) < order(prior):
            group[row.parent] = (value, row)
    ranks = []
    for sid, parents in groups.items():
        best = sorted(parents.values(), key=order)
        exact = sum(r.reaction == query.reaction for _, r in best)
        near = sum(s >= RULES["near_threshold"] for s, _ in best)
        # One vote per parent, weighted by local similarity. No yield weighting.
        score = math.fsum(s for s, _ in best)
        ranks.append(
            Support(sid, len(best), exact, near, score, tuple(best[:example_limit]))
        )
    return tuple(
        sorted(
            ranks, key=lambda r: (-r.exact_parents, -r.near_parents, -r.score, r.sid)
        )
    )


def rank_general_uses(counts: dict[str, int]) -> tuple[str, ...]:
    """Order optional fallback materials by distinct source groups, omitting unseen IDs."""
    return tuple(
        sorted(
            (sid for sid, n in counts.items() if n > 0),
            key=lambda sid: (-counts[sid], sid),
        )
    )


def acid_amine_coupling(graph: ReactionGraph) -> bool:
    """Verify the actual loss of carboxylic OH and formation of the amide bond."""
    if graph.status != "resolved" or len(graph.partners) != 2:
        return False
    heavy = [e for e in graph.edits if e.edit_type != "hydrogen_change"]
    if sorted(e.edit_type for e in heavy) != ["broken", "formed"]:
        return False
    broken, formed = sorted(heavy, key=lambda e: e.edit_type)
    if formed.new_order != "SINGLE" or broken.old_order != "SINGLE":
        return False
    if not (
        formed.atom_2
        and broken.atom_2
        and formed.product_atom_1
        and formed.product_atom_2
    ):
        return False
    c, n = sorted((formed.atom_1, formed.atom_2), key=lambda a: a.element)
    if (c.element, n.element) != ("C", "N") or c.component_index == n.component_index:
        return False
    leaving = [a for a in (broken.atom_1, broken.atom_2) if a != c]
    if (
        len(leaving) != 1
        or leaving[0].element != "O"
        or leaving[0].component_index != c.component_index
    ):
        return False
    reactants = {p.component_index: p.mol() for p in graph.partners}
    carbon = reactants[c.component_index].GetAtomWithIdx(c.atom_index)
    oxygen = reactants[c.component_index].GetAtomWithIdx(leaving[0].atom_index)
    nitrogen = reactants[n.component_index].GetAtomWithIdx(n.atom_index)

    def carbonyl(atom: Chem.Atom) -> bool:
        return any(
            b.GetBondType() == Chem.BondType.DOUBLE
            and b.GetOtherAtom(atom).GetSymbol() == "O"
            for b in atom.GetBonds()
        )

    return (
        carbonyl(carbon)
        and not carbon.GetFormalCharge()
        and (
            carbon.GetTotalNumHs() == 1
            or any(atom.GetSymbol() == "C" for atom in carbon.GetNeighbors())
        )
        and oxygen.GetTotalNumHs() == 1
        and not oxygen.GetFormalCharge()
        and not nitrogen.GetIsAromatic()
        and nitrogen.GetDegree() in (1, 2)
        and all(b.GetBondType() == Chem.BondType.SINGLE for b in nitrogen.GetBonds())
        and nitrogen.GetTotalNumHs() > 0
        and not nitrogen.GetFormalCharge()
        and all(
            a.GetSymbol() == "C" and not carbonyl(a) for a in nitrogen.GetNeighbors()
        )
    )

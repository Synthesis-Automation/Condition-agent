"""Local reaction drawings and graph-backed bond filters for the pilot."""

from __future__ import annotations

from collections.abc import Sequence
from typing import NamedTuple
from xml.etree import ElementTree

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from reactive_taxonomy.chemistry.molecule_components import concrete_material_side
from reactive_taxonomy.chemistry.reaction_smiles import split_reaction_fields
from reactive_taxonomy.reaction_graph import build_reaction_graph

from ..database import element_pair

_WIDTH, _HEIGHT = 860, 155
_PLUS_SPACE, _ARROW_SPACE = 58, 151
_BOND_SPAN = _HEIGHT - 30  # reserve room for terminal labels
_MAX_COMPONENTS = 24
_DRAW_ATOMS, _ANALYSIS_ATOMS = 768, 256
_INK = "#29313a"


class _Piece(NamedTuple):
    width: int
    height: int
    svg: str


def _parse(smiles: str, atom_limit: int) -> list[list[Chem.Mol]]:
    if not isinstance(smiles, str) or len(smiles) > 12000:
        raise ValueError("Provide reaction SMILES of up to 12,000 characters.")
    fields = split_reaction_fields(smiles.strip())
    if len(fields) != 3 or not fields[0] or not fields[2]:
        raise ValueError("Use reactants>>products or reactants>agents>products.")
    if smiles.count(".") + sum(map(bool, fields)) > _MAX_COMPONENTS:
        raise ValueError(f"Use at most {_MAX_COMPONENTS} components per reaction.")

    sides = []
    atoms = 0
    for field in fields:
        molecules = []
        for component in field.split(".") if field else ():
            # Plain concrete SMILES only. RDKit can accept arbitrary trailing names
            # and CXSMILES labels, which should never enter the SVG.
            if "|" in component or not concrete_material_side(component):
                raise ValueError(
                    "Use valid, complete molecular SMILES for each component."
                )
            mol = Chem.MolFromSmiles(component)
            atoms += mol.GetNumAtoms()
            if atoms > atom_limit:
                raise ValueError(f"Use at most {atom_limit} atoms across the reaction.")
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            molecules.append(mol)
        sides.append(molecules)
    return sides


def _shapes(svg: str) -> str:
    """Keep local RDKit geometry and avoid inline CSS in the browser's image."""
    parts = []
    for node in ElementTree.fromstring(svg):
        node.tag = node.tag.rsplit("}", 1)[-1]
        if node.tag not in {"path", "ellipse", "text"} or len(node):
            raise ValueError("Unsupported molecule drawing.")
        for rule in node.attrib.pop("style", "").split(";"):
            name, sep, value = rule.partition(":")
            if sep:
                node.set(name.strip(), value.strip())
        parts.append(ElementTree.tostring(node, encoding="unicode"))
    return "".join(parts)


def _molecule(mol: Chem.Mol, scale: float, agent: bool) -> _Piece:
    drawer = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.includeMetadata = False
    options.padding = 0.012
    options.scalingFactor = scale * (0.67 if agent else 1)
    options.bondLineWidth = 1.45 if agent else 1.75
    options.baseFontSize = 0.81
    options.minFontSize = 12 if agent else 14
    options.maxFontSize = 14 if agent else 20
    options.updateAtomPalette(
        {
            6: (0.09, 0.12, 0.17),
            7: (0.12, 0.25, 0.8),
            8: (0.86, 0.12, 0.10),
            9: (0.0, 0.54, 0.35),
            16: (0.74, 0.48, 0.04),
            17: (0.0, 0.55, 0.24),
        }
    )
    atoms = [a.GetIdx() for a in mol.GetAtoms() if a.HasProp("_site")]
    bonds = [b.GetIdx() for b in mol.GetBonds() if b.HasProp("_site")]
    options.setHighlightColour((0.39, 0.86, 0.74))
    drawer.DrawMolecule(mol, highlightAtoms=atoms, highlightBonds=bonds)
    drawer.FinishDrawing()
    body = _shapes(drawer.GetDrawingText())
    return _Piece(drawer.Width(), drawer.Height(), body)


def _row(molecules: list[Chem.Mol], scale: float, agent: bool) -> _Piece:
    x = height = 0
    parts = []
    for mol in molecules:
        if x and agent:
            x += 13
        elif x:
            parts.append(
                f'<path class="plus" d="M{x + _PLUS_SPACE / 2} -8 v16 m-8 -8 h16" '
                f'stroke="{_INK}" stroke-width="2.1"/>'
            )
            x += _PLUS_SPACE
        ys = mol.GetConformer().GetPositions()[:, 1]
        # Allow tall components to fit while keeping labels at a readable scale.
        local_scale = max(12, min(scale, _BOND_SPAN / max(1, ys.max() - ys.min())))
        item = _molecule(mol, local_scale, agent)
        parts.append(
            f'<g class="molecule" transform="translate({x} {-item.height / 2})">'
            f"{item.svg}</g>"
        )
        x += item.width
        height = max(height, item.height)
    return _Piece(x, height, "".join(parts))


def _scheme(sides: list[list[Chem.Mol]]) -> str:
    # Estimate the common bond scale first, so long chains get legible labels
    # before the entire scheme is fitted into the browser's image box.
    width = height = 1.0
    for side in sides:
        for mol in side:
            rdDepictor.Compute2DCoords(mol)
            rdDepictor.StraightenDepiction(mol)
            x, y, _ = mol.GetConformer().GetPositions().T
            width += x.max() - x.min()
            height = max(height, y.max() - y.min())
    pluses = len(sides[0]) + len(sides[2]) - 2
    available = _WIDTH - 24 - _ARROW_SPACE - pluses * _PLUS_SPACE
    scale = min(25, available / width, 1.35 * _BOND_SPAN / height)
    left, agents, right = (_row(side, scale, i == 1) for i, side in enumerate(sides))
    gap = max(_ARROW_SPACE, agents.width + 68)
    # Keep agents over the arrow, separate from reactants and products.
    arrow_y = max(0, agents.height / 2 - 18)
    total = left.width + gap + right.width
    tallest = max(left.height, right.height, 2 * (agents.height + 13 - arrow_y))
    fit = min(1.1, (_WIDTH - 24) / total, (_HEIGHT - 10) / tallest)
    offset = (_WIDTH - total * fit) / 2
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{_WIDTH}" height="{_HEIGHT}" '
        f'viewBox="0 0 {_WIDTH} {_HEIGHT}">'
        f'<g transform="translate({offset:.3f} {_HEIGHT / 2}) scale({fit:.6f})">'
        f'{left.svg}<g transform="translate({left.width} {arrow_y})">'
        f'<g transform="translate({(gap - agents.width) / 2} {-agents.height / 2 - 13})">'
        f"{agents.svg}</g>"
        f'<path d="M28 0 H{gap - 30}" stroke="{_INK}" stroke-width="2.2"/>'
        f'<path d="M{gap - 26} 0 l-14 -6 l3 6 l-3 6 z" fill="{_INK}"/></g>'
        f'<g transform="translate({left.width + gap} 0)">{right.svg}</g></g></svg>'
    )


def draw(smiles: str, bonds: Sequence[dict] = ()) -> str:
    """Draw the original input order. Never project inferred copies onto a source."""
    sides = _parse(smiles, _DRAW_ATOMS)
    for match in bonds:
        for side, key in ((sides[0], "reactants"), (sides[2], "products")):
            for element, part, index in match[key]:
                if key == "reactants" and part in match["inferred_inputs"]:
                    continue
                if (
                    not 0 <= part < len(side)
                    or not 0 <= index < side[part].GetNumAtoms()
                ):
                    raise ValueError("Site endpoint missing in the source drawing.")
                atom = side[part].GetAtomWithIdx(index)
                if atom.GetSymbol() != element:
                    raise ValueError("Site endpoint disagrees with the source drawing.")
                atom.SetBoolProp("_site", True)
        (_, part, i), (_, _, j) = match["products"]
        bond = sides[2][part].GetBondBetweenAtoms(i, j)
        if bond is None:
            raise ValueError("Site bond missing in the source drawing.")
        bond.SetBoolProp("_site", True)
    return _scheme(sides)


def product_molecule(smiles: str) -> Chem.Mol:
    """Validate a single concrete molecule without treating it as a reaction."""
    value = smiles.strip()
    if (
        not value or len(value) > 12000 or not value.isascii()
        or any(c in value for c in ".>|*") or any(c.isspace() for c in value)
        or not concrete_material_side(value)
    ):
        raise ValueError("Paste one complete product SMILES without a reaction or a name.")
    mol = Chem.MolFromSmiles(value)
    if mol is None or not 1 <= mol.GetNumAtoms() <= _ANALYSIS_ATOMS:
        raise ValueError(f"Use a product with 1 to {_ANALYSIS_ATOMS} atoms.")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return mol


def product(smiles: str) -> dict[str, str]:
    """Render a product on the same canvas as a reaction, without an arrow."""
    mol = product_molecule(smiles)
    rdDepictor.Compute2DCoords(mol)
    rdDepictor.StraightenDepiction(mol)
    piece = _row([mol], 26, False)
    scale = min(1.2, (_WIDTH - 24) / piece.width, (_HEIGHT - 10) / piece.height)
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{_WIDTH}" height="{_HEIGHT}" '
        f'viewBox="0 0 {_WIDTH} {_HEIGHT}"><g transform="translate('
        f'{(_WIDTH - scale * piece.width) / 2} {_HEIGHT / 2}) scale({scale})">'
        f'{piece.svg}</g></svg>'
    )
    return {"smiles": smiles.strip(), "canonical": Chem.MolToSmiles(mol), "svg": svg}


def target(smiles: str) -> dict[str, str | list[str]]:
    """Suggest only the distinct bond filters supported by resolved graph edits."""
    svg = _scheme(_parse(smiles, _ANALYSIS_ATOMS))
    smiles = smiles.strip()
    graph = build_reaction_graph(smiles)
    pairs: dict[str, set[str]] = {"formed": set(), "broken": set()}
    if graph.status == "resolved":
        for edit in graph.edits:
            if edit.edit_type in pairs and edit.atom_2 is not None:
                pairs[edit.edit_type].add(
                    element_pair(edit.atom_1.element, edit.atom_2.element)
                )
    return {
        "smiles": smiles,
        "svg": svg,
        "status": graph.status,
        "formed": sorted(pairs["formed"]),
        "broken": sorted(pairs["broken"]),
    }

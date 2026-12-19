"""Local SMARTS matching at verified edit sites of corresponding reaction partners."""

from __future__ import annotations

from collections.abc import Iterable
from typing import Literal

from rdkit import Chem

from .chemistry.smarts_cache import compile_smarts
from .reaction_graph import ReactionGraph, ReactionPartner


SiteStatus = Literal["matched", "absent", "unresolved"]


def match_partner_sites(
    query: ReactionGraph, partner: ReactionPartner, smarts: str, sources: Iterable[ReactionGraph],
    *, atom: int = 0,
) -> tuple[SiteStatus, ...]:
    """Classify a SMARTS motif on each corresponding precursor in source order.

    The zero-based SMARTS atom must coincide with a retained edited atom on the
    unique source partner. Other pattern atoms can lie anywhere on that molecule.
    Ambiguous alignment or missing edit coordinates cannot establish absence.
    """
    if not isinstance(partner, ReactionPartner) or partner not in query.partners:
        raise ValueError("Select a partner from this search's query_graph")
    if not isinstance(smarts, str) or not smarts.strip() or any(c.isspace() for c in smarts.strip()):
        raise ValueError("Supply a single nonempty SMARTS pattern")
    pattern = compile_smarts(smarts.strip(), validate=True)
    if type(atom) is not int or not 0 <= atom < pattern.GetNumAtoms():
        raise ValueError("atom must be a zero-based atom index in the SMARTS pattern")

    def classify(source: ReactionGraph) -> SiteStatus:
        if query.status != "resolved" or source.definition_version != query.definition_version:
            return "unresolved"
        aligned = source.partner_for(partner)
        if not aligned or not aligned.atom_indices:
            return "unresolved"
        try:
            molecule = aligned.mol()
        except ValueError:
            return "unresolved"
        if any(not 0 <= i < molecule.GetNumAtoms() for i in aligned.atom_indices):
            return "unresolved"
        # Constrain the match itself. Filtering RDKit's default list afterward
        # can lose a valid embedding by symmetry deduplication or the result cap.
        options = Chem.SubstructMatchParameters()
        options.useChirality = True
        options.setExtraFinalCheck(lambda _mol, match: match[atom] in aligned.atom_indices)
        return "matched" if molecule.HasSubstructMatch(pattern, options) else "absent"

    return tuple(classify(source) for source in sources)

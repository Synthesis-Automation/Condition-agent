"""Check site-specific support for the frozen paired C–N development questions."""

from rdkit import Chem

from reactive_taxonomy.reaction_graph import ReactionGraph

from .exhaustive import _bonds
from .site_check import _Question, _Site, _anchored


def _aryl_amination(site: _Site) -> bool:
    """Verify C-to-C and N-to-N retention even when only the amine motif matches."""
    carbon = site.left.GetAtomWithIdx(site.x)
    retained = site.product.GetAtomWithIdx(site.px)
    bond = site.product.GetBondBetweenAtoms(site.px, site.py)
    return (
        carbon.GetAtomicNum() == retained.GetAtomicNum() == 6
        and carbon.GetIsAromatic() and retained.GetIsAromatic()
        and site.right.GetAtomWithIdx(site.y).GetAtomicNum() == 7
        and site.product.GetAtomWithIdx(site.py).GetAtomicNum() == 7
        and bond is not None and bond.GetBondType() == Chem.BondType.SINGLE
    )


def _tags(site: _Site, question: _Question) -> tuple[str, ...]:
    """Evaluate every precursor and product motif at this edit's own endpoints."""
    patterns = question.patterns

    def product(index: int) -> bool:
        c, n = question.product_anchors[index]
        return _anchored(site.product, patterns[index], {c: site.px, n: site.py})

    aryl = _anchored(site.left, patterns[0], {0: site.x}) and product(1)
    amine = _anchored(site.right, patterns[2], {0: site.y})
    tags = []
    if aryl:
        tags.append("aryl")
    if amine:
        tags.append("amine")
    if aryl and _anchored(site.left, patterns[5], {0: site.x}) and product(6):
        tags.append("aryl_detail")
    if amine and _anchored(site.right, patterns[3], {0: site.y}) and product(4):
        tags.append("amine_detail")
    if aryl and amine and "local" in site.levels(question):
        tags.append("local")
    return tuple(tags)


def site_evidence(graph: ReactionGraph, question: _Question) -> list[list[str]]:
    """Return distinct tag combinations without combining evidence across formed bonds."""
    if graph.status != "resolved" or question.bond != "C-N":
        return []
    evidence = set()
    for _, site in _bonds(graph, {"C-N"}):
        if _aryl_amination(site) and (tags := _tags(site, question)):
            evidence.add(tags)
    return [list(tags) for tags in sorted(evidence)]

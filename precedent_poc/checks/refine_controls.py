"""Post hoc C–N control for carbonyl adjacency at the attacking nitrogen, for this panel only."""

from __future__ import annotations

from collections import Counter
import json

from reactive_taxonomy.reaction_graph import ReactionGraph, build_reaction_graph

from .. import Database
from ..sites import _SiteQuery
from .exhaustive import _bonds
from .paired import _read
from .refine_trials import OUT, PANEL, SCALE, _reference
from .site_check import _Question, _Site, _anchored, _questions

N_CARBONYL = "[#7]-[C]=O"
C31_CONTROL = (
    "[c:1]1(I)ccccc1.[N&H1;!$([#7]-[C]=O):2]1CCc2ccccc21>>[c:1]1(-[N&H0:2])ccccc1"
)


def _adjacent(site: _Site) -> bool:
    """Check only the observed input nitrogen. A remote ester is allowed."""
    return _anchored(site.right, N_CARBONYL, {0: site.y})


def _profiles(graph: ReactionGraph, question: _Question) -> dict[bool, set[str]]:
    """Retain matching levels from the same oriented site as the nitrogen context."""
    if graph.status != "resolved":
        return {}
    result = {}
    for _, site in _bonds(graph, {question.bond}):
        matched = site.levels(question)
        if matched:
            if site.right.GetAtomWithIdx(site.y).GetAtomicNum() != 7:
                raise ValueError("This diagnostic requires a nitrogen as partner two")
            result.setdefault(_adjacent(site), set()).update(matched)
    return result


def _expected(graph: ReactionGraph, question: _Question) -> bool:
    profiles = _profiles(graph, question)
    if len(profiles) != 1:
        raise ValueError("Unknown or conflicting target nitrogen context")
    return next(iter(profiles))


def audit() -> dict:
    """Recheck every C–N hit in the original scale study, leaving its grades unchanged."""
    panel = _read(PANEL)
    questions = {q.key: q for q in _questions(panel) if q.key.startswith("C")}
    matches = _reference("large", _read(SCALE / "lock.json"))
    counts, changed = {}, []
    with Database(SCALE / "precedents.sqlite") as db:
        if db.metadata != _read(OUT / "lock.json")["database"]:
            raise ValueError("Snapshot mismatch")
        for key, q in questions.items():
            graph = build_reaction_graph(panel["cases"][key]["reaction"])
            expected = _expected(graph, q)
            totals = Counter()
            retained = set()
            for (case, oid), levels in matches.items():
                if case != key:
                    continue
                row = db.get(oid)
                by_env = _profiles(row.graph, q)
                if set().union(*by_env.values()) != set(levels):
                    raise ValueError("Original site evidence changed")
                keep = by_env.get(expected, set())
                cited = row.stage_count == 1 and bool(row.reference.strip())
                totals.update(
                    local=1,
                    single=int(cited),
                    kept=int(bool(keep)),
                    single_kept=int(bool(keep) and cited),
                )
                if keep:
                    retained.add(oid)
                if set(levels) != keep:
                    changed.append(
                        dict(
                            case=case,
                            id=oid,
                            ref=row.ref,
                            levels=sorted(keep),
                            single=cited,
                        )
                    )
            counts[key] = {
                k: totals[k] for k in ("local", "kept", "single", "single_kept")
            }
            if key == "C31":
                if not _SiteQuery.parse(C31_CONTROL).matches(graph):
                    raise ValueError("Control must include its target")
                actual = {
                    r.observation_id
                    for r in db.reactions(formed_bond="C-N").at_site(C31_CONTROL)
                }
                if actual != retained:
                    raise ValueError("C31 query and direct check disagree")
    return dict(
        schema_version="refine_n_carbonyl.v1",
        query=C31_CONTROL,
        cases=counts,
        changed=changed,
    )


if __name__ == "__main__":
    result = audit()
    (OUT / "nitrogen.json").write_text(json.dumps(result, indent=2) + "\n", "utf-8")
    print(
        "C–N targets", len(result["cases"]), "changed records", len(result["changed"])
    )
    for key, c in result["cases"].items():
        if c["kept"] != c["local"]:
            print(key, c)

"""Exhaustive graph reference for the frozen questions, independent of indexed filters."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Iterable, Iterator

from rdkit import Chem

from reactive_taxonomy.reaction_graph import ReactionGraph
from reactive_taxonomy.reaction_models import ReactionAtomReference

from .. import Database, Observation
from .site_check import DATA, LEVELS, PANEL, _Question, _Site, _align, _questions

CN_PANEL = Path(__file__).with_name("cn_questions.json")
_LITERATURE = "literature_reaction_dataset"


@dataclass(frozen=True)
class _Hit:
    source: str
    reference: str
    pooled: bool
    undeclared: bool
    direct: tuple[str, ...]
    strict: tuple[str, ...]


def _bonds(graph: ReactionGraph, relevant: set[str]) -> Iterator[tuple[str, _Site]]:
    """Visit both directions of every retained intercomponent bond of interest."""
    inputs = {c.component_index: c for c in graph.reactants}
    outputs = {c.component_index: c for c in graph.products}
    molecules = {}

    def mol(ref: ReactionAtomReference) -> Chem.Mol:
        key = ref.side, ref.component_index
        if key not in molecules:
            components = inputs if ref.side == "reactant" else outputs
            molecules[key] = components[ref.component_index].mol()
        return molecules[key]

    for edit in graph.edits:
        if edit.edit_type != "formed":
            continue
        x, y = edit.atom_1, edit.atom_2
        p, q = edit.product_atom_1, edit.product_atom_2
        if not (y and p and q and x.side == y.side == "reactant" and p.side == q.side == "product"
                and x.component_index != y.component_index and p.component_index == q.component_index):
            continue
        pair = "-".join(sorted((x.element, y.element)))
        if pair in relevant:
            for a, b, i, j in ((x, y, p, q), (y, x, q, p)):
                yield pair, _Site(mol(a), mol(b), mol(i), a.atom_index, b.atom_index,
                                  i.atom_index, j.atom_index)


def _classify(graph: ReactionGraph, by_pair: dict[str, list[_Question]]) -> dict:
    """Evaluate every question on its relevant sites, independently of partner alignment."""
    if graph.status != "resolved":
        return {}
    direct, strict, aligned = defaultdict(set), {}, {}
    for pair, site in _bonds(graph, set(by_pair)):
        for question in by_pair[pair]:
            # Accumulate only levels already established on one oriented bond.
            if levels := site.levels(question):
                direct[question.key].update(levels)
    for questions in by_pair.values():
        for question in questions:
            key = question.left.anchor, question.right.anchor, question.version
            if key not in aligned:
                aligned[key] = _align(graph, question)
            if aligned[key] is not None:
                levels = aligned[key].levels(question)
                if not set(levels) <= direct.get(question.key, set()):
                    raise ValueError(f"{question.key} strict match missing from direct scan")
                strict[question.key] = levels
    return {k: (tuple(level for level in LEVELS if level in found), strict.get(k, ()))
            for k, found in direct.items()}


def _scan(rows: Iterable[Observation], questions: list[_Question]) -> tuple[dict, dict]:
    """Read each observation. Graph calculations alone can reuse exact reaction strings."""
    by_pair = defaultdict(list)
    hits = {q.key: {} for q in questions}
    for q in questions:
        by_pair[q.bond].append(q)
    seen, cache, unresolved = set(), {}, 0
    for row in rows:
        oid, smiles = row.observation_id, row.reaction_smiles
        if oid in seen:
            raise ValueError(f"Repeated observation ID {oid}")
        seen.add(oid)
        if smiles not in cache:
            graph = row.graph
            cache[smiles] = _classify(graph, by_pair) if graph.status == "resolved" else None
        levels = cache[smiles]
        if levels is None:
            unresolved += 1
        elif levels:
            conditions = row.raw["conditions"]
            pooled = "UNSTRUCTURED_MULTISTAGE_CONDITIONS" in conditions["warnings"]
            for key, (direct, strict) in levels.items():
                hits[key][oid] = _Hit(row.source, row.reference, pooled,
                                     conditions["declared_stage_count"] is None, direct, strict)
    return {"observations": len(seen), "distinct_reaction_smiles": len(cache),
            "unresolved_observations": unresolved}, hits


def _summary(hits: dict[str, _Hit], arm: str) -> dict:
    rows = list(hits.values())
    if arm == "strict":
        rows = [r for r in rows if r.strict]
    elif arm == "additional":
        rows = [r for r in rows if not r.strict]
    counts = Counter(k for r in rows for k in (r.strict if arm == "strict" else r.direct))
    return {
        **{level: counts[level] for level in LEVELS},
        "by_source": Counter(r.source for r in rows),
        "distinct_reference_text": len({r.reference for r in rows if r.reference}),
        "distinct_literature_reference_text": len({
            r.reference for r in rows if r.source == _LITERATURE and r.reference
        }),
        "unstructured_multistage": sum(r.pooled for r in rows),
        "undeclared_stage_count": sum(r.undeclared for r in rows),
    }


def _compare(data: Path, summary: dict, hits: dict, keys: list[str]) -> dict:
    """Report differences after the scan, including any previously excluded structures."""
    checks, differences = {}, {}
    prior = {}
    for name in ("sites.json", "sites_hits.jsonl", "partner_check.json"):
        if (data / name).exists():
            raw = (data / name).read_bytes()
            checks[name] = sha256(raw).hexdigest()
            if name.endswith(".json"):
                item = json.loads(raw)
                for field in ("sample_sha256", "panel_sha256", "chemistry"):
                    if field in item and item[field] != summary[field]:
                        raise ValueError(f"Different {field} in {name}")
                prior[name] = item["cases"]
            else:
                strict = {key: {} for key in keys}
                for line in raw.splitlines():
                    r = json.loads(line)
                    bucket, oid = strict[r["case_id"]], r["observation_id"]
                    if oid in bucket:
                        raise ValueError("Duplicate prior strict match")
                    bucket[oid] = r["source"], tuple(r["levels"])
                prior[name] = strict
    for key in keys:
        case, delta = summary["cases"][key], {}
        if "sites.json" in prior:
            old = prior["sites.json"][key]["exhaustive"]
            for level in LEVELS:
                if old[level] != case["strict"][level]:
                    delta["strict_" + level] = [old[level], case["strict"][level]]
        if "sites_hits.jsonl" in prior:
            before = prior["sites_hits.jsonl"][key]
            now = {oid: (r.source, r.strict) for oid, r in hits[key].items() if r.strict}
            if now != before:
                delta["strict_gained"] = sorted(now.keys() - before.keys())
                delta["strict_lost"] = sorted(before.keys() - now.keys())
                delta["strict_changed"] = sorted(oid for oid in now.keys() & before.keys()
                                                if now[oid] != before[oid])
        if "partner_check.json" in prior:
            old = prior["partner_check.json"][key]
            if old["strict_local"] != case["strict"]["local"]:
                delta["previous_strict_local"] = [old["strict_local"], case["strict"]["local"]]
            if old["additional_by_source"] != case["additional"]["by_source"]:
                delta["extra_by_source"] = [old["additional_by_source"], case["additional"]["by_source"]]
            extra = {oid for oid, r in hits[key].items() if not r.strict}
            previous = set(old["additional_ids"])
            if len(previous) != len(old["additional_ids"]):
                raise ValueError(f"{key} duplicate prior additional match")
            if extra != previous:
                delta["extra_gained"] = sorted(extra - previous)
                delta["extra_lost"] = sorted(previous - extra)
            for level in ("local", "either_detail", "joint"):
                old_value = old["direct_local" if level == "local" else level]
                if old_value != case["direct"][level]:
                    delta["direct_" + level] = [old_value, case["direct"][level]]
        if delta:
            differences[key] = delta
    return {"checked_sha256": checks, "differences": differences}


def evaluate(db: Database, data: Path = DATA) -> dict:
    """Write all direct hits, their strict levels and a checksummed independent summary."""
    panel, cn_panel = PANEL.read_bytes(), CN_PANEL.read_bytes()
    original = _questions(json.loads(panel))
    questions = original + _questions(json.loads(cn_panel))
    if len({q.key for q in questions}) != len(questions):
        raise ValueError("Duplicate question IDs")
    counts, hits = _scan(db.reactions(), questions)
    if counts["observations"] != int(db.metadata["rows"]):
        raise ValueError("Incomplete observation scan")
    lines = [
        json.dumps({"case_id": key, "observation_id": oid, "source": r.source,
                    "direct": r.direct, "strict": r.strict}, separators=(",", ":")) + "\n"
        for key, bucket in hits.items() for oid, r in sorted(bucket.items())
    ]
    payload = "".join(lines).encode()
    summary = {
        "schema_version": "exhaustive_sites.v1", **counts,
        "sample_sha256": db.metadata["sample_sha256"], "chemistry": db.metadata["chemistry"],
        "panel_sha256": sha256(panel).hexdigest(), "cn_panel_sha256": sha256(cn_panel).hexdigest(),
        "hits_sha256": sha256(payload).hexdigest(), "question_observation_hits": len(lines),
        "cases": {key: {arm: _summary(bucket, arm) for arm in ("strict", "direct", "additional")}
                  for key, bucket in hits.items()},
    }
    summary["prior"] = _compare(data, summary, hits, [q.key for q in original])
    output = data / "followup"
    output.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output) as temp:
        report, records = Path(temp) / "reference.json", Path(temp) / "reference_hits.jsonl"
        records.write_bytes(payload)
        report.write_bytes((json.dumps(summary, indent=2, sort_keys=True) + "\n").encode())
        records.replace(output / records.name)
        report.replace(output / report.name)
    return summary


if __name__ == "__main__":
    with Database() as database:
        result = evaluate(database)
    print(result["observations"], "observations, strict / direct / direct with detail")
    for case, values in result["cases"].items():
        print(case, values["strict"]["local"], values["direct"]["local"],
              values["direct"]["either_detail"])
    print("Prior differences", result["prior"]["differences"])

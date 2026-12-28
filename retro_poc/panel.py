"""Freeze a training-only library and source-separated single-step challenges."""

from __future__ import annotations

from collections import Counter
from contextlib import closing
from dataclasses import asdict, dataclass
import gzip
import json
from pathlib import Path
import sqlite3
from typing import Any

from rdkit import Chem

from condition_recommender.corpus_io import file_sha256
from condition_recommender.processed_catalog import ProcessedCatalog
from condition_recommender.processed_release import resolve_processed_release
from core_retrosynthesis.chemistry import canonical_smiles, contributing_reactants, digest
from core_retrosynthesis.full_scale import FullScaleBuildConfig, merge_operator_shards
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.mapping import materialize_atom_mapping

SOURCES = {"literature": "original_dataset_combined_", "patent": "USPTO_condition_"}
VERSION = "retro_panel.v1"


@dataclass(frozen=True)
class Panel:
    """Sampling rules fixed before generation. Counts are per source."""

    train_shards: int = 32
    test_shards: int = 24
    targets: int = 160
    min_atoms: int = 10
    max_atoms: int = 36
    seed: str = "dec28-v1"


def save(path: Path, value: Any) -> None:
    """Replace only a completed local JSON file."""
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def product_key(smiles: str) -> str:
    """Also exclude stereoisomers and isotope variants of a test product."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid panel product {smiles}")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def _paths(folder: Path, name: str, panel: Panel) -> list[dict[str, Any]]:
    manifests = []
    for path in folder.glob(SOURCES[name] + "*.manifest.json"):
        item = json.loads(path.read_bytes())
        for key in ("ledger_path", "library_path"):
            item[key] = str(folder / Path(item[key]).name)
        manifests.append(item)
    manifests.sort(key=lambda m: digest(VERSION, panel.seed, Path(m["source_path"]).name))
    if len(manifests) < panel.train_shards + panel.test_shards:
        raise ValueError(f"Insufficient {name} shards in {folder}")
    return manifests[:panel.train_shards + panel.test_shards]


def _recover(catalog: ProcessedCatalog, db: sqlite3.Connection, rid: str, ref: str) -> tuple[str, str]:
    """Recover a row absent even from its shard's retained representatives."""
    ids = db.execute("SELECT id,reference_id FROM observations WHERE reaction_id=?", (rid,)).fetchall()
    if len(ids) != 1 or ids[0][1] != ref:
        raise ValueError(f"Ambiguous source for {rid}")
    raw = catalog.observation(ids[0][0], fields=["reaction_smiles"])["reaction_smiles"]
    mapped = materialize_atom_mapping(raw)
    if not mapped:
        raise ValueError(f"Cannot reproduce source mapping for {rid}")
    left, right = mapped.reaction_smiles.split(">>")
    product, precursors = canonical_smiles(right), contributing_reactants(left, right)
    if not product or not precursors:
        raise ValueError(f"Missing contributor graphs for {rid}")
    return product, precursors


def _evidence(train: list[dict[str, Any]], catalog: ProcessedCatalog) -> dict[str, dict[str, Any]]:
    by_id = {}
    with closing(sqlite3.connect(catalog.path.as_uri() + "?mode=ro", uri=True)) as db:
        for i, manifest in enumerate(train, 1):
            partial = load_generic_library(manifest["library_path"])
            known = {p.reaction_id: p for t in partial.templates for p in t.precedents}
            with gzip.open(manifest["ledger_path"]) as ledger:
                for line in ledger:
                    row = json.loads(line)
                    if row["status"] != "accepted":
                        continue
                    rid, ref = row["reaction_id"], row["reference_id"]
                    if not rid or rid in by_id:
                        raise ValueError(f"Nonunique training reaction ID {rid}")
                    p = known.get(rid)
                    if p and p.reference_id != ref:
                        raise ValueError(f"Reference mismatch for {rid}")
                    product, precursors = (p.product_smiles, p.precursor_smiles) if p else _recover(
                        catalog, db, rid, ref,
                    )
                    by_id[rid] = dict(
                        product=product, precursors=precursors, reference=ref,
                        templates=row["template_ids"], recovered=p is None,
                    )
            if i % 8 == 0:
                print(f"Evidence {i}/{len(train)} shards, {len(by_id)} reactions", flush=True)
    return by_id


def _probes(test: list[dict[str, Any]]) -> dict[str, Any]:
    probes = {}
    for manifest in test:
        for template in load_generic_library(manifest["library_path"]).templates:
            for p in template.precedents:
                if p.reaction_id and p.reference_id:
                    probes[p.reaction_id] = p
    return probes


def select_cases(
    groups: dict[str, dict[str, Any]], evidence: dict[str, dict[str, Any]], panel: Panel,
) -> tuple[list[dict[str, str]], dict[str, dict[str, int]]]:
    """Select one product per known source without conditioning on search results."""
    refs = {r["reference"] for r in evidence.values()}
    products = {product_key(r["product"]) for r in evidence.values()}
    used_ids = set(evidence)
    cases = []
    counts = {}
    for name, probes in groups.items():
        stats: Counter[str] = Counter()
        for rid in sorted(probes, key=lambda rid: digest(VERSION, panel.seed, rid)):
            p = probes[rid]
            target = p.product_smiles
            key = product_key(target)
            size = Chem.MolFromSmiles(target).GetNumHeavyAtoms()
            if rid in used_ids or not p.reference_id or p.reference_id in refs:
                stats["seen_id_or_reference"] += 1
            elif key in products:
                stats["seen_product"] += 1
            elif not panel.min_atoms <= size <= panel.max_atoms or target in p.precursor_smiles.split("."):
                stats["size_or_unchanged"] += 1
            else:
                cases.append(dict(id=rid, source=name, target=target, expected=p.precursor_smiles,
                                  reference=p.reference_id))
                used_ids.add(rid)
                products.add(key)
                refs.add(p.reference_id)
                stats["selected"] += 1
                if stats["selected"] == panel.targets:
                    break
        if stats["selected"] != panel.targets:
            raise ValueError(f"Not enough eligible {name} challenges: {stats}")
        counts[name] = dict(stats)
    return cases, counts


def prepare(output: Path, panel: Panel = Panel()) -> None:
    """Build from historical shard ledgers using their original config contract."""
    if min(panel.train_shards, panel.test_shards, panel.targets) < 1:
        raise ValueError("Counts must be positive")
    release = resolve_processed_release()
    folder = release.artifact("retro_library").parent / "shards"
    selected = {name: _paths(folder, name, panel) for name in SOURCES}
    train = [m for shards in selected.values() for m in shards[:panel.train_shards]]
    test = {name: shards[panel.train_shards:] for name, shards in selected.items()}
    files = [m for shards in selected.values() for m in shards]
    configs = {m["definition_id"] for m in files}
    if len(configs) != 1 or len({Path(m["source_path"]).name for m in files}) != len(files):
        raise ValueError("Expected distinct shards of one build version")
    config = FullScaleBuildConfig(definition_id=configs.pop())
    if any(m["config_id"] != config.config_id for m in files):
        raise ValueError("Unrecognized shard build settings")
    output.mkdir(parents=True, exist_ok=False)
    save(output / "inputs.json", {
        "version": VERSION, "panel": asdict(panel), "release": release.manifest["release_id"],
        "train": [Path(m["source_path"]).name for m in train],
        "test": [Path(m["source_path"]).name for group in test.values() for m in group],
        "files": {Path(m[k]).name: file_sha256(Path(m[k])) for m in files
                  for k in ("library_path", "ledger_path")},
    })
    library, report = merge_operator_shards(train, output, config=config)
    print(f"Built {len(library.templates)} training templates", flush=True)
    evidence = _evidence(train, ProcessedCatalog(release.artifact("evidence_catalog")))
    with closing(sqlite3.connect((output / "support.sqlite3").resolve().as_uri() + "?mode=ro", uri=True)) as db:
        expected = {(tid, rid, r["reference"] or rid) for rid, r in evidence.items() for tid in r["templates"]}
        if (len(evidence) != report["accepted_observations"]
                or expected != set(db.execute("SELECT * FROM template_support"))):
            raise ValueError("Training evidence differs from the merged support table")
    save(output / "evidence.json", evidence)
    cases, exclusions = select_cases({name: _probes(ms) for name, ms in test.items()}, evidence, panel)
    save(output / "targets.json", cases)
    files_to_pin = ("inputs.json", "targets.json", "evidence.json", "operator_library_v3.json.gz", "support.sqlite3")
    save(output / "freeze.json", {
        "selected": exclusions, "links": len(expected), "recovered": sum(r["recovered"] for r in evidence.values()),
        "sha256": {name: file_sha256(output / name) for name in files_to_pin},
    })
    print(f"Frozen {len(cases)} cases, {len(expected)} training links", flush=True)

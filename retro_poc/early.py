"""Exploratory second search with one closer historical example per template."""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
import json
from pathlib import Path
from time import perf_counter
from typing import Any

from rdkit import DataStructs, rdBase

from condition_recommender.corpus_io import file_sha256
from condition_recommender.processed_release import resolve_processed_release
from core_retrosynthesis.chemistry import canonical_smiles, fingerprint
from core_retrosynthesis.generic_library import load_generic_library
from core_retrosynthesis.generic_models import GenericTemplateLibrary, GenericTemplatePrecedent
from core_retrosynthesis.generic_search import disconnect_operator_ladder_detailed
from core_retrosynthesis.hierarchical_ranking import build_completion_prior_index

from .assays import add_assays
from .candidates import SearchLimits, check_freeze
from .panel import save


def _witnesses(folder: Path) -> dict[str, GenericTemplatePrecedent]:
    """Read only training shard examples with their original mapped context."""
    release = resolve_processed_release()
    inputs = json.loads((folder / "inputs.json").read_bytes())
    if inputs["release"] != release.manifest["release_id"]:
        raise ValueError("Wrong pilot release")
    directory = release.artifact("retro_library").parent / "shards"
    selected = set(inputs["train"])
    if selected.intersection(inputs["test"]):
        raise ValueError("Training shards must be disjoint")
    result = {}
    for filename, sha in inputs["files"].items():
        if not filename.endswith(".library.json.gz"):
            continue
        path = directory / filename
        manifest = directory / filename.replace(".library.json.gz", ".manifest.json")
        source = Path(json.loads(manifest.read_bytes())["source_path"]).name
        if source not in selected:
            continue
        if file_sha256(path) != sha:
            raise ValueError(f"Training shard changed: {filename}")
        selected.remove(source)
        for t in load_generic_library(path).templates:
            for p in t.precedents:
                if result.setdefault(p.reaction_id, p) != p:
                    raise ValueError("Inconsistent witness across abstraction levels")
    if selected:
        raise ValueError("Missing pilot training shards")
    return result


class NearestExample:
    """Add at most one closer source example without changing IDs or support totals."""

    def __init__(
        self, library: GenericTemplateLibrary, witnesses: dict[str, GenericTemplatePrecedent],
        evidence: dict[str, dict[str, Any]],
    ) -> None:
        self.library = library
        self.witnesses = witnesses
        self.ids = sorted(witnesses)
        self.vectors = [fingerprint(witnesses[rid].product_smiles) for rid in self.ids]
        by_template: dict[str, list[int]] = {}
        for i, rid in enumerate(self.ids):
            p, e = witnesses[rid], evidence[rid]
            if (p.product_smiles, p.precursor_smiles, p.reference_id) != (
                e["product"], e["precursors"], e["reference"],
            ):
                raise ValueError(f"Mismatched reaction {rid}")
            if not e.get("source_transfer_blocked"):
                for tid in e["templates"]:
                    by_template.setdefault(tid, []).append(i)
        offsets = {rid: i for i, rid in enumerate(self.ids)}
        self.extendable = []
        for j, t in enumerate(library.templates):
            original = [offsets[p.reaction_id] for p in t.precedents]
            pool = by_template.get(t.template_id, [])
            extra = sorted(set(pool).difference(original))
            if extra and original:
                self.extendable.append((j, original, extra))

    def for_product(self, smiles: str) -> tuple[GenericTemplateLibrary, dict[str, str]]:
        """Choose the closest product without any precursor or source label query."""
        target = canonical_smiles(smiles)
        if not target:
            raise ValueError("Missing query structure")
        sim = DataStructs.BulkTanimotoSimilarity(fingerprint(target), self.vectors)
        templates = list(self.library.templates)
        added = {}
        for j, original, extra in self.extendable:
            best = max(extra, key=sim.__getitem__)
            if sim[best] > max(map(sim.__getitem__, original)):
                rid = self.ids[best]
                t = templates[j]
                templates[j] = replace(t, precedents=(*t.precedents, self.witnesses[rid]))
                added[t.template_id] = rid
        return replace(self.library, templates=tuple(templates)), added


def _batch(folder: Path, tasks: list[tuple[Path, str]], limits: SearchLimits) -> None:
    library = load_generic_library(folder / "operator_library_v3.json.gz")
    prior = build_completion_prior_index(library)
    evidence = json.loads((folder / "evidence.json").read_bytes())
    add_assays(folder, evidence)
    pool = NearestExample(library, _witnesses(folder), evidence)
    for i, (output, target) in enumerate(tasks, 1):
        start = perf_counter()
        amended, additions = pool.for_product(target)
        values, diagnostics = disconnect_operator_ladder_detailed(
            target, amended, completion_prior_index=prior, **asdict(limits),
        )
        options = [dict(precursors=c.precursor_smiles, site=c.disconnection_site_key,
                        round_trip=c.forward_validation_status, level=c.abstraction_level,
                        template_id=c.template_id, compatibility=c.reaction_compatibility_disposition,
                        precursor_compatibility=c.precursor_compatibility_disposition,
                        added=additions.get(c.template_id)) for c in values]
        save(output, dict(target=target, candidates=options, extended=len(additions),
                          witness_pool=len(pool.ids), attempts=diagnostics.validation_attempt_count,
                          seconds=perf_counter() - start))
        if i % 10 == 0:
            print(f"Completed {output.name} ({i}/{len(tasks)} in batch)", flush=True)


def run_early(folder: Path, workers: int = 1) -> None:
    """Repeat the frozen search using training products for example selection."""
    check_freeze(folder)
    if workers < 1:
        raise ValueError("workers must be positive")
    limits = SearchLimits()
    original = json.loads((folder / "predictions/settings.json").read_bytes())
    if (original["limits"] != asdict(limits) or original["rdkit"] != rdBase.rdkitVersion
            or original["panel"] != file_sha256(folder / "freeze.json")):
        raise ValueError("Repeat requires the same search settings")
    dest = folder / "expanded"
    dest.mkdir(exist_ok=True)
    metadata = dict(original=original, runner=file_sha256(Path(__file__)),
                    assays=file_sha256(folder / "assay_audit.json"))
    path = dest / "settings.json"
    if path.exists() and json.loads(path.read_bytes()) != metadata:
        raise ValueError("Incompatible expanded search")
    save(path, metadata)
    targets = [q["target"] for q in json.loads((folder / "targets.json").read_bytes())]
    tasks = [(dest / f"{i:04d}.json", t) for i, t in enumerate(targets)]
    todo = [(f, t) for f, t in tasks if not f.exists()]
    if todo:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(_batch, folder, todo[i::workers], limits)
                    for i in range(min(workers, len(todo)))]
            for job in jobs:
                job.result()
    counts = Counter()
    for file, target in tasks:
        row = json.loads(file.read_bytes())
        if row["target"] != target:
            raise ValueError("Prediction target mismatch")
        counts["cases"] += 1
        counts["proposals"] += len(row["candidates"])
        counts["extended_proposals"] += sum(bool(r["added"]) for r in row["candidates"])
    save(dest / "freeze.json", dict(counts=counts, files={f.name: file_sha256(f) for f, _ in tasks}))

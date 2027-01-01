"""Small offline regression set for graph retrieval, source fidelity and isolation."""

from contextlib import closing
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem import rdSubstructLibrary as sl

from precedent_poc import Database
from precedent_poc import database as pilot_database
from precedent_poc.build import build
from precedent_poc.checks.record import _coverage
from precedent_poc.database import _labels
from precedent_poc.graphs import prepare

_CN = "Nc1ccccc1.Clc1ccccc1>>c1ccc(Nc2ccccc2)cc1"
_SUZUKI = "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1"
_AMBIGUOUS = "Clc1ccccc1.Nc1ccccc1.Nc1ccccc1>>c1ccc(Nc2ccccc2)cc1"
_BAD_MAPPING = "[CH3:1][Cl:2].[NH3:1]>>[CH3:1][NH2:1]"
_PHENYL = "c1ccccc1"


def _sample(folder: Path, pairs: list[tuple[str, str]]) -> None:
    sample = folder / "sample.jsonl.gz"
    with gzip.open(sample, "wt", encoding="utf-8") as out:
        for oid, smiles in pairs:
            row = {
                "schema_version": "source_observation.v1", "observation_id": oid,
                "source": {"corpus_id": "lab", "reference": "ref 'three'" if oid == "a" else ""},
                "reaction": {"reaction_smiles": smiles}, "ingestion_status": "review",
                "conditions": {"components": [{"identifiers": [
                    {"identifier_type": "cas", "value": " 64-17-5 "},
                    {"identifier_type": "name", "value": "EtOH"},
                ]}] if oid == "a" else [], "procedure_text": "Stage 1", "stages": [1, 2]},
                "outcomes": [{"value": 0.0}], "warnings": ["ambiguous source"],
                "raw_fields": {"other": "αβγ"},
            }
            out.write(json.dumps(row) + "\n")
    (folder / "sample_manifest.json").write_text(json.dumps({
        "schema_version": "precedent_sample.v1", "row_count": len(pairs),
        "sha256": sha256(sample.read_bytes()).hexdigest(),
    }), encoding="utf-8")


@pytest.fixture(scope="module")
def snapshot(tmp_path_factory: pytest.TempPathFactory) -> Path:
    folder = tmp_path_factory.mktemp("snapshot")
    _sample(folder, [
        ("a", _CN), ("b", _CN), ("s", _SUZUKI), ("unresolved", _AMBIGUOUS),
        ("conflict", _BAD_MAPPING), ("invalid", "CC>>C1"),
        ("stereo", "[C@H:3](F)(Cl)Br>>F[C@@H](Cl)Br"),
        ("isotope", "[13CH3]C>>CC"),
    ])
    return build(folder, workers=1)


def test_counts_use_stored_rows_without_selections(snapshot: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with Database(snapshot) as db:
        monkeypatch.setitem(db.metadata, "rows", "1")
        monkeypatch.setattr(db, "reactions", lambda **kw: pytest.fail("materialized selection"))
        assert db._count_observations() == db._count_observations(source="lab") == 8
        assert db._count_observations(source="' OR 1=1 --") == 0


def test_matching_molecules_are_reused_across_sides_only_in_one_snapshot(
    snapshot: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Scan once even for misses, but always project the requested side."""
    calls = []
    compile_pattern = pilot_database.compile_smarts

    def track(smarts, **kwargs):
        calls.append(smarts)
        return compile_pattern(smarts, **kwargs)

    monkeypatch.setattr(pilot_database, "compile_smarts", track)
    with Database(snapshot) as db:
        for _ in range(2):
            assert [r.observation_id for r in db.substructure("cBr", side="reactant")] == ["s"]
            assert not db.substructure("cBr", side="product")
            assert not db.substructure("[Xe]", side="product")
        assert calls == ["cBr", "[Xe]"]
        with pytest.raises(ValueError):
            db.substructure("cBr", side="unknown")
    assert not db._molecule_ids
    with Database(snapshot) as fresh:
        assert len(fresh.substructure("cBr", side="reactant")) == 1
        assert calls == ["cBr", "[Xe]", "cBr"]


def test_eviction_and_oversize_queries_do_not_limit_results(
    snapshot: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(pilot_database, "_SUBSTRUCTURE_CACHE_ENTRIES", 2)
    with Database(snapshot) as db:
        expected = db.substructure(_PHENYL, side="reactant")
        db.substructure("[Xe]", side="product")
        assert db.substructure(_PHENYL, side="reactant") == expected
        db.substructure("cBr", side="product")
        assert list(db._molecule_ids) == [_PHENYL, "cBr"]
        monkeypatch.setattr(pilot_database, "_SUBSTRUCTURE_ENTRY_BYTES", 1)
        assert db.substructure("c1:c:c:c:c:c:1", side="reactant") == expected
        assert list(db._molecule_ids) == [_PHENYL, "cBr"]


def test_short_refs_survive_reopening_and_query_reordering(snapshot: Path) -> None:
    with Database(snapshot) as db:
        rows = db.reactions()
        refs = [row.ref for row in rows]
        assert len(set(refs)) == len(rows)
        assert [x["ref"] for x in rows[::-1].preview(10, compact=True)] == refs[::-1]
        assert "ref" not in rows.preview(1)[0] and "id" not in rows.preview(1, compact=True)[0]
        assert rows.preview(0, compact=True) == []
        assert db.get(refs[0]).raw == db.get("a").raw
        assert db.get(refs[0]).ref != db.get(refs[1]).ref
    with Database(snapshot) as db:
        assert db.get(refs[0]).observation_id == "a"
        assert db.get(refs[-1]).ref == refs[-1]
        for bad in (refs[0] + "0", "r2." + refs[0].split(".")[1],
                    "r99999999999999999999.0123456789", "r0.0000000000"):
            with pytest.raises(KeyError):
                db.get(bad)


def test_short_refs_reject_changed_samples_and_colliding_ids(
    snapshot: Path, tmp_path: Path,
) -> None:
    with Database(snapshot) as original:
        ref = original.get("a").ref
    with closing(sqlite3.connect(tmp_path / "copy.db")) as con:
        with closing(sqlite3.connect(snapshot)) as src:
            src.backup(con)
        con.execute("UPDATE observations SET observation_id=? WHERE observation_id='b'", (ref,))
        con.commit()
        with Database(tmp_path / "copy.db") as db:
            with pytest.raises(ValueError, match="Ambiguous"):
                db.get(ref)
        con.execute("UPDATE observations SET observation_id='b' WHERE observation_id=?", (ref,))
        con.execute("UPDATE metadata SET value='other' WHERE key='sample_sha256'")
        con.commit()
    with Database(tmp_path / "copy.db") as other:
        assert other.get("a").ref != ref
        with pytest.raises(KeyError):
            other.get(ref)


def test_selections_are_lazy_ordered_and_observation_scoped(snapshot: Path) -> None:
    with Database(snapshot) as db:
        all_records = db.reactions()
        hits = db.reactions(formed_bond="N-C", broken_bond="C-Cl")
        assert repr(all_records) == "Selection(8 observations)"
        assert [o.observation_id for o in hits[::-1]] == ["b", "a"]
        assert hits[-1] == db.get("b")
        assert hits[0].reaction_smiles == hits[-1].reaction_smiles
        assert hits.preview(1)[0]["id"] == "a"
        assert hits.preview(0) == []
        assert hits.filter(lambda r: bool(r.reference))[0] == db.get("a")
        assert not db.reactions(formed_bond="C-N", broken_bond="C-Br")
        assert db.reactions(formed_bond="C-C", broken_bond="Br-C")[0] == db.get("s")
        assert len(db.reactions(source="lab")) == 8
        with pytest.raises(sqlite3.OperationalError):
            db._con.execute("UPDATE observations SET reference='oops'")


def test_site_search_preserves_scope_order_and_duplicate_observations(snapshot: Path) -> None:
    with Database(snapshot) as db:
        rows = db.reactions()
        query = "[c:7]Cl.[NH2:9]c>>[NH:9]([c:7])c"
        assert [o.observation_id for o in rows[::-1].at_site(query)] == ["b", "a"]
        assert len(rows[:1].at_site(query)) == 1
        assert not db.reactions(formed_bond="C-C").at_site(query)
        assert rows.at_site("Br[c:1].[c:2]B(O)O>>[c:2]-[c:1]")[0] == db.get("s")
        assert rows.at_site(query)[0].stage_count is None
        assert rows.at_site(query).preview(1)[0]["stages"] is None


def test_retained_bonds_keep_the_stored_orientation_and_provenance(snapshot: Path) -> None:
    with Database(snapshot) as db:
        for key in ("a", "s"):
            obs = db.get(key)
            hit, = obs.retained_bonds()
            assert hit.observation is obs
            assert hit.reactant_atoms == (hit.edit.atom_1, hit.edit.atom_2)
            assert hit.product_atoms == (hit.edit.product_atom_1, hit.edit.product_atom_2)
            assert hit.edit.edit_type == "formed"
            for before, after in zip(hit.reactant_atoms, hit.product_atoms):
                assert obs.atom(before).GetSymbol() == obs.atom(after).GetSymbol()
        for key in ("unresolved", "conflict", "invalid", "stereo"):
            assert not list(db.get(key).retained_bonds())


def test_large_site_search_never_truncates_or_discards_unindexed_sides(tmp_path: Path) -> None:
    _sample(tmp_path, [(str(i), _CN) for i in range(525)] + [("other", _SUZUKI)])
    path = build(tmp_path, workers=1)
    with closing(sqlite3.connect(path)) as con:
        # A graph can retain endpoints even if a side is unavailable for exact lookup.
        con.execute("DELETE FROM components WHERE n=1 AND side='reactant'")
        con.execute("UPDATE observations SET missing_sides=? WHERE n=1", ('["reactant"]',))
        con.commit()
    with Database(path) as db:
        rows = db.reactions()[::-1].at_site("[c:1]Cl.[NH2:2]c>>[c:1][NH:2]c")
        assert [o.observation_id for o in rows] == [str(i) for i in reversed(range(525))]


def test_literal_identifiers_and_full_evidence(snapshot: Path) -> None:
    with Database(snapshot) as db:
        hit = db.reactions(ingredient="64-17-5", reference="ref 'three'")[0]
        assert hit.ingredients == ("EtOH",)
        assert hit.ingredient_names == hit.ingredients
        assert hit == db.reactions(ingredient="EtOH")[0]
        assert not db.reactions(ingredient="etoh")
        assert not db.reactions(reference="' OR 1=1 --")
        assert hit.ingestion_status == "review"
        assert hit.raw["conditions"]["components"][0]["identifiers"][0]["value"] == " 64-17-5 "
        assert hit.raw["outcomes"] == [{"value": 0.0}]
        assert hit.raw["raw_fields"]["other"] == "αβγ"
        hit.raw["conditions"].clear()
        assert hit.raw["conditions"]["procedure_text"] == "Stage 1"
        assert len(hit.raw["conditions"]["stages"]) == 2
        assert "Stage 1" not in repr(hit)
        assert hit.graph.warnings and hit.graph.edits
        hit.reactants[0].GetAtomWithIdx(0).SetAtomMapNum(1234)
        assert not hit.reactants[0].GetAtomWithIdx(0).GetAtomMapNum()
        assert len(hit.products) == 1


def test_optional_names_preserve_ambiguous_warning_and_multiple_ids(monkeypatch: pytest.MonkeyPatch) -> None:
    def resolve(value: str, *, identifier_type: str) -> SimpleNamespace:
        assert identifier_type in {"cas", "smiles"}
        assert value != "conflicting"
        return SimpleNamespace(
            status="ambiguous" if value == "unknown" else "resolved",
            substance=SimpleNamespace(canonical_name="Ethanol"),
            warnings=("uncertain",) if value == "uncertain" else (),
        )

    monkeypatch.setattr("condition_registry.resolve_identifier", resolve)
    conditions = {"components": [
        {"identifiers": [{"identifier_type": kind, "value": v} for kind, v in group]}
        for group in [[("cas", "64-17-5")], [("smiles", "CCO")], [("cas", "unknown")],
                      [("cas", "uncertain")], [("cas", "conflicting"), ("name", "supplied")], []]
    ]}
    raw, values = _labels(conditions)
    names, same_values = _labels(conditions, resolve=True)
    assert raw == ["64-17-5", "CCO", "unknown", "uncertain", "supplied"]
    assert names == ["Ethanol", "Ethanol", "unknown", "uncertain", "supplied"]
    assert values == same_values and "conflicting" in values


def test_unresolved_searchable_but_never_edit_evidence(snapshot: Path) -> None:
    with Database(snapshot) as db:
        hits = db.reactions(reactant="c1ccc(N)cc1", product="c1ccc(Nc2ccccc2)cc1")
        assert [o.observation_id for o in hits] == ["a", "b", "unresolved"]
        assert len(hits & db.reactions(formed_bond="C-N")) == 2
        assert db.get("unresolved").graph_status == "unresolved"
        assert db.get("conflict").graph_status == "unresolved"
        assert any("DUPLICATE_ATOM_MAP" in w for w in db.get("conflict").graph.warnings)
        assert db.get("invalid").missing_sides == ("product",)
        assert db.reactions(reactant="CC")[0] == db.get("invalid")
        assert len(db.substructure(_PHENYL, side="reactant")) == 4
        assert not db.substructure("[Br]", side="product") & hits
        assert db.reactions(reactant="F[C@@H](Cl)Br")[0] == db.get("stereo")
        assert not db.reactions(reactant="F[C@H](Cl)Br")
        assert db.reactions(reactant="C[13CH3]")[0] == db.get("isotope")
        assert len(db.reactions(reactant="CC")) == 1


def test_atom_connects_to_original_molecule_and_rejects_foreign_refs(snapshot: Path) -> None:
    with Database(snapshot) as db:
        row = db.get("a")
        edit = next(e for e in row.graph.edits if e.edit_type == "formed")
        x, y = row.atom(edit.product_atom_1), row.atom(edit.product_atom_2)
        assert x.GetOwningMol().GetBondBetweenAtoms(x.GetIdx(), y.GetIdx()) is not None
        assert {x.GetSymbol(), y.GetSymbol()} == {"C", "N"}
        carbon = next(ref for ref in (edit.atom_1, edit.atom_2) if ref.element == "C")
        assert any(a.GetSymbol() == "Cl" for a in row.atom(carbon).GetNeighbors())
        x.SetAtomMapNum(1234)
        assert row.atom(edit.product_atom_1).GetAtomMapNum() == 0
        with pytest.raises(ValueError, match="endpoint"):
            db.get("b").atom(carbon)
        with pytest.raises(ValueError, match="endpoint"):
            row.atom(None)


def test_invalid_inputs_and_cross_database_intersection(snapshot: Path) -> None:
    with Database(snapshot) as db, Database(snapshot) as other:
        for args in ({"reactant": "C.C"}, {"product": "*"}, {"reactant": "CC name"},
                     {"ingredient": " "}, {"formed_bond": "carbon-N"}, {"broken_bond": "C"}):
            with pytest.raises(ValueError):
                db.reactions(**args)
        with pytest.raises(ValueError):
            db.substructure("", side="product")
        with pytest.raises(ValueError):
            db.substructure("C", side="left")
        with pytest.raises(ValueError):
            db.reactions().preview(-1)
        with pytest.raises(KeyError):
            db.get("unknown")
        with pytest.raises(ValueError):
            db.reactions() & other.reactions()


def test_refuse_version_drift_and_preserve_existing_snapshot(tmp_path: Path) -> None:
    _sample(tmp_path, [("one", _CN)])
    path = build(tmp_path, workers=1)
    _sample(tmp_path, [("dup", _CN), ("dup", _SUZUKI)])
    with pytest.raises(sqlite3.IntegrityError):
        build(tmp_path, workers=1)
    with Database(path) as db:
        assert db.get("one").observation_id == "one"
    with closing(sqlite3.connect(path)) as con:
        con.execute("UPDATE metadata SET value='stale' WHERE key='chemistry'")
        con.commit()
    with pytest.raises(ValueError, match="Incompatible"):
        Database(path)
    with closing(sqlite3.connect(tmp_path / "graphs.sqlite")) as con:
        con.execute("UPDATE meta SET value='old'")
        con.commit()
    with pytest.raises(ValueError, match="graph cache"):
        prepare(tmp_path / "sample.jsonl.gz", tmp_path / "graphs.sqlite", workers=1)
    (tmp_path / "sample.jsonl.gz").write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="checksum"):
        build(tmp_path)


def test_substructure_does_not_stop_at_rdkit_default(snapshot: Path, tmp_path: Path) -> None:
    # Construct just the molecule-to-observation projection to keep this test fast.
    copy = tmp_path / "large.sqlite"
    with closing(sqlite3.connect(snapshot)) as source, closing(sqlite3.connect(copy)) as con:
        source.backup(con)
        library = sl.SubstructLibrary(sl.CachedMolHolder(), sl.PatternHolder())
        con.execute("DELETE FROM components")
        for i in range(1007):
            mol_id = library.AddMol(Chem.MolFromSmiles(f"[{i+1}CH4]"))
            con.execute("INSERT INTO components VALUES('reactant',?,?)", (mol_id, i+1))
        con.execute("UPDATE library SET payload=?", (library.Serialize(),))
        con.commit()
    with Database(copy) as db:
        assert len(db.substructure("[#6]", side="reactant")) == 1007


def test_coverage_counts_unique_observations_and_verifies_bytes(tmp_path: Path) -> None:
    _sample(tmp_path, [("one", _CN), ("two", _BAD_MAPPING)])
    db_path = build(tmp_path, workers=1)
    with Database(db_path) as db:
        manifest = {"sha256": db.metadata["sample_sha256"], "content_sha256": sha256(
            gzip.decompress((tmp_path / "sample.jsonl.gz").read_bytes())
        ).hexdigest()}
        sites = {"chemistry": db.metadata["chemistry"], "cases": {
            key: {"identical_hits": True, "exhaustive": {"local": 1}} for key in ("C1", "C2")
        }}
    with closing(sqlite3.connect(tmp_path / "baseline.sqlite")) as con:
        con.executescript("""
            CREATE TABLE membership(observation_id, position, has_procedure);
            INSERT INTO membership VALUES ('one',NULL,1),('two',0,0);
        """)
    item = {"observation_id": "one", "trusted": False, "levels": ["local"]}
    hits = tmp_path / "sites_hits.jsonl"
    hits.write_text("".join(json.dumps(dict(item, case_id=k)) + "\n" for k in sites["cases"]))
    report = _coverage(tmp_path, manifest, sites)
    assert report["unique_across_panel"]["local"] == {
        "rows": 1, "outside": 1, "outside_with_procedure": 1,
    }
    assert report["by_source"]["lab"]["resolved"] == 1
    with pytest.raises(ValueError, match="Archived source"):
        _coverage(tmp_path, dict(manifest, content_sha256="changed"), sites)

def test_reported_material_examples_verify_all_claims_and_exact_reactant(
    snapshot: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    from shutil import copyfile
    from reagent_poc import demand, reported_uses
    from reagent_poc.enrich import CatalogStore
    from reagent_poc.pipeline import compile_catalog

    monkeypatch.setattr(demand, "SCOPES", ("full",))
    root = tmp_path / "full"
    root.mkdir()
    copyfile(snapshot, root / "precedents.sqlite")
    stats, groups = demand._snapshot(snapshot, "full", None, set(), None)
    store = CatalogStore(tmp_path)
    payload = {"schema_version": "reagent_demand.v1", "sources": {"full": stats}, "rows": groups}
    board = store.publish(compile_catalog(payload,portfolio=tmp_path / "absent"))
    result = reported_uses("EtOH", board=board, data=tmp_path, reactant="c1ccc(N)cc1")
    (source,) = result.sources
    (example,) = source.examples
    assert not source.truncated and not source.issue
    assert example.observation_id == "a" and example.outcomes[0]["value"] == 0
    assert example.warnings == ("ambiguous source",)
    assert example.components[0]["identifiers"][0]["value"] == " 64-17-5 "
    assert example.conditions["procedure_text"] == "Stage 1"
    assert not reported_uses("EtOH", board=board, data=tmp_path, reactant="CC").sources[0].examples
    with pytest.raises(ValueError, match="one concrete"):
        reported_uses("EtOH", board=board, data=tmp_path, reactant="CC.N")
    with pytest.raises(ValueError, match="undisputed"):
        reported_uses("BINAP", board=board, data=tmp_path)
    # A matching token never overrides extra or inconsistent co-reported IDs.
    groups[0]["identifiers"] = [{"identifier_type":"cas","value":"64-17-5"}]
    partial = store.publish(compile_catalog(payload,portfolio=tmp_path / "absent"))
    assert not reported_uses("EtOH", board=partial, data=tmp_path).sources[0].examples
    stats["sha256"] = "different"
    stale = store.publish(compile_catalog(payload,portfolio=tmp_path / "absent"))
    rejected = reported_uses("EtOH", board=stale, data=tmp_path).sources[0]
    assert rejected.issue and not rejected.examples

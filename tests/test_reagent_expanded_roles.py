"""Regression tests for complete-form identification and reagent screening."""

from dataclasses import asdict
import json

import pytest

from condition_registry.screening import screening_anchor_issue, screening_issue
from condition_registry.similarity import substance_profile
from reagent_poc import SimilarityEngine, design_panel
from reagent_poc.behavior import _index_rows
from tests.test_reagent_behavior import _well


@pytest.fixture(scope="module")
def engine() -> SimilarityEngine:
    return SimilarityEngine(source=None)


@pytest.mark.parametrize(
    "name, graph, cas",
    [
        ("MFCD29037017", "Cc1ccccc1[Ni]Cl.CN(C)CCN(C)C", "1702744-45-3"),
        ("MFCD00216965", "C=C(C)C[Ru]CC(C)=C.C1=CCCC=CCC1", "12289-94-0"),
        ("MFCD00003403", "O=C(O[Ag])O[Ag]", "534-16-7"),
        ("PtO2", "O=[Pt]=O", "1314-15-4"),
        ("RuCl3", "Cl[Ru](Cl)Cl", "10049-08-8"),
        ("MFCD00006212", "c1ccc(-c2ccccn2)nc1", "366-18-7"),
        ("MFCD00064810", "CC#N.CC#N.CC#N.CC#N.[Cu+].F[P-](F)(F)(F)(F)F", "64443-05-6"),
        ("CrCl2", "Cl[Cr]Cl", "10049-05-5"),
        ("LDA", "CC(C)N([Li])C(C)C", "4111-54-0"),
        ("MeI", "CI", "74-88-4"),
        ("TBSCl", "CC(C)(C)[Si](C)(C)Cl", "18162-48-6"),
        ("SmI2", "I[Sm]I", "32248-43-4"),
        ("OsO4", "O=[Os](=O)(=O)=O", "20816-12-0"),
        ("TiCl4", "Cl[Ti](Cl)(Cl)Cl", "7550-45-0"),
        ("PPTS", "Cc1ccc(S(=O)(=O)[O-])cc1.c1cc[nH+]cc1", "24057-28-1"),
        ("CeCl3", "Cl[Ce](Cl)Cl", "7790-86-5"),
        ("AgNO3", "[Ag+].[O-][N+](=O)[O-]", "7761-88-8"),
        ("MFCD00044874", "Cl[Pd]CC=C.Cl[Pd]CC=C", "12012-95-2"),
        ("MFCD00013481", "COCCOC.Cl[Ni]Cl", "29046-78-4"),
        (
            "MFCD08459360",
            "C[O+]1[Ir-]2[O+](C)[Ir-]12.C1=CCCC=CCC1.C1=CCCC=CCC1",
            "12148-71-9",
        ),
        ("MFCD00003050", "P(c1ccccc1)(c1ccccc1)CCCP(c1ccccc1)c1ccccc1", "6737-42-4"),
    ],
)
def test_complete_graph_and_reported_identifier(engine, name, graph, cas):
    report = engine.library.lookup(name, smiles=graph)
    assert report.status == "resolved"
    assert report.substance.cas == cas and report.substance.sources
    assert engine.library.lookup(name, smiles="CCO").status == "conflict"


def test_alternate_encodings_do_not_generalize_to_fragments_or_other_forms(engine):
    lookup = engine.library.lookup
    assert not lookup("MFCD00044874", smiles="Cl[Pd]CC=C").substance
    assert not lookup("MFCD00013481", smiles="Cl[Ni]Cl").substance
    assert not lookup("CeCl3", cas="19423-76-8").substance
    assert not lookup("Pd/C", smiles="[Pd].[C]").substance
    assert not lookup("MFCD00011184").substance
    assert not lookup("PtO2", cas="52785-06-5").substance
    assert not lookup("MFCD00064810", smiles="CC#N.[Cu+].F[P-](F)(F)(F)(F)F").substance
    assert not lookup("BINAP").substance
    assert lookup("3G OMs XanthPhos").substance.cas == "1445085-97-1"
    assert lookup("XantPhos Pd G4").substance.cas == "1621274-19-8"
    assert lookup("N-XantPhos Pd G3").substance.cas == "1602922-03-1"
    assert not lookup("XantPhos Pd G4", cas="1445085-97-1").substance


@pytest.mark.parametrize(
    "query,role,expected",
    [
        ("HATU", "condensation_agent", "HBTU"),
        ("DCC", "condensation_agent", "DIC"),
        ("PIDA", "oxidant", "cas:2712-78-9"),
        ("NaBH4", "reductant", "cas:56553-60-7"),
        ("p-TsOH", "acid", "cas:1493-13-6"),
        ("18-Crown-6", "additive", "15-Crown-5"),
        ("HOBt", "additive", "HOAt"),
    ],
)
def test_new_roles_use_the_same_gates_for_neighbors_and_panels(
    engine, query, role, expected
):
    sid = engine.library.lookup(expected).identity.substance_id
    result = engine.neighbors(query, role=role, limit=100)
    panel = design_panel(query, role=role, engine=engine, budget=96)
    assert sid in {n.substance_id for n in result.neighbors}
    if query == "HOBt":
        assert all(n.name != "benzaldehyde oxime" for n in result.neighbors)
    if query == "18-Crown-6":
        assert all(n.structure < 1 for n in result.neighbors)
        assert len(panel.wells) == 3
    assert sid in {w.material.substance_id for w in panel.wells[1:]}
    if role in {"acid", "oxidant", "reductant"}:
        assert result.available_sorts == ("structure", "properties")
        with pytest.raises(ValueError):
            engine.neighbors(query, role=role, sort="outcome")
    json.dumps(asdict(panel), allow_nan=False)


def test_reactive_motif_conflicts_and_missing_evidence_are_held(engine):
    assert (
        screening_anchor_issue(substance_profile("CC(=O)O", "oxidant"))
        == "unsupported_motif"
    )
    assert (
        screening_anchor_issue(substance_profile("OC(=O)CS(=O)(=O)O", "acid"))
        == "ambiguous_motif"
    )
    assert (
        screening_issue(
            substance_profile("CS(=O)(=O)O", "acid"),
            substance_profile("CC(=O)O", "acid"),
        )
        == "reagent_motif_mismatch"
    )
    assert screening_issue(
        substance_profile("[Na+].[BH4-]", "reductant"),
        substance_profile("CC[SiH](CC)CC", "reductant"),
    )
    assert engine.library.lookup("DIC").identity.substance_id not in {
        n.substance_id for n in engine.neighbors("HATU").neighbors
    }


@pytest.mark.parametrize(
    "role,column,reference,other",
    [
        ("condensation_agent", "Coupling Reagent", "DIC", "DCC"),
        ("additive", "Additive", "HOBt", "HOAt"),
    ],
)
def test_new_roche_fields_preserve_matching_and_zero(
    engine, role, column, reference, other
):
    rows = [
        _well("A1", 0, **{column: reference}),
        _well("A2", 22, **{column: other}),
        _well("A3", 90, Solvent="MeCN", **{column: other}),
    ]
    index = _index_rows(engine.library, rows)
    pair = index.compare(
        role,
        *(engine.library.lookup(x).identity.substance_id for x in (reference, other)),
    )
    assert pair.matched_groups == 1 and pair.plate_median_delta == 22
    assert column not in dict(pair.examples[0].background)

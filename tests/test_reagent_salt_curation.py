"""Regression cases for complete source salts and disputed commercial assignments."""

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from condition_registry import get_registry
from reagent_poc.enrich import CatalogStore
from reagent_poc.library import ReagentLibrary
from reagent_poc.pipeline import compile_catalog
from reagent_poc.salt_demand import IonContexts
from reagent_poc.salts import SCOPE, assess_observation
from tests.test_reagent_salt_context import _route
from tests.test_reagent_salt_recovery import _row, _sources

_HATU_O = "CN(C)C(On1nnc2cccnc21)=[N+](C)C.F[P-](F)(F)(F)(F)F"
_HBTU_O = "CN(C)C(On1nnc2ccccc21)=[N+](C)C.F[P-](F)(F)(F)(F)F"
_SATURATED = "CN1CC[NH+](C)C1Cl.[Cl-]"
_DIBAL = "[H-].CC(C)C[Al+]CC(C)C"
_DICHROMATE = "[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-].c1cc[nH+]cc1.c1cc[nH+]cc1"


@pytest.fixture(scope="module")
def library() -> ReagentLibrary:
    return ReagentLibrary()


@pytest.mark.parametrize(
    ("name", "cas", "smiles", "formula"),
    [
        ("PCC", "26299-14-9", "O=[Cr](=O)([O-])Cl.c1cc[nH+]cc1", "C5H6ClCrNO3"),
        ("PDC", "20039-37-6", _DICHROMATE, "C10H12Cr2N2O7"),
        ("DIBAL-H", "1191-15-7", _DIBAL, "C8H19Al"),
        ("CaCl2", "10043-52-4", "[Cl-].[Ca+2].[Cl-]", "CaCl2"),
        ("CMPI", "14338-32-0", "[I-].C[n+]1ccccc1Cl", "C6H7ClIN"),
        (
            "Yb(OTf)3",
            "54761-04-5",
            "[Yb+3]" + ".FC(F)(F)S(=O)(=O)[O-]" * 3,
            "C3F9O9S3Yb",
        ),
        ("Piperidinium acetate", "4540-33-4", "CC(=O)[O-].C1CC[NH2+]CC1", "C7H15NO2"),
    ],
)
def test_complete_salt_graph_and_source_names(
    library: ReagentLibrary, name: str, cas: str, smiles: str, formula: str
) -> None:
    report = library.lookup(name, smiles=smiles, cas=cas)
    assert report.status == "resolved" and report.substance.cas == cas
    assert report.substance.sources
    assert (
        rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(report.substance.smiles))
        == formula
    )
    if name in {"PCC", "PDC"}:
        assert report.substance.possible_roles == ("oxidant",)
    ions = smiles.split(".")
    context = assess_observation(_route(*reversed(ions)))
    assert context.status == "candidate" and context.substance_id == "cas:" + cas
    assert context.ions == tuple(reversed(ions))
    for fragment in set(ions):
        assert library.lookup(smiles=fragment).substance is None
    assert assess_observation(_route(*ions[1:])).status == "held"


@pytest.mark.parametrize(
    ("alias", "smiles", "cas"),
    [
        ("DibalH", "CC(C)C[AlH]CC(C)C", "1191-15-7"),
        ("DIBAL", _DIBAL, "1191-15-7"),
        ("PDC", "C1=CC=NC=C1.C1=CC=NC=C1.O[Cr](=O)(=O)O[Cr](=O)(=O)O", "20039-37-6"),
        (
            "HATU",
            "CN(C)C(=[N+](C)C)N1C2=C(N=CC=C2)[N+](=N1)[O-].F[P-](F)(F)(F)(F)F",
            "148893-10-1",
        ),
    ],
)
def test_explicit_alternate_encodings(
    library: ReagentLibrary, alias: str, smiles: str, cas: str
) -> None:
    assert library.lookup(alias, smiles=smiles).substance.cas == cas
    assert library.lookup("CaCl2", smiles=smiles).status == "conflict"


@pytest.mark.parametrize(
    ("name", "graph", "formula"),
    [
        ("HATU", _HATU_O, "C10H15F6N6OP"),
        ("HBTU", _HBTU_O, "C11H16F6N5OP"),
        ("2-Chloro-1,3-dimethylimidazolinium chloride", _SATURATED, "C5H10Cl2N2"),
    ],
)
def test_disputed_connectivity_keeps_identity_open(
    library: ReagentLibrary, name: str, graph: str, formula: str
) -> None:
    product = library.lookup(name).substance
    mol = Chem.MolFromSmiles(product.smiles)
    assert Chem.GetFormalCharge(mol) == 0
    assert rdMolDescriptors.CalcMolFormula(mol) == formula
    assert (
        get_registry().resolve_identifier(graph, identifier_type="smiles").substance
        is None
    )
    assert library.lookup(name, smiles=product.smiles).status == "resolved"
    conflict = library.lookup(name, smiles=graph)
    assert conflict.status == "conflict" and not conflict.identity.substance_id
    reordered = ".".join(reversed(graph.split(".")))
    review = library.lookup(smiles=reordered, stock=True)
    assert review.status == "review" and review.stock is None
    assert review.substance is None and not review.listings
    assert review.source_review == conflict.source_review
    assert review.source_review.reason and review.source_review.sources
    route = _route(*graph.split("."))
    context = assess_observation(
        route, witnesses={route["observation_id"]: ["corroborated", "whole"]}
    )
    assert context.status == "held" and not context.substance_id
    assert context.reason == "source_graph_review" and context.witness_id == "whole"
    assert context.source_review == review.source_review


def test_disputed_graph_is_counted_once_as_held(tmp_path: Path) -> None:
    ions = _HATU_O.split(".")
    ctx = IonContexts()
    ctx.observe(SCOPE, _route(*ions))
    report = compile_catalog(
        dict(
            schema_version="reagent_demand.v1",
            sources=_sources(),
            rows=[_row(s, 1) for s in ions] + [_row(_HATU_O, 1, "expanded-conditions")],
            ion_contexts=ctx.export(_sources()),
        ),
        portfolio=tmp_path / "absent",
    )
    salt = report["salt_recovery"]
    assert salt["held_uses"] == {"source_graph_review": 2}
    assert not salt["candidates"] and not salt["candidate_observations"]
    assert salt["source_reviews"][0]["observations"] == 1
    assert (
        report["rows"][-1]["source_review"]["title"]
        == salt["source_reviews"][0]["title"]
    )
    assert not report["ranked"]
    board = CatalogStore(tmp_path).publish(report)
    (item,) = board.queue(kind="gaps", text="HATU")["items"]
    assert item["label"] == _HATU_O and not item["substance_id"]
    assert item["source_review"]["title"] == "O-linked HATU drawing"
    assert board.queue(kind="gaps", text=_HATU_O)["items"] == [item]


def test_mdl_and_form_claims_are_independent(library: ReagentLibrary) -> None:
    assert library.lookup("CMPI", mfcd="MFCD00011984").substance.cas == "14338-32-0"
    assert library.lookup("CaCl2", mfcd="MFCD00010903").substance.cas == "10043-52-4"
    assert library.lookup("HATU", mfcd="MFCD00274639").substance.cas == "148893-10-1"
    assert library.lookup("CaCl2", cas="10035-04-8").status == "conflict"
    assert library.lookup("Yb(OTf)3", mfcd="MFCD06200261").status == "review"
    assert library.lookup(mfcd="MFCD06200261").substance is None
    assert library.lookup(smiles="[Ca+2].[Cl-].[Cl-].O.O").substance is None
    assert library.lookup(smiles="[2H-].CC(C)C[Al+]CC(C)C").substance is None

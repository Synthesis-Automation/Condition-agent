"""Drawing and graph projection checks that need no pilot database."""

import json
from pathlib import Path
from xml.etree import ElementTree

import pytest

from precedent_poc.web.draw import draw, target


def test_piperidine_target_and_standalone_svg() -> None:
    panel = Path(__file__).parents[1] / "checks" / "retention_cn.json"
    smiles = json.loads(panel.read_bytes())["cases"]["C35"]["reaction"]
    result = target(f"  {smiles}\n")
    assert result == {
        "smiles": smiles,
        "svg": draw(smiles),
        "status": "resolved",
        "formed": ["C-N"],
        "broken": ["C-I"],
    }
    svg = result["svg"]
    assert isinstance(svg, str) and smiles not in svg
    root = ElementTree.fromstring(svg)
    assert root.attrib["viewBox"] == "0 0 860 155"
    for node in root.iter():
        assert node.tag.rsplit("}", 1)[-1] in {"svg", "g", "path", "text"}
        assert not {"style", "href", "onload"} & node.attrib.keys()
    assert any(
        node.get("stroke") for node in root.iter() if "bond" in node.get("class", "")
    )
    assert len(root.findall(".//*[@class='molecule']")) == 3
    assert len(root.findall(".//*[@class='plus']")) == 1


def test_multiple_edits_share_one_filter_without_drawing_inferred_copies() -> None:
    result = target("Brc1ccc(Br)cc1.CC(N)=O>>CC(=O)Nc1ccc(NC(C)=O)cc1")
    assert result["formed"] == ["C-N"] and result["broken"] == ["Br-C"]
    assert result["svg"].count('class="molecule"') == 3


def test_maps_are_retained_for_analysis_only_and_order_changes_are_separate() -> None:
    smiles = "[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]"
    result = target(smiles)
    assert result["smiles"] == smiles and result["svg"] == draw("CCO>>CC=O")
    assert result["status"] == "resolved"
    assert result["formed"] == result["broken"] == []


@pytest.mark.parametrize(
    "smiles",
    [
        "CC>>CCC",
        "[CH3:1][Br:2].[NH3:1]>>[CH3:1][NH2:1]",
        "[CH3:1][CH2:2][CH2:3][OH:4]>>[CH3:3][CH2:2][CH:1]=[O:4]",
        "O=C1CCCCC1.Cl.NNc1ccc(F)cc1>>Fc1ccc2[nH]c3c(c2c1)CCCC3",
    ],
)
def test_unresolved_or_conflicting_input_is_drawn_without_guesses(smiles: str) -> None:
    result = target(smiles)
    assert result["svg"] and result["status"] == "unresolved"
    assert result["formed"] == result["broken"] == []


def test_explicit_agents_dative_bonds_and_long_chains() -> None:
    assert draw("N->[Cu+2]>O>N->[Cu+2]").count('class="molecule"') == 3
    chain = "C" * 50
    svg = draw(f"{chain}Br.CN>>{chain}NC.[Br-]")
    assert svg.count('class="molecule"') == 4 and svg.count('class="plus"') == 2
    assert "nan" not in svg.lower()


@pytest.mark.parametrize(
    "smiles",
    [
        "",
        ">>C",
        "C>>",
        "CC>C",
        "C>>>N",
        "C..C>>CC",
        "C>>C1",
        "*>>C",
        "C>invalid>C",
        "C>>C <script>",
        "C>>C |$<script>$|",
        "C>>C\x00name",
        "C." * 24 + "C>>C",
    ],
)
def test_invalid_components_and_labels_are_rejected(smiles: str) -> None:
    for fn in (target, draw):
        with pytest.raises(ValueError):
            fn(smiles)


def test_large_targets_are_rejected_before_graph_analysis() -> None:
    with pytest.raises(ValueError, match="atoms"):
        target("C" * 256 + ">>C")

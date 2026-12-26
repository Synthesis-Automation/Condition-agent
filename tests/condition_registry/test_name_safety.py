"""Regressions for exact chemical names and review-only spelling suggestions."""

import pytest

from condition_registry import (
    ConditionRegistry,
    Substance,
    SubstanceIdentifier,
    get_registry,
)
from condition_registry.loader import record_to_substance
from condition_registry.normalization import identifier_normalization_profile


def _named(substance_id: str, name: str) -> Substance:
    return record_to_substance({"id": substance_id, "name": name}, 1)


@pytest.mark.parametrize("kind", ["name", "auto", "abbreviation"])
def test_element_case_cannot_assign_a_molecular_formula(kind: str) -> None:
    gas = record_to_substance({
        "id": "gas",
        "name": "Carbon monoxide",
        "aliases": [{"type": "abbreviation", "value": "CO"}],
    }, 1)
    registry = ConditionRegistry(substances=(gas,))
    result = registry.resolve_identifier("CO", identifier_type=kind)
    assert result.substance == gas
    assert result.matched_identifier.normalization_profile == "abbreviation_v2"
    cobalt = registry.resolve_identifier("Co", identifier_type=kind)
    assert cobalt.status == "unresolved"
    assert registry.suggest_names("Co") == ()


def test_loaded_and_compatibility_names_identify_the_new_profile() -> None:
    compound = Substance("metal", "Cobalt", None, None, aliases=("Co",))
    for substance in (compound, _named("gas", "Carbon monoxide")):
        assert substance.identifiers[0].normalization_profile == "chemical_name_v2"
    assert identifier_normalization_profile("trade_name") == "trade_name_v2"


@pytest.mark.parametrize(("left", "right"), [
    ("Co", "CO"),
    ("CoCl₂", "COCl₂"),
    ("(+)-ligand", "(−)-ligand"),
    ("(R)-BINAP", "(S)-BINAP"),
    ("2,2′-bipyridine", "2,2-bipyridine"),
    ("N,N′-ligand", "N,N″-ligand"),
    ("α-pinene", "β-pinene"),
    ("氯化钠", "氯化钾"),
    ("[Fe(CN)6]3-", "[Fe(CN)6]3+"),
    ("CuSO4", "CuSO4·5H2O"),
    ("CuSO4·H2O", "CuSO4·5H2O"),
    ("dry ethanol", "aqueous ethanol"),
    ("1.0 M solution", "10 M solution"),
    ("XPhos", "XPhos Pd G3"),
    ("XPhos Pd G3", "XPhos Pd G4"),
])
def test_distinguishing_marks_survive_lookup(left: str, right: str) -> None:
    first, second = _named("first", left), _named("second", right)
    registry = ConditionRegistry(substances=(first, second))
    assert registry.resolve(name=left).substance == first
    assert registry.resolve(name=right).substance == second
    assert second.substance_id not in registry.suggest_names(left)


@pytest.mark.parametrize(("stored", "query"), [
    ("Ethanol", "  ETHANOL  "),
    ("Copper(II) acetate", "Copper (II)acetate"),
    ("(-)-α-pinene", "(−)‑α–pinene"),
    ("N,N'-ligand", "N, N′-ligand"),
    ("N,N''-ligand", "N,N″-ligand"),
    ("Pd(dppf)Cl2.CH2Cl2", "Pd(dppf)Cl₂ · CH₂Cl₂"),
    ("氯化钠", "  氯化钠 "),
])
def test_safe_typography_matches_preserve_originals(stored: str, query: str) -> None:
    registry = ConditionRegistry(substances=(_named("test", stored),))
    result = registry.resolve(name=query)
    assert result.status == "resolved"
    assert result.query == query.strip()
    assert result.matched_identifier.value == stored


def test_amine_locants_resolve_to_distinct_registry_structures() -> None:
    registry = get_registry()
    same = registry.resolve(name="N,N-Dimethylethylenediamine")
    separate = registry.resolve(name="N,N′-Dimethylethylenediamine")
    assert same.substance.cas == "108-00-9"
    assert separate.substance.cas == "110-70-3"


@pytest.mark.parametrize(("query", "stored"), [
    ("t-BuBrettPhos Pd G3", "tBuBrettPhos Pd G3"),
    ("P(t-Bu)3", "P(tBu)3"),
    ("X-Phos", "XPhos"),
])
def test_unregistered_spelling_variants_are_candidates_only(query: str, stored: str) -> None:
    registry = ConditionRegistry(substances=(_named("known", stored),))
    assert registry.suggest_names(query) == ("known",)
    assert registry.resolve(name=query).status == "unresolved"
    assert registry.resolve_identifier(query).status == "unresolved"


def test_suggestions_preserve_ambiguity_and_ignore_retired_aliases() -> None:
    retired = Substance(
        "old", "Old", None, None, identifiers=(
            SubstanceIdentifier(
                "old:id", "old", "legacy_name", "B-I-N-A-P", status="deprecated",
            ),
        ),
    )
    registry = ConditionRegistry(substances=(
        Substance("z", "First", None, None, aliases=("BINAP", "BI NAP")),
        Substance("a", "Second", None, None, aliases=("BINAP",)),
        retired,
    ))
    assert registry.resolve(name="BINAP").status == "ambiguous"
    assert registry.resolve(name="BI-NAP").status == "unresolved"
    assert registry.suggest_names("BI-NAP") == ("a", "z")
    assert registry.suggest_names("BI-NAP", limit=1) == ("a",)
    assert registry.suggest_names("BI-NAP", limit=0) == ()
    assert registry.suggest_names("") == ()

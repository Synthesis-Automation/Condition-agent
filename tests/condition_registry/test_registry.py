import pytest

from condition_registry import (
    ConditionRegistry,
    Substance,
    SubstanceIdentifier,
    get_registry,
    load_condition_vocabulary,
    resolve_condition_components,
    resolve_identifier,
    resolve_substance,
    resolve_substance_id,
    validate_registry,
)
from condition_registry.normalization import normalize_cas
from condition_registry.paired_identifiers import paired_identifier_evidence


def _identifier(
    identifier_id: str,
    substance_id: str,
    identifier_type: str,
    value: str,
    *,
    status: str = "active",
) -> SubstanceIdentifier:
    return SubstanceIdentifier(
        identifier_id=identifier_id,
        substance_id=substance_id,
        identifier_type=identifier_type,
        value=value,
        status=status,
    )


def test_exact_cas_resolution_preserves_multiple_roles() -> None:
    result = resolve_substance(cas="14221-01-3")
    assert result.status == "resolved"
    assert result.match_kind == "exact_cas"
    assert result.substance.canonical_name == "Tetrakis(triphenylphosphine)palladium"
    assert "metal_catalyst" in {role.role_id for role in result.substance.roles}


def test_invalid_cas_is_not_silently_resolved() -> None:
    assert normalize_cas("7732-18-4") is None
    result = resolve_substance(cas="7732-18-4")
    assert result.status == "invalid_identifier"


@pytest.mark.parametrize("query,cas,formula,mw", [
    ("Pd(dppf)Cl2", "72287-26-4", "C34H28Cl2FeP2Pd", 731.70),
    ("Pd(dppf)Cl2.CH2Cl2", "95464-05-4", "C35H30Cl4FeP2Pd", 816.64),
    ("potassium acetate", "127-08-2", "C2H3KO2", 98.14),
    ("potassium phosphate tribasic", "7778-53-2", "K3O4P", 212.27),
    ("NaOMe", "124-41-4", "CH3NaO", 54.02),
])
def test_planning_condition_identities_have_consistent_composition(query, cas, formula, mw) -> None:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    result = resolve_identifier(query, identifier_type="name")
    assert result.status == "resolved"
    assert result.substance.cas == cas
    mol = Chem.MolFromSmiles(result.substance.smiles)
    assert rdMolDescriptors.CalcMolFormula(mol) == formula
    assert Descriptors.MolWt(mol) == pytest.approx(mw, abs=0.05)
    assert Chem.GetFormalCharge(mol) == 0
    if cas in {"72287-26-4", "95464-05-4"}:
        assert "metal_catalyst" in {role.role_id for role in result.substance.roles}


def test_incorrect_dppf_stoichiometry_alias_is_not_resolved_to_dcm_adduct() -> None:
    assert resolve_identifier("Pd(dppf)2Cl2", identifier_type="name").status != "resolved"


@pytest.mark.parametrize(("graph", "cas"), [
    ("CO", "67-56-1"),
    ("[2H]OC", "1455-13-6"),
    ("[2H]OC([2H])([2H])[2H]", "811-98-3"),
    ("CC(C)(C)O", "75-65-0"),
    ("CC(C)(C)[O-].[K+]", "865-47-4"),
    ("CC(C)(C)[O-].[Li+]", "1907-33-1"),
    ("CC(C)(C)[O-].[Na+]", "865-48-5"),
])
def test_salt_and_isotope_graphs_resolve_to_distinct_materials(graph: str, cas: str) -> None:
    identity = resolve_identifier(graph, identifier_type="smiles")
    assert identity.status == "resolved" and identity.substance.cas == cas


def test_a_counterion_free_methoxide_graph_cannot_identify_a_specific_salt() -> None:
    assert resolve_identifier("C[O-]", identifier_type="smiles").status == "unresolved"


@pytest.mark.parametrize(("alias", "correct", "previous_cas", "previous_name"), [
    ("AgBF4", "14104-20-2", "7775-27-1", "Sodium persulfate"),
    ("MesCO2H", "480-63-7", "576-26-1", "2,6-Dimethylphenol"),
])
def test_aliases_reference_the_compound_described_by_their_cas(
    alias: str, correct: str, previous_cas: str, previous_name: str,
) -> None:
    assert resolve_identifier(alias, identifier_type="name").substance.cas == correct
    assert resolve_substance(cas=previous_cas).substance.canonical_name == previous_name


def test_canonical_formula_in_smiles_field_is_reported_on_its_own_row(tmp_path) -> None:
    path = tmp_path / "registry.jsonl"
    path.write_text('{"id":"test:1","name":"coordination complex","smiles":"C8H12CuF6N4P"}\n'
                    '{"id":"test:2","name":"formulation awaiting a structure"}\n', encoding="utf-8")
    audit = validate_registry(substances_path=path)
    assert audit["issue_counts"] == {"INVALID_CANONICAL_SMILES": 1}
    assert audit["issues"][0]["substance_id"] == "test:1"
    assert audit["accepted_rows"] == 1


@pytest.mark.parametrize("name,smiles,status,substance_id", [
    ("NaOMe", "[Na+].C[O-]", "corroborated", "cas:124-41-4"),
    ("MeONa", "[Na+].C[O-]", "corroborated", "cas:124-41-4"),
    ("MeONa", "CO", "conflict", None),
    ("NaOMe", "CO", "conflict", None),
    ("MeOH", "CO", "corroborated", "cas:67-56-1"),
    ("MeOH", "C[O-].[Na+]", "conflict", None),
])
def test_methoxide_and_methanol_source_pairs(
    name: str, smiles: str, status: str, substance_id: str | None,
) -> None:
    evidence = paired_identifier_evidence({"source_identifiers": [
        {"identifier_type": "name", "value": name},
        {"identifier_type": "smiles", "value": smiles},
    ]})
    assert evidence.status == status
    assert evidence.corroborated_substance_id == substance_id


def test_ethyl_trifluoroacetate_abbreviation_requires_matching_structure() -> None:
    def compare(smiles: str):
        return paired_identifier_evidence({"source_identifiers": [
            {"identifier_type": "name", "value": "CF3CO2Et"},
            {"identifier_type": "smiles", "value": smiles},
        ]})

    assert compare("CCOC(=O)C(F)(F)F").corroborated_substance_id == "cas:383-63-1"
    assert compare("CCOC(=O)C").status == "conflict"
    assert resolve_identifier("CF3CO2Et", identifier_type="name").substance.roles == ()


@pytest.mark.parametrize("query,expected_id", [("acetic acid", "cas:64-19-7"),
                                                ("AcOH", "cas:64-19-7"),
                                                ("methyl iodide", "cas:74-88-4"),
                                                ("iodomethane", "cas:74-88-4")])
def test_source_names_resolve_to_existing_substances(query: str, expected_id: str) -> None:
    result = resolve_identifier(query, identifier_type="name")
    assert result.status == "resolved"
    assert result.substance.substance_id == expected_id
    if expected_id == "cas:74-88-4":
        # A recently curated transfer capability is independent of the alias used.
        assert [cap.role_id for cap in result.substance.roles] == ["alkylating_agent"]


def test_exact_substance_id_resolution_is_available_to_definitions() -> None:
    result = resolve_substance_id("cas:1536473-72-9")

    assert result.status == "resolved"
    assert result.match_kind == "exact_substance_id"
    assert result.substance is not None
    assert result.substance.canonical_name == "t-BuBrettPhos Palladacycle Gen. 3"


def test_condition_component_resolution_keeps_source_fields() -> None:
    resolved = resolve_condition_components(
        catalyst_cas=("14221-01-3",),
        reagent_cas=("584-08-7",),
        solvent_cas=("7732-18-5",),
    )
    assert set(resolved) == {"catalyst_cas", "reagent_cas", "solvent_cas"}
    assert all(items[0].status == "resolved" for items in resolved.values())


def test_registry_audit_reconciles_all_rows() -> None:
    report = validate_registry()
    assert report["total_rows"] == get_registry().size
    assert report["accepted_rows"] + report["issue_rows"] == report["total_rows"]
    assert report["issue_rows"] == 0
    assert report["identifier_total_rows"] >= 2
    assert report["identifier_issue_rows"] == 0


@pytest.mark.parametrize(
    ("query", "identifier_type", "expected_id"),
    (
        ("(R)-BINAP", "name", "cas:76189-55-4"),
        ("76189-55-4", "cas", "cas:76189-55-4"),
        ("rac-BINAP", "name", "cas:98327-87-8"),
        ("98327-87-8", "cas", "cas:98327-87-8"),
        (
            "RAC-2,2'-BIS(DIPHENYLPHOSPHINO)-1,1'-BINAPHTHYL",
            "common_name",
            "cas:98327-87-8",
        ),
    ),
)
def test_binap_enantiomer_and_racemate_resolve_separately(
    query: str, identifier_type: str, expected_id: str,
) -> None:
    result = resolve_identifier(query, identifier_type=identifier_type)

    assert result.status == "resolved"
    assert result.substance is not None
    assert result.substance.substance_id == expected_id
    if expected_id == "cas:76189-55-4":
        assert result.substance.canonical_name == "(R)-BINAP"
        assert "rac-BINAP" not in result.substance.aliases


def test_unqualified_binap_name_and_structure_preserve_ambiguity() -> None:
    enantiomer = resolve_substance(cas="76189-55-4").substance
    assert enantiomer is not None
    assert enantiomer.smiles is not None

    for query, identifier_type in (
        ("BINAP", "name"), (enantiomer.smiles, "smiles"),
    ):
        result = resolve_identifier(query, identifier_type=identifier_type)
        assert result.status == "ambiguous"
        assert result.substance is None
        if identifier_type == "name":
            assert result.candidates == ("cas:76189-55-4", "cas:98327-87-8")
        else:
            assert {
                "cas:76189-55-4", "cas:76189-56-5", "cas:98327-87-8",
            } <= set(result.candidates)
        assert result.warnings == ("AMBIGUOUS_IDENTIFIER",)


def test_condition_vocabulary_is_immutable_and_versioned() -> None:
    vocabulary = load_condition_vocabulary()

    assert "metal_catalyst" in vocabulary.role_ids
    assert not hasattr(vocabulary, "family_ids")
    assert vocabulary.schema_version == "roles.v2"


def test_substance_supports_unbounded_typed_aliases() -> None:
    result = resolve_identifier(
        "Dipotassium carbonate",
        identifier_type="systematic_name",
    )

    assert result.status == "resolved"
    assert result.substance is not None
    assert result.substance.substance_id == "cas:584-08-7"
    assert {"K2CO3", "Dipotassium carbonate"} <= set(
        result.substance.aliases
    )
    assert result.matched_identifier is not None
    assert result.matched_identifier.source is None
    assert result.matched_identifier.identifier_type == "systematic_name"


def test_canonical_smiles_resolves_exact_condition_identity() -> None:
    ethanol = resolve_identifier("OCC", identifier_type="smiles")
    toluene = resolve_identifier("Cc1ccccc1", identifier_type="smiles")
    triethylamine = resolve_identifier(
        "CCN(CC)CC",
        identifier_type="smiles",
    )

    assert ethanol.status == "resolved"
    assert ethanol.match_kind == "exact_smiles"
    assert ethanol.substance is not None
    assert ethanol.substance.canonical_name == "Ethanol"
    assert ethanol.substance.cas == "64-17-5"
    assert toluene.status == "resolved"
    assert toluene.match_kind == "exact_smiles"
    assert toluene.substance is not None
    assert toluene.substance.canonical_name == "Toluene"
    assert toluene.substance.cas == "108-88-3"
    assert triethylamine.status == "resolved"
    assert triethylamine.substance is not None
    assert triethylamine.substance.canonical_name == "Triethylamine"
    assert triethylamine.substance.cas == "121-44-8"


def test_invalid_smiles_is_not_silently_treated_as_a_name() -> None:
    result = resolve_identifier("not smiles", identifier_type="smiles")

    assert result.status == "invalid_identifier"
    assert result.warnings == ("INVALID_SMILES",)


def test_shared_structure_returns_all_candidates_instead_of_guessing() -> None:
    first = Substance(
        substance_id="sub:test:first-structure",
        canonical_name="First structure",
        cas=None,
        smiles="CCO",
        identifiers=(
            _identifier(
                "id:first-structure:name",
                "sub:test:first-structure",
                "canonical_name",
                "First structure",
            ),
        ),
    )
    second = Substance(
        substance_id="sub:test:second-structure",
        canonical_name="Second structure",
        cas=None,
        smiles="OCC",
        identifiers=(
            _identifier(
                "id:second-structure:name",
                "sub:test:second-structure",
                "canonical_name",
                "Second structure",
            ),
        ),
    )

    result = ConditionRegistry(substances=(first, second)).resolve_identifier(
        "CCO",
        identifier_type="smiles",
    )

    assert result.status == "ambiguous"
    assert result.candidates == (
        "sub:test:first-structure",
        "sub:test:second-structure",
    )
    assert result.warnings == ("AMBIGUOUS_IDENTIFIER",)


def test_shared_alias_returns_all_candidates_instead_of_guessing() -> None:
    first_id = "sub:test:first"
    second_id = "sub:test:second"
    first = Substance(
        substance_id=first_id,
        canonical_name="First compound",
        cas=None,
        smiles="C",
        identifiers=(
            _identifier(
                "id:first:name", first_id, "canonical_name", "First compound"
            ),
            _identifier("id:first:shared", first_id, "common_name", "Shared alias"),
        ),
    )
    second = Substance(
        substance_id=second_id,
        canonical_name="Second compound",
        cas=None,
        smiles="CC",
        identifiers=(
            _identifier(
                "id:second:name", second_id, "canonical_name", "Second compound"
            ),
            _identifier("id:second:shared", second_id, "common_name", "Shared alias"),
        ),
    )

    result = ConditionRegistry(substances=(first, second)).resolve_identifier(
        "shared alias",
        identifier_type="common_name",
    )

    assert result.status == "ambiguous"
    assert result.candidates == (first_id, second_id)
    assert result.substance is None
    assert result.warnings == ("AMBIGUOUS_IDENTIFIER",)


def test_deprecated_alias_is_retained_but_not_used_for_resolution() -> None:
    substance_id = "sub:test:deprecated"
    substance = Substance(
        substance_id=substance_id,
        canonical_name="Current name",
        cas=None,
        smiles="N",
        identifiers=(
            _identifier("id:current", substance_id, "canonical_name", "Current name"),
            _identifier(
                "id:deprecated",
                substance_id,
                "legacy_name",
                "Retired name",
                status="deprecated",
            ),
        ),
    )
    registry = ConditionRegistry(substances=(substance,))

    assert registry.resolve(name="Current name").status == "resolved"
    assert registry.resolve(name="Retired name").status == "unresolved"
    assert substance.identifiers[1].status == "deprecated"
    assert "Retired name" not in substance.aliases


def test_formulation_words_are_not_erased_by_typed_name_resolution() -> None:
    solution_id = "sub:test:solution"
    dry_id = "sub:test:dry"
    solution = Substance(
        substance_id=solution_id,
        canonical_name="Example solution",
        cas=None,
        smiles=None,
        identifiers=(
            _identifier(
                "id:solution",
                solution_id,
                "canonical_name",
                "Example reagent aqueous solution",
            ),
        ),
    )
    dry = Substance(
        substance_id=dry_id,
        canonical_name="Dry example",
        cas=None,
        smiles=None,
        identifiers=(
            _identifier(
                "id:dry",
                dry_id,
                "canonical_name",
                "Example reagent anhydrous",
            ),
        ),
    )
    registry = ConditionRegistry(substances=(solution, dry))

    assert registry.resolve(name="Example reagent aqueous solution").substance == solution
    assert registry.resolve(name="Example reagent anhydrous").substance == dry


def test_registry_validation_rejects_source_metadata(tmp_path) -> None:
    path = tmp_path / "substances.v2.jsonl"
    payload = {
        "id": "sub:test",
        "name": "Test",
        "source": "obsolete metadata",
    }
    import json
    path.write_text(json.dumps(payload) + "\n", encoding="utf-8")

    report = validate_registry(substances_path=path)

    assert report["issue_rows"] == 1
    assert "Unsupported fields" in report["issues"][0]["issues"][0]


def test_identifier_validation_requires_declared_shared_aliases(tmp_path) -> None:
    import json
    path = tmp_path / "substances.v2.jsonl"
    records = []
    for index in (1, 2):
        records.append({
            "id": f"sub:{index}",
            "name": f"Compound {index}",
            "aliases": [{
                "type": "common_name",
                "value": "Shared curated alias",
            }],
        })
    path.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )

    report = validate_registry(substances_path=path)

    assert any(
        "UNDECLARED_AMBIGUOUS_IDENTIFIER" in item["issues"]
        for item in report["identifier_issues"]
    )

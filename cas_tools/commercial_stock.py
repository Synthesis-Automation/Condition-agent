"""Select exact condition-registry substances used as commercial planning assumptions."""

from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

from condition_registry.loader import SUBSTANCES_PATH, iter_substance_records, record_to_substance

from .stock_check import stock_identity


COMMERCIAL_POLICY = Path(__file__).with_name("definitions") / "common_commercial.v1.json"
POLICY_VERSION = "common_commercial.v1"


def commercial_stock_rows(
    policy_path: Path = COMMERCIAL_POLICY, registry_path: Path = SUBSTANCES_PATH,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    """Admit individually listed IDs when their registered exact form matches the policy."""
    policy = json.loads(policy_path.read_text(encoding="utf-8"))
    expected = policy["expected_smiles_by_substance_id"]
    if policy["schema_version"] != POLICY_VERSION or not isinstance(expected, dict) or not expected:
        raise ValueError("Invalid common-commercial stock policy")
    forms = {}
    for substance_id, smiles in expected.items():
        identity, issue = stock_identity(smiles)
        if not substance_id.startswith("cas:") or issue or identity is None:
            raise ValueError(f"Invalid common-commercial policy entry {substance_id}")
        forms[substance_id] = identity.canonical_smiles
    records: dict[str, dict[str, str]] = {}
    seen: set[str] = set()
    held = dict.fromkeys(forms, "registry_id_missing")
    groups: dict[str, list[str]] = defaultdict(list)
    for line, raw in iter_substance_records(registry_path):
        substance_id = raw.get("id")
        if substance_id not in forms:
            continue
        if substance_id in seen:
            raise ValueError(f"Duplicate registry ID {substance_id}")
        seen.add(substance_id)
        substance = record_to_substance(raw, line)
        identity, issue = stock_identity(substance.smiles or "")
        if substance_id != f"cas:{substance.cas}":
            held[substance_id] = "cas_conflict"
        elif not substance.smiles:
            held[substance_id] = "missing_structure"
        elif issue or identity is None or identity.canonical_smiles != forms[substance_id]:
            held[substance_id] = issue or "structure_conflict"
        else:
            aliases = [item.value for item in substance.identifiers if not item.is_preferred]
            records[substance_id] = {
                "source_kind": "registry", "substance_id": substance_id,
                "name": substance.canonical_name, "cas": substance.cas,
                "aliases_json": json.dumps(aliases, ensure_ascii=False),
                "policy_version": POLICY_VERSION, "registry_file": registry_path.name,
                "canonical_smiles": identity.canonical_smiles, "source_row": str(line),
            }
            groups[identity.canonical_smiles].append(substance_id)
            del held[substance_id]
    for ids in groups.values():
        if len(ids) > 1:
            for substance_id in ids:
                held[substance_id] = "conflicting_approved_cas"
                del records[substance_id]
    return list(records.values()), held

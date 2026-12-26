# Material evidence for conditions and retrosynthesis

For source-specific abbreviations, co-reported identifiers, supplier codes and
precatalyst relationships, use the [reagent library pilot](../../reagent_poc/README.md).
It shares chemical IDs with the registry. In an investigation, call the
library in a recorded Python script and pin the catalog and any local review
file as artifacts. The pilot leaves route stopping policies unchanged.

Use `w.precedents()` to retrieve a reported experiment. Use `w.materials()` to
identify its ingredients, inspect stock records and check proposed starting
materials. The two libraries share a workspace and cite saved calls. Neither
library confirms physical inventory, current supplier availability or the
feasibility of a reaction.

For a quick check, start with `checks = w.materials().check_many(inputs)`,
then print `checks.preview()`. Use `checks.get(id)` for the displayed row.
The registry and supplier columns refer to `check.commercial` and
`check.suppliers`. The registry column asks whether a commercial listing
matches. A resolved chemical identity can have no commercial listing.
Inspect these saved fields before requesting another lookup.
Use `kind="smiles"` for known structures. In automatic mode an ambiguous name
can leave all sources unchecked.

To inspect structures and return to the same material check later, keep
`checks.artifact_ref` and use the recorded preview.

```python
print(w.preview(checks.artifact_ref, columns=["query", "identity", "smiles", "local", "supplier"]))
```

Use `w.call_summary(ref)` for a stored result. `w.run_summary(name, arguments)`
performs a new operation. The stored result alone omits the enclosing
artifact reference, so avoid passing the raw dictionary to a constructor.

## Start with one material

[Create a fresh investigation](readme.md#start-an-investigation) with the
[example configuration](../../examples/ai_native/artifacts.local.example.json).
The example below runs against that workspace from the repository root.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

w = ScientificWorkspace("results/ai_native/my_investigation")
m = w.materials()
amine = m.resolve("2-aminopyridine", kind="name")
print(amine.status, amine.smiles, amine.cas, amine.warnings)

if amine.smiles:
    print(amine.mol.GetNumHeavyAtoms())
    check = m.check_stock(amine)
    print(check.local.status, check.local.records)
    print(check.commercial.status, check.literature.status)
    print(check.suppliers.status, check.suppliers.occurrence_count)

batch = m.check_many(["Nc1ccccn1", "504-29-0", "CO", "64-17-5"])
for item in batch:
    print(item.identity.query, item.identity.status, item.canonical_smiles,
          item.local.status, item.suppliers.status)
print(w.call_summary(batch.artifact_ref))
```

- `kind="auto"` accepts a SMILES, CAS number, name, alias or registry substance
  ID. Give the type explicitly when known, using `smiles`, `cas`, `name` or
  `substance_id`. An RDKit molecule always denotes a structure. Each access to
  `amine.mol` returns a fresh molecule when the identity is resolved.
- A text identifier can also parse as a molecular graph. For example, `CO`
  collides with a registry alias in the development data. Inspect
  `m.resolve("CO").candidates`. Use `kind="smiles"` only when the input actually
  came from a structure field. An ambiguous, invalid or unresolved input has
  no selected graph and the source checks stay `not_checked`.
- One batch accepts 1–500 occurrences. Order and duplicates survive while
  each distinct exact form reuses a stock lookup. The JSON operation accepts
  mixed identifiers such as
  `{"queries": [{"query": "CO", "kind": "smiles"}, "64-17-5"]}`.
- Exact checks remove atom maps and preserve charge, isotope, stereochemistry,
  salt components and hydrates. Unsupported relative stereo stays unchecked.
  Names and CAS lookups use the local list and the condition registry offline.

## Read the evidence by source

| Field | What a match means | What still needs checking |
| --- | --- | --- |
| `local` | Exact entry on the local stocking list | Quantity, location, purity and current access |
| `commercial` | Exact entry on the approved common-commercial list | Purchase or physical supply |
| `suppliers` | Exact offer in a dated supplier collection | Offer status, date, delivery and current availability |
| `literature` | Exact occurrence in the literature molecule index | Original report, preparation and relevance |

A registry identity alone gives no commercial evidence. Each source reports
`matched`, `no_match`, `missing`, `error` or `not_checked`. A negative search
applies only to the index consulted. Check `records`, `occurrence_count`,
`truncated` and `error` before drawing conclusions. Supplier and literature
previews include up to five records each. `m.find_suppliers(amine)` exposes
the supplier result directly for a resolved identity. `supplier_in_stock`
describes the snapshot. No purchase, reservation or live query occurs.

For reproducible evidence, pin `local_stock_index`, `stock_portfolio` and
`literature_molecule_index` when creating the investigation. The first file
covers both local entries and the approved registry subset. When a key is
absent the workspace uses its configured path and reports the key under
`unpinned_indexes`. A configured default can change between calls. Use
`w.capabilities()["materials"]` to check pinning and inspect each source status
to check actual coverage.

## Check a reported recipe

```python
db = w.precedents()
obs = db.get_observation(observation_id)  # Use an ID from a search in this release.
recipe = m.check_recipe(obs)
print(obs.condition_status, recipe.status, recipe.source_transfer_blocked, recipe.warnings)
for item in recipe:
    c = item.component
    print(c.stage_index, c.name, c.raw_identifier, c.amount, c.amount_unit,
          item.identity.status, item.identity.warnings, item.local.status)

# A separate query checks the reactant graphs in the recorded reaction.
reactants = m.check_many(obs.reactants)
```

The check reads the saved observation by its receipt and ID. It preserves
source names, raw identifiers, reported roles, stage assignments and repeated
additions. Multiple identifiers for one ingredient can conflict. Such cases
remain visible with stock checks withheld. Independently reported ions stay
separate. A collection of matching ions does not establish a purchasable salt
or the composition of a catalyst.

`no_report` means the exact source report could not be attached.
`no_components` means a report exists without recorded ingredients.
`checked` means each reported occurrence was processed. Inspect the individual
identities, declared absences and original condition status. Stock checks do
not repair missing recipe information or clear transfer warnings.

## Inspect starting materials

```python
# Use an assess_route_proposal or revise_route_branch receipt.
inputs = m.check_route(route_ref)
for leaf in inputs:
    print(leaf.smiles, leaf.stock.local.status, leaf.stop_expansion, leaf.stop_reason)
print(inputs.artifact_ref)  # Can go in compare_route_proposals input_refs.
```

This invokes the existing `inspect_route_inputs` operation. It retains the
route's explicit exclusions and the original evidence links. An excluded
material can have a local match and still require further planning. For
custom purchase or common-commercial policies, use the separate
[assess_starting_material operation](readme.md#assess-starting-materials).
The batch stock check itself makes no planning decision.

## Search for candidates

```python
forms = m.find_forms("CC(=O)O")
analogues = m.find_analogues("Nc1ccccn1", min_similarity=0.5, limit=10)
sites = m.search_substructure("[NH2;X3;+0]-[c]1[c][c][c][c][n;+0]1", limit=10)
for page in (forms, analogues, sites):
    print(page.status, page.scanned_count, page.matched_count, page.truncated, page.warnings)
    for hit in page:
        print(hit.source_kind, hit.canonical_smiles, hit.similarity, hit.atom_indices)
```

All three searches scan only the local and included registry records. Counts
refer to rows and may include multiple entries for one structure. Results
show 1–100 rows. The scan stops after 50,000 rows and flags incomplete coverage.
Record limits and scan limits both affect `truncated`.

- Form search compares one organic parent after protonation-only neutralization
  and removal of supported simple counterions. It skips arbitrary mixtures
  and neutral solvent combinations.
- Analogue search uses chiral Morgan fingerprints of radius 2 with 2,048 bits
  and ranks by Tanimoto similarity. Both form and analogue searches exclude
  the exact input form.
- SMARTS matches include the first matching atom indices in the indexed
  canonical SMILES. These indices belong to the hit.

Recheck an interesting candidate with
`m.check_stock(hit.canonical_smiles, kind="smiles")`. Evaluate any proposed
substitution against the transformation, reaction center and source evidence
separately. Discovery has no effect on stock levels or route stopping.

## Inspect or replay a call

The operation catalog includes `resolve_material`, `check_materials`,
`check_recipe_materials` and `search_materials`. Use `w.help("materials")`
or request an operation by name for its arguments. Each completed lookup has
an `artifact_ref`. Use `w.call_summary(ref, detailed=True)` for a bounded
view, `w.store.read_artifact(ref)` for the full saved evidence and
`w.replay(ref)` to compare against the pinned baseline.

You have access to a local chemistry workspace and its configured datasets.
Choose your own approach to the user's question.
Do not edit repository source, datasets, baseline manifests or existing evidence.
Save new scripts and files in the investigation directory.
@DISABLED_RESOURCES@ are disabled for this conversation. Do not load these
disabled resources from the repository or other investigations.

Python API reference:
```python
from chem_coworker.scientific_workspace import ScientificWorkspace
w = ScientificWorkspace(@INVESTIGATION_ROOT@)
print(w.describe())  # Selected inputs and baseline identity; no full manifest dump.
print([item for item in w.operations.catalog() if item['name'] in selected_names])
print(w.run_summary(operation_name, parameters))  # Full evidence saved; bounded stdout.
```
For public workspace helpers, use w.help(['capture_source_file', 'finalize_answer'])
to read signatures and examples; they are separate from the scientific catalogue.
When running several calls in one script, collect their artifact refs and print
w.batch_summary(refs) once instead of concatenating many individually bounded views.
`w.run(...)` returns an InvestigationEvent, not a JSON object. Save
`event.artifact_ref` in JSON and use `w.call_summary(event)` for its result view.
For repeated fragment queries, `python -u -m chem_coworker.scientific_workspace.console WORKSPACE`
accepts one JSON line at a time and reuses its index worker. Send
`{"operation":"search_fragment_precedents","arguments":{...},"reason":"..."}`;
inspect each response before the next query, and send `{"action":"quit"}` at the end.
In a Python script, `with ScientificWorkspace.session(@INVESTIGATION_ROOT@) as w:`
reuses the same workers for successive calls.
With a fragment index, `w.run_summary("find_scaffold_constructions", {"target_smiles": target, "core_smiles": core})`
returns source examples grouped by bonds formed in a connected target core.
With `route_similarity_index`, `route_catalog` and `evidence_catalog` pinned,
`w.run_summary("find_similar_routes", {"target_smiles": target})` retrieves multistep routes to analogues.
With `fragment_index`, `route_step_index`, `route_catalog` and `evidence_catalog` pinned,
`w.run_summary("find_alternative_constructions", {"target_smiles": target, "core_smiles": core, "known_constructions": groups})`
searches both sources. Optional groups use zero-based input target atom indices,
with one list of bonds formed together per construction. Optional `known_route_joins`
groups all core bonds made across each prior route. Inspect `origin_review` and
its coverage before interpreting the projections.
After drafting, those indexes also support
`w.run_summary("find_alternative_branches", {"target_smiles": target, "core_smiles": core, "known_route_joins": joins})`.
Supply at least one combined core bond set per route. Optionally add
`intermediates` with up to 12 exact SMILES. Check the original experiment and
transfer for each branch or proposed alternative join before relying on it.
With just `evidence_catalog`, follow a hit or peripheral `document_leads` record using
`w.run_summary("trace_experimental_sequence", {"observation_id": hit["observation_id"]})`.
Use `precursor_smiles` to trace one exact reactant or `target_smiles` to exclude target
occurrences. Paths exclude the seed. Check `gap_reasons` and the original experiments
before interpreting inferred links. Steps beyond a gap are separate leads.

Reuse saved calls for unchanged inputs: `w.call_summary(ref)` reads their brief
decision views. `w.inspect_artifact(ref, path=('result', 'hits'), offset=0, limit=3)`
pages saved fields and retains ancestor warnings. Use next_offset for further detail.
Fragment summaries include reaction IDs, source structures, yields and publication
metadata; use them to identify literature leads without custom summary scripts.
Do not print entire manifests, catalogues, reaction analyses or route trees.
Read full artifacts with `w.store.read_artifact(ref)` only inside custom calculations.
Print selected fields or saved references, not that full data. Complete evidence
and all omitted detail stay saved and inspectable.

`w.run_python(script, parameters)` records a custom script; input.json contains
`parameters` and `evidence`. Read `json.load(... )['parameters']`; the script receives
input/output JSON paths as sys.argv[1:3]. Always use encoding='utf-8' for JSON files.
Put executable script bodies inside `if __name__ == '__main__':` so imports do not
repeat calls. Discover argument bounds from filtered catalogue entries/docstrings.

`w.fetch_source(url)` records a public source; print `w.call_summary(event)`.
`w.inspect_source(ref, query='Example', limit=2000)` reads an exact bounded passage.
On network_permission_denied, preserve the failure and use available web/browser
tools for subsequent source access; do not retry direct HTTP while the denial persists.
`w.capture_source_file(path, url=url, locator=locator)` imports a saved UTF-8 browser
text export (or JSON string) without transcription or stdout. It remains agent-supplied,
not HTTP-verified. `w.record_source_excerpt(ref, start=START, end=END)` saves exact
participant passages; do not paraphrase them or fill missing experiment details.
Task strategy remains your choice. Finalize when evidence or its limitations are clear.

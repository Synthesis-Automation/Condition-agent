Workspace API usage:

Use a saved Python script with the recorded workspace:
```python
from chem_coworker.scientific_workspace import ScientificWorkspace
w = ScientificWorkspace(@INVESTIGATION_ROOT@)
print(w.describe())  # Selected inputs, baseline identity and recent event references.
print([entry for entry in w.operations.catalog() if entry['name'] in selected_names])
print(w.run_summary(operation_name, parameters))
```

Discover exact arguments for unfamiliar operations from the catalogue, choosing
relevant names yourself. Batch independent signature lookups; do not print the
whole catalogue or read implementation files solely to discover public arguments.
Reuse saved calls for unchanged inputs. Put executable script bodies inside
`if __name__ == '__main__':` so importing helpers does not repeat scientific calls.
Prefer saved Python files for structured inputs over nested shell quoting.
Use w.help(['capture_source_file', 'attach_literature_reaction']) for public helper
signatures and callable examples. Helpers are not in w.operations.catalog().
Do not guess old module paths or read implementation files to learn these APIs.
For a consequential unresolved question, optionally use `w.record_question` on
the exact saved call (and `step_id` for a route). State the resolution criterion
and next useful check. `w.list_questions()` restores current questions on resume;
`w.update_question` requires the latest revision_ref, a status and rationale.
Resolved questions require completed-call or captured-passage resolution_refs,
but remain agent-assessed and unreviewed. Contradictions remain visible. Changed
routes or recipes need new scoped questions; old resolutions never transfer.
`w.step_dossier(source_ref, step_id=...)` saves existing assessment views and scoped
questions without running science. Optional evidence_refs attach relevant context.
Inspect its call_summary, then root sections with inspect_artifact as needed.
Cite underlying scientific calls/sources; questions and dossiers are not evidence
of chemical feasibility. Use these helpers when useful, not as a required checklist.
For several results, collect event.artifact_ref and print w.batch_summary(refs)
once. Its 16 KiB budget applies to the entire batch, with every omitted ref retained.
`w.run(...)` returns an InvestigationEvent, not a JSON object. Save only
`event.artifact_ref` in JSON; `w.call_summary(event)` reads the recorded result.
For repeated fragment queries, reuse one persistent terminal process:
`python -u -m chem_coworker.scientific_workspace.console WORKSPACE`, using the
recorded interpreter and investigation directory. Send one JSON line at a time:
`{"operation":"search_fragment_precedents","arguments":{"target_smiles":"TARGET","query":"CORE","timeout_seconds":30},"reason":"Construction question"}`.
Read each response before choosing the next query; allow time for the first index
load. Use the catalogue for query arguments and
`w.task_guide('retrosynthesis_fragments')` for additional console examples.
In a Python investigation script, use `with ScientificWorkspace.session(@INVESTIGATION_ROOT@) as w:`
around repeated searches. The index loads once and the worker closes on exit.
With a fragment index, an optional focused lookup is
`w.run_summary("find_scaffold_constructions", {"target_smiles": target, "core_smiles": core})`.
Choose a connected core with whole rings. Check source bonds and alternative
placements on the returned canonical target before transferring a precedent.
With `route_similarity_index`, `route_catalog` and `evidence_catalog` pinned, use
`w.run_summary("find_similar_routes", {"target_smiles": target})` to compare step order in routes to analogues.

Manifest investigation.json identifies selected datasets, versions and limitations.
Events and artifacts retain complete calls and notes. Start with w.run_summary(...)
or w.call_summary(ref) for a saved result. No custom summary script is needed.
Console summaries are bounded to 16 KiB; any omitted decision detail is explicit.
Fragment summaries retain publication metadata and source reaction structures.
Inspect only a decision-critical field when needed:
```python
print(w.inspect_artifact(event.artifact_ref, path=('result', 'warnings'), limit=5))
```
Paths are literal JSON keys/list indices, not expressions; next_offset continues a
selected page. Read warnings and non-passing gates before relying on results.
`inspect_artifact` accepts `path`, `offset`, and `limit`; it has no `keys_only` or
`max_bytes` argument. Read `w.help('inspect_artifact')` before changing the call.
For fragment searches, use `limit=1..10`, `query_format='smiles'` or `'smarts'`,
and `topology='preserve_rings'` or `'subgraph'`; `topology='exact'` is not supported.
A target-bound fragment must actually match the target graph: `[nH]` is not an
N-methyl nitrogen and `c` is not an aromatic nitrogen. Use `propose_fragment_queries`
to inspect explicit broadenings instead of guessing incompatible fragments.
Pass the parent search call's `artifact_ref` to `investigate_fragment_precedent`,
not a nested artifact or literature-source ref; preserve its selected observation ID.
Counts refer to saved results; displayed lists may contain only a preview. Do not
dump whole analyses, manifests or route trees to stdout or rerun a tool for detail.
Use w.store.read_artifact(ref) for complete data in custom analysis. The store
verifies and reconstructs linked compact sections; raw JSON may have a storage
envelope rather than the expanded result. Cite the parent scientific-call ref.

Recipe assessments report a versioned coverage object separately from admission
and score. Inspect coverage.capability_status and evaluated rule IDs: an empty
checked_requirements list does not mean conflict rules were skipped. A score of
one means no encoded penalty, not experimental confidence. No applicable capability
requirement, unresolved identities, and an unassessed reaction remain explicit.
Attribute each recipe check to its saved recipe; changing that recipe requires a
new assessment. Structural precedent support does not establish condition support.
Before recommending concrete operating conditions, use assess_proposed_recipe
with the actual complete condition components and operating_conditions, citing the
source evidence. It resolves identities through condition_registry and checks the
actual recipe. Preserve temperature/time stages and atmosphere when reported;
do not replace an addition/activation/workup sequence with an invented single stage.
If the signature or recipe is unresolved, retain that status; never invent mapping
or use an unrelated analogue check as the target recipe's validation.

Saved disconnect_target realization_id identifies a template realization and can
repeat across different concrete precursor sets. Select with strategy_id AND
precursor_smiles from the chosen saved candidate for inspect_step_precedents or
assess_retro_validity. Ambiguous IDs are rejected, not silently selected.

For route-finding tasks, apply these decision checks without needing to load a guide:

- Establish chemical identity with analyze_molecule. Its v2 atom IDs refer to the
  map-free canonical SMILES; motif/site indices are component-local and project
  through components. Do not use input SMILES indices for a focused disconnection.
  Inspect coverage and graph observations even when no named motif is recognized.
  Use inspect_reactive_sites or compare_molecules for a concrete local question.
- For a draft route, try check_route_consistency with reactions in forward order
  and target_smiles. Inspect each flagged change, propagate verified corrections
  through later steps and check again. Keep uncertain assignments visible.
  A clean structural check leaves experimental feasibility open.
- After drafting independently, try compare_route_constructions with target_smiles
  and two to five routes, each with a unique route_id and forward reactions.
  Inspect distinguishing_steps and checks. With a pinned fragment_index, try
  search_fragment_precedents using a check's searches. Verify an experiment on
  the differing bond or ring construction itself. Keep shared finishing steps
  separate. Optional submitted reviews are advisory. A missing hit is neutral.
  Use compare_route_proposals for the final assessed comparison_ref.
- Optionally call collect_route_evidence on one to five drafts for the same
  target. Keep the original leads alongside later reviews. Use previous_ref
  after edits and lookup_refs for saved exact lookups. Inspect unmatched and
  adverse claims. A shared citation does not verify the proposed conditions.
- With a pinned evidence_catalog, optionally try lookup_reported_experiments
  for the whole proposed reaction_smiles. Check lookup_complete, query_warnings
  and record warnings. Verify the procedure and assay against the original source.
  Include zero and trace outcomes. Missing evidence is neutral.
- Track genuinely different construction strategies in decision notes: core
  construction or entry material, key disconnection, preparation burden, supporting
  refs, weakest step, next decisive question, and stop/revisit reason. Changes only
  in halide, boron form or catalyst are usually realizations of the same strategy.
  Consider alternative core construction and literature-derived intermediates;
  use focused SSR to test concrete precursor choices. Keep a bounded open SSR
  probe when it could reveal an overlooked strategy; supplier agreement is not
  independent experimental support. Do not require every tool for every target.
- When plans repeat and `fragment_index`, `route_step_index`, `route_catalog` and
  `evidence_catalog` are pinned, try
  `w.run_summary("find_alternative_constructions", {"target_smiles": target, "core_smiles": core, "known_constructions": groups})`.
  Choose a whole ring system or major join. Group bonds formed together in each
  step, using zero-based RDKit indices on the supplied target SMILES. Pass
  `known_route_joins` separately with one combined bond set per route across
  all steps. Inspect `origin_review` for repeated joins, uncertain origins and
  carbonyl differences. Verify the cited experiment and check
  both source coverage reports before interpreting a sparse result.
- After drafting, the same indexes support an optional
  `w.run_summary("find_alternative_branches", {"target_smiles": target, "core_smiles": core, "known_route_joins": joins, "intermediates": materials})`.
  Or replace known_route_joins with routes (route_id and ordered reactions)
  to trace all earlier drafts. Inspect draft_history and review_only for
  unresolved comparisons. When specifying bonds, supply one combined set
  of core bonds per prior route. Include up
  to 12 exact intermediate SMILES if useful. Inspect `new_bond_options` for
  possible different joins and `branches` for preparations. Verify the source
  procedures and transfer separately. A new placement alone cannot establish
  an independent strategy. Missing examples are neutral.
- For related substrates after drafting, use
  `w.run_summary("find_analogue_constructions", {"target_smiles": target, "routes": drafts})`.
  The search selects up to four cores. To focus on an upstream preparation
  add `intermediate_smiles` from the drafts. Inspect `transfer_context` and
  `possible_new_bond_options` in the returned focus coordinates. Check all
  placements, the original experimental product and the differences in
  substrate and stereo. Keep `review_only` leads separate. No support for
  the target reaction follows automatically from an analogue.
- For a different preparation of a shared intermediate, try
  `w.run_summary("find_intermediate_alternatives", {"target_smiles": target, "routes": drafts})`.
  This compares whole branches at the handoff. Inspect each original experiment
  for the actual isolated product. A deposited product alone is a lead.
  Repeat with step-specific reviews and check blocked_observations. Only
  supported_branch entries contain checked replacement proposals. Preserve
  independent drafts and verify the remaining steps separately.
- To follow an observation or peripheral `document_leads` hit after drafting,
  use the pinned `evidence_catalog` with
  `w.run_summary("trace_experimental_sequence", {"observation_id": hit["observation_id"], "target_smiles": target})`.
  Optionally focus on one exact reactant with `precursor_smiles`. Each path
  lists earlier steps in forward order, excluding the seed. Inspect
  `strategic_steps` (one-based) and `gap_reasons`. Links within a publication
  are inferred. Verify original experiments and keep leads across a gap separate.
- Inspect transfer_review in step/condition precedents before borrowing conditions.
  Same product with changed precursors is not an exact reaction precedent. A
  transfer-group inventory change (for example B versus Sn) requires checking
  the actual donor and reaction center. Equal inventories are not proof of transfer.
  Record exact inspected experiment, inspected analogue with explicit differences,
  generic transformation support, or unsupported proposal separately from graph
  admission. No automatic similarity threshold establishes a close analogue.
  For a decisive step with a published substrate series, compare examples sharing
  the bond edits. Use compare_molecules on the reacting substrates and products to
  identify substrates with similar nearby groups and ring junctions. If a later
  step needs a handle at a specific position, include that handle and its position
  in core_smiles, with the complete attached ring system as it exists at this
  step. Compare against the proposed intermediate at this stage. Inspect the
  matching row in the substrate table and trace that
  handle through intervening steps. Record any untested retention as a gap. Inspect poor
  outcomes on those substrates alongside successes on simpler ones. If changing
  conditions changes the outcome, retain both experiments. Add each to the step's
  support with its locator, analogue substrate, reported conditions and outcome.
  Explain remaining substrate differences in the note. For mixtures, include
  the competing site, observed ratio and isolation status.
- A recipe's no_known_conflict only means the covered rules found no conflict.
  Inspect compatibility.coverage and missing procedures/operating fields; do not
  turn not_covered into a positive feasibility judgment. Reconcile formula, chemical
  form and source quantities before converting them into a proposed protocol.
- For a Level 1 stock constraint, run check_level1_stock_access in the investigation
  worker before route search. Use assess_starting_material on candidate entries and
  inspect_route_inputs on the selected routes. Check the local and registry source
  outcomes explicitly. If the index is unavailable, record the error and the provenance
  of any alternative exact-structure stock evidence. List membership leaves quantity open.
- For a step limit, count preparations on every branch and any separate isolation of
  the target stereoisomer. Track the longest branch separately. Carry unknown separation
  requirements forward when choosing a route.
- For alternative routes, use disconnect_target with diverse_constructions=True
  and top_k=5 on the target or a pivotal intermediate. Keep the best baseline
  and explore different verified ring closures or fragment joins before filling
  in routine steps. A new donor or protecting group alone is a variant. A shared
  target bond may still admit a different construction that bypasses a key risk.
  Check displaced_baseline for variants with potentially better substrate or
  material evidence before deciding. Use construction_proposals[i].proposal or
  displaced_baseline[i].proposal with its saved_candidate in route assessments,
  adding external_step_id. Cite the search in the operation's evidence_refs
  for mapping recovery. Respect the validation budget and report shortfalls.
  Inspect find_synthesis_precedents exact_target and route_connections.leads.
  Use get_routes with a promising lead's get_routes_args to check the reported
  sequence and retained handles. An exact product hit alone cannot verify a step.
- Identify the shared synthesis bottleneck and a credible starting-material entry
  before expanding finishing variants. In compare_route_proposals, check shared
  target bonds across steps and the entry fragments each route assumes. Read
  weakest_steps and the individual step_reviews for conflicts, detector coverage
  and the closest precedent's substrate differences and measured outcome.
  Before filling in routine steps, draw the proposed core-forming reaction and its
  plausible competing site, product or stereoisomer. Seek an experiment on that
  competition, including adverse outcomes. When useful, assess the competing
  proposal explicitly. State which unresolved result would change the preference.
  For a separate or expanded precedent check, give assess_step_plausibility the
  proposed reaction SMILES directly or select a saved route step by ID.
  If the final answer starts at a later intermediate, use revise_route_branch to
  remove the upstream steps, inspect the revised inputs and compare the final
  alternatives. Pass the resulting comparison_ref to route_answer.
  Supply the exact inspect_route_inputs refs as input_refs in compare_route_proposals.
  Consult step_evidence and preflight route_selection.review for weak constructions.
  For a material risk, seek the closest supporting and adverse experiments and
  revise the branch if a credible alternative addresses it. Explain which risk
  changes and why the preferred route merits investigation, or state a tie.
  Separate operator examples, transferable support and measured outcomes.
  Never average grades or multiply analogue yields into a success estimate.
- Before stopping at advanced route inputs, use inspect_route_inputs on the saved
  route assessment, supplying leaf_queries=[{'smiles': leaf, 'terms': [source_name]}].
  For unresolved preparation or supply, search exact structures/names in captured
  sources and accessible primary literature. Inspect the passages behind a lead;
  a name match, molecular-weight stop or vendor listing does not establish access.
  If a plausible upstream preparation or alternative entry addresses the gap,
  assign explicit structures, assess it and revise the branch. A limitation note
  alone should not replace an available decision-changing check.
- To check one proposed bond formation with search_fragment_precedents, give
  target_smiles for the step product and required_formed_bond=[i,j] in zero-based
  query atom order. Keep the site and critical feature together in one product
  SMILES fragment, omitting peripheral groups and specifying relevant stereo.
  Only bond_evidence=formed identifies an unambiguous mapped site. Check the
  experiment for selectivity and outcome. Missing evidence is neutral.
- If discovery is partial or transfer reports incomplete_search, keep the source
  as a lead. When transfer could change the route choice, run an explicit
  search_fragment_precedents query using the promising hit's discovery.query,
  query_format and topology, with the target. Narrow a still-broad query to one
  relevant attached region while preserving the core and substitution position.
  Investigate the new search result; inspecting an old artifact does not complete
  a search. Never clear a partial flag or infer absence from a bounded empty result.
- Compare precursor complexity and preparation burden, including protection and
  deprotection costs, alongside structural support. Reassess a proposed change;
  more references or structural admission do not establish experimental feasibility.
- Keep follow-up work bounded to a question that could change the decision. Stop
  when evidence resolves it or distinct reasonable searches leave an explicit gap;
  record the attempted check, remaining uncertainty and reason for stopping. If
  upstream access remains unresolved, label the proposal as a route from advanced
  inputs and compare alternatives on that same starting scope. State the preferred
  route and its shared bottleneck in the concise answer summary.

Notes use w.store.note(kind, text, evidence_refs=(ref,)); kinds are 'hypothesis',
'decision', 'question', 'limitation' and 'review'. Record branch choices as 'decision'.
This prompt, catalogue and optional guides are the starting reference. For unresolved
usage questions, read only the relevant section of @README@. Do not read the README
at startup.

Custom analysis is a normal capability. Read repository source, compose public APIs,
and save scripts and outputs inside this investigation. Attach useful files with
w.store.attach_file and label derived analysis. For recorded calculations:
```python
event = w.run_python('analysis.py', parameters,
                     evidence_refs=(source_ref,), timeout_seconds=60)
```
The script receives input.json and output.json paths as sys.argv[1:3]. Read parameters
and evidence from the input and write JSON output. Code, inputs, exit status and
output are recorded. Execution records a calculation, not its correctness.

Literature access is an application capability, independent of deterministic chemistry:
- w.fetch_source(url, title=title) saves a raw HTML/text/PDF snapshot and extracted
  text, including recorded retrieval failures.
- w.inspect_source(source.artifact_ref, query='Example', limit=4000) reads bounded
  passages with character/line/page locations. Follow next_offset for details.
- w.record_source_excerpt(source.artifact_ref, start=START, end=END,
  locator='Example 1') saves an exact passage. Alternatively supply excerpt=VERBATIM_TEXT.
- w.capture_source(text, url=url, title=title, locator=locator) preserves text already
  inspected with browser/search tools. It is agent_supplied_excerpt, not an independent
  fetch of the URL. Keep raw external sources separate from local-corpus evidence.
- w.capture_source_file('browser.txt', url=url, locator=locator, reference_id=REF1)
  imports an exact saved UTF-8 browser export without retyping it or printing it.
  JSON strings are supported; structured JSON requires text_path=[literal keys].
  reference_id is optional agent-attributed publication identity, not verification.
  reference_id must be REF1:<64 lowercase hex> from an indexed record, not a DOI;
  put a DOI in url/title or omit reference_id for a new external publication.
- w.search_captured_sources is not a helper: use w.run('search_captured_sources',
  {'queries': [literal_name], 'limit': 3}). Read matches, record exact offsets, and
  follow next_offset. It searches captured roots, including earlier upstream text.
- w.capture_source_image('scheme.png', source_ref=source_ref, locator='Scheme 1, p. 2')
  preserves a local PNG/JPEG inside the investigation. Pass its artifact_ref as
  scheme_refs when preparing a literature drawing. A stored screenshot supports
  visual comparison; it does not certify graph assignment or experimental stereo.
- If direct access reports network_permission_denied, use an available browser and
  capture passages for subsequent URLs while the same denial applies. Preserve the
  failure/acquisition scope. Do not repeatedly retry or relax the sandbox.
  Subsequent direct fetches are skipped after a recorded permission denial.
  Use retry_network=True only after a concrete network-permission change.
- w.capabilities() checks local imports and data presence. Requested web/model settings
  do not establish working tools; disclose unavailable search, full text or PDF parsing.
  Check operation_readiness for the tools needed by the current question. Missing
  pinned artifacts need a correctly configured new investigation; do not edit the
  fixed baseline or repeat the same failing call. Presence is not index compatibility.

Search snippets are leads, not inspected experiments. Source snapshots can omit
drawings, tables or scans; inspect the original when these matter. An unspecified
stereoisomer does not establish exact stereo. Literature identity needs comparison
with the actual graph, chemical form, protecting groups and specified stereochemistry;
computed CIP labels do not establish experimental enantiopurity.
After exact/close searches, state the missing decision-relevant evidence. Repeat a
search only with a distinct structure, source or question that could change the answer.
Usually try one alternative access path after a failed publisher/SI request, then use
accessible primary evidence or disclose the gap. This is advice, not a hard quota.
Once the answer is supported or its limits are clear, finalize rather than keep collecting.

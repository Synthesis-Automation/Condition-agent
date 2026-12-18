# Finding a different way to build the same core

Use `find_alternative_constructions` when the agent's initial routes keep
building the same ring or joining the same large fragments. Keep Python,
RDKit and live literature search available. The operation returns experimental
leads for the agent to inspect. It does not plan an entire route or certify
that a transfer will work.

## Start a new investigation

Run these commands from the repository root with RDKit and the active processed
release. Use fresh output directories. If you have a compatible route similarity
index already, skip the first command and supply its path to the second.

```powershell
python -m examples.ai_native.prepare_route_search results/ai_native/routes --workers 4
python -m examples.ai_native.prepare_route_steps results/ai_native/alternatives --route-index results/ai_native/routes/routes.sqlite --workers 4
```

To reuse a step index built against the same route catalog, run this instead.

```powershell
python -m examples.ai_native.prepare_route_steps results/ai_native/alternatives_next --index results/ai_native/alternatives/steps.sqlite
```

The generated `artifacts.json` selects the processed dataset and the new
`route_step_index`. To keep custom settings, add only that entry to your own
configuration. The workspace also needs `fragment_index`, `evidence_catalog`
and `route_catalog` from the same release. The source catalogs stay read-only.
Start a fresh investigation after a code or release change.

```powershell
python -m app.web_api --scientific-chat --port 8011 --chat-artifacts results/ai_native/alternatives/artifacts.json
```

The optional stdio MCP server exposes just this operation. Give it a dedicated
investigation directory so two clients do not append to the same log.

```powershell
python -m examples.ai_native.alternative_server results/ai_native/alternatives/workspace
```

## Ask for one more route

> Compare my current plans by the fragments supplying the ring atoms. If
> they converge, use find_alternative_constructions once on the most
> consequential region. Check any promising bond set against the complete
> earlier sequences. Verify the pivotal example in the original document
> and explain what would have to transfer. Show one genuinely different
> proposal with explicit intermediates, or explain why the leads fell short.

A direct workspace call makes the exclusion rule easy to inspect.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

with ScientificWorkspace.session("results/ai_native/alternatives/workspace") as work:
    event = work.run("find_alternative_constructions", {
        "target_smiles": "O=C1N(Cc2cc(F)ccn2)CCOc2cc(-c3ccc(C#N)cc3)ccc21",
        "core_smiles": "O=C1NCCOc2ccccc21",
        "known_constructions": [[[1, 2]], [[13, 14]]],
        "limit": 3,
    })
    call = work.store.read_artifact(event.artifact_ref)
    print(call["execution_status"])
    result = call.get("result") or {}
    print(result.get("sources"), result.get("warnings"))
    for card in result.get("constructions", []):
        print(card["target_bond_options"], card["citation"], card["observation_id"])
        print(card.get("route_context"))
```

* Use a single unmapped target and a connected SMILES core. Keep ring
  systems complete. A simpler core may expose constructions that precede
  substitution. Include key carbonyls and stereochemistry where relevant.
* Use zero-based indices from `Chem.MolFromSmiles(target_smiles)` as written.
  Each entry is a set of bonds formed **together in one step**. In the
  example, the lactam and aryl ether closures are excluded separately. A
  ring expansion forming both 1–2 and 2–11 can still appear. Exclude that
  construction with `[[[1, 2], [2, 11]]]`. An input group must fit one
  occurrence of the core. Unknown origins can be left out.
* Use `known_route_joins` to **compare whole plans**. Each inner group
  combines all proposed bonds made in the core over one route, independent
  of step order. For example, `[[[6, 7], [6, 15]]]` flags a condensation
  followed by a closure if those steps together produce the two joins in
  a prior one-pot proposal. For a route with uncertain origins, compare
  credible alternatives separately and describe that uncertainty. Never
  combine the bonds of two independent routes into one history entry.
  Leave `known_constructions` empty to retain earlier single-step patterns
  for review in a different upstream context.
* The tool preserves ambiguous placements together and withholds an example
  if any placement matches an excluded set. Product indices refer to the
  example's own product. Target placements are proposals. Multiple possible
  placements of one join are not separate routes.
* Each returned card describes one source reaction. `sources` identifies where
  that reaction was found. `pattern_sources` also includes searches that found
  the same placements through a different reaction. `supporting_records`
  lists records retained for the chosen reaction. Check the original source
  and the adjacent route steps when available. Tree connections can be inferred.

## Read the precursor evidence

Each `alternative_constructions.v2` card includes `origin_review`.
Start with `comparison` and `scope`. A `single_step` observation supports
only that step. A `route` can trace earlier steps through the selected
branch of the reported tree. The trace stops after 12 steps. Cross-step
alignment uses matching isomeric precursor graphs and retains positions
invariant over the enumerated matches. Atom-map labels are local to the
individual reaction.

For each retained projection, `step_joins` lists the bonds made at each
source step and still present at the hit. `combined_joins` is their union
on the input target. Use `precursor_groups` to connect target atom indices
to a step and an input component in `steps`. Check the corresponding
observation ID. Missing assignments appear in `unresolved_target_atoms`.
More than six different projections, a capped embedding search or missing
alignments prevent a definitive comparison. A partial trace can still
account for every atom of the core when the only ambiguity is symmetric
atoms outside the core. Inspect both `trace_status` and `all_core_atoms_traced`.

The comparison reports `same_route_joins`, `same_step_joins`,
`part_of_known_set`, `different_joins`, `no_history` or `unresolved`.
These labels compare the surviving joins in the selected region. Different
joins alone cannot establish strategic novelty. When a lost neighbor has the
same element and isotope as a ring atom retaining another contact, check
`competing_origins` against the experiment. This caution does not assign a
replacement atom map. Check `ring_carbonyl_context` for differences in the
drawn oxidation state or tautomer.

## What the evidence can establish

The route prefilter covers every product occurrence in qualified observed
multistep trees. Hits are checked against the pinned tree, atom mapping,
new adjacency, product identity and source observation. The fragment search
uses the existing mapped core search with target products excluded before
choosing representatives. Both return bounded shortlists. The merge checks
acyclic endpoint environments, suppresses target connectivity in returned
examples, withholds conflicting placements and collapses repeated reaction
graphs. Prior sets, incomplete core origins and carbonyl discrepancies
move behind cleaner alternatives while remaining available for review.
Within each group the search favors unambiguous placement, ring formation,
citation, product similarity and route context. Yield has no ranking role.

A search returns up to six cards, three by default. Inspect each source's
coverage, limits and warnings. A partial result, timeout or empty shortlist
cannot establish that another route is impossible. The workspace allows
1–120 seconds per call with a 90-second default including worker startup.
One session can reuse the loaded fragment library.

For a broad core, the combined operation can examine a second page of
confirmed fragment products. Each page contains at most 500 products under
the current search policy. Both share the fragment engine's 30-second
cooperative budget. The first page is retained if the second stops early.
An outer worker deadline can still interrupt the entire call. Inspect
`sources.fragments.pages` and the page number on fragment support records.
Standalone fragment lookup keeps its original limits. Try adding a single
important target substituent when the core is common. Keep uncertain
attachment sites open so close analogues can still align.

A supplied map can assign chemically similar atoms incorrectly. An isolated
ring closure can also be the second half of an excluded one-pot process.
Compare where the ring atoms came from across the **whole sequence**.
Check the substrate, competing sites, selectivity and access to starting
materials. A record admitted for review remains a lead, even when both
searches retrieve it. This development tool does not satisfy the independent
chemist review or untouched evaluation gates.

## After an independent draft

Use `find_alternative_branches` in a scientific workspace configured as above.
The standalone experiment server exposes the earlier construction search only.
Keep an independent first proposal. Identify the important joins on the
target, including earlier steps of each proposed route, then search a
specific core. The following example describes a hydrazine annulation
on a pyridyl ketone and asks about another way to make that fused ring.

```python
event = w.run("find_alternative_branches", {
    "target_smiles": "COc1ccccc1-c1n[nH]c2cc(F)cnc12",
    "core_smiles": "c1n[nH]c2cc(F)cnc12",
    "known_route_joins": [[[8, 9], [10, 11]]],
    "intermediates": ["COc1ccccc1C(=O)c1c(F)cc(F)cn1"],
    "limit": 3,
})
call = w.store.read_artifact(event.artifact_ref)
if call["execution_status"] == "completed":
    result = call["result"]
    print(result["search_status"], result["stop_reason"], result["warnings"])
    for item in result["alternatives"]:
        print(item["citation"], item["new_bond_options"], item["transfer_cautions"])
    for branch in result["branches"]:
        print(branch["product_smiles"], branch["route_id"], branch["steps"])
    for lead in result["document_leads"]:
        print(lead["citation"], lead["observation_id"], lead["caution"])
```

Give one nonempty bond set per previous route, in zero-based atom indices
on the submitted target. Include only bonds in the chosen core. Omitted
joins can create apparent novelty. Keep unresolved histories explicit.

* `alternatives` gives mapped examples on other products. Every retained
  placement must include a bond absent from **all** supplied histories.
  Regrouping old sites or using symmetry-equivalent positions cannot
  qualify. An acyclic cut must separate the chosen core into two fragments
  meeting the strategic complexity definition's minimum heavy atom count
  (currently three each). Include both important fragments in the query.
  The search defers to the existing
  source mapping, provenance and ambiguity checks. An example with a
  conflicting or incomplete core trace is withheld. Inspect
  `origin_review.projections` for fragments and `transfer_context.alignments`
  for substituent differences at each possible placement. The neighbor
  description records bond type, element, formal charge and aromaticity.
  Matching immediate neighbors says little about distant or steric effects.
* `branches` gives preparations of up to twelve requested exact intermediate
  graphs from the indexed multistep trees. Each branch is in forward order
  with direct dependencies and observation IDs. An indexed tree can infer
  adjacency from molecular identity. Check source procedures and each
  step’s admission flags. An exact intermediate can support the current
  proposal without changing its strategy.
* `document_leads` lists distinct references found through peripheral
  reactions on this core. Check earlier examples for the preparation of
  that starting material. Cite the actual example and its substrate. The
  peripheral step itself supplies no evidence for a new construction.
  These links are counted separately from `returned_count`.

The limit applies separately to each list. Inspect `sources`,
`intermediate_search.coverage`, `retrieval_exclusions` and `excluded` before
interpreting a short list. A smaller model core omits structural context.
If you search it as a new target, recalculate indices, disclose what changed
and recheck the full target. Keep a second route only after checking its
principal construction, access to advanced precursors, structural consistency
and the original pivotal experiment. Missing coverage carries no penalty.

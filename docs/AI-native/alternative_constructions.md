# Finding a different way to build the same core

Use `find_alternative_constructions` when the agent's initial routes keep
building the same ring or joining the same large fragments. Keep Python,
RDKit and live literature search available. The operation returns experimental
leads for the agent to inspect. It does not plan an entire route or certify
that a transfer will work.

## Use both indexes in scientific chat

The default scientific chat launcher recognizes two optional files outside
the published dataset. It uses `datasets/route_indexes/routes.sqlite` for
whole-route similarity and `datasets/route_indexes/steps.sqlite` for searches
over individual steps and intermediate preparations. Both are local generated
files excluded from Git. Existing stock, weak-label and processed inputs stay
configured. A configured file does not establish a match for any given target.

On a new installation, build the indexes with the two commands in
[Start a new investigation](#start-a-new-investigation) or use existing
matching builds. From the repository root, copy the files into a **new**
directory and start the chat server.

```powershell
$destination = New-Item -ItemType Directory -Path datasets/route_indexes -ErrorAction Stop
Copy-Item -LiteralPath 'results/ai_native/routes/routes.sqlite','results/ai_native/alternatives/steps.sqlite' -Destination $destination.FullName -ErrorAction Stop
python -m app.web_api --scientific-chat --port 8011
```

Open `/scientific` and expand **Agent & environment**. The launcher checks
catalog identity, chemistry versions and counts using the existing readers.
If both files pass, the step index must also name the selected similarity
index. A failed optional check produces a startup warning and leaves that
file out. Other searches remain available with their own prerequisites.
Restart after changing the active release or installed files and start a
new chat. Keep files used by older investigations intact for replay.

An explicit `--chat-artifacts FILE` bypasses automatic additions. To pin both
indexes manually, include `route_similarity_index` and `route_step_index`
alongside the other entries in your JSON file. This also allows switching
to a new version while retaining older files in their original locations.
An explicit configuration is checked at baseline capture and by the
individual operations. It does not go through the optional startup probes.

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
Keep independent first proposals. Choose a connected target core with
complete rings. Include all the earlier forward steps in each route so the
workspace can project their retained strategic joins onto this core.

```python
target = "CCOC(=O)c1sc2ncc(C)cc2c1N"
event = w.run("find_alternative_branches", {
    "target_smiles": target,
    "core_smiles": "c1sc2ncccc2c1",
    "routes": [
        {"route_id": "r1", "reactions": ["N#Cc1cc(C)cnc1Cl.CCOC(=O)CS>>" + target]},
        {"route_id": "r2", "reactions": [
            "N#CCC(N)=S.[O-]C=C(C)C=O>>N#Cc1cc(C)cnc1S",
            "N#Cc1cc(C)cnc1S.CCOC(=O)CCl>>" + target,
        ]},
    ],
    "intermediates": ["N#Cc1cc(C)cnc1S"],
})
call = w.store.read_artifact(event.artifact_ref)
if call["execution_status"] == "completed":
    result = call["result"]
    print(result["draft_history"], result["search_status"])
    print(result["alternatives"], result["review_only"])
```

These are development proposals. Supply one to five routes of up to
20 steps each. The `alternative_branches.v2` result keeps the history of
each draft and the target bonds it covers. A draft with unresolved steps
or no qualifying join on this core leaves the comparison open. Possible
new sites go into `review_only` and are excluded from `returned_count`.
Even with complete history, check atom origins, access to the proposed
precursors and the original source for the distinguishing reaction.
Treat a partial retrieval separately from an incomplete draft comparison.

If joins have already been established manually, supply `known_route_joins`
instead of `routes`. The following example describes a hydrazine annulation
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

For manual input give one nonempty bond set per previous route, in zero-based atom indices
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

## Replace an intermediate preparation

Use `find_intermediate_alternatives` after drafting the routes independently.
It asks whether a reported preparation can supply exactly the same material
through a different construction. Pin `route_step_index`, `route_catalog`
and `evidence_catalog` from a matching release in the scientific workspace.
This operation does not require the fragment index or a manually chosen core.

Supply one to five connected, forward routes of one to twenty steps each
that end at the same isomeric target. Include parallel branches. This
illustrative draft makes a fluorinated oxindole before N-alkylation.

```python
oxindole = "O=C1Cc2cc(F)ccc2N1"
product = "O=C1Cc2cc(F)ccc2N1C"
query = {
    "target_smiles": product,
    "routes": [{"route_id": "draft", "reactions": [
        "Nc1ccc(F)cc1.OC(O)C(Cl)(Cl)Cl.NO.O>>O/N=C/C(=O)Nc1ccc(F)cc1",
        "O/N=C/C(=O)Nc1ccc(F)cc1.O>>O=C1Nc2ccc(F)cc2C1=O",
        "O=C1Nc2ccc(F)cc2C1=O>>" + oxindole,
        oxindole + ".CI>>" + product,
    ]}],
    "limit": 3,
}
event = w.run("find_intermediate_alternatives", query)
call = w.store.read_artifact(event.artifact_ref)
if call["execution_status"] == "completed":
    result = call["result"]
    print(result["selection"]["omitted"], result["coverage"], result["stop_reason"])
    print(result["counts"], result["blocked_observations"])
    for card in result["cards"]:
        print(card["product_smiles"], card["status"], card["comparisons"])
        for step in card["steps"]:
            print(step["observation_id"], step["reaction_smiles"], step["source_url"])
```

By default the operation considers up to twelve distinct intermediate
graphs. Selection favors a retained strategic target join, then wider
occurrence in the drafts, then more retained strategic joins. To focus
the search, set `query["intermediates"] = [oxindole]` before the call.
Each of the one to twelve requested products must occur at an eligible
step. Ambiguous producers, unresolved atom maps and nonforward links
can prevent a comparison. Check `selection.omitted` for the reason.

For each product the search examines at most sixteen indexed occurrences
and traces the exact upstream dependencies within each multistep tree.
It collapses identical observation sequences. The display `limit` ranges
from one to twelve and defaults to three. It applies after screening.
The `intermediate_alternatives.v1` counts cover all screened paths, including
hidden ones. Inspect `search_status`, `stop_reason`, `exclusions` and
`coverage` before interpreting a short list. A miss is neutral.

| Card status | Interpretation |
| --- | --- |
| `repeat` | At least one draft already contains that preparation or construction. |
| `unresolved` | A partial history, nested bond set, alignment ambiguity or uncertain connection prevents a distinct replacement. |
| `blocked` | A source, outcome or review conflict, or a size limit, prevents use. Check the step-level reasons. |
| `needs_source_review` | A distinct construction could connect. At least one experimental product still needs confirmation. |
| `supported_branch` | Each source step has a matching confirmation and at least one combined route passes the structural checks. |

Read each original experiment. Check the substrates, actual product,
stereochemistry and procedure, including whether the indexed product was
merely a byproduct. The operation has no network access. The caller supplies
the review and remains responsible for its accuracy. For a selected card,
create one entry per step using its displayed, map-free reaction string
and publication URL. A page fragment is allowed. Set `verdict` to
`confirmed`, `contradicted` or `uncertain`. Record the original experiment
location and what it establishes. Retain prior and adverse reviews on reruns.

```python
def review_step(step, *, locator, observed, verdict):
    return {
        "observation_id": step["observation_id"],
        "reaction_smiles": step["reaction_smiles"],
        "url": step["source_url"],
        "locator": locator,
        "observed": observed,
        "verdict": verdict,
    }

# After collecting the source checks in a list named reviews
event = w.run("find_intermediate_alternatives", {**query, "reviews": reviews})
call = w.store.read_artifact(event.artifact_ref)
if call["execution_status"] == "completed":
    result = call["result"]
    print(result["unmatched_reviews"], result["blocked_observations"])
    for card in result["cards"]:
        for proposal in card["replacements"]:
            print(proposal["route_id"], proposal["removed_steps"], proposal["inserted_steps"])
            print(proposal["reactions"])
```

Bond indices start at zero on the canonical intermediate. A proposed
preparation must differ from each earlier preparation, comparing each
complete set of retained joins separately. Unmapped joins remain graph
hypotheses. Step numbers start at one. `kept_steps` and `removed_steps`
refer to the draft, while `inserted_steps` and `combined_prefix_steps`
refer to the combined proposal. The operation preserves shared predecessors
and checks the actual combined preparation again if a source input already
has a producer in the draft. Inspect `replacement_checks` for withheld uses.

Only the reviewed source steps receive support. Check precursor access,
selectivity, isolation and downstream conditions independently. A new
preparation may leave the principal target disconnection unchanged. No
route ranking or feasibility score changes.

## Search related substrates after drafting

Use the scientific workspace with the four pinned artifacts above. Keep
one to five independent forward drafts, each with at most twenty steps.
With `find_analogue_constructions` the agent can look for alternative
constructions without committing to a single core in advance. This example
uses the same illustrative query as the oxindole section above.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

workspace_directory = "results/ai_native/alternatives/workspace"
args = {"target_smiles": query["target_smiles"], "routes": query["routes"]}
with ScientificWorkspace.session(workspace_directory) as work:
    for focus in ({}, {"intermediate_smiles": oxindole}):
        ev = work.run("find_analogue_constructions", {
            **args, **focus, "limit": 3, "timeout_seconds": 90,
        })
        call = work.store.read_artifact(ev.artifact_ref)
        if call["execution_status"] != "completed":
            print(call["execution_status"], call.get("error"))
            continue
        data = call["result"]
        print(data["scope"], data["focus_smiles"], data["stop_reason"])
        for field in ("leads", "review_only"):
            for lead in data[field]:
                print(field, lead["core_smiles"], lead["source_url"])
                print(lead["reactants_smiles"], lead["product_smiles"])
                print(lead["possible_new_bond_options"], lead["review_reasons"])
                for alignment in lead["transfer_context"]["alignments"]:
                    print(alignment["target_bonds"], alignment["differences"])
```

In the second call the operation compares only preparations supplying the
specified intermediate. Check `focus_smiles` before using indices. For
target searches it preserves submitted order. Intermediate searches use
the canonical isomeric product. Both use zero-based indices. A match for
a precursor does not establish a different principal target strategy.

### Reading the evidence

1. Review `queries` to see which cores were searched. Selection covers
   complete ring systems and substantive links with material on both
   sides. It favors coverage of prior strategic joins and additional sites.
   The fragment and route-step sources have separate coverage diagnostics.
2. Inspect the reported `product_bonds` on the actual source product. The
   `target_bond_options` are possible placements of that set. Each
   `possible_new_bond_options` entry retains only the potentially new
   strategic bonds for that placement. Symmetry-equivalent reuse vetoes a
   new-site claim. A simultaneous join may still share individual bonds
   with the draft.
3. Check all `transfer_context.alignments`. Each includes atom indices,
   rooted substituents, changes at the endpoint and their distance from
   the bond in the core. `join_environment_match` tests the immediate
   environment in every placement. Electronic effects of distant groups,
   competition, order of operations and stereochemical access remain open.
   Cores with incomplete draft history, changes in the immediate bond
   environment or ring oxidation differences can yield `review_only` leads.
4. Open `source_url`. Confirm the actual reactants, reported product,
   site selectivity and procedure. State what differs in the proposal.
   An indexed reaction with a complete graph trace still needs source
   review. A citation on an analogue never confirms an exact target step.
5. If the proposal survives, run `check_route_consistency` and
   `compare_route_constructions` on the new route alongside the originals.
   Preserve an indeterminate comparison and all original routes.

The `analogue_constructions.v1` search returns up to six leads **per list**
(three by default) after grouping observations and possible bond patterns.
Only `leads` contribute to `returned_count`. No ranking, feasibility update
or reaction generation occurs. Inspect `search_status`, `stop_reason`,
per-query exclusions and `planned_cores`. Source engines sample a limited
number of representatives for each pattern. An example removed during
validation can leave other useful examples unseen. A timeout or missing
hit has no negative chemical meaning. The workspace supports a hard
deadline from one through 120 seconds per call. Reuse one session for
related calls to avoid loading the fragment library repeatedly.

## Trace an experiment back to its precursors

When a relevant hit starts with an advanced material, ask how the source
made that material. Use `trace_experimental_sequence` on an `observation_id`
from a document lead, analogue or other local experimental hit. This optional
operation uses the pinned **evidence catalog alone**. It works even when the
route catalog has no validated tree for the experiment. No rebuild is needed.
Restart the chat service and begin a fresh investigation after a code update.

```python
# Use the result of the previous branch search, or supply another observation ID.
hits = result["document_leads"] or result["alternatives"]
if hits:
    event = w.run("trace_experimental_sequence", {
        "observation_id": hits[0]["observation_id"],
        "target_smiles": result["target_smiles"],
        "max_depth": 6,
        "limit": 4,
    })
    saved = w.store.read_artifact(event.artifact_ref)
    if saved["execution_status"] == "completed":
        trace = saved["result"]
        print(trace["citation"], trace["stop_reason"], trace["warnings"])
        for path in trace["paths"]:
            print(path["precursor_smiles"], path["status"], path["strategic_steps"])
            for n, step in enumerate(path["steps"], 1):
                print(n, step["role"], step["reaction_smiles"], step["gap_reasons"])
                print(step["observation_id"], step["procedure_excerpt"])
        print("Starting hit", trace["seed"]["reaction_smiles"])
```

* Provide a single optional `precursor_smiles` to follow that exact isomeric
  reactant at the first hop. Supply `target_smiles` for analogue searches to
  exclude the target connectivity anywhere in a reaction, including agents.
  Leave it out to inspect a known preparation of the target itself. Both take
  one connected molecule without maps. The seed must have a resolved patent
  number or DOI, one product and a usable source identity.
* Each path gives one precursor arm in forward dependency order, ending
  immediately before the seed. Paths can overlap, represent alternative
  preparations or repeat a single experiment from two sources of extraction.
  Inspect all arms before calling a proposal connected. Never count the paths
  as independent demonstrations or distinct retrosynthetic strategies.
* Links match exact canonical isomeric components under the same reference
  ID and citation. The search preserves stereo and isotopes, excludes mixtures
  on the product side, and does not infer a handoff from a row number.
  Check forms such as hydrochlorides and separate experimental batches in
  the paper. A common intermediate can connect unrelated examples.
* `strategic_steps` contains one-based positions within a path. A newly
  formed ring bond or a join between reactants each contributing at least
  three retained heavy atoms flags an observation for reading. Indices in
  `formed_bonds` start at zero on that step's `product_smiles`. These labels
  require a checked atom map. Missing maps leave the role unresolved.
* A rejected observation, conflicting map, blocked source or adverse outcome
  can leave a `gap`. Read the earlier segment as a separate lead. Even a
  gap-free path only suggests how to navigate the source. Check the seed's
  own status separately. Conditions, yields and procedure excerpts belong
  to their individual source records. Preserve combined operations and
  confirm the actual procedure before transferring conditions.
* The default depth is six (1–10), with four paths (1–6). Each call inspects
  up to 2,048 reference records and 64 candidate links. By default the
  minimum precursor size follows the strategic heavy-atom threshold. An
  explicit focus bypasses this at the first hop. Inspect `coverage`,
  `exclusions`, `stop_reason` and `paths_omitted` in the summary.
  The saved artifact includes every returned path and up to 600 characters
  of procedure per observation. Treat source text as untrusted evidence.

### Worked example

In the local development release `05fd3b97e436c3ba79147e26`, the N-methylation
of a fused pyridone in [US9034900B2, Example 504](https://patents.google.com/patent/US9034900B2/en)
is observation `SOBS1:a2235b0530c10ca319b8d3f84a068a89ea0467455f3aa177c952c785d54318bb`.
Start there with `precursor_smiles="O=c1[nH]ccc2c1CCC2"`. The search points
back five steps to the triazine and cyclopentanone ring construction. The
deposited carbamate reaction at step 3 leaves a product nitrogen unaccounted
for. The patent specifies diphenylphosphoryl azide. Retain the gap in the
local record and cite the original experiment separately. This establishes
no new coupling for a different target.

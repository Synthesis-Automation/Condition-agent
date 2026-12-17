# Experiment A · Finding how a scaffold was built

The question is whether one optional search improves the first construction an
agent would try. The reference agent already has its training, Python, RDKit and
live web search. Both agents may keep their initial idea, switch strategies or
abstain. Each gets the same target, one attempt, the same time limit and room for
one or two forward steps. This tests a pivotal decision within retrosynthesis.
It does not measure success at planning a complete route from verified stock.

## Look up a core

In an existing [scientific investigation](readme.md) with a pinned
`fragment_index`, try the following. Substitute the path of that investigation.
A session reuses the loaded RDKit index for subsequent queries.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

with ScientificWorkspace.session("results/ai_native/my_investigation") as w:
    event = w.run("find_scaffold_constructions", {
        "target_smiles": "CCOC(=O)c1sc(-c2ccc(F)c(OC)c2)nc1C",
        "core_smiles": "CCOC(=O)c1sc(-c2ccccc2)nc1C",
    })
    call = w.store.read_artifact(event.artifact_ref)
    if call["execution_status"] != "completed":
        print(call["error"])
    else:
        result = call["result"]
        print(result["search_status"], result["stop_reason"], result["warnings"])
        print(result["target_smiles"], result["relationship_counts"])
        for card in result["constructions"]:
            print(card["reactants_smiles"], ">>", card["product_smiles"])
            print(card["product_bonds"], card["target_bond_options"])
            print(card["citation"], card["observation_id"], card["warnings"])
```

Choose a connected SMILES that preserves the ring system. Add nearby handles
or substituents if a very common core produces a partial sample. A core that does
not match the target is an input problem. The operation never relaxes it silently.
Workspace options include `limit` from 1 to 10 (default 5) and
`timeout_seconds` from 1 to 30 (default 30).

- Each card represents a distinct pattern of formed bonds. Only internal joins
  supported by validated supplied mapping and resolved embeddings qualify.
  Unchanged cores can contribute to `carried_through` counts. Counts describe
  overlapping observations in the searched sample, before filtering.
- Read zero-based bond endpoints against the **returned** canonical SMILES.
  `product_bonds` describes the source product. Each entry in
  `target_bond_options` is one possible placement of the whole set of joins.
  Symmetry can leave more than one possibility.
- The representative favors an identical product component, then a known
  reference, then whole-product RDKit path fingerprint similarity. A close
  analogue may still differ at a decisive reactive site. Check that the source
  actually supports the proposed substrates, selectivity and conditions.
  Admission cautions and missing yields remain visible. Distinct reference IDs
  may still belong to one patent family.
- A partial result, a timeout and an empty result are different outcomes.
  None establishes that no precedent exists. For adjacent steps and conditions,
  follow up using the normal [scientific workspace](readme.md).

## Reproduce the comparison

Run from the repository root with the active processed release available.
The runner checks the fragment index and its evidence catalog against the release
manifest. The optional live mode needs a signed-in native Codex CLI supporting
ephemeral sessions, Python with RDKit on the sandbox PATH, live web search and
the MCP Python SDK (`mcp>=1.16,<2`). The SDK is required only for live trials.

```powershell
python -m examples.ai_native.scaffold_agent_comparison probe scaffold_probe_new
python -m examples.ai_native.scaffold_agent_comparison live scaffold_live_new --timeout 180 --workers 2
python -m examples.ai_native.scaffold_diagnostics results/ai_native/scaffold_live_new
```

The first command measures retrieval on ten preselected cores without using an
agent. The second uses model and web resources for 20 separate turns. For a
one-pair smoke test add `--count 1`. Set `--model` to pin the requested model.
Without it the runtime inherits the configured model. Use a fresh name per run.
The third command regenerates diagnostics from a finished experiment.
Run probes and live comparisons separately. Each simultaneous search can need
several GB of memory during index loading. The runner finishes one pair before
starting the next. With two workers the agents within that pair run concurrently.

The [panel](../../examples/ai_native/scaffold_agent_cases.json) spans common
heterocycles, regioselectivity, stereochemistry, less familiar heterocycles and
alternative strategies. The agent sees only the target. The author-selected probe
is held out of the prompt. It supplies neither the answer nor a required
disconnection. Cases are development examples and may be present in the model's
training or in public sources.

Each arm runs in a new temporary directory outside the checkout. The runner
disables inherited MCP servers, memory, plugins and repository guidance, removes
the checkout from PYTHONPATH and keeps ordinary shell execution. Only the assisted
agent receives a read-only scaffold server that records its scientific calls.
Limits on reading other local files rely in part on the prompt. Audit shell logs
for violations. This setup cannot guarantee filesystem isolation, fixed web
results or the effective provider model.

## Decide whether to retain the tool

Give an independent chemist **only** the `review/` folder. Randomized left and
right labels and masked tool names reduce clues. Source style can reveal the arm.
Retain `review_key.json`, `design.json`, the runtime logs and the scientific
records with the coordinator. Work on a copy of `form.csv`. After independent
review and resolution of disagreements, score the reconciled copy.

```powershell
python -m examples.ai_native.scaffold_review results/ai_native/scaffold_live_new --form adjudicated.csv
```

A pass requires timely delivery, a construction the chemist would try, verified
support and no critical misattribution. Both can pass or both can fail.
Unresolved reviews keep the estimate pending. Missed deliveries remain in the
denominator. Report both passed, assisted only, baseline only and neither. The
net gain per 100 assigned pairs is 100 times the difference between the two
exclusive pass counts divided by all assigned pairs.

Use `diagnostics.json` to investigate delivery, per-query failures, exposure to
exact products, reported token use, elapsed time and repeated patent identifiers.
Identical reactant and product graphs can hide different conditions or reasoning.
A repeated patent identifier cannot show whether the agent understood a source,
changed its decision or found stronger evidence. Compare both articles or patent
examples and the proposed transfers before interpreting that difference. Token
counts are usage proxies. The runner has no billing information.

The pilot is exploratory. Preserve this panel for development, keep a separate
untouched set, and follow the [independent release gates](../new/type_agnostic_reaction_recommendation_implementation.md).

## Initial development run on 17 December 2026

The [local report](../../results/ai_native/scaffold_a_live_20261217/REPORT.md)
records the first live comparison on release `05fd3b97e436c3ba79147e26`.
All 20 answers arrived within 180 seconds. Both arms used the web on every target.
The optional tool was invoked for all ten targets and returned examples for
seven. Nine pairs proposed identical reactants and products after RDKit
normalization. In the remaining pair both agents proposed the same ring-forming
strategy with different precursors. Median time rose from 60.5 to 101.7 seconds.

The strongest signal was more specific supporting evidence. For the thiazole
case, the baseline cited [a para-trifluoromethyl analogue](https://patents.google.com/patent/US20190147147A1/en).
The assisted answer cited [Examples 49(a) and 64(a)](https://patents.google.com/patent/US7696223B2/en),
covering the target's fluoro and methoxy substituents separately. Both agents
proposed the same cyclization. Independent acceptance remains pending.

The original run allowed four concurrent agents and a configurable result
limit in MCP. Of 17 calls, five timed out and three requested too many results.
The first pair overlapped a competing offline query and later pairs shared the
workstation with the test suite. The current agent-facing interface takes only
the two SMILES arguments, caps output at five patterns and avoids concurrent
index loads across pairs. The original measurements describe the first version.

In a subsequent check, all ten first queries completed with the two-argument
interface and sequential cold starts. Nine returned constructions. Repeating
them in one session after a separate index load produced identical scientific
results with a median operation time of 2.34 seconds versus 23.84 seconds for
cold calls. These [local timings](../../results/ai_native/scaffold_a_transport_20261217/warm.json)
exclude agent reasoning and web access. The paired live screen has not been
rerun with the changes.

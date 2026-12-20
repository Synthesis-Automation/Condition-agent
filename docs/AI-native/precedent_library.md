# Shared reaction precedents in Python

Use `db = w.precedents()` to ask what was reported, which atom changed and
where an intermediate appeared next. The same observation ID can come from
a condition search, a fragment match or a route. The observation retains its
own evidence. A search match describes a relationship to a particular query.

Start with `page = db.find_molecule(smiles)` and `print(page.preview())`.
The default view uses one-based row numbers and short source labels for
long corpus IDs. Repeated matches to one observation are marked. Source
labels are local to the current selection. After filtering, look up IDs
in the new view. Use `page.get(id).observation_id` and
`page.get(id).reference_id` for joins, or print
`page.preview(columns=["observation_id", "reference_id"])`. The same
convention applies to the observation batch returned by `page.observations()`.

Use `page.get(id).details` to read one match. Accessing `.observation`
requests the source report. If you have a condition search already, reuse
`db.from_search(pool)` or `q.review(pool)`. A new
`db.find_transformation(reaction_smiles, analogues=True)` starts a new search.

Keep `page.artifact_ref` for the query. A collection of source reports can span
several batches. If `reports = page.observations()`, keep `reports.artifact_refs`
and check `reports.missing_ids`. An individual report has its own `artifact_ref`.
Use `w.preview(ref)` to revisit a saved page or batch.

The default preview for a saved `get_routes` call shows only memberships
linked to one observation. Check the header for omitted memberships and
missing or unresolved routes. Inspect the saved call to review those gaps.

Pass a saved observation to [`w.materials().check_recipe(obs)`](materials.md#check-a-reported-recipe)
to check reported ingredients against local and supplier records. For its
reactant structures use `w.materials().check_many(obs.reactants)`.

[Initialize a local investigation](readme.md#start-an-investigation) with the
processed dataset first. Use a fresh investigation after a scientific code
change. The workspace pins the evidence, fragment, condition, shared-core and
route catalogs available in that release. A structure-only workspace supports
local graph analysis and individual bond checks.

## Follow one intermediate

This example uses a previously studied heteroaryl C–N coupling. It looks for
a specific product, inspects the bond that formed, then follows the retained
aryl chloride into the next step when the route catalog can link it.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace

work = "results/ai_native/my_investigation"
product = "COc1ncc(Cl)cc1Nc1ccnc(C)n1"
halide = "COc1ncc(Cl)cc1Br"

with ScientificWorkspace.session(work) as w:
    db = w.precedents()
    occurrences = db.find_molecule(product, side="product")
    print(occurrences.status, occurrences.next_offset)

    # Optional for repeated fragment searches. Exact lookup above needs no warmup.
    ready = db.prepare()
    print(ready["status"], ready["execution"]["worker_elapsed_seconds"])

    formed = db.find_bond_formation(product, (8, 9), limit=10)
    broken = db.find_bond_cleavage(halide, (8, 9), limit=10)
    retained = db.find_preserved_site(halide, (5, 6), limit=10)

    for page in (formed, broken, retained):
        print(page.status, page.truncated, page.metadata.get("bond_focus"))

    # Require all three observations of bond fate in the same source record.
    broken_ids = {h.observation_id for h in broken if h.bond_evidence == "broken"}
    retained_ids = {h.observation_id for h in retained if h.bond_evidence == "preserved"}
    matched = formed.filter(
        lambda h: h.bond_evidence == "formed"
        and h.observation_id in broken_ids & retained_ids
    )
    observations = matched.observations()
    print(observations.missing_ids)
    for obs in observations:
        print(obs.observation_id, obs.condition_status, obs.outcome_status)
        print(obs.yield_pct, obs.measurement_bases, obs.source_transfer_blocked)
        print(obs.source, obs.procedure)
        next_steps = obs.downstream()
        print(next_steps.status, next_steps.warnings)
        for link in next_steps:
            print(link.route_id, link.status, link.observation_id)
            if link.observation is not None:
                print(link.observation.graph.edits)
```

The intersection concerns **the returned pages**. A page may omit other
observations. Its `truncated` flag includes search caps, offset pages and
results omitted from display. A completed scan can still return a short
page. Check the focus counts, `stop_reason`, scope and original match
embeddings in `hit.details["matches"]`. For substrates with repeated motifs,
check that the witnesses point to the intended sites. Matching the same
observation ID alone cannot distinguish equivalent or competing embeddings.

## Let RDKit decide which analogues to inspect

Here the agent asks a narrower question than “is a ring nitrogen nearby?”
It requires a neutral primary amine on a pyridine substructure and checks
that the matched amino nitrogen is an edited atom on the corresponding
reactant. A matching group on a spectator cannot satisfy this predicate.
The pattern also allows substituted or fused analogues.

```python
from chem_coworker.scientific_workspace import ScientificWorkspace
from reactive_taxonomy.chemistry.smarts_cache import compile_smarts

work = "results/ai_native/my_investigation"
rxn = "N#Cc1cc(Cl)ccc1Br.Nc1ccccn1>>N#Cc1cc(Cl)ccc1Nc1ccccn1"
AMINOPYRIDINE = "[NH2;X3;+0]-[c]1[c][c][c][c][n;+0]1"

with ScientificWorkspace.session(work) as w:
    db = w.precedents()
    query = w.conditions(rxn)
    amine, = (p for p in query.graph.partners if p.smiles == "Nc1ccccn1")
    pattern = compile_smarts(AMINOPYRIDINE, validate=True)
    pool = query.search(candidate_limit=128)

    def has_edited_amine(hit):
        partner = hit.graph.partner_for(amine)
        if partner is None:
            return False
        return any(
            match[0] in partner.atom_indices
            for match in partner.mol().GetSubstructMatches(pattern)
        )

    unresolved = pool.filter(lambda h: h.graph.partner_for(amine) is None)
    selected = pool.filter(has_edited_amine)
    print(pool.candidate_truncated, len(selected), len(unresolved))

    # Only the selected observations need full source records.
    rows = db.from_search(selected).observations()
    print(rows.counts(lambda o: o.outcome_status))
    for ref, group in rows.group_by(lambda o: o.reference_id).items():
        print(ref, len(group))
    table = rows.rows()  # suitable for pandas.DataFrame(table)
```

The more general [partner-feature comparison](readme.md#search-by-a-missing-partner-feature)
remains available. Use `pool.where(feature)` for a registered feature and
`pool.filter(predicate)` for an arbitrary local question. Neither operation
reruns retrieval. The generic candidate bound still applies. Source graphs
are saved by `find_condition_precedents` contract version 2. A local subset
retains its parent artifact. Pass the subset itself to `from_search` to
preserve the selection. Passing its artifact reference alone reopens the
whole saved search. For reproducible custom analysis, [record the Python
script](readme.md#custom-analysis-and-persistent-notes) and the evidence IDs.

## Choose a starting point

| Scientific question | Python call | Evidence and scope |
|---|---|---|
| What changed in a submitted reaction? | `db.reaction(rxn)` | Local graph with original component order, edited atoms and warnings. |
| Did one particular bond change? | `db.bond_fate(rxn, "reactant", 0, (i, j))` | Recorded before/after evidence and uncertainty. |
| Where does a molecule appear? | `db.find_molecule(smiles, side="either", offset=0, limit=20)` | Exact component occurrences. Follow `next_offset` in the same pinned index. |
| Which preparations use these exact materials? | `db.find_transformation(rxn)` | Whole material graphs, including stereochemistry. Conditions can differ. |
| Which reactions share the reaction center? | `db.find_transformation(rxn, analogues=True, limit=128)` | Bounded shared-core leads, including unfavorable outcomes. |
| Where does a fragment occur? | `db.find_substructure(query, side="either")` | Matched embeddings. Substructure presence alone gives no bond history. |
| How was a bond formed or broken? | `db.find_bond_formation(product, bond)` or `db.find_bond_cleavage(reactant, bond)` | Query SMILES atom indices. Specify `target_smiles` for a smaller core within a larger structure. |
| What survived? | `db.find_preserved_site(query, bond, side="reactant")` | Requires correspondence and equal bond order. Check stereo separately. |
| What was reported? | `db.get_observation(oid)` or `db.get_observations(ids)` | Exact IDs. Batch reads deduplicate IDs in request order, with up to 100 per recorded call. |
| Which observations support this search? | `db.from_search(ref).observations()` | Reopens saved condition, molecule, fragment, synthesis or experiment results. Inspect `link_scope` for template and route membership records. |
| What else was in this publication? | `obs.related()` | Same reference only. Rejected records may be present. |
| What comes before or after this step? | `obs.upstream()` or `obs.downstream()` | Page by route. Connectivity is inferred. Only unambiguous graph-checked links carry a neighboring observation. |

### Interpret the evidence

- **Atom indices** are zero-based within the original SMILES component.
  Query atom indices belong to the query string. A new canonical SMILES can
  change atom order. Map numbers are local to a reaction. `component.mol()`
  returns a fresh RDKit molecule. `obs.products` and `obs.reactants` are tuples.
- **Bond evidence** records a specific bond. Inspect `status`, `before`,
  `after`, `observation_scope` and warnings. A leaving group disappearing from
  a main-product projection does not establish a byproduct. A preserved bond
  does not imply preservation of all stereochemistry or site selectivity.
  Fragment searches use validated supplied mappings. Unresolved leads can remain
  in results. Use the individual graph checker for a particular reaction.
- **Conditions and measurements** belong to the source substrate. Check
  `obs.recipe`, `obs.condition_status`, `obs.report.components`,
  `obs.report.stages`, `obs.report.missing_fields` and `obs.outcomes`.
  `obs.report` may be absent when source material graphs disagree. An indexed
  recipe can still have unresolved details. Keep target-specific zeroes,
  missing assays and blocked records distinct. Use the established recipe
  compatibility and recommendation operations before proposing a transfer.
- **Provenance** includes `obs.catalog_id`, `obs.observation_id`,
  `obs.reference_id` and `obs.artifact_ref`. Multiple observations can
  share a preparation or reference. `obs.procedure` contains only text
  attributed to that report. A source link alone cannot verify a claim.
- **Limits** apply to every search. Check `page.status`, `page.truncated`,
  `page.metadata`, `rows.missing_ids` and route warnings. Fragment searches
  return up to 10 hits with a 1–30 second deadline. Session preparation has a
  separate 1–120 second deadline. A timeout can leave a partial page. Supplemental
  observations without a bound route catalog return unavailable navigation.
  Search and inspection receipts can be opened via `w.call_summary(ref)`.

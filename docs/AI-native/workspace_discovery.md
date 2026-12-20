# How agents discover the scientific workspace

20 December 2026 · Interface audit and development checks

For [working examples](readme.md#start-with-one-question), use `w.help()`.
It returns the same short records as asking for `conditions`, `precedents`
and `materials` individually. It makes no scientific calls and does not
load the operation catalogue. Availability of the underlying indexes still
depends on the investigation. Use `w.capabilities()` to check availability.
Named help covers all public workspace methods and recorded operations.
The [paired interface pilot](compact_interface_pilot.md) describes the
current short views and how to request full identifiers and fields.

## One way to get started

| Question | First result | What to keep |
|---|---|---|
| Which conditions were reported for similar reactions? | `q = w.conditions(rxn)`, `pool = q.search()`, `review = q.review(pool)` | `review.artifact_ref` and original review row IDs |
| Which reactions used this compound? | `page = w.precedents().find_molecule(smiles)` | `page.artifact_ref` and observation IDs |
| What evidence exists for these starting materials? | `checks = w.materials().check_many(inputs)` | `checks.artifact_ref`, input order and resolved structures |

Print `result.preview()` and expand an interesting row with `result.get(id)`.
Use `help(result.get)` for the local convention. Use `w.preview(ref)` or
`w.call_summary(ref)` for a recorded call. Only `w.run_summary(name, arguments)`
of these three makes a new scientific call. The console accepts
`{"action":"help"}` and the CLI accepts `help WORKSPACE`. Supplying names
preserves the existing signatures, examples and operation-specific schemas.

When checking many reported experiments, a single search page has
`artifact_ref`, while the resulting `ObservationSet` has `artifact_refs`
because reads can span batches. Keep the references and check `missing_ids`.
An individual report exposes its original citation and source outcome.

## Which numbers can identify a report?

Displayed IDs start at one. Use zero-based offsets to page within the current
view. A search result's short source tag and position belong to the current
selection. They can change as soon as a predicate removes earlier rows.

```python
# The full pool has already been reviewed.
part = pool.filter(predicate)
selected = review.for_leads(part)
print(selected.preview(limit=3))
if selected:
    chosen = next(iter(selected))
    print(chosen.brief())
    packet = q.evidence(review.artifact_ref, [chosen.row_id])
```

In a replay of six development searches, 45 of 46 locally relevant leads
changed position when the pool was filtered before display. For one C–N
question, the first filtered lead was row 33 of the full review. This
illustrates a risk of citing the wrong record. It does not count mistakes
made by agents. The search preview marks the selection scope. Review rows
retain their original IDs through filtering, reordering and grouping. Use
full observation and reference IDs to join records from different calls.

## When method names overlap

The audit counted 83 public method declarations across nine modules, with
54 distinct names. These counts include restoration methods and exclude
properties. Many repeats give different result types the same vocabulary.
We retained existing methods with distinct behavior and simplified the first
examples. Scientific search, scoring, identity and recipe rules are unchanged.

| Need | Use | Distinction |
|---|---|---|
| A few source details | `row.brief()` | Source, ingredients, outcome and screen. Use `detailed=True` for the full context and warning codes |
| Custom local analysis | `row.fields()` | Full columns including raw identifiers |
| Counts and search limits | `review.summary()` | Summarizes the current selection |
| Counts by a chosen field | `review.counts(lambda row: row.screen)` | Takes a function that returns the key for each row |
| An attached experimental report | `obs.report` | Read the attribute directly. It can be absent |
| An interactive comparison | `review.groups(key)` | Reopens full groups. Each missing key stays separate |
| A Python dictionary | `review.group_by(key)` | Combines all `None` keys in one entry |
| A quick sample | `review.representatives(key)` | First row per key. Keeps each `None`. Can select adverse reports |
| Original source objects | `db.get_observations(ids)` | Python `help(db.get_observations)` describes this method. `w.help("get_observations")` describes a separate paged operation |
| An existing condition search | `db.from_search(pool)` | Reads matches. `q.review(pool)` checks the reports and recipes |
| Existing supplier evidence | `check.suppliers` | `m.find_suppliers(query)` performs another lookup |
| Chemical identity | `check.identity` | The material preview's registry column refers to commercial evidence in `check.commercial` |

For a few site-matched reports, compare them directly. A request for
distinct systems in a crowded selection can justify opening the optional
[alternatives guide](../../chem_coworker/scientific_workspace/task_playbooks/conditions_alternatives.md).
Rebuild labels when the selection changes. Retain every original report.

## What changed in the default instructions

- The workspace usage text fell from 4,088 to 3,288 tokens, then to 1,772.
  The optional conditions guide fell from 1,399 to 730. The three-example
  menu fell from 318 to 239 tokens when printed. Measurements use
  `o200k_base` on these resources alone.
  The scientific chat prompt also contains the operation catalogue, shared
  evidence rules, environment and answer requirements.
- Detailed ingredient grouping moved to a separate guide available on
  demand in investigations with current guidance. Previously recorded
  snapshots retain their earlier instructions.
- Exact transformation previews preserve the recorded assay basis, including
  measured zero yields. Route previews identify resolved memberships and
  disclose omitted memberships and unresolved or missing routes. Underlying
  source records and the set of linked observations are unchanged.

## What fresh agents discovered

Six fresh agents received a reaction, the scientific question, a workspace
import, an invitation to use help, a search budget and an answer format.
They received no sequence of calls. Each opened help, ran a single
128-candidate search and reviewed the full batch. All 16 submitted IDs
linked to the original evidence. Three agents also mentioned rows outside
their selections. Those reports were recovered separately. Include important
contrary evidence in the IDs you submit for export.

| Measure | Earlier instructions | Minimal instructions |
|---|---:|---:|
| At least one relevant local analogue | 6/6 | 6/6 |
| Also supplied a positive measured, resolved and screened report | 5/6 | 5/6 |
| Joint match on both partners' detailed environments | 0/6 | 0/6 |
| Distinct ingredient markers in those measured reports | 7/9 | 9/9 |
| Median elapsed time | 85 s | 133 s |
| Median command output for five complete pairs | 7,600 tokens | 11,065 tokens |

The agents found the entry points with fewer instructions. They still
spent time discovering methods and reading outputs. One interactive
session lacked a completed output record, so both versions of that question
were excluded only from the command-output comparison. The ingredient
measure used fixed, case-specific markers. A larger count does not establish
better chemical choices. These questions had been studied before, the
comparison used historical controls and no experimental outcomes were tested.

Two separate checks located an indexed preparation and reconciled a CAS
number with a starting-material structure. Both agents recovered from Python
mistakes around saved results. The [precedent](precedent_library.md) and
[material](materials.md) guides explain how to revisit them.

The local report, prompts, metrics and verification scripts are in
`results/ai_native/discovery_20261220/REPORT.md` on the study machine.

### A short prompt for crowded searches

> Keep full tables in Python. For a reacting site, see `help(pool.at_site)`
> and `help(review.for_leads)` before printing many rows.

Adding that hint in six new sessions reduced the median printed command
output to 8,483 tokens across the five comparable questions. One agent
printed at least 128 lines in one command, down from four. Relevant
coverage stayed at 6/6 and measured coverage at 5/6. The agents selected
eight of the nine strict markers. For one C–N coupling, a closer
ortho-nitrile comparison with unknown yield replaced a measured alternative.
The runtime input counter rose and there were four observed failed commands,
including two attempts to open row zero. The hint remains optional.
See `results/ai_native/discovery_hint_20261220/REPORT.md`.

# Which atoms actually reacted?

Start with `rows.at_site(query)` for a list of records. Use `rows.site_matches(query)`
when the answer depends on the atoms. Use `rows.site_coverage(query)` when
the denominator matters. None of these operations assigns a named family,
selects conditions or predicts success.

## Inspect one reported bond

Run this from the repository root with the 100,000-observation literature sample.

```python
from precedent_poc import Database

with Database("precedent_poc/data/scale/precedents.sqlite") as db:
    rows = db.reactions(reactant="C=Cc1cc(Cl)nnc1Cl")
    query = "[NH2:1].[c:2]Cl>>[N:1][c:2]"
    print(rows.site_coverage(query))
    for m in rows.site_matches(query):
        row = m.observation
        carbon = row.atom(m.reactant_atoms[1])
        print(row.ref, m.edit.evidence, [a.GetSymbol() for a in carbon.GetNeighbors()])
```

Both endpoint pairs follow the **reactant query order**, even if the stored
edit or product query is reversed. Query map labels identify endpoints within
one query. The graph supplies correspondence. Warnings remain on `row.graph.warnings`.
Keep the database open while iterating and use `m.observation.atom(ref)`
on the observation that owns the endpoint.

Stereo matching uses the same map-free chemistry as the component index.
Source map numbers alone can make two identical substituents appear
different. [The cutoff regression](tests/test_site_coverage.py) checks that
the 512-row direct search and the 513-row indexed search agree for this
case and for a genuine stereocenter. Source references retain their maps.

Recursive SMARTS can constrain the environment of either endpoint.
For example, `C[N;!$(N-C=O):2].[c:1]I>>[c:1]-[N:2]` excludes an incoming
nitrogen directly bonded to a carbonyl carbon. The outer labels orient
the edit. [Nested patterns](tests/test_recursive_sites.py) have their own
atom order. See the [literature checks](HARD_CONDITIONS.md#search-correction).

A single observation can contain several matched bonds. A symmetric query
can match both directions of one bond. Different embeddings of the same
oriented endpoints are collapsed. Count records with `len(rows.at_site(query))`.
Inspect a particular record in [Precedent Lab](web/README.md) by opening it
from the site search. The drawing highlights each physical bond once.

## Test whether two bonds share a nitrogen

These examples run against the [small offline fixture](tests/test_site_matches.py)
with `python -m pytest -q precedent_poc/tests/test_site_matches.py`.
The fixture supplies `db`. The first example includes two positive cases,
a reaction at bromine with chlorine elsewhere, an ambiguous correspondence
and an intramolecular closure.

```pycon
>>> ids = {"shared", "distinct", "wrong-site", "ambiguous", "intramolecular"}
>>> rows = db.reactions().filter(lambda row: row.observation_id in ids)
>>> aryl = "[NH2:1].[c:2]Cl>>[N:1][c:2]"
>>> vinyl = "[NH2:1].[CH2:2]=C>>[N:1][CH2:2]"
>>> audit = rows.site_coverage(aryl)
>>> def names(selection):
...     return sorted(row.observation_id for row in selection)
>>> names(audit.matched), names(audit.unmatched)
(['distinct', 'shared'], ['wrong-site'])
>>> names(audit.unresolved), names(audit.out_of_scope)
(['ambiguous'], ['intramolecular'])
>>> names(rows.at_site(aryl) & rows.at_site(vinyl))
['distinct', 'shared']
>>> def nitrogen_sites(pattern):
...     return {(m.observation.observation_id, m.reactant_atoms[0], m.product_atoms[0])
...             for m in rows.site_matches(pattern)}
>>> common = nitrogen_sites(aryl) & nitrogen_sites(vinyl)
>>> sorted(oid for oid, before, after in common)
['shared']

```

In `distinct`, two different amines both have nitrogen at atom index zero.
The component index separates them. In `shared`, checking the same nitrogen
on both sides supports ring formation. Further edits, product geometry and
the procedure can matter for transfer to a new substrate.

## What coverage measures

The audit scans the current selection on demand. Every input record
belongs to one of four selections. On literature sample `11c796d8c6f3`,
applying `aryl` above to **all** records gives the following counts.

| Selection | Records | Meaning |
| --- | ---: | --- |
| `matched` | 1,881 | A retained new bond between two inputs satisfies the motifs. |
| `unmatched` | 63,216 | Such a bond exists, but none satisfies the query. |
| `unresolved` | 29,435 | Graph resolution failed or remains ambiguous. Inspect the warnings. |
| `out_of_scope` | 5,468 | The resolved graph lacks a retained new bond between different inputs. |

A prior bond filter already discards unresolved graphs. An exact component
filter depends on indexable structures. Coverage cannot recover either
omission. Use `db.reactions()` for a full-sample audit. A zero match count
does not establish experimental failure.

## Development checks

A comparison against the [archived graph traversal](RETENTION.md) reproduced
the exact ID sets for 12 targets under two queries each. Across cases there
were 2,052 record hits for the broad queries and 1,990 for the narrower
queries. Both counts include repeated records across cases. Each set yielded
five more oriented matches than records.

Four fresh agent runs covered two new questions. Each had the same objective,
interface notes and sample. One run per question also received a four-step
procedure. We compared every record assignment with a separate direct
traversal of the same stored graph edits, then checked example citations,
stage counts and recorded identifiers against the source rows.

| Exact reactant and question | First site only | Second site only | Both | Neither, resolved | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2,4-Dichloropyrimidine, new C–N at C2 or C4 | 3 | 9 | 2 | 51 | 4 |
| 4-Aminophenol, new bond to a carbonyl carbon through N or O | 23 | 0 | 0 | 40 | 30 |

Both prompt styles reproduced every assignment. The eight requested examples
across the four runs came from five distinct records. All had verifiable
sample references and ingredient identifiers. The first
question includes a four-stage record with two new C–N bonds. The source
row alone does not establish reaction order. The second includes any
retained carbonyl, including carbamates. Its 30 unresolved records matter
when interpreting the zero for oxygen.

These small development trials support keeping guidance optional. They
cannot determine which prompt style is better, validate underlying atom
mapping independently or measure condition recommendation quality.
No full papers were checked in these trials.

## Reuse in retrosynthesis

The [optional example](checks/retro_evidence.py) finds a bond in the exact
reported product, excluding hits confined to a co-product. It passes the
two original input components to the existing [material library](../docs/AI-native/materials.md)
and retains a separate receipt. A bond is one part of a transformation.
Review the other edits before proposing a disconnection.

For Turkett et al., *J. Org. Chem.* **2020**, 85, 6123–6130
(`r82407.c5bb79ef07` in this sample), the graph infers correspondence and
flags partial provenance. The two exact inputs each had a supplier listing
dated 2026-08-02. Neither matched the local stock list. Neither current
orderability nor physical stock was verified.

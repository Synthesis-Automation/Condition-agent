# Find alternatives supported by reaction precedents

Use **HTE designer** in Precedent Lab. Look up **HATU**, choose **Design
HTE panel** and select **Reaction precedents**. Enter the complete reaction
below, including the product. Select **Find supported alternatives**.

```text
CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1
```

Well 1 is the reference. Open the evidence under each proposal to inspect the
reported components, reaction, source, original outcomes and warnings. Review
different activation chemistries with their original recipes. Changing an
activator may require different additives, base or stoichiometry. Exclude
unsuitable materials and export the remaining wells with their observation IDs.
By default each alternative requires a matching reaction. To explore less
supported materials, select **Fill open wells by general use**. The designer
keeps the existing wells and labels additional choices **General use only**.
Open their separate source record to inspect the other chemistry. Remaining
empty places mean the chosen filters found no further eligible options.

## Running locally

Use the [complete source build](EXPANSION.md#rebuild-locally) with Roche v2.1,
the full and expanded condition databases and the patent route database.
The first command is needed only when regenerating the demand extraction.
Run the last index build after publishing a new catalog or changing identity
decisions, source snapshots or graph and ranking definitions.

```powershell
python -m reagent_poc.demand
python -m reagent_poc.enrich build
python -m reagent_poc.reaction_index
python -m reagent_poc reaction-panel HATU --reaction-smiles 'CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1' --budget 4
python -m reagent_poc hte THF --objective frequency --budget 4 --published
```

The THF command with all supplier statuses allowed gave toluene (9,760
Roche wells), acetonitrile (6,996) and 1,4-dioxane (6,439). These counts
include wells without a matched readout.

To allow the optional fallback, add `--frequency-fallback` to
`reaction-panel`, pass `frequency_fallback=True` in Python or send
`"frequency_fallback": true` to the web API. The fallback uses distinct
source groups across the indexed reaction library. Roche well frequency is a
separate objective.

Use a new path with `--csv` to save a review sheet. The web API accepts
`POST /api/reagents/reaction-panel` using the same local session token as
the other reagent endpoints. In Python, including the Precedent Lab helper,
the result exposes the source records directly.

```python
from reagent_poc import reaction_panel

panel = reaction_panel("HATU", "CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1",
                       role="condensation_agent", budget=4)
for well in panel.wells:
    print(well.number, well.material.name, well.parents, well.cross_motif)
    for example in well.examples:
        print(example.corpus, example.reported.observation_id,
              example.exact_reaction, example.reported.outcomes)
```

## Catalyst structure review (v0.13)

We revisited the 20 most used resolved Roche catalysts without a usable
structure in the [v0.12 snapshot](COMPLETE_AUDIT.md). Seventeen now have
a unique, charge-balanced material graph with a formula check and a registry
round trip. The original names and supplier evidence remain available in
[identity_evidence.v1.jsonl](identity_evidence.v1.jsonl).

| Coverage on the same extraction | v0.12 | Updated |
| --- | ---: | ---: |
| Roche catalyst uses with identity, of 56,600 | 48,034 | 48,034 |
| Roche catalyst uses with usable structure | 24,897 (43.99%) | 42,948 (75.88%) |
| All uses with identity, of 6,542,556 | 4,912,382 | 4,912,392 |
| All uses with usable structure | 4,820,969 | 4,840,060 |
| Identifier groups with usable structure, of 49,720 | 8,023 | 8,049 |

The ten newly resolved uses came from copper(I) oxide. The fixed 300-material
panel retains 25 linked products and 181 structure matches. A graph match
alone confers no supplier approval or evidence of stock.

The [Pd-175](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-175)
and [Pd-173](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-173)
product specifications support the five-oxygen forms. The Pd-175 kit CAS
disagreement remains under review. Allylic complexes use a localized Pd–C
representation. Coordination and hapticity may be implicit. These graphs
describe material composition and connectivity, with no claim about solution
speciation, coordination geometry or catalytic activity.

Three drawings remain on hold.

- [Josiphos SL-J009-1 Pd G3](https://www.sigmaaldrich.com/US/en/product/aldrich/747130) lacks a verified encoding of both stereochemical elements.
- [R-BINAP Pd(allyl) chloride](https://matthey.com/products-and-markets/pgms-and-circularity/pgm-chemicals-and-catalysts/catalysts/pd-176) requires an unambiguous axial configuration.
- [Me3(OMe)tBuXPhos Pd G3](https://www.sigmaaldrich.com/US/en/product/aldrich/804193) has variable substituent positions in the supplier drawing.

Roche reports tBuBrettPhos, CataCXiumA and Josiphos SL-J009-1 together with
the corresponding preformed catalyst in 4,298 uses. The three new mappings
treat each complex as a single input. The Josiphos relationship is useful for
interpretation while the drawing stays excluded from HTE.

## What qualifies as a precedent (v0.14)

The private SQLite index uses literature, USPTO-Condition, CbyD and HiTEA.
The build retained **535,303 observations** and 1,378,396 material and
field associations across 1,679 substances. Literature contributed 114,646
observations, USPTO-Condition 338,894, CbyD 48,644 and HiTEA 33,119.
After removing 257,499 duplicate observation IDs, it excluded 86,908
unverified records, 63,535 multistage records and 8,865 records without
a resolved material in a usable field. It retains
accepted observations with resolved graphs, a resolved material and a usable
source field. Explicit multistage records and graph conflicts are excluded.
A missing stage count can still conceal a pooled recipe. Patent route agents
with unspecified roles remain available under **Reported uses**.

The catalog must resolve the entire typed identifier set. The registry and
screening rules must support the requested role. A reported field restricts
where we look for evidence and cannot prove what the material did in that
reaction. Ligand screens of preformed complexes require the same precursor.
Only a verified acid plus amine to amide edit can connect the supported
carbodiimide, phosphonium and guanidinium activation motifs. Ordinary Roche
screens retain their existing motif restrictions.

[Graph matching](../condition_recommender/reagent_analogs.py) checks the
complete edit pattern, partner anchors, first-shell environments and the
amide gate. Exact reactions additionally require matching canonical reactant
and product multisets, ignoring atom maps and input order. A radius-three
Morgan comparison at the edited partner atoms measures local similarity.
Remote functionality and competing sites still require review.

Each parent group contributes its best example per material. The grouping
key uses patent, notebook, route, reference or source record in that order.
Different source IDs can still describe related experiments. Ranking uses
the number of exact groups, then the number with similarity at least 0.50,
then the sum of local similarities and a stable ID tie-break. Near counts
can include exact groups. Up to three examples per material are checked
against the original records. No outcomes enter this ranking. The reference
can be unsupported. Every proposed alternative must have source evidence.

The optional fallback orders remaining eligible materials by the number
of distinct groups reporting each one in an allowed field across the index.
A stable substance ID resolves ties. Unseen materials are excluded. Fallback
wells have zero matching groups, no reaction examples and separate
`general_parents` and `general_example` fields. The CSV separates both kinds
of citations. All identity, precursor, sourcing and exclusion filters apply.

In the HATU example above, the three alternatives were HBTU (132 matching
groups), DCC (88) and BOP (34). All evidence for these three came from
analogues. DCC and BOP were flagged for changes in activation motif.
For a separate aryl bromide coupling the free XPhos panel yielded tBuXPhos,
triphenylphosphine and SPhos. Locking the precursor to XPhos Pd(crotyl)Cl
left only the reference in the strict panel.

## Ranking evaluation (v0.15)

**Frequency** ranks Roche candidates by training well count, falling back to
structural proximity when observed choices run out. **Balanced** remains the
default. The [five-fold replay](HTE.md) held out whole ELNs and used four
wells including a common reference. Across 207 solvent backgrounds in 56 ELNs,
Frequency included a best measured LC area in 87.36% of cases, Balanced in
82.76%, Performance in 82.64% and nearest structure in 69.50%. Each ELN
has equal weight. Only five base ELNs and one ligand ELN qualified.
The tested menu, missing readout labels and near absence of zero-area wells
limit extrapolation. These numbers measure retrospective recovery.


### Can the panel recover a reported material in another source group?

The answer depends on whether we allow suggestions with general-use evidence.
**The first three alternatives included the reported material in 5,910 of
6,874 cases (85.98%) with the optional fallback.** Frequency alone recovered
5,357 (77.93%). Strict matching recovered 4,817 (70.08%) and returned fewer
than three supported choices in 55.91% of cases. A strict search found at
least one alternative in 5,456 cases (79.37%). Missing positions count as
misses when the target was absent.

| Method | First choice | First three |
| --- | ---: | ---: |
| Closest structures to the fixed reference | 30.39% | 46.32% |
| Most common materials across training sources | 47.15% | 77.93% |
| Most source groups with matching edit and environment | 52.43% | 69.93% |
| Reaction precedents, strict | 53.23% | 70.08% |
| Reaction precedents, then general use | **61.97%** | **85.98%** |

| Reference | Alternatives in pool | Cases | Top three by frequency | Strict top three | With fallback |
| --- | ---: | ---: | ---: | ---: | ---: |
| HATU | 6 | 500 | 73.60% | 77.60% | 78.60% |
| THF | 43 | 1,740 | 53.85% | 63.62% | 73.22% |
| DIPEA | 13 | 1,534 | 83.38% | 73.66% | 89.70% |
| XPhos, free ligand | 48 | 1,563 | 79.08% | 69.03% | 85.09% |
| Potassium carbonate | 3 | 1,537 | 100% | 72.41% | 100% |

The carbonate pool has only three alternatives. Excluding it, the combined
method recovered 81.94% compared with 71.58% for frequency and 69.40% for
strict matching. Site similarity added just 0.15 percentage points to
strict top-three recovery over counting matched source groups. For HATU,
counting matched groups alone did better at 80.20%. The main benefit came
from filling gaps. The strict mode stays the default for users who need
reaction-specific evidence for every alternative.

**Protocol.** Five folds used the first ten hexadecimal digits of the SHA-256
of the serialized parent key modulo five. Each training partition also
excluded every canonical reaction in the held-out partition across sources.
A case required exactly one reported alternative from the eligible pool.
For each reference and fold we took at most one case per parent and 100
per corpus in hashed observation-ID order. HATU cases required a verified
acid and amine coupling and came from literature. We counted a hit when
the held-out material appeared in the first one or three alternatives.
The fixed reference was excluded from the alternatives. No yield or readout
value entered selection. The first fold motivated exposing the separate
fallback option. The other four folds with unchanged ranking rules recovered
86.26% with fallback versus 78.09% by frequency over 5,496 cases.

This is a development comparison of reported use within fixed candidate
pools. An observation can contribute to different reference tasks. The
sample is capped by corpus, and the registry already contains identities
from those sources. The protocol cannot establish how an untested
substitution will perform. Independent chemical review and the untouched
release evaluation remain open. Local scripts and aggregates are recorded
in `results/ai_native/reagent_v15` alongside the investigation.

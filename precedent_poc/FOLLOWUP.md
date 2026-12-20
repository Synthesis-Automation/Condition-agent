# Reaction-site retrieval and condition diversity

20 December 2026 · [Pilot API](README.md) · [Initial study](REPORT.md)

**Use direct site matching as an additional search option.** It recovered
every local hit in the exhaustive check. Most of the extra observations still
need their reaction stages checked. Keep the original data processing and
the production ranking unchanged while evaluating this interface.

## What changed

One Python call checks two reactant motifs against the same observed new
bond and its retained product endpoints. The labels in the query identify
atoms to follow. No named reaction or source atom numbering is required.

```python
from precedent_poc import Database

with Database() as db:
    literature = db.reactions(source="literature_reaction_dataset")
    hits = literature.at_site("[c:1]Cl.[NH2:2]c>>[c:1]-[NH:2]c")
    print(len(hits), hits.preview(1))
```

The preview includes the declared stage count. An unknown count remains
unknown. Use `row.atom(ref)` for custom neighborhood checks. A match can
involve inferred correspondence, extra bond changes or a later workup.
A match alone cannot assign a catalyst to a step.

## Did the search recover relevant chemistry?

The [six new hypothetical C–N questions](checks/cn_questions.json) were frozen
before measuring coverage. Two methods used identical local SMARTS criteria
at the reacting atoms and retained product bond. The strict comparison also
required exact, unique partner anchors and one aligned edit. Direct matching
examined both orientations of each supported intercomponent bond independently.

The public query returned exactly the same observation IDs as a separate
scan of all 50,000 graphs for each of the 16 questions. This checks access to
the stored chemistry. Both implementations depend on the same underlying
atom correspondences and motif definitions.

| New target | Strict | Direct | Literature | Single-stage literature | Extra nearby detail, any source |
| --- | ---: | ---: | ---: | ---: | ---: |
| C7 · Chloropyridine retaining Br and N-methylpiperazine | 11 | 13 | 9 | 8 | 2 |
| C8 · Dichloroquinazoline and ethynylfluoroaniline | 140 | 159 | 125 | 102 | 3 |
| C9 · Ortho-cyano aryl bromide and a lactam | 13 | 14 | 12 | 10 | 3 |
| C10 · Fluorinated aryl bromide and aminopyridine | 8 | 8 | 8 | 5 | 0 |
| C11 · Bromothiazole ester and a functionalized benzylamine | 0 | 0 | 0 | 0 | 0 |
| C12 · Bromo-iodoarene and difluoropiperidine | 9 | 10 | 10 | 7 | 0 |
| **Six new questions** | **181** | **204** | **164** | **132** | **8** |
| **All 16 questions** | **2,137** | **2,402** | **2,243** | **1,501** | **321** |

Literature and detail columns refer to direct matches. A detail requires a
prespecified neighboring group on the same reacting partner and product.
All eight new detail matches were on the amine side. None covered both sides.
C8 supplied 159 of 204 local matches. Across all 16 questions, only one hit
matched both detail motifs, on S3.

**The 23 additional C–N matches included 11 literature entries and 12 patent
entries.** Nine of those literature records pooled multiple stages. The one
additional detailed match was a patent. There was no increase in literature
hits with the frozen extra detail. Compare the [exhaustive counts](data/followup/reference.json)
with the [indexed result](data/followup/comparison.json).

**C11 illustrates a coverage gap.** The [diagnostic](data/followup/c11.json)
found 18 bromothiazole-motif inputs, 17 with resolved graphs. Even allowing any
nitrogen partner produced zero matches at the specified carbon. Neither exact
reactant was found in the index. This small sample cannot establish absence
in the full corpus. Leave this shortlist empty and broaden the corpus first.

## What the sources changed

All 11 additional literature records for the new C–N panel and all 13
additional literature records for C1, C3 and A3 were reviewed for stage
attribution. Source availability varied. The linked reviews distinguish
compound procedures, publication-level support, stored evidence and unknowns.

- [C7, C9 and C12](data/followup/c7_c9_c12.md) each yielded a traceable
  coupling step. In [Li et al., compound 13](https://doi.org/10.1021/acs.orglett.2c03368.s001),
  acidic deprotection follows the Pd/Xantphos coupling. The lactam ring size
  differs and precursor naming is inconsistent. The C7 and C12 examples
  leave bromide retention untested.
- Of [eight additional C8 matches](data/followup/c8_extra.md), a direct
  procedure and a procedure assigned by analogy concern different heterocycles.
  The four quinazoline examples from one paper remain unresolved.
- [C1 and C3](data/followup/cn_sources/review.md) yielded two verified
  analogue steps among six additional records. All five additional C1 entries
  involve other bond changes. In [Foutz et al., Scheme 1](https://vtechworks.lib.vt.edu/bitstreams/719df309-773a-48a0-8f38-96bd06b9097c/download),
  the coupling and deprotection use different bases and solvents.
- [All seven A3 literature hits](data/followup/amide_sources/README.md)
  were multistage. Two directly confirmed examples from the
  [Qi supplement, S10–S11 and S14](https://doi.org/10.1021/acs.jmedchem.9b00353.s001)
  give one EDCI/DMAP system in THF. The earlier thionyl chloride step is
  separate. Two further records have qualified support and three are unresolved.

## What to keep from four fresh agent trials

Each agent received a target and a goal of up to five materially different
literature systems. It had the README and the Python API. All 20 returned IDs
reopened to referenced literature observations. Atom correspondence was
inferred for all 20. The following judgments were made after retrieval and
source review. They are intentionally outside the deterministic library.

| Trial | Local / five | With extra detail | Single stage | Evidence to carry forward |
| --- | ---: | ---: | ---: | --- |
| [C1](data/followup/c1.json) | 4 | 1 | 4 | Two supported chloride-stage systems, a partially supported melt method, an unverified example and a bromide comparison |
| [C8](data/followup/c8.json) | 5 | 2 | 5 | One verified acetate example, one provisional alcohol group with three variants and one unresolved HCl assignment |
| [A3](data/followup/amide.json) | 1 | 0 | 2 | The closest selected match remains uncertain. Keep the independently reviewed Qi examples alongside it |
| [S3](data/followup/suzuki.json) | 5 | 5 | 5 | Three supported catalyst families, a PPh₃ precursor variant and a specialized milling lead |

**C1.** The [chloride review](data/followup/c1_sources.md) identifies
CuI with ligand L3 and a separate Co/Cu example. The latter has a
reaction-direction and yield discrepancy. No lead demonstrates the whole
target substitution pattern.

**C8.** The [source checks](data/followup/c8_sources.md) support potassium
acetate in THF/water on a related substrate. [Liu et al., SI S3, step 9](https://doi.org/10.1021/acs.jmedchem.9b02153.s001)
place Pd in neighboring steps. The alcohol-only records preserve useful
substrate differences, but the absence of listed additives proves little.

**A3.** DMTMM is present in the selected pooled record. Its assignment to
the relevant step could not be confirmed. The EDC/HOBt piperazine example
has a different acid. Neither record establishes selectivity in the presence
of the target's free alcohol. The verified Qi chemistry concerns morpholine.

**S3.** The [source review](data/followup/suzuki_sources.md) separates
dppf, dtbpf and PPh₃ systems. It keeps two Pd precursors with PPh₃ as
variants. The [micellar protocol, Table S1](https://doi.org/10.1021/acs.orglett.6b03817.s001)
requires attention to the surfactant recorded only in the local notes.
Preserve the earlier flow citation separately because it alone matched
both detailed motifs. Its operating mode limits transfer to batch chemistry.

On the three repeated questions the [ID audit](data/followup/trial_check.json)
found 10 of 15 local matches this round versus 9 of 15 previously, but 6
versus 7 hits with extra detail and 0 versus 1 matching both details.
The runs differ in agent, prompt wording and interface. There is no basis
for claiming that the new API improves recommendation quality. No experiments
were run and the panel is a development set.

## Reproduce the retrieval checks

Run from the repository root with the local pilot database available.

```powershell
python -m precedent_poc.checks.exhaustive
python -m precedent_poc.checks.site_access
python -m pytest -q precedent_poc/tests
```

The archive and raw IDs are local under `data/followup/`. The agent selections
and paper reviews are saved observations of this investigation. The replay
commands recompute the structural comparison only. Keep the site query and
compact stage field in the pilot. Evaluate a larger independent set of difficult
substrates before changing the production retrieval path.

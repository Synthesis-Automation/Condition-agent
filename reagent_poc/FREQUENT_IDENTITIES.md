# High-frequency chemical identities

## How to review the next batch

Open [Identity gaps](http://127.0.0.1:8017/#gaps) in Precedent Lab. To
focus on HTE catalysts, choose `roche-v2.1` and the Catalyst field.
[Coverage](http://127.0.0.1:8017/#coverage) shows all uses by source and
field, including charged fragments that the focused queue leaves out.

```powershell
python -m reagent_poc.enrich queue --kind gaps --scope roche-v2.1 --role Catalyst --limit 10
python -m reagent_poc lookup QPhos
python -m reagent_poc lookup HOPO --scope roche-v2.1
python -m reagent_poc lookup 'Pd(OAc)2' --mfcd MFCD00012453
```

The queue shows one representative group per task. It ranks the busiest
matching group by occurrences, then by distinct source parents and stable
ID. A parent can be a patent, publication or ELN. A plate can repeat a
condition in many wells. The count measures likely coverage impact and
says nothing about reaction success. A pending task can represent
uncertainty, conflicting evidence or a partially identified list.

1. Inspect the literal, original identifier types, examples and counts.
   Check the source structure and a primary reference before selecting an ID.
2. Reuse an existing substance ID. Store a general synonym or an exact MDL
   identifier in [the registry](../condition_registry/definitions/substances.v2.jsonl).
   Leave salts, hydrates, labeled isotopes and supported materials distinct.
   Store the rationale and reference URLs in [identity evidence](identity_evidence.v1.jsonl).
3. For shorthand defined by a specific study, use the local source-name
   review workflow or a documented [Roche definition](roche_labels.v1.json).
   Published labels are exact, scoped claims. A contradictory structure
   or a rejected mapping blocks selection. A precatalyst may contain a
   known donor even if a separate addition is unsupported.
4. After changing definitions, run `python -m reagent_poc.enrich build`
   against the existing demand artifact. The build preserves review history
   and the frozen panel. Restart the web process to reload definitions.
   Compare the same groups and check lost or changed matches as well as gains.

## What changed

- The [QPhos product](https://www.sigmaaldrich.com/US/en/product/aldrich/675784)
  identifies the ferrocenyl phosphine, CAS 312959-24-3. The old alias pointed
  to a different substance. [IPr](https://www.sigmaaldrich.com/US/en/product/aldrich/696196)
  and the [second-generation Grubbs catalyst](https://pmc.umicore.com/en/products/product-finder/grubbs-catalyst-m204)
  also have separate identities.
- [Roche supporting information](https://pubs.acs.org/doi/10.1021/acscentsci.5c02031)
  and commercial references distinguish donor labels from the corresponding
  precatalysts. For example, `IPENT Cl` in this study denotes a dichlorinated
  donor. It cannot establish the imidazolium chloride salt. Six source labels
  and thirteen additional complex–ligand relationships have explicit definitions.
- The [1,4-dioxane graph](https://webbook.nist.gov/cgi/cbook.cgi?ID=C123911&Units=SI)
  previously also identified dioxane-d8. Graphs missing the stated isotope,
  counterion, ligand or carrier were removed or corrected. The original held
  inputs remain in [graph checks](graph_checks.v1.json) to prevent reuse.
- HiTEA co-reported MDL numbers now contribute independent evidence.
  The registry gained 61 MDL aliases. A malformed number, a missing
  corroboration or a contradictory graph can still prevent a match.
  A match alone supplies no information about concentration, grade or stock.

## Replay on 26 December 2026

Compared with the [v0.2 baseline](EXPANSION.md), the same 8,337 groups
and 6,443,954 retained uses yielded 3,539 single-identity groups, up from
3,141. Single-identity coverage is the share of included occurrences
resolved to one registry ID. The source fields are reporting groups.
These results measure development coverage. Independent precision testing
and reaction-performance evaluation remain open.

| Source | Included uses | Before | After | Net additional single identities by use |
| --- | ---: | ---: | ---: | ---: |
| Full literature | 911,095 | 94.79% | 96.59% | 16,350 |
| Expanded conditions | 1,137,691 | 66.97% | 89.96% | 261,499 |
| Patent routes | 4,125,042 | 45.53% | 65.46% | 822,363 |
| Roche v2.1 | 270,126 | 88.27% | 93.73% | 14,757 |
| **Total** | **6,443,954** | **58.07%** | **75.37%** | **1,114,969** |

| Roche field | Included uses | Before | After | Additional resolved uses |
| --- | ---: | ---: | ---: | ---: |
| Catalyst | 56,600 | 73.20% | 84.87% | 6,603 |
| Ligand | 54,763 | 85.52% | 92.75% | 3,959 |
| Base | 61,978 | 95.10% | 96.76% | 1,030 |
| Solvent | 71,533 | 97.63% | 99.89% | 1,622 |
| Additive | 18,088 | 79.86% | 87.97% | 1,467 |
| Coupling reagent | 7,164 | 97.10% | 98.16% | 76 |

- Single identities rose from 3,742,062 to 4,857,031 uses. Fully identified
  component lists rose separately from 3,779 to 4,770. Of 71,854 uses
  carrying MDL claims, 30,903 resolved with the supplied evidence.
- Three previously resolved labels or graphs changed target. Thionyl
  chloride now maps to the unformulated substance
  (10,805 uses), trimethylamine to the free amine (226), and `IPENT Cl`
  to the Roche donor (1,183). Another 348 uses lost their previous match.
  An unspecified dibenzylideneacetone graph cannot establish trans,trans
  geometry (340). The name paraformaldehyde conflicts with a monomer
  graph (8). Explicit conflicts rose from 12,195 to 12,701 uses.
- Charged fragments account for 1,330,327 uses marked for whole-form
  review. The [follow-up investigation](SALT_RECOVERY.md) checks intact
  component evidence from original records. Arbitrarily pairing ions would produce false salts.
  Neutral source graphs can also describe components of a larger formulation.
  In particular, typed SMILES `Cl` denotes hydrogen chloride and cannot
  establish a solution strength or a separate HCl addition.
- On the same 300-material panel, supplier structure matches rose from 139
  to 170. Exact linked products remained at 25 materials. All 401 product
  proposals remained pending. The 1,027 supplier structure matches across
  all indexed materials are leads. Availability has not been checked.

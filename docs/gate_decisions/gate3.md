# Gate 3 Decision Record (`passed_maintainer_approved`, peripheral within band)

Preclinical hypothesis selection for Phase 6 wet-lab validation only. Not a medical or patient guidance decision. Primary record: `gates.gate3` in `data/curated/PROGRESS.json`.

| Field | Value |
| :--- | :--- |
| Gate | `gate3` (Oncology Safety & Synthesizability) |
| Status | `passed_maintainer_approved` |
| Confirmed CNS Pick (`TCGA-GBM`) | `vcan_05934` |
| Confirmed Peripheral Pick (`TCGA-PAAD` / `TCGA-BRCA`) | `vcan_00845` |
| Peripheral Cohort Disposition | `within_band_no_lock_carried_jointly` (`TCGA-PAAD`, `TCGA-BRCA` carried jointly) |
| Decided by | `jkbennitt (Jason Bennitt), maintainer` |
| Decision UTC | `2026-12-11T21:56:38Z` |
| GPR55 Scoring Weight | `0.0` (QSAR-disqualified; structural context only) |
| Dossier | `dossiers/gate3_oncology_safety_synthesizability.md` |
| Decision Package | `data/curated/g3d_gate3_decision_package.json` |

## Phase 6 Entry Wet-Lab Gates (Mandatory Before Biological/ICI Arms)

- CB2 functional polarity (cAMP inhibition + beta-arrestin2 recruitment vs WIN 55,212-2 and SR144528) mandatory before any TNBC/ICI combination arm (resolving vcan_00845 high_ici_blunting_caution=0.6964)
- Recombinant human CYP3A4/CYP2C9/CYP2C19 IC50 + MDCK-MDR1 (ABCB1) / Caco-2-BCRP (ABCG2) bidirectional BA/AB substrate efflux ratios to resolve out-of-domain in silico endpoints (vcan_05934: 2/5 OOD; vcan_00845: 3/5 OOD)

## Commercial Benchmark Controls (Parallel Phase 6 Comparators)

- Peripheral commercial parent benchmark: Sch-336 (CHEMBL180465, 33 named PubChem vendors) run in parallel with vcan_00845
- CNS literature CB2 reference benchmark (HU-308 / JWH-133 + SR144528 antagonist rescue) run in parallel with Tier 3 RDKit-verified vcan_05934

## Ranked Candidates Summary (`in_silico`)

| Overall Rank | Candidate | Context | C1 Pass | C2a | C2b | C3 Pass | Primary Score | Gate 3 Eligible |
| ---: | --- | --- | --- | ---: | ---: | --- | ---: | --- |
| 1 | `vcan_05934` | GBM | true | 0.585 | 0.573 | true | **76.23** | true |
| 2 | `vcan_00845` | PAAD/BRCA | true | 0.393 | 0.304 | true | **73.82** | true |
| 3 | `vcan_02660` | GBM | true | 0.597 | 0.645 | true | **71.00** | true |
| 4 | `vcan_01409` | GBM | false | 0.679 | 0.750 | true | **65.10** | false |
| 5 | `vcan_05456` | GBM | false | 0.728 | 0.478 | true | **62.21** | false |
| 6 | `vcan_04045` | PAAD/BRCA | false | 0.351 | 0.566 | true | **61.70** | false |
| 7 | `vcan_00624` | GBM | false | 0.670 | 0.478 | true | **61.22** | false |
| 8 | `vcan_01391` | GBM | false | 0.610 | 0.555 | true | **60.46** | false |
| 9 | `vcan_02677` | PAAD/BRCA | false | 0.333 | 0.414 | true | **59.19** | false |
| 10 | `vcan_05897` | PAAD/BRCA | false | 0.435 | 0.345 | true | **56.17** | false |
| 11 | `vcan_01482` | PAAD/BRCA | true | 0.360 | 0.307 | false | **51.80** | false |
| 12 | `vcan_02940` | PAAD/BRCA | false | 0.487 | 0.700 | false | **46.38** | false |
| 13 | `vcan_05933` | GBM | false | 0.585 | 0.631 | false | **43.34** | false |
| 14 | `vcan_01564` | GBM | false | 0.608 | 0.576 | false | **42.75** | false |
| 15 | `vcan_01315` | PAAD/BRCA | false | 0.361 | 0.373 | false | **42.18** | false |

## Sensitivity Summary (Among Strict Gate 3-Eligible Leads)

| Weighting / Sensitivity Case | Top CNS (`TCGA-GBM`) | Top Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) |
| --- | --- | --- |
| `docking_only_equal_depth` | `vcan_05934` | `vcan_00845` |
| `equal_weights` | `vcan_05934` | `vcan_00845` |
| `primary_weighted` | `vcan_05934` | `vcan_00845` |
| `safety_heavy` | `vcan_05934` | `vcan_00845` |

## Maintainer Decision Checklist

- [x] Confirmed CNS lead and Peripheral lead among strictly Gate 3-eligible candidates.
- [x] Kept peripheral indication within band (`within_band_no_lock_carried_jointly`, carrying `TCGA-PAAD` + `TCGA-BRCA` jointly into Phase 6 wet-lab validation).
- [x] Updated `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.

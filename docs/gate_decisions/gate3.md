# Gate 3 Decision Record (PROPOSED — AWAITING MAINTAINER CONFIRMATION)

> [!WARNING]
> **STATUS: pending_maintainer_review — AWAITING MAINTAINER CONFIRMATION.** This document is a decision-ready scaffold. `recommended_pick` remains `null` in `data/curated/PROGRESS.json` and `data/curated/g3d_gate3_decision_package.json` until the maintainer (`jkbennitt`) confirms or overrides the proposed selections and flips Gate 3.

| Field | Value |
| :--- | :--- |
| Gate | `gate3` (Oncology Safety & Synthesizability) |
| Status | `pending_maintainer_review` |
| Recommended Pick | `None` (pending maintainer) |
| Decided by | pending (`jkbennitt`) |
| Decision UTC | `null` |
| Proposed CNS Pick (`TCGA-GBM`) | `vcan_05934` (awaiting confirmation) |
| Proposed Peripheral Pick (`TCGA-PAAD` / `TCGA-BRCA`) | `vcan_00845` (awaiting confirmation) |
| GPR55 Scoring Weight | `0.0` (QSAR-disqualified; structural context only) |
| Dossier | `dossiers/gate3_oncology_safety_synthesizability.md` |
| Decision Package | `data/curated/g3d_gate3_decision_package.json` |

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

- [ ] Confirm or override proposed CNS lead (`TCGA-GBM`) and Peripheral lead (`TCGA-PAAD` / `TCGA-BRCA`).
- [ ] Confirm whether peripheral indication stays within-band (`TCGA-PAAD` + `TCGA-BRCA` jointly) or locks in Phase 6.
- [ ] Flip `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.

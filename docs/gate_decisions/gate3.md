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

| Overall Rank | Candidate | Context | C1 3D | C2a CYP/Efflux | C2b ICI | C3 Synth | Primary Score | Gate 3 Eligible |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | `vcan_05934` | GBM | 0.945 | 0.614 | 0.573 | 0.647 | **74.87** | true |
| 2 | `vcan_00845` | PAAD/BRCA | 0.894 | 0.502 | 0.304 | 0.866 | **72.00** | true |
| 3 | `vcan_02660` | GBM | 0.785 | 0.603 | 0.645 | 0.692 | **70.42** | true |
| 4 | `vcan_01482` | PAAD/BRCA | 1.000 | 0.513 | 0.307 | 0.621 | **70.37** | true |
| 5 | `vcan_01409` | GBM | 0.559 | 0.715 | 0.750 | 0.760 | **66.89** | true |
| 6 | `vcan_02940` | PAAD/BRCA | 0.653 | 0.609 | 0.700 | 0.699 | **66.29** | true |
| 7 | `vcan_05456` | GBM | 0.551 | 0.711 | 0.478 | 0.875 | **65.31** | true |
| 8 | `vcan_02677` | PAAD/BRCA | 0.727 | 0.486 | 0.414 | 0.799 | **64.99** | true |
| 9 | `vcan_04045` | PAAD/BRCA | 0.619 | 0.495 | 0.566 | 0.858 | **64.57** | true |
| 10 | `vcan_00624` | GBM | 0.560 | 0.638 | 0.478 | 0.867 | **64.01** | true |
| 11 | `vcan_01315` | PAAD/BRCA | 0.734 | 0.487 | 0.373 | 0.627 | **60.38** | true |
| 12 | `vcan_01391` | GBM | 0.548 | 0.634 | 0.555 | 0.694 | **60.27** | true |
| 13 | `vcan_01564` | GBM | 0.549 | 0.664 | 0.576 | 0.583 | **58.45** | true |
| 14 | `vcan_05933` | GBM | 0.555 | 0.614 | 0.631 | 0.578 | **58.36** | true |
| 15 | `vcan_05897` | PAAD/BRCA | 0.610 | 0.465 | 0.345 | 0.689 | **56.08** | true |

## Sensitivity Summary

| Weighting / Sensitivity Case | Top CNS (`TCGA-GBM`) | Top Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) |
| --- | --- | --- |
| `docking_only_equal_depth` | `vcan_01409` | `vcan_00845` |
| `equal_weights` | `vcan_05934` | `vcan_00845` |
| `primary_weighted` | `vcan_05934` | `vcan_00845` |
| `safety_heavy` | `vcan_05934` | `vcan_00845` |

## Maintainer Decision Checklist

- [ ] Confirm or override proposed CNS lead (`TCGA-GBM`) and Peripheral lead (`TCGA-PAAD` / `TCGA-BRCA`).
- [ ] Confirm whether peripheral indication stays within-band (`TCGA-PAAD` + `TCGA-BRCA` jointly) or locks in Phase 6.
- [ ] Flip `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.

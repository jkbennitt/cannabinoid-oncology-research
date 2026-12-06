# Gate 1 decision of record

Preclinical indication prioritization. Not a clinical efficacy, treatment, or dosing decision. Primary record: `gates.gate1` in `data/curated/PROGRESS.json`.

| Field | Value |
| :--- | :--- |
| Gate | `gate1` |
| Status | `passed_provisional` |
| Decision UTC | `2026-12-06T00:00:00Z` |
| Decided by | jkbennitt (Jason Bennitt), maintainer |
| Source commit | `ba29be693c4b0de8a129a44a31ced1a732fbd01b` |
| Scoring spec | `docs/GATE1_SCORING.md` |
| Dossier | `dossiers/gate1_pancancer_ranking.md` |
| Scores | `data/curated/2e_gate1_ranking_table.json` |
| Mirror | `docs/gate_decisions/gate1.md` |

## Scores

Frozen full-precision values from the source commit. Display columns use `display_rounded` to 1 decimal.

| Cohort | Role | 4-component | 5-component | Display 4c | Display 5c |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `TCGA-GBM` | CNS lock (`hard`, `locked`), rank 1 / 1 | 85.98534510184255 | 86.78394806249304 | 86.0 | 86.8 |
| `TCGA-BRCA` | Peripheral candidate | 66.26970700739236 | 64.78631247064706 | 66.3 | 64.8 |
| `TCGA-PAAD` | Peripheral candidate | 64.52581551094663 | 64.97838825432504 | 64.5 | 65.0 |

## Disposition

| Track | Record |
| :--- | :--- |
| CNS | `TCGA-GBM` `hard` `locked` |
| Peripheral | `provisional_no_hard_lock` |
| Candidates | `TCGA-BRCA`, `TCGA-PAAD` |
| Deferred to | `phase3_gate2` |

The 4-component and 5-component scores do not share one peripheral leader. No hard peripheral lock is taken.

## Provenance

- Pull request: https://github.com/jkbennitt/cannabinoid-oncology-research/pull/1
- Independent review: https://github.com/jkbennitt/cannabinoid-oncology-research/pull/1#pullrequestreview-6209116755
- Final review comment: https://github.com/jkbennitt/cannabinoid-oncology-research/pull/1#issuecomment-7453948258

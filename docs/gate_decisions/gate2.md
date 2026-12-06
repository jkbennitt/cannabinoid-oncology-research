# Gate 2 decision record (pending maintainer approval)

Preclinical compound specificity and artifact filtering plus peripheral indication recommendation. Not a clinical efficacy, treatment, or dosing decision. Primary record: `gates.gate2` in `data/curated/PROGRESS.json`.

| Field | Value |
| :--- | :--- |
| Gate | `gate2` |
| Status | `pending_maintainer_approval` |
| Generated UTC | `2026-12-06T09:35:52Z` |
| Decided by | `null` (awaiting Jason Bennitt maintainer review & merge approval) |
| Source commit | `3a6a0ff602eee8493b43f73dce3d04627eadfb58` |
| Gate 1 baseline | `7b0ab651c7400a9a2ec949a433bc34d2d7205e33` (`gate1-2026-12-06`) |
| Dossier | `dossiers/gate2_specificity_filter.md` |
| Filter results | `data/curated/3f_gate2_filter_results.json` |
| Citation audit | `data/curated/3g_citation_audit_summary.json` |
| Mirror | `docs/gate_decisions/gate2.md` |

## Gate 2 Thresholds & Summary Counts

- Max human target Ki/EC50/IC50: `1000.0` nM
- Max rescued tumor cellular IC50: `5000.0` nM (with normal-cell SI > `3.0` or KO/antagonist rescue)
- Max PAINS alerts: `0`
- Named library (31 compounds): **15** `advance` leads, **3** `advance_reference_probe` (`SR141716A`, `SR144528`, `AM630`), **13** `discard`
- Curated cellular tumor/rescue records (9 assays): **3** `pass`, **6** `reject` (14.6–26.7 uM artifacts)
- ChEMBL CB2-selective top 50 series: **48** `advance` (**18** with CNS MPO >= 4.0), **2** `discard` (PAINS); **2113** paired CB2/CB1 compounds across **14** selective scaffolds (n >= 15)
- Citation audit (`dossiers/gate2_specificity_filter.md`): 18 references verified ({'CORRECT': 17, 'MINOR_INCONSISTENCY': 1}), 6 open-access PDFs audited, 46 claims ({'NO_FULLTEXT': 37, 'SUPPORTED': 9})

## Peripheral Hard-Pick Comparison (Full-Precision Frozen Values)

| Cohort | Disposition | Gate 1 4c | Gate 1 5c | Regimen DDI | Bulk TCGA Subscore | `CNR2` p90 RSEM | `GPR55` Med RSEM | `TRPV2` Med RSEM | `PPARG` Med RSEM |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `TCGA-PAAD` | Recommended (`recommended_pending_maintainer_approval`) | 64.52581551094663 | 64.97838825432504 | 0.65 | 0.7855131944444445 | 39.1083 | 13.5837 | 493.228 | 607.055 |
| `TCGA-BRCA` | Alternate | 66.26970700739236 | 64.78631247064706 | 0.6 | 0.7134944444444444 | 12.9729 | 8.1275 | 200.1785 | 118.7645 |

## Disposition

| Track | Record |
| :--- | :--- |
| CNS | `TCGA-GBM` `hard` `locked` (carried from `gate1`) |
| Peripheral | `recommended_pending_maintainer_approval` (`unlocked_pending_maintainer_approval`) |
| Recommended Pick | `TCGA-PAAD` (alternate: `TCGA-BRCA`) |
| Candidates | `TCGA-BRCA`, `TCGA-PAAD` |

Peripheral lock decision is intentionally deferred to maintainer Jason Bennitt.

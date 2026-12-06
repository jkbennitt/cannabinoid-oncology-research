# Gate 2 decision record (passed within band, no peripheral lock)

Preclinical compound specificity and artifact filtering plus peripheral indication comparison. Not a clinical efficacy, treatment, or dosing decision. Primary record: `gates.gate2` in `data/curated/PROGRESS.json`.

| Field | Value |
| :--- | :--- |
| Gate | `gate2` |
| Status | `passed_within_band` |
| Generated UTC | `2026-12-06T11:05:22Z` |
| Decision UTC | `2026-12-06T12:16:17Z` |
| Decided by | `jkbennitt (Jason Bennitt), maintainer` |
| Source commit | `1e34ab1ec01640740e61f3663896f71d927a9970` |
| Gate 1 baseline | `7b0ab651c7400a9a2ec949a433bc34d2d7205e33` (`gate1-2026-12-06`) |
| Dossier | `dossiers/gate2_specificity_filter.md` |
| Filter results | `data/curated/3f_gate2_filter_results.json` |
| Citation audit | `data/curated/3g_citation_audit_summary.json` |
| Mirror | `docs/gate_decisions/gate2.md` |

## Gate 2 Thresholds & Summary Counts

- Max direct-affinity target `Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme`: `1000.0` nM (functional `IC50_receptor` does not bypass the cellular gate)
- Max rescued tumor cellular `IC50_cell`: `5000.0` nM (with antagonist/KO rescue and matched normal-cell SI > `3.0`)
- Max PAINS alerts: `0`
- Named library (31 compounds): **14** `advance` leads, **3** `advance_reference_probe` (`SR141716A`, `SR144528`, `AM630`), **14** `discard`
- Curated tumor cellular `IC50_cell` assays (6 assays): **0** `pass`, **6** `reject` (14.6–26.7 uM artifacts)
- Cellular branch (b): No curated cell-line IC50 has both antagonist/KO rescue and matched normal-cell SI > 3; branch (b) is unexercised in the data and the advanceable shortlist is receptor-potency only.
- ChEMBL CB2-selective top 50 series: **48** `advance` (**18** with CNS MPO >= 4.0), **2** `discard` (PAINS); **2113** paired CB2/CB1 compounds across **14** selective scaffolds (n >= 15)
- Citation audit (`dossiers/gate2_specificity_filter.md`): 22 references checked (21 exact metadata matches, 1 minor venue-label mismatch; 10 open-access PDFs downloaded); 48 of 96 claims verified against full text, 48 without full text.

## Peripheral Candidate Comparison (Full-Precision Frozen Values, Within Band)

| Cohort | Role in Sensitivity Band | Gate 1 4c | Gate 1 5c | Regimen DDI | Bulk TCGA Subscore | `CNR2` p90 RSEM | `GPR55` Med RSEM | `TRPV2` Med RSEM | `PPARG` Med RSEM | In Vivo Rescue Lib Studies |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `TCGA-PAAD` | Within-band candidate; per-metric leaders: 4c `TCGA-BRCA`, 5c `TCGA-PAAD`, DDI `TCGA-PAAD`, in-vivo rescue `TCGA-BRCA` | 64.52581551094663 | 64.97838825432504 | 0.65 | 0.7855131944444445 | 39.1083 | 13.5837 | 493.228 | 607.055 | 0 |
| `TCGA-BRCA` | Within-band candidate; per-metric leaders: 4c `TCGA-BRCA`, 5c `TCGA-PAAD`, DDI `TCGA-PAAD`, in-vivo rescue `TCGA-BRCA` | 66.26970700739236 | 64.78631247064706 | 0.6 | 0.7134944444444444 | 12.9729 | 8.1275 | 200.1785 | 118.7645 | 1 |

Pathway/axis and total in-vivo study counts in `frozen_scores.peripheral_comparison` are curation-coverage metadata, not systematic-review effect estimates. They are not used as comparative evidence in the peripheral decision; the specific antagonist-rescued library-study count remains a separate study-level field.

## Disposition

| Track | Record |
| :--- | :--- |
| CNS | `TCGA-GBM` `hard` `locked` (carried from `gate1`) |
| Peripheral | `within_band_no_lock_carried_jointly` (`unlocked_by_maintainer_decision`) |
| Recommended Pick | `None` |
| Carried to | `phase5` |
| Carried candidates | `TCGA-BRCA`, `TCGA-PAAD` |
| DDI/ICI Differentiator Leader | `TCGA-PAAD` |
| Gate 1 4c Leader | `TCGA-BRCA` |
| Gate 1 5c Leader | `TCGA-PAAD` |
| Bulk RNA Leader | `TCGA-PAAD` |
| In Vivo Antagonist-Rescued Library Study Leader | `TCGA-BRCA` |
| Candidates | `TCGA-BRCA`, `TCGA-PAAD` |

TCGA-PAAD and TCGA-BRCA remain within the Gate 1/Gate 2 sensitivity band (PAAD-minus-BRCA 5-component gap +0.19 pts; no hard pick forced). TCGA-PAAD leads Gate 1 5-component safety-adjusted score (64.98 vs 64.79); TCGA-BRCA leads Gate 1 4-component score (66.27 vs 64.53); TCGA-PAAD leads regimen DDI/ICI compatibility (0.65 vs 0.60); TCGA-PAAD leads bulk TCGA target RNA subscore (0.7855 vs 0.7135); TCGA-BRCA leads in-vivo antagonist-rescued library studies (1 vs 0; TCGA-PAAD refs: none; TCGA-BRCA refs: PMID:19887554). Regimen context: PDAC gemcitabine monotherapy uses non-CYP CDA clearance and 1L ICI is restricted to the MSI-H/dMMR subset; BRCA includes paclitaxel/tamoxifen/everolimus CYP/P-gp overlap and PD-L1+ TNBC pembrolizumab exposure. Bulk-RNA detail: CNR2 p90 39.11 vs 12.97, GPR55 13.58 vs 8.13, TRPV2 493.23 vs 200.18 (PAAD vs BRCA). Ferro 2018 PMID:30061636 GPR55 loss-of-function runs opposite to CB2 agonism, and Carracedo 2006 / Karelia 2024 rescues are in vitro. Pathway/axis and total in-vivo study counts are curation-coverage metadata, not a balanced systematic review, and are not used as comparative evidence. Within BRCA, PMID:25855725 HER2-CB2 crosstalk is scoped strictly to the HER2+ subtype, where Caffarel 2010 (PMID:20649976) also reports THC/JWH-133 agonist inhibition in MMTV-neu.

Maintainer decision: Gate 2 passed within band. No peripheral cohort is locked. `TCGA-BRCA` and `TCGA-PAAD` are carried jointly to `phase5`. `recommended_pick` remains null.

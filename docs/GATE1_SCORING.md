# Gate 1 Pan-Cancer Scoring Specification (Phases 1–2)

> **Research-Use-Only Scope:** This specification documents the reproducible formulas generating `data/curated/2e_gate1_ranking_table.json` and `dossiers/gate1_pancancer_ranking.md`. It is preclinical hypothesis prioritization, not clinical efficacy, treatment, or dosing guidance. All scoring inputs originate from `LicenseLane::PermissiveCore` artifacts. Human Protein Atlas (`CC-BY-SA-3.0`) data is isolated in `data/curated/2b_hpa_cc_by_sa.json`; zero inputs come from `exploratory_noncommercial/`.

## 1. Generating Scripts and Review Policy

| Stage | Script | Output(s) |
| :--- | :--- | :--- |
| 1a | `scripts/pipeline_1a_ontologies.py` | `1a_target_panel_standardized.json`, `1a_tumor_tissue_ontologies.json` |
| 1b | `scripts/pipeline_1b_clinical_trials.py` | `1b_clinical_trials.json`, `1b_clinical_trials_summary.json` |
| 1c | `scripts/pipeline_1c_literature.py` | `1c_literature_mechanisms_ici.json`, `1c_literature_summary.json` |
| 1d | `scripts/pipeline_1d_openfda.py` | `1d_openfda_labels_ddi.json`, `1d_openfda_faers_signals.json` |
| 2a | `scripts/pipeline_2a_opentargets.py` | `2a_opentargets_pancancer.json` with default and direct association rows |
| 2b | `scripts/pipeline_2b_gtex_hpa.py` | `2b_gtex_expression.json`, `2b_hpa_cc_by_sa.json` |
| 2c | `scripts/pipeline_2c_pathways_ppi.py` | `2c_pathways_ppi_go.json` |
| 2d | `cannabis-onc ingest-somatic` | `2d_somatic_tcga_cbioportal.json`, `2d_somatic_tcga_cbioportal.sha256` |
| 2e | `scripts/pipeline_2e_gate1_score.py` | `2e_gate1_ranking_table.json` |
| QC | `scripts/verify_gate1_integrity.py` | Row hashes, review regressions, license isolation, recomputed-ranking agreement, sensitivity presence, provisional within-band decision, manifest/provenance hashes, and JSON/Markdown drift |

The primary literature policy is deliberately conservative:

- Include only peer-reviewed, direct-cannabinoid, antitumor-endpoint records.
- Retain preprints in a separate sensitivity case rather than silently mixing them with peer-reviewed work.
- Credit every explicitly studied tumor cohort for multi-tumor papers.
- Exclude out-of-scope false positives, indirect-only endocannabinoid studies, supportive-care records, reviews/editorials, and ICI-interaction records from the antitumor score.
- Track `peer_review_status`, `study_design`, `scope_status`, `evidence_direction`, and `tumor_attributions` on every literature row. `evidence_direction` remains `not_assessed` unless a record-level direction was actually reviewed; it is not inferred from a favorable title.

## 2. Primary 4-Component Formula and 5-Component Safety Sensitivity

\[
S^{(4)}_i = 100(0.25s_{trial,i}+0.25s_{lit,i}+0.20s_{OT,i}+0.30s_{bulkRNA,i})
\]

\[
S^{(5)}_i = 100(0.20s_{trial,i}+0.20s_{lit,i}+0.15s_{OT,i}+0.25s_{bulkRNA,i}+0.20s_{safety,i})
\]

JSON stores full-precision scores. Human-readable tables round totals to 1 decimal, subscores to 3 decimals, Breast-minus-PDAC margins to 3 decimals, and OT-weight break-evens to 4 decimals through `display_rounded` in `scripts/pipeline_2e_gate1_score.py`. Ranks use full-precision scores. The 4-component score remains the primary sort because the safety rubric is not compound-specific. That sort is not a hard peripheral lock.

### Component Definitions and Limits

| Component | 4c / 5c weight | Formula and source | Interpretation limit |
| :--- | :---: | :--- | :--- |
| Antitumor-intent trial activity | 0.25 / 0.20 | `ln(1+N_distinct_antitumor_studies)/ln(1+7)` from `1b_clinical_trials.json`; multi-tumor studies credit every matched cohort and `NCT01812603` + `NCT01812616` collapse to `GWCA1208`. | Measures research activity, **not clinical benefit**. Safety-endpoint, unknown-status, terminated, and not-yet-recruiting studies remain in the activity count. Supportive-care trials have weight 0. |
| Peer-reviewed experimental literature | 0.25 / 0.20 | `ln(1+N_lit+2N_rescue)/ln(1+14)` from `1c_literature_mechanisms_ici.json` where `include_in_primary_score=true`; multi-tumor attribution uses `tumor_attributions`. `N_rescue` counts `mechanistic_perturbation_class=receptor_rescue_or_ko` only. | Search results are not a systematic-review prevalence estimate. The rescue bonus is a mechanistic-quality heuristic, not a measured effect size. Concordant target validation does not receive it. `PMID:30061636` (Ferro 2018, GPR55 knockout/antagonism with CBD plus gemcitabine) is concordant target validation. `PMID:36880938` (SR144528 CB2 antagonist rescue) is the only rescue/KO record. |
| Open Targets association | 0.20 / 0.15 | Sum of official overall scores over 12 therapeutic targets divided by the cohort maximum, 1.2953 (`TCGA-PRAD`), from `2a_opentargets_pancancer.json`. | This is a repository-defined gene-set statistic, not an OT disease score, a confidence score, a direction-of-effect measurement, or cannabinoid-specific evidence. Default disease-side associations include ontology descendants. Literature, somatic, and expression evidence overlap the other components. |
| Bulk TCGA RNA expression | 0.30 / 0.25 | `min(1, 0.55*mean_log2_9/8 + 0.25*K_median_ge10/9 + 0.20*mean_log2_immune3/8)` from `2d_somatic_tcga_cbioportal.json`. | Absolute bulk-tumor RNA only. It is not somatic mutation, tumor-versus-normal overexpression, tumor-cell-intrinsic expression, or functional dependency. Immune/stromal admixture can contribute. |
| Regimen/DDI compatibility | 0.00 / 0.20 | `max(0, 1-P_CYP-P_ICI-P_hepatic)` from the source-informed rubric in `pipeline_2e_gate1_score.py`. | Numeric penalties are analyst-assigned rubric points, not measured safety differences. No compound-specific DDI conclusion is available at Gate 1. |

Normalization maxima are cohort-relative: 7 distinct antitumor-intent studies, weighted literature 14, default OT sum 1.2953, and direct-only OT sum 1.1082. Adding or removing a cohort changes normalized scores, so ranks must be read with the sensitivity cases below.

## 3. Corrected 15-Indication Ranking

| 4c | 5c | Cohort | Indication | Studies | Lit (rescue) | OT default | OT direct | s_trial | s_lit | s_OT | s_bulk | s_safety | **4c** | **5c** |
|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | `TCGA-GBM` | glioblastoma (`MONDO:0018177`) | 7 | 14 (0) | 0.9356 | 0.6919 | 1.000 | 1.000 | 0.722 | 0.718 | 0.900 | **86.0** | **86.8** |
| 2 | 3 | `TCGA-BRCA` | breast carcinoma (`MONDO:0004989`) | 2 | 3 (0) | 1.2214 | 1.0241 | 0.528 | 0.512 | 0.943 | 0.713 | 0.600 | **66.3** | **64.8** |
| 3 | 2 | `TCGA-PAAD` | pancreatic ductal adenocarcinoma (`MONDO:0005184`) | 2 | 5 (1) | 0.5541 | 0.5538 | 0.528 | 0.768 | 0.428 | 0.786 | 0.650 | **64.5** | **65.0** |
| 4 | 4 | `TCGA-PRAD` | prostate carcinoma (`MONDO:0005159`) | 1 | 2 (1) | 1.2953 | 1.1082 | 0.333 | 0.594 | 1.000 | 0.658 | 0.700 | **62.9** | **64.0** |
| 5 | 5 | `TCGA-COAD` | colorectal carcinoma (`MONDO:0024331`) | 1 | 3 (0) | 0.9265 | 0.4171 | 0.333 | 0.512 | 0.715 | 0.695 | 0.650 | **56.3** | **58.0** |
| 6 | 7 | `TCGA-SKCM` | melanoma (`MONDO:0005105`) | 0 | 4 (0) | 1.1670 | 0.8141 | 0.000 | 0.594 | 0.901 | 0.760 | 0.350 | **55.7** | **51.4** |
| 7 | 9 | `TCGA-LIHC` | hepatocellular carcinoma (`MONDO:0007256`) | 3 | 0 (0) | 0.9410 | 0.9410 | 0.667 | 0.000 | 0.726 | 0.642 | 0.200 | **50.5** | **44.3** |
| 8 | 6 | `TCGA-DLBC` | diffuse large B-cell lymphoma (`MONDO:0018905`) | 0 | 2 (0) | 0.6748 | 0.6748 | 0.000 | 0.406 | 0.521 | 0.956 | 0.650 | **49.3** | **52.8** |
| 9 | 8 | `TCGA-LAML` | acute myeloid leukemia (`MONDO:0018874`) | 0 | 2 (0) | 0.4096 | 0.3906 | 0.000 | 0.406 | 0.316 | 0.858 | 0.600 | **42.2** | **46.3** |
| 10 | 10 | `TCGA-LUAD` | non-small cell lung carcinoma (`MONDO:0005233`) | 0 | 0 (0) | 1.1300 | 0.9721 | 0.000 | 0.000 | 0.872 | 0.811 | 0.350 | **41.8** | **40.4** |
| 11 | 13 | `TCGA-HNSC` | head and neck squamous cell carcinoma (`MONDO:0010150`) | 0 | 0 (0) | 0.6735 | 0.4054 | 0.000 | 0.000 | 0.520 | 0.640 | 0.500 | **29.6** | **33.8** |
| 12 | 15 | `TCGA-KIRC` | clear cell renal cell carcinoma (`MONDO:0005005`) | 0 | 0 (0) | 0.3427 | 0.3075 | 0.000 | 0.000 | 0.265 | 0.805 | 0.300 | **29.5** | **30.1** |
| 13 | 12 | `TCGA-OV` | ovarian carcinoma (`MONDO:0005140`) | 0 | 0 (0) | 0.6423 | 0.4383 | 0.000 | 0.000 | 0.496 | 0.623 | 0.700 | **28.6** | **37.0** |
| 14 | 11 | `TCGA-LGG` | astrocytoma (`MONDO:0019781`) | 0 | 0 (0) | 0.3934 | 0.2090 | 0.000 | 0.000 | 0.304 | 0.654 | 0.850 | **25.7** | **37.9** |
| 15 | 14 | `TCGA-BLCA` | urothelial carcinoma (`MONDO:0040679`) | 0 | 0 (0) | 0.4064 | 0.0363 | 0.000 | 0.000 | 0.314 | 0.638 | 0.500 | **25.4** | **30.7** |

## 4. Sensitivity and Gate Decision

| Scenario | GBM 4c / 5c | PDAC 4c / 5c | Breast 4c / 5c | Peripheral leader 4c / 5c |
| :--- | :---: | :---: | :---: | :--- |
| Primary (`ferro_2018_rescue_bonus_withheld`) | 86.0 / 86.8 | 64.5 / 65.0 | 66.3 / 64.8 | Breast / PDAC |
| Include preprints (`including_preprints`) | 86.0 / 86.8 | 64.5 / 65.0 | 68.3 / 66.4 | Breast / Breast |
| Direct OT only (`direct_opentargets_only`) | 84.0 / 85.3 | 66.0 / 66.1 | 65.9 / 64.5 | PDAC / PDAC |
| Include preprints + direct OT (`including_preprints_and_direct_opentargets`) | 84.0 / 85.3 | 66.0 / 66.1 | 68.0 / 66.2 | Breast / Breast |

`ferro_2018_rescue_bonus_withheld` is the primary score. Ferro 2018 is concordant target validation, so the rescue/KO bonus is not applied. Under that scoring Breast leads the 4-component score and PDAC leads the 5-component score. Direct-OT 4-component scores display as 66.0 (PDAC) and 65.9 (Breast); the full-precision Breast-minus-PDAC margin is -0.072. Breast-minus-PDAC margins (4-component / 5-component): `ferro_2018_rescue_bonus_withheld` 1.744 / -0.192; `including_preprints` 3.804 / 1.456; `direct_opentargets_only` -0.072 / -1.554; `including_preprints_and_direct_opentargets` 1.988 / 0.094.

The OT-weight break-even analysis keeps the other components' relative weights unchanged and renormalizes them:

| Score | Current OT weight | Break-even OT weight | Leader below break-even | Leader above break-even |
| :--- | :---: | :---: | :--- | :--- |
| 4-component (`opentargets_weight_break_even`) | 0.20 | 0.1720 | PDAC | Breast |
| 5-component (`opentargets_weight_break_even`) | 0.15 | 0.1532 | PDAC | Breast |

The former `breast carcinoma + 0.5 * TNBC` add-on was removed. Default disease-side OT associations can already include evidence propagated from TNBC and other descendants, so the add-on was not independent and risked double counting.

### Gate 1 Disposition

- **CNS:** lock `TCGA-GBM`.
- **Peripheral:** `provisional_no_hard_lock` with separation `within_sensitivity_band`. The primary 4-component leader is `TCGA-BRCA`; the primary 5-component leader is `TCGA-PAAD`. `working_pick` follows the 4-component sort and is not a hard lock.
- **Ferro 2018:** `PMID:30061636` is concordant target validation. Without the rescue/KO bonus, Breast leads the 4-component score and PDAC leads the 5-component score.
- **Gate 2 requirement:** run both peripheral candidates through the same prespecified Phase 3 / Gate 2 comparison before a hard peripheral lock. Do not change weights or publication policy after seeing Gate 2 outcomes.

## 5. Evidence QC Changes Applied

- Removed false-positive cannabinoid records `PMID:37062216` and `PMID:38683724`.
- Marked `PMID:42613898` as indirect endocannabinoid-system evidence because the intervention is berberine.
- Corrected `PMID:41233461` from `in_vivo` to `in_vitro`.
- Moved `PMID:33477420` to `cns_other`; it concerns medulloblastoma/ependymoma and reports no orthotopic survival advantage, so it no longer inflates GBM.
- Marked `PMID:40766353` as a preprint, excluded it from the primary score, and retained it in the preprint sensitivity.
- Credited `PMID:36254639` to pancreatic and breast cohorts and `PMID:36880938` to pancreatic and prostate cohorts.
- Reclassified `PMID:30670598` and `PMID:32872248` as `ici_interaction`, not antitumor efficacy.
- Classified `PMID:30061636` (Ferro 2018) as `concordant_target_validation`. GPR55 knockout or antagonism with CBD plus gemcitabine acts in the same direction as target inhibition; it does not reverse a cannabinoid effect and does not receive the rescue/KO bonus. The `in_vivo` call is unchanged.
- Left `PMID:36880938` as the only `receptor_rescue_or_ko` record: SR144528 abolished `(±)5-epi-CP55,940` apoptosis.
- Retained the Likar 2021 `clinical` call, which was supportable from its abstract.

## 6. Provenance and License Hygiene

- Every curated row carries `source_id`, `evidence_tier`, `endpoint_class`, `license_lane`, and canonical row-content `provenance_sha256`.
- Human Protein Atlas entries remain isolated in `2b_hpa_cc_by_sa.json` with `license_lane=share_alike_cc_by_sa_3_0`.
- Publisher abstract text is not committed in `1c_literature_mechanisms_ici.json`.
- Zero inputs come from `exploratory_noncommercial/`.
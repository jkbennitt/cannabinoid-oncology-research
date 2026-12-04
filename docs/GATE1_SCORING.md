# Gate 1 Pan-Cancer Scoring Specification (Phases 1–2)

> **Research-Use-Only Scope:** This specification documents the exact reproducible formulas generating `data/curated/2e_gate1_ranking_table.json` and `dossiers/gate1_pancancer_ranking.md` across all 15 surveyed TCGA/MONDO tumor indications. All scoring inputs originate strictly from `LicenseLane::PermissiveCore` artifacts under `data/curated/`. Human Protein Atlas (`CC-BY-SA-3.0`) data is isolated in `data/curated/2b_hpa_cc_by_sa.json` (`license_lane: "share_alike_cc_by_sa_3_0"`), and zero inputs come from `exploratory_noncommercial/` (e.g., AlphaGenome).

---

## 1. Reproducible Generating Scripts (`scripts/`)

Every curated table can be regenerated deterministically from committed scripts (all comment-free per `AGENTS.md` and `scripts/check_no_comments.py`):

| Stage | Script | Output(s) |
| :--- | :--- | :--- |
| 1a | `scripts/pipeline_1a_ontologies.py` | `1a_target_panel_standardized.json`, `1a_tumor_tissue_ontologies.json` |
| 1b | `scripts/pipeline_1b_clinical_trials.py` | `1b_clinical_trials.json`, `1b_clinical_trials_summary.json` |
| 1c | `scripts/pipeline_1c_literature.py` | `1c_literature_mechanisms_ici.json`, `1c_literature_summary.json` |
| 1d | `scripts/pipeline_1d_openfda.py` | `1d_openfda_labels_ddi.json`, `1d_openfda_faers_signals.json` |
| 2a | `scripts/pipeline_2a_opentargets.py` | `2a_opentargets_pancancer.json` |
| 2b | `scripts/pipeline_2b_gtex_hpa.py` | `2b_gtex_expression.json` (`permissive_core`), `2b_hpa_cc_by_sa.json` (`share_alike_cc_by_sa_3_0`) |
| 2c | `scripts/pipeline_2c_pathways_ppi.py` | `2c_pathways_ppi_go.json` |
| 2d | `crates/cannabis-onc-ingest/src/lib.rs` (`cannabis-onc ingest-somatic`) | `2d_somatic_tcga_cbioportal.json`, `2d_somatic_tcga_cbioportal.sha256` |
| 2e | `scripts/pipeline_2e_gate1_score.py` | `2e_gate1_ranking_table.json` |
| QC | `scripts/verify_gate1_integrity.py` | Verifies row-content SHA-256 hashes, HPA license isolation, review/abstract exclusions, and 0.00 numerical drift across JSON, dossier, and this file |

*Note on `1e_citation_audit_summary.json`:* Generated via the Antigravity `citation-checker` + `paper-finder` workflow against CrossRef, OpenAlex, and local artifact-only OA PDFs (never committed to git).

---

## 2. Primary Objective 4-Component Formula & 5-Component Safety Sensitivity

To avoid letting a subjective regimen-compatibility score dominate indication ranking, `scripts/pipeline_2e_gate1_score.py` reports **both**:

1. **Primary Objective 4-Component Score (No Safety Weight):**
$$
S^{(4)}_i = 100 \times \left( 0.25\,s_{\text{clin},i} + 0.25\,s_{\text{lit},i} + 0.20\,s_{\text{OT},i} + 0.30\,s_{\text{somatic},i} \right)
$$

2. **5-Component Sensitivity Score (With Source-Backed Regimen/DDI Compatibility, 20%):**
$$
S^{(5)}_i = 100 \times \left( 0.20\,s_{\text{clin},i} + 0.20\,s_{\text{lit},i} + 0.15\,s_{\text{OT},i} + 0.25\,s_{\text{somatic},i} + 0.20\,s_{\text{safety},i} \right)
$$

### Exact Component Definitions & API Fields

| Subscore Key | 4-Comp / 5-Comp Weight | Exact Formula & Denominators | Source File & API Field |
| :--- | :---: | :--- | :--- |
| `clinical_antitumor` ($s_{\text{clin},i}$) | **0.25 / 0.20** | $\dfrac{\ln(1 + N_{\text{distinct\_antitumor\_studies},i})}{\ln(1 + 7)}$ where $\max = 7$ (`TCGA-GBM`) | `1b_clinical_trials.json`: `study_group_id` where `endpoint_class == "antitumor"`. Collapses `NCT01812603` + `NCT01812616` into 1 study (`GWCA1208`). Uniform multi-tumor rule credits each antitumor-intent study equally to every surveyed TCGA cohort matched in `conditionsModule.conditions` or `briefTitle` (`NCT03607643` -> `GBM`, `PAAD`, `LIHC`, `COAD`; `NCT02423239` -> `PAAD`, `LIHC`). **Supportive-care trials (103) have weight 0.00.** |
| `experimental_literature` ($s_{\text{lit},i}$) | **0.25 / 0.20** | $\dfrac{\ln(1 + N_{\text{exp\_lit},i} + 2\,N_{\text{rescue},i})}{\ln(1 + 16)}$ where $\max = 16$ (`TCGA-GBM`) | `1c_literature_mechanisms_ici.json`: counts **only** `is_review_or_editorial == false`, `evidence_tier in {in_vitro, in_vivo, clinical}`, and `endpoint_class == "antitumor"`. Reviews/editorials (verified via PubMed `esummary` `pubtype`), non-oncology papers (e.g., pancreatic islets), and supportive-care papers are strictly excluded. `verified_receptor_rescue_ko_count` counts abstract-verified cannabinoid-receptor antagonist or genetic-KO antitumor rows (`PMID:36880938` CB2-antagonist rescue in Panc-1; `PMID:30061636` `Gpr55` ablation in KPC mice and GPR55 antagonist plus gemcitabine). |
| `opentargets_official` ($s_{\text{OT},i}$) | **0.20 / 0.15** | $\dfrac{\Sigma_{\text{OT\_official},i}}{1.2953}$ where $\max = 1.2953$ (`TCGA-PRAD`) | `2a_opentargets_pancancer.json`: direct GraphQL `disease(efoId).associatedTargets(Bs: [17 Ensembl IDs])` returning the **official Open Targets Platform overall association `score`** and `datatypeScores` (`literature`, `somatic_mutation`, `genetic_association`, `rna_expression`, `clinical`) with **zero top-N truncation**. Summed across the 12 therapeutic targets (`CNR1`, `CNR2`, `GPR55`, `GPR18`, `GPR119`, `TRPV1`, `TRPV2`, `TRPA1`, `TRPM8`, `PPARG`, `FAAH`, `MGLL`); excludes `ABCB1`/`ABCG2`/`CYP*`. Most cannabinoid target scores in Open Targets are driven by `literature` text-mining plus `somatic_mutation` (`PPARG`) and `rna_expression` — **not** germline GWAS genetics. |
| `somatic_tcga` ($s_{\text{somatic},i}$) | **0.30 / 0.25** | $\min\!\left(1.0,\; 0.55\dfrac{\bar{L}_{9,i}}{8.0} + 0.25\dfrac{K_{\ge 10,i}}{9.0} + 0.20\dfrac{\bar{L}_{\text{immune3},i}}{8.0}\right)$ | `2d_somatic_tcga_cbioportal.json`: $\bar{L}_{9,i}$ = mean `mean_log2_rsem_plus1` across 9 actionable genes (`CNR1`, `CNR2`, `GPR55`, `GPR18`, `TRPV1`, `TRPV2`, `PPARG`, `FAAH`, `MGLL`); $K_{\ge 10,i}$ = count with `median_rsem >= 10.0`; $\bar{L}_{\text{immune3},i}$ = mean `mean_log2_rsem_plus1` of `CNR2`, `GPR55`, `TRPV2`. |
| `regimen_ddi_compatibility` ($s_{\text{safety},i}$) | **0.00 / 0.20** | $\max(0,\; 1.0 - P_{\text{CYP}} - P_{\text{ICI\_1L}} - P_{\text{hepatic}})$ | Additive penalty rubric derived from FDA SPL labels (`1d_openfda_labels_ddi.json`), FAERS co-reports (`1d_openfda_faers_signals.json`), and observational/mouse ICI cohorts (`PMID:30670598`, `PMID:32872248`, `PMID:35383142`). Specifically, `TCGA-PAAD` receives $P_{\text{CYP}} = 0.30$ (nab-paclitaxel CYP2C8/3A4/P-gp in `NCT02423239` and FOLFIRINOX irinotecan CYP3A4/UGT1A1/ABCG2; only gemcitabine monotherapy is non-CYP) and $P_{\text{ICI\_1L}} = 0.05$ (MSI-H/dMMR subset), giving $s_{\text{safety}} = 0.650$. |

### Separate Sensitivity Case: Breast Carcinoma + TNBC (`MONDO:0005494`)

In the primary ranking, `TCGA-BRCA` uses **only** `MONDO:0004989` (`breast carcinoma`, official OT sum = `1.2214`). `MONDO:0005494` (`triple-negative breast cancer`, official OT sum = `0.4217`) is **not** added into the primary `TCGA-BRCA` score; adding `+0.5 * OT_TNBC` as a documented sensitivity case raises `TCGA-BRCA` from `67.67` to `68.79` (4-comp) and `65.91` to `66.75` (5-comp), leaving its #2 rank unchanged.

---

## 3. Exact 15-Indication Score Table (Matches `2e_gate1_ranking_table.json` & `dossiers/gate1_pancancer_ranking.md`)

| 4c Rank | 5c Rank | Cohort | Indication (`MONDO`) | Antitumor Studies (Collapsed) | Supportive Trials (Wt 0.00) | Exp. Antitumor Lit (Rescue) | Official OT Sum | TCGA Log2 | `s_clin` | `s_lit` | `s_OT` | `s_somatic` | `s_safety` | **4-Comp Score** | **5-Comp Score** |
| :---: | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **1** | `TCGA-GBM` | glioblastoma (`MONDO:0018177`) | 7 | 3 | 16 (0) | 0.9356 | 6.151 | 1.000 | 1.000 | 0.722 | 0.718 | 0.900 | **85.99** | **86.78** |
| **2** | **2** | `TCGA-BRCA` | breast carcinoma (`MONDO:0004989`) | 2 | 12 | 4 (0) | 1.2214 | 6.020 | 0.528 | 0.568 | 0.943 | 0.713 | 0.600 | **67.67** | **65.91** |
| **3** | **3** | `TCGA-PAAD` | pancreatic ductal adenocarcinoma (`MONDO:0005184`) | 2 | 3 | 4 (2) | 0.5541 | 6.793 | 0.528 | 0.776 | 0.428 | 0.786 | 0.650 | **64.72** | **65.13** |
| 4 | 4 | `TCGA-COAD` | colorectal carcinoma (`MONDO:0024331`) | 1 | 3 | 4 (0) | 0.9265 | 6.192 | 0.333 | 0.568 | 0.715 | 0.695 | 0.650 | **57.68** | **59.12** |
| 5 | 7 | `TCGA-SKCM` | melanoma (`MONDO:0005105`) | 0 | 1 | 4 (0) | 1.1670 | 5.763 | 0.000 | 0.568 | 0.901 | 0.760 | 0.350 | **55.03** | **50.88** |
| 6 | 5 | `TCGA-PRAD` | prostate carcinoma (`MONDO:0005159`) | 1 | 1 | 1 (0) | 1.2953 | 5.863 | 0.333 | 0.245 | 1.000 | 0.658 | 0.700 | **54.18** | **57.00** |
| 7 | 9 | `TCGA-LIHC` | hepatocellular carcinoma (`MONDO:0007256`) | 3 | 0 | 0 (0) | 0.9410 | 6.018 | 0.667 | 0.000 | 0.726 | 0.642 | 0.200 | **50.47** | **44.29** |
| 8 | 6 | `TCGA-DLBC` | diffuse large B-cell lymphoma (`MONDO:0018905`) | 0 | 2 | 2 (0) | 0.6748 | 7.386 | 0.000 | 0.388 | 0.521 | 0.956 | 0.650 | **48.81** | **52.48** |
| 9 | 10 | `TCGA-LUAD` | non-small cell lung carcinoma (`MONDO:0005233`) | 0 | 3 | 0 (0) | 1.1300 | 6.728 | 0.000 | 0.000 | 0.872 | 0.812 | 0.350 | **41.79** | **40.37** |
| 10 | 8 | `TCGA-LAML` | acute myeloid leukemia (`MONDO:0018874`) | 0 | 2 | 2 (0) | 0.4096 | 6.613 | 0.000 | 0.388 | 0.316 | 0.858 | 0.600 | **41.76** | **45.95** |
| 11 | 13 | `TCGA-HNSC` | head and neck squamous cell carcinoma (`MONDO:0010150`) | 0 | 2 | 0 (0) | 0.6735 | 5.307 | 0.000 | 0.000 | 0.520 | 0.640 | 0.500 | **29.60** | **33.80** |
| 12 | 15 | `TCGA-KIRC` | clear cell renal cell carcinoma (`MONDO:0005005`) | 0 | 0 | 0 (0) | 0.3427 | 6.749 | 0.000 | 0.000 | 0.265 | 0.805 | 0.300 | **29.45** | **30.10** |
| 13 | 12 | `TCGA-OV` | ovarian carcinoma (`MONDO:0005140`) | 0 | 0 | 0 (0) | 0.6423 | 5.283 | 0.000 | 0.000 | 0.496 | 0.623 | 0.700 | **28.61** | **37.02** |
| 14 | 11 | `TCGA-LGG` | astrocytoma (`MONDO:0019781`) | 0 | 0 | 0 (0) | 0.3934 | 5.861 | 0.000 | 0.000 | 0.304 | 0.654 | 0.850 | **25.70** | **37.91** |
| 15 | 14 | `TCGA-BLCA` | urothelial carcinoma (`MONDO:0040679`) | 0 | 1 | 0 (0) | 0.4064 | 5.894 | 0.000 | 0.000 | 0.314 | 0.638 | 0.500 | **25.41** | **30.65** |

---

## 4. Row-Content Provenance Hashing & License Hygiene

- **Row-Content `provenance_sha256`:** Every curated row under `data/curated/` (and every `CohortGeneSignal`/`CcleGeneLineageSummary` emitted by `crates/cannabis-onc-ingest`) hashes the canonical sorted-key JSON of the row content itself (excluding `provenance_sha256`), enabling tamper detection of any field edit.
- **HPA License Isolation:** Human Protein Atlas entries (`CC-BY-SA-3.0`) stay in `data/curated/2b_hpa_cc_by_sa.json` with `license_lane = "share_alike_cc_by_sa_3_0"`, separate from `permissive_core` GTEx v2 (`2b_gtex_expression.json`). The CC-BY 4.0 dossier gene panel does not copy HPA tissue-specificity strings.
- **Publisher Abstract Removal:** All 94 PubMed `abstract_excerpt` strings and abstract copies in `provenance.target_text` have been removed from `1c_literature_mechanisms_ici.json` so only factual bibliographic metadata and structured classifications are committed.

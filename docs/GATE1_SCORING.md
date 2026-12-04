# Gate 1 Pan-Cancer Scoring Specification (Phases 1–2)

> **Research-Use-Only Scope:** This specification documents the exact quantitative formula used to generate `data/curated/2e_gate1_ranking_table.json` and `dossiers/gate1_pancancer_ranking.md` across all 15 surveyed TCGA/MONDO tumor indications. All inputs originate strictly from `LicenseLane::PermissiveCore` artifacts under `data/curated/`; zero inputs come from `exploratory_noncommercial/` (e.g., AlphaGenome).

---

## 1. Composite Formula & Input Weights

For each surveyed tumor indication $i$, the Gate 1 antitumor prioritization score $S_i \in [0, 100]$ is computed as:

$$
S_i = 100 \times \left( 0.20\,s_{\text{clin},i} + 0.20\,s_{\text{lit},i} + 0.15\,s_{\text{OT},i} + 0.25\,s_{\text{somatic},i} + 0.20\,s_{\text{safety},i} \right)
$$

Every subscore is bounded on $[0, 1]$ and rounded to 3 decimal places in `subscores`; $S_i$ is rounded to 2 decimal places in `gate1_composite_score`.

| Subscore Key | Weight | Exact Mathematical Definition | Source File (`data/curated/`) | Endpoint Scope |
| :--- | :---: | :--- | :--- | :--- |
| `clinical_20pct` ($s_{\text{clin},i}$) | **0.20** | $\min\!\left(1.0,\;\dfrac{\ln(1 + N_{\text{antitumor\_trials},i})}{\ln(1 + 8)}\right)$ | `1b_clinical_trials.json` | **Antitumor only** (`endpoint_class == "antitumor"`, 15 trials total). Supportive-care trials (103 trials) have weight **0.00**. |
| `literature_20pct` ($s_{\text{lit},i}$) | **0.20** | $\min\!\left(1.0,\;\dfrac{\ln(1 + N_{\text{lit},i} + 2\,N_{\text{rescue\_ko},i})}{\ln(1 + 45)}\right)$ | `1c_literature_mechanisms_ici.json` | Mechanistic/clinical literature counts per `primary_tumor` + 2x weight for antagonist/KO rescue mentions (see Section 2 audit note). |
| `opentargets_15pct` ($s_{\text{OT},i}$) | **0.15** | $\min\!\left(1.0,\;\dfrac{\Sigma_{\text{OT\_therap},i}}{1.75}\right)$ | `2a_opentargets_pancancer.json` | Sum of Open Targets overall scores across the 12 therapeutic targets (`CNR1`, `CNR2`, `GPR55`, `GPR18`, `GPR119`, `TRPV1`, `TRPV2`, `TRPA1`, `TRPM8`, `PPARG`, `FAAH`, `MGLL`); excludes `ABCB1`/`ABCG2`/`CYP*`. For `TCGA-BRCA`, includes $+0.5 \times \Sigma_{\text{OT,TNBC}}$ (`MONDO:0005494`). |
| `somatic_tcga_25pct` ($s_{\text{somatic},i}$) | **0.25** | $\min\!\left(1.0,\; 0.55\dfrac{\bar{L}_{9,i}}{8.0} + 0.25\dfrac{K_{\ge 10,i}}{9.0} + 0.20\dfrac{\bar{L}_{\text{immune3},i}}{8.0}\right)$ | `2d_somatic_tcga_cbioportal.json` | $\bar{L}_{9,i}$: mean `mean_log2_rsem_plus1` across 9 actionable genes (`CNR1`, `CNR2`, `GPR55`, `GPR18`, `TRPV1`, `TRPV2`, `PPARG`, `FAAH`, `MGLL`). $K_{\ge 10,i}$: count of those 9 genes with `median_rsem >= 10.0`. $\bar{L}_{\text{immune3},i}$: mean `mean_log2_rsem_plus1` of `CNR2`, `GPR55`, `TRPV2`. |
| `ici_cyp_safety_20pct` ($s_{\text{safety},i}$) | **0.20** | Pre-specified regimen compatibility score $\in [0.20, 0.90]$ reflecting 1L PD-1/PD-L1 ICI blunting risk and CYP2C9/2C19/3A4 + P-gp/BCRP DDI burden | `1b_clinical_trials.json`, `1c_literature_mechanisms_ici.json`, `1d_openfda_labels_ddi.json`, `1d_openfda_faers_signals.json` | Penalizes 1L ICI-standard tumors (`SKCM` 0.25, `LUAD`/`KIRC` 0.30, `HNSC` 0.35) and cirrhotic/CYP3A4+ICI risk (`LIHC` 0.20); rewards non-CYP/non-ICI regimens (`GBM` 0.90, `LGG`/`PAAD` 0.85). |

---

## 2. Strict Separation of Antitumor vs. Supportive-Care Evidence

1. **Clinical Trials (`1b_clinical_trials.json` -> `2e_gate1_ranking_table.json`):**
   - Every one of the **118** verified ClinicalTrials.gov records carries an explicit binary `endpoint_class`: **`antitumor`** (15 trials) vs. **`supportive_care`** (103 trials).
   - **Never summed together:** `clinical_20pct` counts **only** `antitumor_trials_count` (15 trials). Supportive-care trial counts are reported separately in `supportive_care_trials_count_excluded_from_score` (weight **0.00** in `gate1_composite_score`) and in `1b_clinical_trials_summary.json`.
   - For example, `TCGA-BRCA` has **12** supportive-care trials (pain/arthralgia/CINV/QOL) and **2** direct antitumor trials (`NCT06148038`, `NCT05016349`); only the **2** antitumor trials enter `clinical_20pct` (`0.500`).
2. **openFDA Labels & FAERS (`1d_openfda_*.json`):**
   - Approved cannabinoid labels (`MARINOL`, `SYNDROS`, `CESAMET` tagged `endpoint_class: "supportive_care"`; `EPIDIOLEX` epilepsy/DDI baseline and FAERS pharmacovigilance probes tagged `endpoint_class: null`) inform **only** the `ici_cyp_safety_20pct` DDI/safety penalty and never add positive antitumor efficacy credit.
3. **Literature Transparency Audit (`1c_literature_mechanisms_ici.json`):**
   - In the frozen Phase 1–2 run (`2e_gate1_ranking_table.json`), `literature_records_count` aggregated `1c` records by `primary_tumor`. Schema auditing identified two non-antitumor edge rows inside those per-tumor buckets: `PMID:42603608` (CBD/TMZ antidepressant-like behavior in GBM mice, tagged `endpoint_class: "supportive_care"`, 1 of 38 GBM records) and `PMID:41008526` (CBD dermatology review, tagged `endpoint_class: null`, 1 of 7 melanoma records).
   - Per Gate 1 freeze policy, scores in `2e_gate1_ranking_table.json` are preserved verbatim without recalculation; excluding those two rows would shift `TCGA-GBM` by `-0.00` (still capped at `1.000` on `literature_20pct`) and `TCGA-SKCM` by `-0.74` points (`38.80 -> 38.06`), with **zero change to any indication rank**.

---

## 3. Exact 15-Indication Score Table (Matches `2e_gate1_ranking_table.json` & `dossiers/gate1_pancancer_ranking.md`)

| Rank | Cohort | Indication (`MONDO`) | Antitumor Trials (Wt 0.20) | Supportive Trials (Wt 0.00) | Lit (KO/Rescue) | OT Sum | TCGA Log2 | `s_clin` | `s_lit` | `s_OT` | `s_somatic` | `s_safety` | **Gate 1 Score** |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | `TCGA-GBM` | glioblastoma (`MONDO:0018177`) | 8 | 3 | 38 (4) | 0.7848 | 6.151 | 1.000 | 1.000 | 0.448 | 0.718 | 0.900 | **82.68** |
| **2** | `TCGA-BRCA` | breast carcinoma (`MONDO:0004989`) | 2 | 12 | 9 (1) | 1.7418 | 6.020 | 0.500 | 0.649 | 0.995 | 0.713 | 0.650 | **68.75** |
| **3** | `TCGA-PAAD` | pancreatic ductal adenocarcinoma (`MONDO:0005184`) | 2 | 3 | 9 (5) | 0.0000 | 6.793 | 0.500 | 0.782 | 0.000 | 0.786 | 0.850 | **62.29** |
| 4 | `TCGA-DLBC` | diffuse large B-cell lymphoma (`MONDO:0018905`) | 0 | 2 | 5 (1) | 0.0000 | 7.386 | 0.000 | 0.543 | 0.000 | 0.956 | 0.700 | **48.77** |
| 5 | `TCGA-PRAD` | prostate carcinoma (`MONDO:0005159`) | 1 | 1 | 1 (1) | 0.3687 | 5.863 | 0.315 | 0.362 | 0.211 | 0.658 | 0.700 | **47.15** |
| 6 | `TCGA-COAD` | colorectal carcinoma (`MONDO:0024331`) | 0 | 3 | 8 (1) | 0.0000 | 6.192 | 0.000 | 0.626 | 0.000 | 0.695 | 0.750 | **44.89** |
| 7 | `TCGA-LAML` | acute myeloid leukemia (`MONDO:0018874`) | 0 | 2 | 5 (1) | 0.0000 | 6.613 | 0.000 | 0.543 | 0.000 | 0.858 | 0.600 | **44.31** |
| 8 | `TCGA-SKCM` | melanoma (`MONDO:0005105`) | 0 | 1 | 7 (0) | 0.4589 | 5.763 | 0.000 | 0.543 | 0.262 | 0.760 | 0.250 | **38.80** |
| 9 | `TCGA-LIHC` | hepatocellular carcinoma (`MONDO:0007256`) | 1 | 0 | 0 (0) | 1.2948 | 6.018 | 0.315 | 0.000 | 0.740 | 0.642 | 0.200 | **37.47** |
| 10 | `TCGA-LGG` | astrocytoma (`MONDO:0019781`) | 0 | 0 | 1 (0) | 0.0000 | 5.861 | 0.000 | 0.181 | 0.000 | 0.654 | 0.850 | **36.97** |
| 11 | `TCGA-LUAD` | non-small cell lung carcinoma (`MONDO:0005233`) | 0 | 3 | 1 (0) | 0.3755 | 6.728 | 0.000 | 0.181 | 0.215 | 0.812 | 0.300 | **33.13** |
| 12 | `TCGA-OV` | ovarian carcinoma (`MONDO:0005140`) | 0 | 0 | 0 (0) | 0.0000 | 5.283 | 0.000 | 0.000 | 0.000 | 0.623 | 0.600 | **27.58** |
| 13 | `TCGA-BLCA` | urothelial carcinoma (`MONDO:0040679`) | 0 | 1 | 0 (0) | 0.0000 | 5.894 | 0.000 | 0.000 | 0.000 | 0.638 | 0.550 | **26.95** |
| 14 | `TCGA-KIRC` | clear cell renal cell carcinoma (`MONDO:0005005`) | 0 | 0 | 0 (0) | 0.0000 | 6.749 | 0.000 | 0.000 | 0.000 | 0.805 | 0.300 | **26.13** |
| 15 | `TCGA-HNSC` | head and neck squamous cell carcinoma (`MONDO:0010150`) | 0 | 2 | 0 (0) | 0.2519 | 5.307 | 0.000 | 0.000 | 0.144 | 0.640 | 0.350 | **25.16** |

---

## 4. Curated Row Provenance & Schema Coverage Audit

Every row across all curated data tables under `data/curated/` carries `source_id`, `evidence_tier` (`{in_vitro, in_vivo, in_silico, clinical}` or `null` when non-empirical/ambiguous), `endpoint_class` (`{antitumor, supportive_care}` or `null` when non-endpoint reference/DDI metadata), `license_lane` (`permissive_core`), and `provenance_sha256` (`SHA-256(source_db|source_id|retrieved_utc)`):

- **`1b_clinical_trials.json` (118/118 complete):** 100% populated (`NCT` `source_id`, `evidence_tier = "clinical"`, `endpoint_class` = 15 `antitumor` / 103 `supportive_care`).
- **`1c_literature_mechanisms_ici.json` (153 rows):** 100% carry `PMID`/`DOI` `source_id`, `license_lane`, and `provenance_sha256`. Empirical tiers populated strictly from existing data (`47 in_vitro`, `32 in_vivo`, `8 clinical`, `3 in_silico`); **73** rows leave `evidence_tier` and/or `endpoint_class` as `null` rather than inventing values (54 title-only OpenAlex records without abstracts, 8 review articles, 1 non-empirical preprint, and 10 non-oncology/unspecified-tumor background papers).
- **`1d_openfda_*.json`:** `MARINOL`, `SYNDROS`, and `CESAMET` carry `clinical` / `supportive_care`; `EPIDIOLEX` (non-oncology epilepsy approval / DDI baseline) and the 19 FAERS pharmacovigilance rows carry `clinical` / `endpoint_class: null`.
- **`1e_citation_audit_summary.json` (10 refs):** 9 empirical references populated with exact `evidence_tier` and `endpoint_class = "antitumor"`; `ref-10` (2025 immunology review spanning both irAEs and ICI outcomes) leaves `evidence_tier: null` and `endpoint_class: null`.
- **Reference/Omics Tables (`1a`, `2a`, `2b`, `2c`, `2d`, `2e`):** 100% carry `source_id`, `evidence_tier` (`in_silico` for ontologies/Open Targets/GTEx/HPA/Reactome/QuickGO/Gate 1 composite; `clinical` for TCGA human tumors; `in_vitro` for CCLE cell lines), `license_lane = "permissive_core"`, and `provenance_sha256`. Non-endpoint reference rows (`1a`, `2a`–`2d`) set `endpoint_class: null` by design; `2e_gate1_ranking_table.json` sets `endpoint_class: "antitumor"`.

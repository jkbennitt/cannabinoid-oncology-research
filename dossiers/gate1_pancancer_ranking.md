# Gate 1 Dossier: Pan-Cancer Indication Ranking & Target-Biology Baseline (Phases 1–2)

> **Research-Use-Only Guardrail:** This dossier is a computational pharmacology and target-biology evidence synthesis for preclinical hypothesis generation and wet-lab collaborator planning. It does not establish clinical efficacy or provide clinical guidance. Every table separates **(1) antitumor-intent vs. supportive/palliative care** and **(2) preclinical mechanisms vs. human clinical or spontaneous pharmacovigilance data**. All `PermissiveCore` datasets reside under Apache-2.0 (code) / CC-BY 4.0 (curated metadata); Human Protein Atlas (`CC-BY-SA-3.0`) annotations are isolated in `data/curated/2b_hpa_cc_by_sa.json`; zero `exploratory_noncommercial/` outputs or copyrighted full-text PDFs/abstracts are committed.

## 1. Executive Gate 1 Summary (Not Yet Locked — Pending Reviewer Decision)

| Track | Top Candidate Indication | Ontology / TCGA Cohort | 4-Comp Objective (/100) | 5-Comp w/ Safety (/100) | Primary Actionable Targets (Human Data) | Preclinical Study-Design Constraints (With Evidence Tier) |
| :--- | :--- | :--- | :---: | :---: | :--- | :--- |
| **1. CNS Solid Tumor** | **Glioblastoma (GBM)** | `MONDO:0018177` / `TCGA-GBM` (n=160) | **85.99** (#1) | **86.78** (#1) | `CNR1` (1190.1 RSEM), `MGLL` (2233.1), `TRPV2` (252.2; OT 0.0638), `GPR55` (11.9; OT 0.0931), `PPARG` (61.5; OT 0.3499) | **PK/BBB constraint (`in_silico` TCGA/GTEx):** require `CNS MPO >= 4` and P-gp/BCRP efflux screening (`ABCG2` 787.2, `ABCB1` 324.8). Bulk TCGA-GBM `CNR2` median RSEM is **0.0** (`p90 = 1.11`, microglia-restricted); do not rely on tumor-intrinsic CB2 alone. Temozolomide showed no nabiximols PK interaction in Phase 1b (`clinical` `PMID:33623076`). |
| **2. Peripheral Solid Tumor** | **Breast Carcinoma** | `MONDO:0004989` / `TCGA-BRCA` (n=1082) | **67.67** (#2) | **65.91** (#2) | `PPARG` (OT 0.4563), `TRPV1` (OT 0.1049), `TRPV2` (200.2 RSEM; OT 0.1018), `CNR2` (OT 0.0953; `p90 = 12.97`), `MGLL` (1290.4), `FAAH` (560.8) | **Selectivity constraint (`in_silico` OT/GTEx):** prioritize CB2/GPR55-selective or peripherally restricted scaffolds to limit `CNR1` CNS liabilities (29 OT safety events vs. 5 for `CNR2`). **ADME/DDI design constraint (`clinical` FDA SPL `EPIDIOLEX`/`MARINOL` + FAERS):** include CYP2C9/2C19/3A4/P-gp inhibition profiling in Phase 3–4 for regimens containing CYP/efflux substrates (e.g., tamoxifen, paclitaxel, everolimus). **ICI design constraint (`in_vivo` `PMID:35383142`; observational `PMID:30670598`, `PMID:32872248`):** model CB2-mediated T-cell JAK1/STAT suppression as a confounding interaction variable in PD-L1+ TNBC ICI models. |
| *Peripheral Swap-In (#3)* | *Pancreatic Ductal Adenocarcinoma (PDAC)* | `MONDO:0005184` / `TCGA-PAAD` (n=177) | **64.72** (#3) | **65.13** (#3) | `MGLL` (4476.4 RSEM), `PPARG` (607.1; OT 0.2990), `TRPV2` (493.2), `GPR55` (13.6; OT 0.0395; scored KPC KO `PMID:30061636`), `CNR2` (`p90 = 39.11`) | **ADME/DDI design constraint (`clinical` FDA SPL + `NCT02423239`):** PDAC SOC includes **nab-paclitaxel** (CYP2C8/CYP3A4/P-gp; used in `NCT02423239`) and **irinotecan** (FOLFIRINOX; CYP3A4/UGT1A1/ABCG2); only gemcitabine monotherapy is non-CYP (cytidine deaminase). Scored literature includes CB2-antagonist rescue (`SR144528` in Panc-1, `in_vitro` `PMID:36880938`) and `Gpr55` KO plus GPR55-antagonist/gemcitabine in KPC mice (`in_vivo` `PMID:30061636`). TCGA actionable mean log2 remains `6.793`. |
| *CB2+ Immune Benchmark* | *Diffuse Large B-Cell Lymphoma (DLBCL)* | `MONDO:0018905` / `TCGA-DLBC` (n=48) | **48.81** (#8) | **52.48** (#6) | `CNR2` (**337.8** RSEM, `p90 = 753.22`), `GPR18` (270.9), `GPR55` (43.1), `TRPV2` (1529.7) | Zero dedicated DLBCL cannabinoid trials and preclinical CAR-T suppression with CBD (`in_vitro` `PMID:37878339`); retain CCLE `PFEIFFER`/`DB` lines as Phase 3–5 CB2/GPR55 cellular positive controls. |

---

## 2. Standardized 17-Gene Target Panel, Tractability & Normal Expression Baseline

Core panel: **17 standardized human genes** (`1a_target_panel_standardized.json`, `2a_opentargets_pancancer.json`, `2b_gtex_expression.json` [`permissive_core`]). Human Protein Atlas tissue-specificity strings remain only in `2b_hpa_cc_by_sa.json` (`CC-BY-SA-3.0`) and are not copied into this CC-BY 4.0 table.

| Symbol | Category | Ensembl Gene (GRCh38) | UniProt (aa) | OT SM Tractability Flags | OT Safety Events | GTEx CNS Max (TPM) | GTEx Immune Max (TPM) | GTEx Liver (TPM) |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `CNR1` | Receptor/Channel | `ENSG00000118432` | `P21554` (472) | 4 | **29** | **33.24** | 3.85 | 0.06 |
| `CNR2` | Receptor/Channel | `ENSG00000188822` | `P34972` (360) | 4 | **5** | **0.01** | **17.54** | 0.07 |
| `GPR55` | Receptor/Channel | `ENSG00000135898` | `Q9Y2T6` (319) | 3 | 0 | 1.64 | **21.68** | 0.04 |
| `GPR18` | Receptor/Channel | `ENSG00000125245` | `Q14330` (331) | 2 | 0 | 0.19 | **11.22** | 0.28 |
| `GPR119` | Receptor/Channel | `ENSG00000147262` | `Q8TDV5` (335) | 4 | 0 | 0.00 | 0.00 | 0.00 |
| `TRPV1` | Receptor/Channel | `ENSG00000196689` | `Q8NER1` (839) | 4 | 1 | 22.74 | 7.05 | 13.62 |
| `TRPV2` | Receptor/Channel | `ENSG00000187688` | `Q9Y5S1` (764) | 1 | 0 | 7.36 | **85.26** | 2.21 |
| `TRPA1` | Receptor/Channel | `ENSG00000104321` | `O75762` (1119) | 4 | 0 | 0.07 | 0.25 | 0.01 |
| `TRPM8` | Receptor/Channel | `ENSG00000144481` | `Q7Z2W7` (1104) | 4 | 0 | 0.11 | 0.04 | 7.75 |
| `PPARG` | Receptor/Channel | `ENSG00000132170` | `P37231` (505) | 5 | 20 | 1.64 | 6.51 | 2.02 |
| `FAAH` | Endocannabinoid Enzyme | `ENSG00000117480` | `O00519` (579) | 3 | 8 | 68.64 | 9.23 | 34.84 |
| `MGLL` | Endocannabinoid Enzyme | `ENSG00000074416` | `Q99685` (303) | 5 | 0 | 72.44 | 37.83 | 31.49 |
| `ABCB1` | Efflux Transporter | `ENSG00000085563` | `P08183` (1280) | 4 | 72 | 13.93 | 4.92 | 7.14 |
| `ABCG2` | Efflux Transporter | `ENSG00000118777` | `Q9UNQ0` (655) | 3 | 14 | 17.12 | 0.65 | 3.62 |
| `CYP2C9` | CYP450 Enzyme | `ENSG00000138109` | `P11712` (490) | 4 | 14 | 0.04 | 0.03 | **427.58** |
| `CYP2C19` | CYP450 Enzyme | `ENSG00000165841` | `P33261` (490) | 3 | 17 | 0.07 | 0.01 | **15.79** |
| `CYP3A4` | CYP450 Enzyme | `ENSG00000160868` | `P08684` (503) | 5 | 18 | 0.49 | 0.37 | **338.26** |

### Mandatory Biological Positive & Negative Controls (All Passed)

| Control | Dataset | Observed Quantitative Metric | Status |
| :--- | :--- | :--- | :---: |
| `CNR1` CNS enrichment | GTEx v2 | `CNS_max = 33.24 TPM` (`Brain_Cerebellar_Hemisphere`) vs. `Immune_max = 3.85 TPM` (ratio **8.62x**) | **PASS** |
| `CNR2` Immune vs. CNS specificity | GTEx v2 | `Immune_max = 17.54 TPM` (`Spleen`) vs. `CNS_max = 0.01 TPM` (CNS/Immune ratio **0.001**) | **PASS** |
| `CYP3A4` Hepatic ADME specificity | GTEx v2 | `Liver = 338.26 TPM` vs. `CNS_max = 0.49 TPM` (`CYP2C9` Liver = 427.58 TPM) | **PASS** |
| `CNR1` CNS tumor expression | TCGA PanCancer Atlas | #1 `TCGA-GBM` (1190.1 RSEM, 100% >=10), #2 `TCGA-LGG` (586.8); CCLE #1/#2 `KNS42`/`U251MG` | **PASS** |
| `CNR2` Lymphoid tumor expression | TCGA PanCancer Atlas | #1 `TCGA-DLBC` (337.8 RSEM, `p90 = 753.22`), #2 `TCGA-LAML` (48.7); CCLE `KHYG`/`PFEIFFER`/`DB` | **PASS** |
| `TRPM8` Prostate & `CYP3A4` Liver controls | TCGA PanCancer Atlas | `TRPM8` #1 `TCGA-PRAD` (9853.6 RSEM); `CYP3A4` #1 `TCGA-LIHC` (1838.3 RSEM) | **PASS** |

---

## 3. Phase 1 Audit: ClinicalTrials.gov, Experimental Literature, openFDA & Citation Check

### 3.1 ClinicalTrials.gov Oncology Audit (`data/curated/1b_clinical_trials.json`)

Querying ClinicalTrials.gov API v2 yielded **118 verified cannabinoid oncology trials** (excluding 29 non-cannabinoid acronym/healthy-volunteer false positives):
- **Supportive Care / Palliative / Observational:** **103 / 118 (87.3%)** (weight `0.00` in Gate 1 antitumor scores).
- **Antitumor-Intent Trials (Interventional):** **15 / 118 (12.7%)** representing **14 distinct clinical studies** after collapsing `NCT01812603` (Part 1, open-label, n=6) and `NCT01812616` (Part 2, randomized, n=21) into one study (`GWCA1208`).
- **Primary Endpoint Caveat:** **9 of 15 antitumor-intent NCTs (8 of 14 distinct studies)** have **safety / DLT / MTD** primary endpoints (not efficacy); only 6 of 14 distinct studies list survival, response, tumor-size, or proliferation/apoptosis primary endpoints.
- **Uniform Multi-Tumor Rule:** Multi-tumor studies (`NCT03607643`: `GBM`, `PAAD`, `LIHC`, `COAD`; `NCT02423239`: `PAAD`, `LIHC`) are credited consistently (1 distinct study) to every surveyed TCGA cohort explicitly matched in `conditionsModule.conditions` or `briefTitle`.

| Study Group / NCT ID | Attributed Cohort(s) | Phase | Status | N | Primary Endpoint Class | Intervention(s) & Key Caveat |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `NCT05629702` (ARISTOCRAT) | `TCGA-GBM` | Phase 2 | Active, Not Recruiting | 122 | Efficacy (OS) | Nabiximols + TMZ vs. Placebo |
| `GWCA1208` (`NCT01812603` + `NCT01812616`) | `TCGA-GBM` | Phase 1/2 | Completed | 6 + 21 | Safety / AEs | Sativex + dose-intense TMZ. **Phase 1b caveat (`PMID:33623076`):** n=21 (12 vs 9), 1-yr OS 83% vs 44% (p=0.042) with **two early deaths within 40 days in the placebo arm**; 6-mo PFS was 33% in both arms; authors concluded an adequately powered RCT is needed. |
| `NCT03529448` (GEINO 1601) | `TCGA-GBM` | Phase 1/2 | Completed | 33 | Safety / MTD | TN-TC11G (THC+CBD) + TMZ + RT |
| `NCT01654497` | `TCGA-GBM` | Phase 1 | Completed | 26 | Safety / DLT / MTD | Dexanabinol |
| `NCT03246113` | `TCGA-GBM` | Phase 1 | Terminated | 1 | Safety / Tolerability | Cannabis + TMZ + RT |
| `NCT07909811` | `TCGA-GBM` | Phase 1 | Not Yet Recruiting | 6 | Safety / RLT | Bevacizumab + Cannabinoids |
| `NCT03607643` *(multi-tumor)* | `TCGA-GBM`, `TCGA-PAAD`, `TCGA-LIHC`, `TCGA-COAD` | Phase 1/2 | Unknown | 160 | Efficacy (Response rate) | CBD + SOC regimens (also includes multiple myeloma & gallbladder) |
| `NCT02423239` *(multi-tumor)* | `TCGA-PAAD`, `TCGA-LIHC` | Phase 1 | Unknown | 112 | Safety / MTD / AEs | Dexanabinol + Gemcitabine/Nab-paclitaxel or Sorafenib |
| `NCT06148038` | `TCGA-BRCA` | Phase 1 | Recruiting | 84 | Biomarker (Prolif./Apoptosis) | Oral CBD vs. Control |
| `NCT05016349` | `TCGA-BRCA` | Phase 3 | Unknown | 160 | Efficacy / Biomarker (CK5, pCR) | Quadrate combo (incl. CBD) |
| `NCT04428203` | `TCGA-PRAD` | Phase 1 | Completed | 21 | Safety / DLT | Epidiolex (CBD) |
| `NCT06518434` | `TCGA-LIHC` | Phase 2 | Recruiting | 20 | Efficacy (Tumor size) | Cannabis Oil |
| `NCT01489826` | *(solid tumors, mixed)* | Phase 1 | Completed | 40 | Safety / DLT | Dexanabinol |
| `NCT02255292` | *(solid tumors, mixed)* | Phase 2 | Unknown | 60 | Efficacy (ORR RECIST 1.1) | Pure CBD monotherapy |

**ICI-Interaction Clinical Trials (3 Supportive/Observational/Avoidance):** `NCT05520294`, `NCT06206941` (IMPACT, Recruiting), and `NCT07661459` (OAT ICI Phase 2 testing THC avoidance during ICI, Recruiting).

### 3.2 Experimental Literature & Citation Verification (`1c_literature_mechanisms_ici.json` & `1e_citation_audit_summary.json`)

- **Strict Review/Non-Oncology Filtering (`scripts/pipeline_1c_literature.py`):** Of 154 curated bibliographic records (abstract prose omitted to avoid publisher copyright issues), **95** are PubMed/OpenAlex reviews, editorials, or title-only entries (`evidence_tier = null`, excluded from experimental scores), and **44** are verified **experimental antitumor** records (`in_vitro`, `in_vivo`, or `clinical`): GBM/CNS (16), Breast (4), Colorectal (4), Melanoma (4), PDAC (4, including scored `in_vivo` `PMID:30061636`; islet papers `PMID:23499687`/`26494286`/`27607913` remain excluded and A375 `PMID:25974027` remains melanoma), Hematologic (2), Prostate (1), and pan-cancer/other (9).
- **Receptor-Antagonist / KO Rescue Audit:** `1c` counts **2** abstract-verified receptor KO or antagonist antitumor rows. `PMID:36880938` (`SR144528` CB2 antagonist abolished `(±)5-epi-CP55,940` apoptosis in Panc-1 PDAC and PC-3 prostate cells, `in_vitro`). `PMID:30061636` (Ferro 2018, Oncogene, `1e` `ref-5`) is scored on PDAC as `in_vivo` / `antitumor` / `receptor_rescue_or_ko_verified`. PubMed pubtypes are `Journal Article` and `Research Support, Non-U.S. Gov't`. The title and abstract support `Gpr55` genetic ablation in KPC mice, GPR55 antagonist plus gemcitabine in those mice, and in vitro growth reduction.
- **`PMID:35403130` (Likar 2021):** PubMed pubtype is `Journal Article` only. The title (`Patients With Glioblastoma Multiforme`) and abstract (retrospective patient cohort, survival readout) determine `evidence_tier = clinical` and `endpoint_class = antitumor`, replacing the prior `in_vitro` tag. The row stays inside the GBM experimental-antitumor count (16).
- **ICI-Interaction Evidence Precision:**
  - `Taha et al. 2019` (`PMID:30670598`, retrospective observational, n=140 nivolumab in melanoma/NSCLC/ccRCC): cannabis use was associated with **lower response rate only** (`15.9%` vs. `37.5%`, `p=0.016`, OR=3.13); cannabis was **not** a significant factor for PFS or OS.
  - `Bar-Sela et al. 2020` (`PMID:32872248`, prospective observational, n=102; **published 2022 erratum** `PMID:35454955`, `doi:10.3390/cancers14081957` noted in `1e`): cannabis use correlated with shorter time to tumor progression and overall survival alongside fewer irAEs.
  - `Xiong et al. 2022` (`PMID:35383142`, **`in_vivo`** mouse knock-in model + patient serum AEA association, not a clinical trial): THC and anandamide impaired T-cell antitumor immunity via CNR2 binding to JAK1 and inhibiting STAT signaling.
  - `Vigano et al. 2025` (`PMID:40109334`, **review**, `evidence_tier = null`): notes attenuation of irAEs with **no significant beneficial effect on OS/PFS/relapse** and adverse CB2 immunosuppression concern.
- **Citation Audit (`1e_citation_audit_summary.json`):** 10/10 DOIs verified (`9 CORRECT`, `1 MINOR_INCONSISTENCY`, `0 MAJOR`); 7 OA PDFs fact-checked in local artifacts only (**31 SUPPORTED, 0 CONTRADICTED, 6 INCONCLUSIVE, 14 NO_FULLTEXT**); Brookes 2024 (`PMID:39516685`, `ref-3`) aligned as `in_vitro` in both `1c` and `1e`.

### 3.3 openFDA Labeling & FAERS Oncology DDI Baseline (`1d_openfda_*.json`)

*Caveat: FAERS spontaneous reports reflect co-reporting volume and cannot establish incidence rates or causality.*

| Product (Generic) | SPL `set_id` | Labeled CYP / Transporter Flags | Total FAERS Reports | DDI / Hepatotoxicity Reports |
| :--- | :--- | :--- | :---: | :---: |
| **Epidiolex** (Cannabidiol) | `8bf27097-4870-43fb-94f0-f3d0871d1eec` | `CYP2C9`, `CYP2C19`, `CYP3A4`, `CYP1A2`, `CYP2B6`, `CYP2C8`, `UGT1A9`, `UGT2B7`, `P-gp`, `BCRP`, `BSEP` | 24,103 | 724 |
| **Marinol / Syndros** (Dronabinol) | `d0efeeec-640d-43c3-8f0a-d31324a11c68` / `3cdcb4f5-5af9-4ff7-b535-2a5cf4c6da89` | `CYP2C9`, `CYP3A4` | 8,108 | 209 |
| **Cesamet** (Nabilone) | `83c7ac15-ece9-47de-b83c-d575544fa449` | `CYP1A2`, `CYP2C8` | 2,055 | 41 |
| **Sativex** (Nabiximols) | *(non-US label)* | THC/CBD composite CYP profile | 897 | 38 |

FAERS co-exposure probes: `CBD+Clobazam` (903 control), `Dronabinol+Warfarin` (114 control), `CBD+Everolimus` (72), `CBD+Tacrolimus` (67), `Dronabinol+Paclitaxel` (67), `CBD+Paclitaxel` (53), `CBD+Tamoxifen` (48), `Dronabinol+Nivolumab` (73), `Dronabinol+Pembrolizumab` (24), `CBD+Nivolumab` (22), `CBD+Temozolomide` (19), `Dronabinol+Temozolomide` (7).

---

## 4. Phase 2 Pathways, PPI Networks & Rust Somatic TCGA/CCLE Mapping

- **Reactome (`2c_pathways_ppi_go.json`, Human `R-HSA-*`, FDR < 0.05):** `R-HSA-3295583` (*TRP channels*, 4/32, `FDR = 1.72e-3`), `R-HSA-9841922` (*MLL4/MLL3 regulation of PPARG target genes*, 5/139, `FDR = 1.32e-2`).
- **STRING (`Homo sapiens`, Taxon `9606`):** 17/17 mapped; 66 intra-panel edges (`score >= 0.4`), 69 extended edges (`score >= 0.7`), forming GPCR/hydrolase (`CNR1–GPR55` 0.983, `CNR1–CNR2` 0.981, `FAAH–MGLL` 0.974), TRP (`TRPV1–TRPM8` 0.994), and ADME (`CYP2C9–CYP2C19` 0.988, `ABCB1–CYP3A4` 0.886) modules.
- **QuickGO (`ECO:0000269` experimental human):** All 17 proteins annotated.

### Pan-Cancer Somatic Expression Matrix (`data/curated/2d_somatic_tcga_cbioportal.json`)

Ingested via standalone Rust CLI (`cannabis-onc ingest-somatic`; NCI GDC `Data Release 46.0` + cBioPortal TCGA PanCancer Atlas 2018, 15 cohorts, 255 rows, n=5,781 tumors + Broad CCLE 2019 n=1,156 cell lines). Values are exact median RSEM (`CNR2` shows `median (p90)`):

| Cohort | N | `CNR1` | `CNR2` (p90) | `GPR55` | `TRPV2` | `PPARG` | `FAAH` | `MGLL` | `ABCB1` | `ABCG2` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `TCGA-GBM` | 160 | 1190.1 | 0.0 (1.11) | 11.9 | 252.2 | 61.5 | 128.6 | 2233.1 | 324.8 | 787.2 |
| `TCGA-LGG` | 514 | 586.8 | 0.0 (0.83) | 6.5 | 108.7 | 31.3 | 331.4 | 2529.7 | 575.4 | 1045.6 |
| `TCGA-BRCA` | 1082 | 18.7 | 1.4 (12.97) | 8.1 | 200.2 | 118.8 | 560.8 | 1290.4 | 57.3 | 55.9 |
| `TCGA-PAAD` | 177 | 59.3 | 2.4 (39.11) | 13.6 | 493.2 | 607.1 | 397.7 | 4476.4 | 301.9 | 71.6 |
| `TCGA-DLBC` | 48 | 182.9 | 337.8 (753.22) | 43.1 | 1529.7 | 56.0 | 36.5 | 1348.4 | 79.3 | 14.1 |
| `TCGA-LAML` | 173 | 3.6 | 48.7 (115.19) | 75.6 | 1180.0 | 14.6 | 297.0 | 949.0 | 95.3 | 10.6 |
| `TCGA-COAD` | 592 | 4.0 | 0.9 (4.96) | 10.1 | 189.0 | 1268.7 | 856.4 | 3109.6 | 479.2 | 24.4 |
| `TCGA-LUAD` | 510 | 71.3 | 5.4 (26.71) | 13.5 | 440.5 | 284.1 | 369.2 | 3857.0 | 45.4 | 66.4 |
| `TCGA-SKCM` | 443 | 12.8 | 1.3 (25.55) | 15.7 | 2483.1 | 51.9 | 26.0 | 747.4 | 46.0 | 46.4 |
| `TCGA-PRAD` | 493 | 16.3 | 0.7 (5.22) | 5.7 | 111.0 | 66.4 | 3000.3 | 1238.0 | 197.6 | 174.7 |
| `TCGA-LIHC` | 366 | 4.4 | 0.6 (3.82) | 3.9 | 170.8 | 423.7 | 683.1 | 3358.2 | 1488.9 | 371.0 |
| `TCGA-KIRC` | 510 | 27.2 | 1.6 (5.98) | 14.9 | 503.3 | 466.6 | 492.5 | 6622.9 | 682.0 | 328.1 |
| `TCGA-BLCA` | 407 | 8.5 | 0.6 (7.91) | 5.1 | 155.2 | 2230.3 | 519.5 | 521.4 | 31.9 | 44.7 |
| `TCGA-HNSC` | 515 | 5.0 | 1.2 (8.29) | 12.9 | 222.2 | 27.6 | 184.3 | 1501.9 | 28.2 | 37.3 |
| `TCGA-OV` | 300 | 10.6 | 0.5 (2.49) | 7.5 | 165.7 | 45.1 | 310.1 | 651.8 | 21.8 | 52.1 |

**Top Broad CCLE Positive-Control Cell Lines:** `CNR1`: `KNS42` (138.3), `U251MG` (130.0); `CNR2`: `KHYG` (40.8), `PFEIFFER` (24.5), `DB` (17.3); `GPR55`: `SMZ1` (52.0), `LNZ308` (29.2), `DU4475` (29.1); `TRPV2`: `MDST8` (118.2), `SKMEL28` (103.2); `PPARG`: `UMUC9` (301.4), `JOPACA1` (91.5); `MGLL`: `SLR26` (69.8), `AM38` (58.3).

---

## 5. Gate 1 Pan-Cancer Ranking (Both Objective 4-Component & Safety-Sensitivity 5-Component)

Full formula, Open Targets datatype breakdowns, TNBC sensitivity case (`MONDO:0005494`), and source-backed safety rubric are documented in `docs/GATE1_SCORING.md` and `data/curated/2e_gate1_ranking_table.json`.

| 4c Rank | 5c Rank | Cohort | Indication (`MONDO`) | Antitumor Studies | Supportive Trials (Wt 0) | Exp. Antitumor Lit (Rescue) | Official OT Sum | TCGA Log2 | Safety Score | **4-Comp Score** | **5-Comp Score** |
| :---: | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **1** | `TCGA-GBM` | **Glioblastoma** (`MONDO:0018177`) | 7 | 3 | 16 (0) | 0.9356 | 6.151 | 0.900 | **85.99** | **86.78** |
| **2** | **2** | `TCGA-BRCA` | **Breast carcinoma** (`MONDO:0004989`) | 2 | 12 | 4 (0) | 1.2214 | 6.020 | 0.600 | **67.67** | **65.91** |
| **3** | **3** | `TCGA-PAAD` | **Pancreatic ductal adenocarcinoma** (`MONDO:0005184`) | 2 | 3 | 4 (2) | 0.5541 | 6.793 | 0.650 | **64.72** | **65.13** |
| 4 | 4 | `TCGA-COAD` | Colorectal carcinoma (`MONDO:0024331`) | 1 | 3 | 4 (0) | 0.9265 | 6.192 | 0.650 | **57.68** | **59.12** |
| 5 | 7 | `TCGA-SKCM` | Melanoma (`MONDO:0005105`) | 0 | 1 | 4 (0) | 1.1670 | 5.763 | 0.350 | **55.03** | **50.88** |
| 6 | 5 | `TCGA-PRAD` | Prostate carcinoma (`MONDO:0005159`) | 1 | 1 | 1 (0) | 1.2953 | 5.863 | 0.700 | **54.18** | **57.00** |
| 7 | 9 | `TCGA-LIHC` | Hepatocellular carcinoma (`MONDO:0007256`) | 3 | 0 | 0 (0) | 0.9410 | 6.018 | 0.200 | **50.47** | **44.29** |
| 8 | 6 | `TCGA-DLBC` | Diffuse large B-cell lymphoma (`MONDO:0018905`) | 0 | 2 | 2 (0) | 0.6748 | 7.386 | 0.650 | **48.81** | **52.48** |
| 9 | 10 | `TCGA-LUAD` | Non-small cell lung carcinoma (`MONDO:0005233`) | 0 | 3 | 0 (0) | 1.1300 | 6.728 | 0.350 | **41.79** | **40.37** |
| 10 | 8 | `TCGA-LAML` | Acute myeloid leukemia (`MONDO:0018874`) | 0 | 2 | 2 (0) | 0.4096 | 6.613 | 0.600 | **41.76** | **45.95** |
| 11 | 13 | `TCGA-HNSC` | Head and neck SCC (`MONDO:0010150`) | 0 | 2 | 0 (0) | 0.6735 | 5.307 | 0.500 | **29.60** | **33.80** |
| 12 | 15 | `TCGA-KIRC` | Clear cell renal cell carcinoma (`MONDO:0005005`) | 0 | 0 | 0 (0) | 0.3427 | 6.749 | 0.300 | **29.45** | **30.10** |
| 13 | 12 | `TCGA-OV` | Ovarian carcinoma (`MONDO:0005140`) | 0 | 0 | 0 (0) | 0.6423 | 5.283 | 0.700 | **28.61** | **37.02** |
| 14 | 11 | `TCGA-LGG` | Astrocytoma (`MONDO:0019781`) | 0 | 0 | 0 (0) | 0.3934 | 5.861 | 0.850 | **25.70** | **37.91** |
| 15 | 14 | `TCGA-BLCA` | Urothelial carcinoma (`MONDO:0040679`) | 0 | 1 | 0 (0) | 0.4064 | 5.894 | 0.500 | **25.41** | **30.65** |

---

## 6. Upstream Attribution & License Isolation

- **License Isolation:** `PermissiveCore` artifacts (Apache-2.0 / CC-BY 4.0) are verified in `data/curated/MANIFEST.sha256`. Human Protein Atlas (`CC-BY-SA-3.0`) is isolated in `data/curated/2b_hpa_cc_by_sa.json` and its tissue-specificity strings are not copied into this CC-BY 4.0 dossier. Zero `exploratory_noncommercial/` data or copyrighted publisher PDFs/abstracts enter `data/curated/`.
- **Upstream Sources (Logged in `.licenses/`):** Ensembl GRCh38, UniProtKB/Swiss-Prot, EMBL-EBI OLS4 (MONDO CC-BY 4.0, EFO Apache-2.0, Uberon CC-BY 3.0, Mungall et al. *Genome Biology* 2012, CL CC-BY 4.0), ClinicalTrials.gov API v2, NCBI PubMed, OpenAlex, Europe PMC, bioRxiv/medRxiv, openFDA, CrossRef, Open Targets Platform, GTEx Portal API v2, Human Protein Atlas (`CC-BY-SA-3.0`), QuickGO, Reactome, STRING, NCI GDC (`Data Release 46.0`), and cBioPortal (`TCGA PanCancer Atlas 2018` / `Broad CCLE 2019`).

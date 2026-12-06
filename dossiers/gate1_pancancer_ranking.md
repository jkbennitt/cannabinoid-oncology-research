# Gate 1 Dossier: Pan-Cancer Indication Ranking & Target-Biology Baseline (Phases 1–2)

> **Research-Use-Only Guardrail:** This dossier is a computational pharmacology and target-biology evidence synthesis for preclinical hypothesis generation and wet-lab collaborator planning. It does not establish clinical efficacy or provide clinical guidance. Every table separates **(1) antitumor-intent vs. supportive/palliative care** and **(2) preclinical mechanisms vs. human clinical or spontaneous pharmacovigilance data**. All `PermissiveCore` datasets reside under Apache-2.0 (code) / CC-BY 4.0 (curated metadata); Human Protein Atlas (`CC-BY-SA-3.0`) annotations are isolated in `data/curated/2b_hpa_cc_by_sa.json`; zero `exploratory_noncommercial/` outputs or copyrighted full-text PDFs/abstracts are committed.

## 1. Executive Gate 1 Summary (GBM Locked; Peripheral Provisional)

**Gate 1 disposition:** `TCGA-GBM` is locked. Peripheral status is `provisional_no_hard_lock` with separation `within_sensitivity_band`. The primary 4-component leader is `TCGA-BRCA` and the primary 5-component leader is `TCGA-PAAD`. `ferro_2018_rescue_bonus_withheld` is the primary classification: Ferro 2018 does not receive the rescue/KO bonus, and under that scoring Breast leads the 4-component score while PDAC leads the 5-component score. No hard peripheral lock is taken. Both candidates must complete the same prespecified Phase 3 / Gate 2 comparison.

| Track | Candidate Indication | Ontology / TCGA Cohort | 4-Comp (/100) | 5-Comp w/ Safety (/100) | Candidate Targets (Association / Bulk-Expression Evidence) | Preclinical Study-Design Constraints (With Evidence Tier) |
| :--- | :--- | :--- | :---: | :---: | :--- | :--- |
| **1. CNS Solid Tumor — LOCKED** | **Glioblastoma (GBM)** | `MONDO:0018177` / `TCGA-GBM` (n=160) | **86.0** (#1) | **86.8** (#1) | `CNR1` (1190.1 RSEM), `MGLL` (2233.1), `TRPV2` (252.2; OT 0.0638), `GPR55` (11.9; OT 0.0931), `PPARG` (61.5; OT 0.3499) | **PK/BBB constraint (`in_silico` TCGA/GTEx):** require `CNS MPO >= 4` and P-gp/BCRP efflux screening (`ABCG2` 787.2, `ABCB1` 324.8). Bulk TCGA-GBM `CNR2` median RSEM is **0.0** (`p90 = 1.11`); do not infer tumor-intrinsic CB2 from bulk RNA. No nabiximols–temozolomide PK interaction was reported in the small Phase 1b study (`clinical` `PMID:33623076`); absence of interaction was not established. |
| **2. Peripheral — 4-component sort, not a hard lock** | **Breast carcinoma** | `MONDO:0004989` / `TCGA-BRCA` (n=1082) | **66.3** (#2) | **64.8** (#3) | `PPARG` (OT 0.4563), `TRPV1` (OT 0.1049), `TRPV2` (200.2 RSEM; OT 0.1018), `CNR2` (OT 0.0953; `p90 = 12.97`), `MGLL` (1290.4), `FAAH` (560.8) | **Selectivity constraint (`in_silico` OT/GTEx):** prioritize CB2/GPR55-selective or peripherally restricted scaffolds to limit `CNR1` CNS liabilities. **ADME/DDI design constraint (`clinical` FDA SPL + FAERS):** include CYP2C9/2C19/3A4/P-gp profiling in Phase 3–4. **ICI design constraint (`in_vivo` `PMID:35383142`; observational `PMID:30670598`, `PMID:32872248`):** model CB2-mediated T-cell JAK1/STAT suppression as an interaction variable in PD-L1+ TNBC ICI models. Breast has three primary peer-reviewed literature records; the fourth is a bioRxiv preprint retained only in sensitivity. Breast leads the peripheral 4-component score only. |
| *Peripheral — 5-component leader* | *Pancreatic ductal adenocarcinoma (PDAC)* | `MONDO:0005184` / `TCGA-PAAD` (n=177) | **64.5** (#3) | **65.0** (#2) | `MGLL` (4476.4 RSEM), `PPARG` (607.1; OT 0.2990), `TRPV2` (493.2), `GPR55` (13.6; OT 0.0395; KPC `PMID:30061636`), `CNR2` (`p90 = 39.11`) | **ADME/DDI design constraint (`clinical` FDA SPL + `NCT02423239`):** PDAC regimens include **nab-paclitaxel** (CYP2C8/CYP3A4/P-gp) and **irinotecan** (FOLFIRINOX; CYP3A4/UGT1A1/ABCG2). Primary literature credits five peer-reviewed records and one rescue/KO row (`PMID:36880938`, also prostate). `PMID:30061636` (Ferro 2018) is concordant GPR55 target validation with CBD plus gemcitabine and does not receive the rescue/KO bonus. Direct-OT sensitivity favors PDAC on both scores. PDAC leads the peripheral 5-component score only. |
| *CNR2-high Immune Benchmark* | *Diffuse Large B-Cell Lymphoma (DLBCL)* | `MONDO:0018905` / `TCGA-DLBC` (n=48) | **49.3** (#8) | **52.8** (#6) | `CNR2` (**337.8** RSEM, `p90 = 753.22`), `GPR18` (270.9), `GPR55` (43.1), `TRPV2` (1529.7) | Zero dedicated DLBCL cannabinoid trials and preclinical CAR-T suppression with CBD (`in_vitro` `PMID:37878339`); retain CCLE `PFEIFFER`/`DB` lines as Phase 3–5 CB2/GPR55 cellular positive controls. “CNR2-high” denotes bulk RNA, not protein or functional validation. |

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

- **Review-Aware Literature QC (`scripts/pipeline_1c_literature.py`):** Of 154 curated bibliographic records (abstract prose omitted), **91** are reviews/editorials and **94** have `evidence_tier = null`. The primary score contains **38 eligible peer-reviewed records**: GBM/CNS (14), Breast (3), Colorectal (3), Melanoma (4), PDAC (5), Hematologic (2), Prostate (2), sarcoma/other (1), CNS-other (1), and pan-cancer/other (3). The preprint sensitivity contains **39** records, including Breast (4). Two false positives (`PMID:37062216`, `PMID:38683724`) are excluded as out of scope, `PMID:42613898` is indirect endocannabinoid-system evidence, and two ICI-interaction records are no longer counted as antitumor efficacy.
- **Receptor rescue versus concordant target validation:** `receptor_rescue_or_ko` means an antagonist or knockout reverses a cannabinoid effect and receives the 2x literature bonus. `concordant_target_validation` means the perturbation acts in the same direction as the cannabinoid and does not receive that bonus. `PMID:36880938` (`SR144528` CB2 antagonist abolished `(±)5-epi-CP55,940` apoptosis in Panc-1 PDAC and PC-3 prostate cells, `in_vitro`) is the only rescue/KO record and is credited to pancreatic and prostate cohorts. `PMID:30061636` (Ferro 2018, Oncogene, `1e` `ref-5`) stays `in_vivo` / `antitumor` on PDAC but is `concordant_target_validation`: GPR55 knockout or antagonism with CBD plus gemcitabine does not reverse a cannabinoid effect.
- **Entity, Tier, and Direction Corrections:** `PMID:33477420` is `cns_other`, not GBM, and its direction is `mixed` because in-vitro cytotoxicity did not translate to orthotopic survival benefit. `PMID:41233461` is corrected to `in_vitro`. `PMID:40766353` is marked `preprint`, excluded from primary scoring, and retained in sensitivity. `PMID:36254639` credits both pancreatic and breast cohorts. `evidence_direction` remains `not_assessed` unless record-level direction was reviewed.
- **`PMID:35403130` (Likar 2021):** PubMed pubtype is `Journal Article` only. The title (`Patients With Glioblastoma Multiforme`) and abstract (retrospective patient cohort, survival readout) determine `evidence_tier = clinical` and `endpoint_class = antitumor`. The row remains in the GBM primary count (14).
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

### Pan-Cancer Bulk-Tumor RNA Expression Matrix (`data/curated/2d_somatic_tcga_cbioportal.json`)

Ingested via standalone Rust CLI (`cannabis-onc ingest-somatic`; NCI GDC `Data Release 46.0` + cBioPortal TCGA PanCancer Atlas 2018, 15 cohorts, 255 rows, n=5,781 tumors + Broad CCLE 2019 n=1,156 cell lines). Values are exact median RSEM (`CNR2` shows `median (p90)`). This is absolute bulk-tumor RNA, not somatic mutation, tumor-versus-normal overexpression, tumor-cell-intrinsic expression, or functional dependency; immune/stromal admixture can contribute:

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

## 5. Gate 1 Pan-Cancer Ranking (Corrected Primary + Sensitivity)

Full formulas, component limits, direct/default OT handling, publication policy, and the safety rubric are documented in `docs/GATE1_SCORING.md` and `data/curated/2e_gate1_ranking_table.json`. JSON stores full-precision scores. This dossier rounds totals to 1 decimal through `display_rounded` in `scripts/pipeline_2e_gate1_score.py`. Ranks use full-precision scores.

| 4c | 5c | Cohort | Indication (`MONDO`) | Antitumor-Intent Studies | Supportive Trials (Wt 0) | Primary Lit (Rescue) | OT Default | OT Direct | Bulk RNA Mean Log2 | Safety Rubric | **4c** | **5c** |
|:---:|:---:|---|---|:---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| **1** | **1** | `TCGA-GBM` | **Glioblastoma** (`MONDO:0018177`) | 7 | 3 | 14 (0) | 0.9356 | 0.6919 | 6.151 | 0.900 | **86.0** | **86.8** |
| **2** | **3** | `TCGA-BRCA` | **Breast carcinoma** (`MONDO:0004989`) | 2 | 12 | 3 (0) | 1.2214 | 1.0241 | 6.020 | 0.600 | **66.3** | **64.8** |
| **3** | **2** | `TCGA-PAAD` | **Pancreatic ductal adenocarcinoma** (`MONDO:0005184`) | 2 | 5 | 5 (1) | 0.5541 | 0.5538 | 6.793 | 0.650 | **64.5** | **65.0** |
| 4 | 4 | `TCGA-PRAD` | Prostate carcinoma (`MONDO:0005159`) | 1 | 2 | 2 (1) | 1.2953 | 1.1082 | 5.863 | 0.700 | **62.9** | **64.0** |
| 5 | 5 | `TCGA-COAD` | Colorectal carcinoma (`MONDO:0024331`) | 1 | 7 | 3 (0) | 0.9265 | 0.4171 | 6.192 | 0.650 | **56.3** | **58.0** |
| 6 | 7 | `TCGA-SKCM` | Melanoma (`MONDO:0005105`) | 0 | 2 | 4 (0) | 1.1670 | 0.8141 | 5.763 | 0.350 | **55.7** | **51.4** |
| 7 | 9 | `TCGA-LIHC` | Hepatocellular carcinoma (`MONDO:0007256`) | 3 | 0 | 0 (0) | 0.9410 | 0.9410 | 6.018 | 0.200 | **50.5** | **44.3** |
| 8 | 6 | `TCGA-DLBC` | Diffuse large B-cell lymphoma (`MONDO:0018905`) | 0 | 0 | 2 (0) | 0.6748 | 0.6748 | 7.386 | 0.650 | **49.3** | **52.8** |
| 9 | 8 | `TCGA-LAML` | Acute myeloid leukemia (`MONDO:0018874`) | 0 | 0 | 2 (0) | 0.4096 | 0.3906 | 6.613 | 0.600 | **42.2** | **46.3** |
| 10 | 10 | `TCGA-LUAD` | Non-small cell lung carcinoma (`MONDO:0005233`) | 0 | 5 | 0 (0) | 1.1300 | 0.9721 | 6.728 | 0.350 | **41.8** | **40.4** |
| 11 | 13 | `TCGA-HNSC` | Head and neck SCC (`MONDO:0010150`) | 0 | 4 | 0 (0) | 0.6735 | 0.4054 | 5.307 | 0.500 | **29.6** | **33.8** |
| 12 | 15 | `TCGA-KIRC` | Clear cell renal cell carcinoma (`MONDO:0005005`) | 0 | 0 | 0 (0) | 0.3427 | 0.3075 | 6.749 | 0.300 | **29.5** | **30.1** |
| 13 | 12 | `TCGA-OV` | Ovarian carcinoma (`MONDO:0005140`) | 0 | 1 | 0 (0) | 0.6423 | 0.4383 | 5.283 | 0.700 | **28.6** | **37.0** |
| 14 | 11 | `TCGA-LGG` | Astrocytoma (`MONDO:0019781`) | 0 | 0 | 0 (0) | 0.3934 | 0.2090 | 5.861 | 0.850 | **25.7** | **37.9** |
| 15 | 14 | `TCGA-BLCA` | Urothelial carcinoma (`MONDO:0040679`) | 0 | 1 | 0 (0) | 0.4064 | 0.0363 | 5.894 | 0.500 | **25.4** | **30.7** |

### Sensitivity and Gate Decision

| Scenario | GBM 4c / 5c | PDAC 4c / 5c | Breast 4c / 5c | Peripheral leader 4c / 5c |
| :--- | :---: | :---: | :---: | :--- |
| Primary (`ferro_2018_rescue_bonus_withheld`) | 86.0 / 86.8 | 64.5 / 65.0 | 66.3 / 64.8 | Breast / PDAC |
| Include preprints (`including_preprints`) | 86.0 / 86.8 | 64.5 / 65.0 | 68.3 / 66.4 | Breast / Breast |
| Direct OT only (`direct_opentargets_only`) | 84.0 / 85.3 | 66.0 / 66.1 | 65.9 / 64.5 | PDAC / PDAC |
| Include preprints + direct OT (`including_preprints_and_direct_opentargets`) | 84.0 / 85.3 | 66.0 / 66.1 | 68.0 / 66.2 | Breast / Breast |

`ferro_2018_rescue_bonus_withheld` is the primary score. Without the Ferro 2018 rescue bonus, Breast leads the 4-component score and PDAC leads the 5-component score. Direct-OT 4-component scores display as 66.0 (PDAC) and 65.9 (Breast); the full-precision Breast-minus-PDAC margin is -0.072. Breast-minus-PDAC margins (4-component / 5-component): `ferro_2018_rescue_bonus_withheld` 1.744 / -0.192; `including_preprints` 3.804 / 1.456; `direct_opentargets_only` -0.072 / -1.554; `including_preprints_and_direct_opentargets` 1.988 / 0.094. OT-weight break-even points (`opentargets_weight_break_even`) are 0.1720 for the 4-component score and 0.1532 for the 5-component score. Below those weights PDAC leads; above them Breast leads. The former TNBC add-on was removed because default disease-side OT associations can already include TNBC descendant evidence.

**Disposition:** GBM is locked. Peripheral status remains `provisional_no_hard_lock` because the separation is `within_sensitivity_band`. The 4-component and 5-component scores do not pick the same peripheral leader. Both candidates must complete the same prespecified Phase 3 / Gate 2 comparison before a peripheral lock is finalized.

---

## 6. Upstream Attribution & License Isolation

- **License Isolation:** `PermissiveCore` artifacts (Apache-2.0 / CC-BY 4.0) are verified in `data/curated/MANIFEST.sha256`. Human Protein Atlas (`CC-BY-SA-3.0`) is isolated in `data/curated/2b_hpa_cc_by_sa.json` and its tissue-specificity strings are not copied into this CC-BY 4.0 dossier. Zero `exploratory_noncommercial/` data or copyrighted publisher PDFs/abstracts enter `data/curated/`.
- **Upstream Sources (Logged in `.licenses/`):** Ensembl GRCh38, UniProtKB/Swiss-Prot, EMBL-EBI OLS4 (MONDO CC-BY 4.0, EFO Apache-2.0, Uberon CC-BY 3.0, Mungall et al. *Genome Biology* 2012, CL CC-BY 4.0), ClinicalTrials.gov API v2, NCBI PubMed, OpenAlex, Europe PMC, bioRxiv/medRxiv, openFDA, CrossRef, Open Targets Platform, GTEx Portal API v2, Human Protein Atlas (`CC-BY-SA-3.0`), QuickGO, Reactome, STRING, NCI GDC (`Data Release 46.0`), and cBioPortal (`TCGA PanCancer Atlas 2018` / `Broad CCLE 2019`).

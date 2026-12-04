# Gate 1 Dossier: Pan-Cancer Indication Ranking & Target-Biology Baseline (Phases 1–2)

> **Research-Use-Only Guardrail:** This dossier is a computational pharmacology and target-biology evidence synthesis for preclinical hypothesis generation and wet-lab collaborator planning. It does not establish clinical efficacy or guide clinical oncology care. Every table separates **(1) direct antitumor efficacy vs. supportive/palliative care** and **(2) preclinical mechanisms vs. human clinical or spontaneous pharmacovigilance data**. All curated datasets and code reside strictly under `LicenseLane::PermissiveCore` (Apache-2.0 code / CC-BY 4.0 curated metadata); no non-commercial exploratory outputs (`exploratory_noncommercial/`) or copyrighted full-text PDFs are committed.

## 1. Executive Gate 1 Verdict

**Recommended Top 2 Indications for Phases 3–5 (Subject to User Approval):**

| Track | Recommended Indication | Ontology / TCGA Cohort | Gate 1 Score (/100) | Primary Actionable Targets (Human Data) | Key Design & Safety Constraints |
| :--- | :--- | :--- | :---: | :--- | :--- |
| **1. CNS Solid Tumor** | **Glioblastoma (GBM)** | `MONDO:0018177` / `TCGA-GBM` (n=160) | **82.68** | `CNR1` (1190.1 RSEM), `MGLL` (2233.1), `TRPV2` (252.2; OT 0.319), `GPR55` (11.9; OT 0.466) | Requires BBB penetration (`CNS MPO >= 4`) and P-gp/BCRP efflux avoidance (`ABCG2` 787.2, `ABCB1` 324.8). Bulk TCGA-GBM `CNR2` median RSEM is **0.0** (microglia/immune-restricted); do not rely on tumor-intrinsic CB2 alone. Temozolomide has no CYP2C9/2C19/3A4 DDI and GBM is not 1L ICI-responsive. |
| **2. Peripheral Solid Tumor** | **Breast Carcinoma (Non-ICI / CB2-TRPV2-GPR55 Stratified)** | `MONDO:0004989` (`MONDO:0005494` TNBC) / `TCGA-BRCA` (n=1082) | **68.75** | `CNR2` (OT 0.476; subtype/immune-enriched), `TRPV2` (200.2 RSEM; OT 0.462), `GPR55` (8.1; OT 0.256), `MGLL` (1290.4), `FAAH` (560.8) | Requires CB2/GPR55-selective or peripherally restricted leads to avoid `CNR1` CNS liabilities (29 OT safety events vs. 5 for `CNR2`). Exclude/monitor CYP2C9/2C19/3A4/P-gp co-medications (tamoxifen, paclitaxel, everolimus) and avoid CB2 agonists in PD-L1+ TNBC receiving pembrolizumab. |
| *Peripheral Swap-In Option* | *Pancreatic Ductal Adenocarcinoma (PDAC)* | `MONDO:0005184` / `TCGA-PAAD` (n=177) | **62.29** | `MGLL` (4476.4 RSEM), `PPARG` (607.1), `TRPV2` (493.2), `GPR55` (13.6; KPC *in vivo* KO-validated), `CNR2` (p90 39.1) | Highest peripheral SOC/ICI safety margin (0.85): >98% MSS ICI-refractory; gemcitabine cleared via cytidine deaminase (non-CYP). Strong alternative if zero ICI-blunting overlap is prioritized over Open Targets genetic/literature breadth. |
| *CB2+ Immune Benchmark* | *Diffuse Large B-Cell Lymphoma (DLBCL)* | `MONDO:0018905` / `TCGA-DLBC` (n=48) | **48.77** | `CNR2` (**337.8** RSEM, 98% >=10), `GPR18` (270.9), `GPR55` (43.1), `TRPV2` (1529.7) | No dedicated DLBCL cannabinoid trials and CAR-T suppression risk (`PMID:38334660` / `Chantarat 2024`), so not a primary clinical indication; retain `PFEIFFER`/`DB` CCLE lines as the Phase 3–5 CB2/GPR55 positive-control cell benchmark. |

---

## 2. Standardized 17-Gene Target Panel, Tractability & Normal Expression Baseline

The core panel spans **17 standardized human genes** (10 receptors/channels, 2 endocannabinoid hydrolases, 2 ABC efflux transporters, and 3 CYP450 enzymes; referred to informally as the 16-gene panel in planning notes, all 17 included). Provenance: `data/curated/1a_target_panel_standardized.json`, `data/curated/2a_opentargets_pancancer.json`, `data/curated/2b_gtex_hpa_expression.json`.

| Symbol | Category | Ensembl Gene (GRCh38) | UniProt (aa) | OT SM Tractability Flags | OT Safety Events | GTEx CNS Max (TPM) | GTEx Immune Max (TPM) | GTEx Liver (TPM) | HPA RNA Specificity |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `CNR1` | Receptor/Channel | `ENSG00000118432` | `P21554` (472) | 4 | **29** | **33.24** | 3.85 | 0.06 | Low tissue specificity |
| `CNR2` | Receptor/Channel | `ENSG00000188822` | `P34972` (360) | 4 | **5** | **0.01** | **17.54** | 0.07 | Tissue enhanced (Lymphoid) |
| `GPR55` | Receptor/Channel | `ENSG00000135898` | `Q9Y2T6` (319) | 3 | 0 | 1.64 | **21.68** | 0.04 | Tissue enhanced (Immune) |
| `GPR18` | Receptor/Channel | `ENSG00000125245` | `Q14330` (331) | 2 | 0 | 0.19 | **11.22** | 0.28 | Group enriched |
| `GPR119` | Receptor/Channel | `ENSG00000147262` | `Q8TDV5` (335) | 4 | 0 | 0.00 | 0.00 | 0.00 | Tissue enriched (Pancreas/GI) |
| `TRPV1` | Receptor/Channel | `ENSG00000196689` | `Q8NER1` (839) | 4 | 1 | 22.74 | 7.05 | 13.62 | Low tissue specificity |
| `TRPV2` | Receptor/Channel | `ENSG00000187688` | `Q9Y5S1` (764) | 1 | 0 | 7.36 | **85.26** | 2.21 | Low tissue specificity |
| `TRPA1` | Receptor/Channel | `ENSG00000104321` | `O75762` (1119) | 4 | 0 | 0.07 | 0.25 | 0.01 | Tissue enhanced (Bladder) |
| `TRPM8` | Receptor/Channel | `ENSG00000144481` | `Q7Z2W7` (1104) | 4 | 0 | 0.11 | 0.04 | 7.75 | Group enriched (Prostate) |
| `PPARG` | Receptor/Channel | `ENSG00000132170` | `P37231` (505) | 5 | 20 | 1.64 | 6.51 | 2.02 | Tissue enhanced (Adipose) |
| `FAAH` | Endocannabinoid Enzyme | `ENSG00000117480` | `O00519` (579) | 3 | 8 | 68.64 | 9.23 | 34.84 | Low tissue specificity |
| `MGLL` | Endocannabinoid Enzyme | `ENSG00000074416` | `Q99685` (303) | 5 | 0 | 72.44 | 37.83 | 31.49 | Low tissue specificity |
| `ABCB1` | Efflux Transporter | `ENSG00000085563` | `P08183` (1280) | 4 | 72 | 13.93 | 4.92 | 7.14 | Tissue enhanced |
| `ABCG2` | Efflux Transporter | `ENSG00000118777` | `Q9UNQ0` (655) | 3 | 14 | 17.12 | 0.65 | 3.62 | Tissue enhanced |
| `CYP2C9` | CYP450 Enzyme | `ENSG00000138109` | `P11712` (490) | 4 | 14 | 0.04 | 0.03 | **427.58** | Tissue enriched (Liver) |
| `CYP2C19` | CYP450 Enzyme | `ENSG00000165841` | `P33261` (490) | 3 | 17 | 0.07 | 0.01 | **15.79** | Tissue enriched (Liver) |
| `CYP3A4` | CYP450 Enzyme | `ENSG00000160868` | `P08684` (503) | 5 | 18 | 0.49 | 0.37 | **338.26** | Tissue enriched (Liver) |

### Mandatory Biological Positive & Negative Controls (All Passed)

| Control | Dataset | Observed Quantitative Metric | Status |
| :--- | :--- | :--- | :---: |
| `CNR1` CNS enrichment | GTEx v2 | `CNS_max = 33.24 TPM` (`Brain_Cerebellar_Hemisphere`) vs. `Immune_max = 3.85 TPM` (ratio **8.62x**) | **PASS** |
| `CNR2` Immune vs. CNS specificity | GTEx v2 | `Immune_max = 17.54 TPM` (`Spleen`) vs. `CNS_max = 0.01 TPM` (CNS/Immune ratio **0.001**) | **PASS** |
| `CYP3A4` Hepatic ADME specificity | GTEx v2 | `Liver = 338.26 TPM` vs. `CNS_max = 0.49 TPM` (`CYP2C9` Liver = 427.58 TPM) | **PASS** |
| `CNR1` CNS tumor expression | TCGA PanCancer Atlas | #1 pan-cancer `TCGA-GBM` (1190.1 RSEM, 100% >=10), #2 `TCGA-LGG` (586.8); CCLE #1/#2 `KNS42`/`U251MG` | **PASS** |
| `CNR2` Lymphoid tumor expression | TCGA PanCancer Atlas | #1 pan-cancer `TCGA-DLBC` (337.8 RSEM, 98% >=10), #2 `TCGA-LAML` (48.7); CCLE `KHYG`/`PFEIFFER`/`DB` | **PASS** |
| `TRPM8` Prostate & `CYP3A4` Liver controls | TCGA PanCancer Atlas | `TRPM8` #1 `TCGA-PRAD` (9853.6 RSEM); `CYP3A4` #1 `TCGA-LIHC` (1838.3 RSEM) | **PASS** |

---

## 3. Phase 1 Audit: ClinicalTrials.gov, Mechanistic/ICI Literature, openFDA & Citation Check

### 3.1 ClinicalTrials.gov Oncology Audit (`data/curated/1b_clinical_trials.json`)

Querying ClinicalTrials.gov API v2 across 12 cannabinoid intervention terms + oncology conditions yielded **118 verified cannabinoid oncology trials** (after removing 29 non-cannabinoid acronym/healthy-volunteer false positives such as common bile duct `CBD` and Carfilzomib-Bendamustine-Dexamethasone `NCT02056756`):
- **Supportive Care / Palliative / Observational:** **103 / 118 (87.3%)** (pain/CIPN, CINV, cachexia/anorexia, anxiety/QOL, GVHD prophylaxis, and cannabis-use observational cohorts).
- **Direct Antitumor Efficacy (Interventional):** **15 / 118 (12.7%)**, of which **8 / 15 (53.3%)** target **Glioblastoma / CNS Brain Tumors**.

| NCT ID | Tumor Group | Phase | Status | N | Intervention(s) | Primary Endpoint(s) |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `NCT05629702` | Glioblastoma (ARISTOCRAT) | Phase 2 | Active, Not Recruiting | 122 | Nabiximols + Temozolomide vs. Placebo | Overall Survival (OS) |
| `NCT01812616` | Glioblastoma (Part 2 RCT) | Phase 1/2 | Completed | 21 | Sativex + Dose-intense TMZ vs. Placebo | Safety/AEs (1-yr OS 83% vs 44%, p=0.042; `PMID:33623076`) |
| `NCT01812603` | Glioblastoma (Part 1) | Phase 1/2 | Completed | 6 | Sativex + Dose-intense TMZ | Safety/AEs (`PMID:33623076`) |
| `NCT03529448` | Glioblastoma (GEINO 1601) | Phase 1/2 | Completed | 33 | TN-TC11G (THC+CBD) + TMZ + RT | MTD / Safety / Efficacy |
| `NCT01654497` | Brain Cancer | Phase 1 | Completed | 26 | Dexanabinol | DLT / MTD |
| `NCT03607643` | GBM / Myeloma / GI | Phase 1/2 | Unknown | 160 | CBD + SOC regimens | Response rate |
| `NCT03246113` | Glioblastoma | Phase 1 | Terminated | 1 | Cannabis + TMZ + RT | Safety / Tolerability |
| `NCT07909811` | Glioblastoma | Phase 1 | Not Yet Recruiting | 6 | Bevacizumab + Cannabinoids | Regimen-limiting toxicity |
| `NCT06148038` | Breast Cancer | Phase 1 | Recruiting | 84 | Oral CBD vs. Control | Tumor proliferation & apoptosis |
| `NCT05016349` | Breast Cancer (Early) | Phase 3 | Unknown | 160 | Quadrate combo (incl. CBD) | CK5 expression / pCR rate |
| `NCT02423239` | Pancreatic / HCC | Phase 1 | Unknown | 112 | Dexanabinol + Gemcitabine/Nab-paclitaxel or Sorafenib | MTD / AEs |
| `NCT04428203` | Prostate (Biochem. Rec.) | Phase 1 | Completed | 21 | Epidiolex (CBD) | DLT (CTCAE v5.0) |
| `NCT06518434` | Hepatocellular Carcinoma | Phase 2 | Recruiting | 20 | Cannabis Oil | Tumor size |
| `NCT01489826` | Advanced Solid Tumors | Phase 1 | Completed | 40 | Dexanabinol | DLT |
| `NCT02255292` | Solid Tumors | Phase 2 | Unknown | 60 | Pure CBD monotherapy | ORR (RECIST 1.1) |

**ICI-Interaction Clinical Trials Identified (3 Supportive/Observational/Avoidance):** `NCT05520294` (Circulating cannabinoids & tumor immunology), `NCT06206941` (IMPACT prospective cannabis + ICI assessment, Recruiting), and `NCT07661459` (OAT ICI Phase 2 explicitly testing **THC Avoidance** during checkpoint blockade, Recruiting).

### 3.2 Mechanistic Literature & Citation Verification (`data/curated/1c_literature_mechanisms_ici.json` & `1e_citation_audit_summary.json`)

Multi-database retrieval across **PubMed** (91 PMIDs), **OpenAlex** (60 citation-ranked works), **Europe PMC** (49 OA matches), and **bioRxiv/medRxiv** (4 verified preprints via DOI lookup) curated **153 provenance-backed records**:
- **Mechanisms:** ICI/immunomodulation (38), apoptosis (37), ER stress/autophagy (23), metastasis/invasion (23), angiogenesis (15); **13** records explicitly report receptor-antagonist or genetic-knockout rescue.
- **ICI Blunting Signal:** **12** curated records report impaired response, reduced T-cell function, or shorter survival when cannabis/THC/CB2 agonists are combined with PD-1/PD-L1 inhibitors (`PMID:30670598`, `PMID:32872248`, `PMID:35383142`, `PMID:40109334`), versus 6 reporting synergy/enhancement.
- **Citation Checker Verification (`1e_citation_audit_summary.json`):** Audited 10 landmark mechanistic, clinical, and ICI references against CrossRef + OpenAlex (`9 CORRECT`, `1 MINOR_INCONSISTENCY`, `0 MAJOR_INCONSISTENCY`, `0 NOT_FOUND`). Seven open-access PDFs were retrieved to the local conversation artifact directory (excluded from git) and fact-checked: **31 claims SUPPORTED, 0 CONTRADICTED, 6 INCONCLUSIVE, 14 NO_FULLTEXT (3 paywalled refs verified via CrossRef/PubMed metadata)**.

### 3.3 openFDA Labeling & FAERS Oncology DDI Baseline (`data/curated/1d_openfda_*.json`)

*Caveat: FAERS spontaneous reports reflect co-reporting volume and cannot establish incidence rates or causality; label data reflects FDA-approved SPL text.*

| Product (Generic) | SPL `set_id` | Labeled CYP / Transporter Flags | Total FAERS Reports | DDI / Hepatotoxicity Reports |
| :--- | :--- | :--- | :---: | :---: |
| **Epidiolex** (Cannabidiol) | `8bf27097-4870-43fb-94f0-f3d0871d1eec` | `CYP2C9`, `CYP2C19`, `CYP3A4`, `CYP1A2`, `CYP2B6`, `CYP2C8`, `UGT1A9`, `UGT2B7`, `P-gp`, `BCRP`, `BSEP` | 24,103 | 724 |
| **Marinol** (Dronabinol) | `d0efeeec-640d-43c3-8f0a-d31324a11c68` | `CYP2C9`, `CYP3A4` | 8,108 | 209 |
| **Syndros** (Dronabinol) | `3cdcb4f5-5af9-4ff7-b535-2a5cf4c6da89` | `CYP2C9`, `CYP3A4` | *(pooled above)* | *(pooled above)* |
| **Cesamet** (Nabilone) | `83c7ac15-ece9-47de-b83c-d575544fa449` | `CYP1A2`, `CYP2C8` (+ hepatic CYP clearance) | 2,055 | 41 |
| **Sativex** (Nabiximols) | *(non-US label)* | THC/CBD composite CYP profile | 897 | 38 |

**Selected Oncology & Control FAERS Co-Exposure Probes:**
- Positive DDI controls: `CBD + Clobazam` (CYP2C19: **903** cases), `Dronabinol + Warfarin` (CYP2C9: **114** cases), `CBD + Warfarin` (**27** cases).
- High-alert oncology CYP3A4/CYP2C8/P-gp partners: `CBD + Everolimus` (**72**), `CBD + Tacrolimus` (**67**), `CBD + Paclitaxel` (**53**), `Dronabinol + Paclitaxel` (**67**), `CBD + Tamoxifen` (**48**).
- Checkpoint-inhibitor co-reports: `Dronabinol + Nivolumab` (**73**), `Dronabinol + Pembrolizumab` (**24**), `CBD + Nivolumab` (**22**), `CBD + Pembrolizumab` (**6**).
- Lower-CYP GBM comparator: `CBD + Temozolomide` (**19**), `Dronabinol + Temozolomide` (**7**); consistent with clinical PK showing no nabiximols–TMZ interaction (`PMID:33623076`).

---

## 4. Phase 2 Pathways, PPI Networks & Rust Somatic TCGA/CCLE Mapping

### 4.1 Signaling Cascades & PPIs (`data/curated/2c_pathways_ppi_go.json`)

- **Reactome (Human `R-HSA-*`, FDR < 0.05):** Therapeutic 12-gene subset enriches `R-HSA-3295583` (*TRP channels*, 4/32, `FDR = 1.72e-3`) and `R-HSA-9841922` (*MLL4/MLL3 regulation of PPARG target genes*, 5/139, `FDR = 1.32e-2`); full 17-gene panel strongly enriches CYP450 xenobiotic and arachidonic/eicosanoid metabolism.
- **STRING (`Homo sapiens`, Taxon `9606`):** All 17 proteins mapped; **66** intra-panel edges (`score >= 0.4`) and **69** extended high-confidence edges (`score >= 0.7`), highlighting three coupled modules: (1) GPCR/hydrolase core (`CNR1–GPR55` 0.983, `CNR1–CNR2` 0.981, `FAAH–MGLL` 0.974, `FAAH–CNR1` 0.972, `FAAH–CNR2` 0.886), (2) TRP channel cluster (`TRPV1–TRPM8` 0.994, `TRPV1–TRPA1` 0.991, `TRPV1–GPR55` 0.922, `TRPV2–TRPM8` 0.929), and (3) hepatic/BBB ADME module (`CYP2C9–CYP2C19` 0.988, `CYP2C9–CYP3A4` 0.980, `ABCB1–CYP3A4` 0.886).
- **QuickGO (`ECO:0000269` experimental human):** All 17 proteins verified with experimental GO annotations (ranging from 2–10 terms for GPCRs/TRPs to 20–29 terms for `PPARG`, `ABCB1`, `ABCG2`, `CYP2C9`, `CYP3A4`).

### 4.2 Pan-Cancer Somatic Expression Matrix (`data/curated/2d_somatic_tcga_cbioportal.json`)

Ingested via standalone Rust CLI (`cannabis-onc ingest-somatic`; NCI GDC `Data Release 46.0` + cBioPortal TCGA PanCancer Atlas 2018, 15 cohorts, 255 gene-cohort records, 5,781 tumors + Broad CCLE 2019 n=1,156 cell lines; SHA-256 `2b270bd21a04702af98b313c93ac0120776b2a195d66d6295e53e9ab6df3d917`). Values are median RSEM unless noted:

| Cohort | N | `CNR1` | `CNR2` (p90) | `GPR55` | `TRPV2` | `PPARG` | `FAAH` | `MGLL` | `ABCB1` | `ABCG2` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `TCGA-GBM` | 160 | **1190.1** | 0.0 (3.5) | 11.9 | 252.2 | 61.5 | 128.6 | 2233.1 | 324.8 | **787.2** |
| `TCGA-LGG` | 514 | 586.8 | 0.0 (2.1) | 6.5 | 108.7 | 31.3 | 331.4 | 2529.7 | 575.4 | 1045.6 |
| `TCGA-BRCA` | 1082 | 18.7 | 1.4 (14.1) | 8.1 | 200.2 | 118.8 | 560.8 | 1290.4 | 57.3 | 55.9 |
| `TCGA-PAAD` | 177 | 59.3 | 2.4 (**39.1**) | 13.6 | 493.2 | 607.1 | 397.7 | **4476.4** | 301.9 | 71.6 |
| `TCGA-DLBC` | 48 | 182.9 | **337.8** (753.2) | 43.1 | 1529.7 | 56.0 | 36.5 | 1348.4 | 79.3 | 14.1 |
| `TCGA-LAML` | 173 | 3.6 | 48.7 (115.2) | **75.6** | 1180.0 | 14.6 | 297.0 | 949.0 | 95.3 | 10.6 |
| `TCGA-COAD` | 592 | 4.0 | 0.9 (11.8) | 10.1 | 189.0 | 1268.7 | 856.4 | 3109.6 | 479.2 | 24.4 |
| `TCGA-LUAD` | 510 | 71.3 | 5.4 (26.7) | 13.5 | 440.5 | 284.1 | 369.2 | 3857.0 | 45.4 | 66.4 |
| `TCGA-SKCM` | 443 | 12.8 | 1.3 (17.5) | 15.7 | **2483.1** | 51.9 | 26.0 | 747.4 | 46.0 | 46.4 |
| `TCGA-PRAD` | 493 | 16.3 | 0.7 (4.5) | 5.7 | 111.0 | 66.4 | **3000.3** | 1238.0 | 197.6 | 174.7 |
| `TCGA-LIHC` | 366 | 4.4 | 0.6 (5.1) | 3.9 | 170.8 | 423.7 | 683.1 | 3358.2 | **1488.9** | 371.0 |
| `TCGA-KIRC` | 510 | 27.2 | 1.6 (9.2) | 14.9 | 503.3 | 466.6 | 492.5 | **6622.9** | 682.0 | 328.1 |
| `TCGA-BLCA` | 407 | 8.5 | 0.6 (7.2) | 5.1 | 155.2 | **2230.3** | 519.5 | 521.4 | 31.9 | 44.7 |
| `TCGA-HNSC` | 515 | 5.0 | 1.2 (14.4) | 12.9 | 222.2 | 27.6 | 184.3 | 1501.9 | 28.2 | 37.3 |
| `TCGA-OV` | 300 | 10.6 | 0.5 (4.7) | 7.5 | 165.7 | 45.1 | 310.1 | 651.8 | 21.8 | 52.1 |

**Top Broad CCLE Positive-Control Cell Lines for Phase 3–6 Wet-Lab Design:**
- `CNR1`: `KNS42` (Glioma, 138.3), `U251MG` (Glioma, 130.0)
- `CNR2`: `KHYG` (Lymphoid, 40.8), `PFEIFFER` (B-cell Lymphoma, 24.5), `DB` (B-cell Lymphoma, 17.3)
- `GPR55`: `SMZ1` (Lymphoid, 52.0), `LNZ308` (Glioma, 29.2), `DU4475` (Breast, 29.1)
- `TRPV2`: `MDST8` (Colorectal, 118.2), `SKMEL28` (Melanoma, 103.2), `NCIH650` (NSCLC, 90.7)
- `PPARG`: `UMUC9` (Bladder, 301.4), `JOPACA1` (Pancreas, 91.5)
- `MGLL`: `SLR26` (RCC, 69.8), `AM38` (Glioma, 58.3)

---

## 5. Transparent Gate 1 Pan-Cancer Ranking (All 15 Surveyed Indications)

**Scoring Formula (`data/curated/2e_gate1_ranking_table.json`):**
`Gate1 = 100 * (0.20 * Clinical_Antitumor + 0.20 * Mechanistic_Lit + 0.15 * OpenTargets + 0.25 * TCGA_Somatic + 0.20 * ICI_CYP_Safety)`.

| Rank | Cohort | Indication (`MONDO`) | Compartment | Antitumor Trials | Lit (KO/Rescue) | OT Sum | TCGA Mean Log2 | Safety Score | **Gate 1 Score** | Key Limitation / Flag |
| :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **1** | `TCGA-GBM` | **Glioblastoma** (`MONDO:0018177`) | CNS | 8 | 38 (4) | 0.78 | 6.15 | 0.90 | **82.68** | Bulk `CNR2` median 0.0; high BBB `ABCG2`/`ABCB1` efflux |
| **2** | `TCGA-BRCA` | **Breast carcinoma** (`MONDO:0004989`) | Peripheral | 2 | 9 (1) | **1.74** | 6.02 | 0.65 | **68.75** | CYP DDIs (tamoxifen/taxanes/everolimus); avoid CB2+ICI in PD-L1+ TNBC |
| **3** | `TCGA-PAAD` | **Pancreatic ductal adenocarcinoma** (`MONDO:0005184`) | Peripheral | 2 | 9 (1) | 0.00 | 6.79 | 0.85 | **62.29** | Zero Open Targets genetic score yet; strong *in vivo* KPC `Gpr55` KO data |
| 4 | `TCGA-DLBC` | Diffuse large B-cell lymphoma (`MONDO:0018905`) | Heme/Immune | 0 | 5 (0) | 0.00 | **7.39** | 0.70 | 48.77 | No dedicated DLBCL trials; CAR-T suppression risk; retain as CB2+ benchmark |
| 5 | `TCGA-PRAD` | Prostate carcinoma (`MONDO:0005159`) | Peripheral | 1 | 1 (0) | 0.37 | 5.86 | 0.70 | 47.15 | Strong `TRPM8`/`FAAH`; CYP3A4 DDI with AR pathway inhibitors |
| 6 | `TCGA-COAD` | Colorectal carcinoma (`MONDO:0024331`) | Peripheral | 0 | 8 (0) | 0.00 | 6.19 | 0.75 | 44.89 | No dedicated CRC antitumor trials; high `ABCB1` (479.2) |
| 7 | `TCGA-LAML` | Acute myeloid leukemia (`MONDO:0018874`) | Heme/Immune | 0 | 5 (0) | 0.00 | 6.61 | 0.60 | 44.31 | High `GPR55`/`CNR2`, but venetoclax/FLT3i CYP3A4 DDI risk |
| 8 | `TCGA-SKCM` | Melanoma (`MONDO:0005105`) | Peripheral | 0 | 7 (2) | 0.46 | 5.76 | 0.25 | 38.80 | **High 1L ICI blunting risk** (anti-PD-1/CTLA-4 SOC) |
| 9 | `TCGA-LIHC` | Hepatocellular carcinoma (`MONDO:0007256`) | Peripheral | 1 | 0 (0) | 1.29 | 6.02 | 0.20 | 37.47 | **Severe hepatic/CYP3A4 + 1L ICI (atezo/bev) risk** + `ABCB1` 1488.9 |
| 10 | `TCGA-LGG` | Astrocytoma (`MONDO:0019781`) | CNS | 0 | 1 (0) | 0.00 | 5.86 | 0.85 | 36.97 | No dedicated LGG antitumor trials; subsumed under GBM CNS track |
| 11 | `TCGA-LUAD` | Non-small cell lung carcinoma (`MONDO:0005233`) | Peripheral | 0 | 1 (0) | 0.38 | 6.73 | 0.30 | 33.13 | **High 1L ICI blunting risk** (`PMID:30670598`, `PMID:32872248`) |
| 12 | `TCGA-OV` | Ovarian carcinoma (`MONDO:0005140`) | Peripheral | 0 | 0 (0) | 0.00 | 5.28 | 0.60 | 27.58 | Minimal clinical/preclinical antitumor evidence |
| 13 | `TCGA-BLCA` | Urothelial carcinoma (`MONDO:0040679`) | Peripheral | 0 | 0 (0) | 0.00 | 5.89 | 0.55 | 26.95 | Strong `PPARG` (13% amplified), but no cannabinoid oncology trials |
| 14 | `TCGA-KIRC` | Clear cell renal cell carcinoma (`MONDO:0005005`) | Peripheral | 0 | 0 (0) | 0.00 | 6.75 | 0.30 | 26.13 | **High 1L ICI blunting risk** (`PMID:30670598`) |
| 15 | `TCGA-HNSC` | Head & neck SCC (`MONDO:0010150`) | Peripheral | 0 | 0 (0) | 0.25 | 5.31 | 0.35 | 25.16 | **High 1L ICI blunting risk**; minimal cannabinoid antitumor evidence |

---

## 6. Upstream Attribution, Licensing & Checkpoint Integrity

- **License Isolation:** All artifacts in `data/curated/` and `dossiers/` are `LicenseLane::PermissiveCore` (CC-BY 4.0 curated metadata / Apache-2.0 Rust code). Zero non-commercial AlphaGenome/AF3 runs were mixed into `data/curated/`.
- **Upstream Data Sources & License Notices (Recorded in `.licenses/`):** Ensembl GRCh38, UniProtKB/Swiss-Prot, EMBL-EBI OLS4 (MONDO CC-BY 4.0, EFO Apache-2.0, Uberon CC-BY 3.0 `https://purl.obolibrary.org/obo/uberon.owl`, Mungall et al. *Genome Biology* 2012, CL CC-BY 4.0), ClinicalTrials.gov API v2, NCBI PubMed, OpenAlex, Europe PMC, bioRxiv/medRxiv, openFDA, CrossRef, Open Targets Platform, GTEx Portal API v2, Human Protein Atlas, QuickGO, Reactome, STRING, NCI GDC (`Data Release 46.0`), and cBioPortal (`TCGA PanCancer Atlas 2018` / `Broad CCLE 2019`).
- **Next Gate:** Awaiting user confirmation to lock **Top 2 Indications (GBM + Breast Carcinoma, or GBM + PDAC swap-in)** before initiating Phase 3 (4-Tier Stereochemical Compound Library, Active Hepatic Metabolites, ChEMBL Bioactivity Normalization, and Gate 2 Artifact Filtering).

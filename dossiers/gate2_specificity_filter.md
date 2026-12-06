# Gate 2 Specificity & Artifact Filter Dossier (Phase 3)

> **Research-Use-Only Guardrail:** This dossier is a computational pharmacology, cheminformatics, and medicinal-chemistry evidence synthesis for preclinical hypothesis generation and wet-lab collaborator planning. It does not establish clinical efficacy or provide clinical care guidance. All tables strictly separate **(1) direct antitumor mechanisms vs. supportive/palliative care** and **(2) in vitro / animal preclinical findings vs. human clinical or pharmacovigilance data**. All `PermissiveCore` artifacts reside under Apache-2.0 (code) / CC-BY 4.0 (curated data); zero `exploratory_noncommercial/` outputs or copyrighted PDFs are committed.

## 1. Executive Gate 2 Summary & Peripheral Indication Comparison

- **CNS Track (Hard-Locked at Gate 1):** `TCGA-GBM` (`MONDO:0018177`), carried forward unchanged (`status: locked`).
- **Peripheral Track (Unlocked — Within Band):** `disposition: within_band_pending_maintainer_approval`, `recommended_pick: None (within sensitivity band — maintainer decides)`. `TCGA-PAAD` and `TCGA-BRCA` remain within +/-2.0 points on Gate 1 safety-adjusted score (`64.98` vs. `64.79`). Per-metric leaders are `TCGA-BRCA` for Gate 1 4-component (`66.27` vs. `64.53`), `TCGA-PAAD` for Gate 1 5-component (`64.98` vs. `64.79`), `TCGA-PAAD` for Regimen DDI / 1L ICI compatibility (`0.65` vs. `0.60`), `TCGA-PAAD` for bulk TCGA target RNA (`0.7855` vs. `0.7135`), and `TCGA-BRCA` for in vivo antagonist-rescued library studies (`1` vs. `0`).- **Gate 2 Compound Filtering (31 Named Compounds, Strict Direct-Affinity + Cellular Rules):** **14** advancing agonist/modulator leads + **3** advancing wet-lab reference antagonist probes + **14** discarded (`Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme` <= 1,000 nM at a human 17-panel target and `0` PAINS alerts; functional `IC50_receptor` does not bypass the cellular gate).
- **Cellular Assay Gate (6 Curated Tumor `IC50_cell` Assays):** **0** pass and **6** discard (all 6 curated `IC50_cell` cytotoxicity measurements sit in the 14.6–26.7 µM lipophilic artifact band lacking antagonist/KO rescue and matched normal-cell selectivity index > 3).
- **Cellular Branch (b) Evidence:** No curated cell-line IC50 has both antagonist/KO rescue and matched normal-cell SI > 3; Gate 2 branch (b) is unexercised in the data and the advanceable shortlist is receptor-potency only.
- **ChEMBL Congeneric Series (`CNR2` / `CNR1` / `GPR55` / `TRPV1`):** **10947** WT human exact measurements across **8512** unique compounds (`2113` paired CB2/CB1 compounds; **766** with CB2 Ki <= 1,000 nM and >= 10x CB2/CB1 selectivity across **14** scaffolds with n >= 15). Of the top 50 CB2-selective series representatives, **48** pass Gate 2 (**18** achieve `CNS MPO >= 4.0`) and **2** are discarded for PAINS alerts.

### A. Quantitative Peripheral Cohort Comparison (`TCGA-PAAD` vs. `TCGA-BRCA`, Within Sensitivity Band)

| Criterion | `TCGA-PAAD` | `TCGA-BRCA` | Provenance |
| :--- | :--- | :--- | :--- |
| Gate 1 Score (4-comp / 5-comp w/ Safety) | 64.53 / **64.98** | **66.27** / 64.79 | `2e_gate1_ranking_table.json` |
| Regimen DDI & 1L ICI Compatibility (Primary Differentiator) | **0.65** (non-CYP gemcitabine clearance; 1L ICI MSI-H/dMMR subset only) | 0.60 (paclitaxel/tamoxifen/everolimus CYP/P-gp DDI; higher 1L PD-L1+ TNBC ICI overlap) | `1d_openfda_*`, `1c_literature_*` |
| Bulk TCGA Target RNA Subscore (`CNR2` p90 / `GPR55` / `TRPV2` / `PPARG` RSEM) | **0.7855** (**39.11** / **13.58** / **493.23** / **607.05**) | 0.7135 (12.97 / 8.13 / 200.18 / 118.76) | `2d_somatic_tcga_cbioportal.json` |
| Pathway/Axis Count Use | Curated coverage only; no cohort axis-count comparison | Curated coverage only; no cohort axis-count comparison | Not a systematic review; see per-study audit below |
| In Vivo Antagonist-Rescued Library Compound Studies | 0 | **1** (`PMID:19887554`: JWH-133 + SR144528) | `3b_bioactivity_curated.json` |
| Subtype & Mechanistic Caveats | `PMID:30061636` GPR55 is pro-tumorigenic LOF (opposite direction to CB2 agonism); FOLFIRINOX irinotecan CYP3A4/ABCG2 DDI note | Scoped to **HER2+ breast cancer** only: `PMID:25855725` HER2–CB2 pro-oncogenic crosstalk & heteromers, whereas `PMID:20649976` shows THC/JWH-133 agonist inhibition in `MMTV-neu` | `PMID:30061636`, `PMID:25855725`, `PMID:20649976` |

### B. Preclinical Pathway & Evidence-Tier Audit (`TCGA-PAAD` vs. `TCGA-BRCA`; Curated Studies, Not a Systematic Review)

| Cohort | Study (`PMID`) | Evidence Tier | Axis & Direction | In Vitro / In Vivo Rescue | Library Compound | Key Experimental Finding |
| :--- | :--- | :---: | :--- | :---: | :---: | :--- |
| `TCGA-PAAD` | `PMID:16818650` (2006) | `in_vitro` | `CNR2` (`receptor_agonist`) | True / False | d9_thc | MiaPaCa2/Panc1 in vitro apoptosis (SR144528 and ceramide/p8/ATF4/TRB3 siRNA rescue). Full text checked: s.c. MiaPaCa2 xenografts received THC, JWH-133, or vehicle; intrapancreatic MiaPaCa2 tumors received WIN55,212-2 or vehicle. Neither animal arm included antagonist or CB2-KO rescue. |
| `TCGA-PAAD` | `PMID:30061636` (2018) | `in_vivo` | `GPR55` (`loss_of_function_inhibition`) | False / False | cbd | KPC PDAC: Gpr55 genetic ablation prolongs survival; separately CBD + gemcitabine prolongs survival ~3x vs vehicle/gemcitabine |
| `TCGA-PAAD` | `PMID:36880938` (2024) | `in_vitro` | `CNR2` (`receptor_agonist`) | True / False | None (non-library) | Panc-1 in vitro 48h MTT screen (10 uM); SR144528 abolishes apoptosis induced by non-library (±)5-epi-CP55,940 |
| `TCGA-BRCA` | `PMID:19887554` (2009) | `in_vivo` | `CNR2` (`receptor_agonist`) | True / True | jwh_133 | MDA-MB-231 s.c. flank xenograft: JWH-133 (46%) and WIN-55,212-2 (42%) reduced tumor growth; SR144528 reversed the JWH-133 effect. MDA-MB-231-luc-D3H2LN i.v. lung-metastasis model: JWH-133 and WIN-55,212-2 reduced metastasis and lung nodules, with reversal by CB1/CB2 antagonists including SR144528. MDA-MB-468 was in vitro only. PyMT transgenic mice received JWH-133 without an antagonist arm. |
| `TCGA-BRCA` | `PMID:20649976` (2010) | `in_vivo` | `CNR2` (`receptor_agonist`) | False / False | d9_thc, jwh_133 | ErbB2/HER2-driven MMTV-neu transgenic mice; Δ9-THC and JWH-133 reduce tumor growth, tumor number, and lung metastases via Akt inhibition |
| `TCGA-BRCA` | `PMID:25855725` (2015) | `in_vivo` | `CNR2` (`receptor_crosstalk_caveat`) | False / False | None (non-library) | HER2+ breast cancer only: CB2 genetic inactivation impairs tumor generation and progression in MMTV-neu mice; HER2/CB2 heteromers and c-SRC signaling in human breast cancer cells; human tumor series associate elevated CB2 with poor prognosis. Pro-oncogenic caveat, not an antitumor-efficacy experiment. |
| `TCGA-BRCA` | `PMID:27340777` (2016) | `in_vivo` | `GPR55` (`loss_of_function_inhibition`) | False / False | None (non-library) | Basal/TNBC metastasis models; LPI activation of GPR55 promotes invasion in vitro and metastasis in vivo via Gq/11-ERK-ETV4/PEA3 |
| `TCGA-BRCA` | `PMID:30323891` (2018) | `in_vivo` | `TRPV2` (`ion_channel_sensitizer`) | True / False | cbd | TNBC models; CBD/TRPV2 increases doxorubicin uptake & apoptosis (abrogated in vitro by TRPV2 block/knockdown); CBD+DOX shrinks tumors in vivo |
| `TCGA-BRCA` | `PMID:31611800` (2019) | `in_vitro` | `GPR55+GPR18` (`receptor_agonist`) | True / False | None (non-library) | Paclitaxel-resistant MDA-MB-231/MCF-7 (blocked in vitro by GPR55+GPR18 siRNA) + 2 uM zebrafish xenograft with O-1602/abnormal-CBD |

**Count interpretation:** `target_axes_evidenced`, `in_vivo_pathway_studies_count`, and `in_vitro_rescue_studies_count` are curation-coverage metadata, not systematic-review effect estimates, and are not used as comparative evidence in the peripheral decision. The specific antagonist-rescued library-study count remains a separate, study-level field.

---

## 2. 4-Tier Stereochemical Compound Library & Gate 2 Verdicts (All 31 Compounds)

| Compound | Tier | Chiral InChIKey | CID / ChEMBL | pH 7.4 q | cLogP | CNS MPO | PAINS/Brenk | Best Strict Target (Median) | CB2/CB1 | Gate 2 Verdict |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | :---: | :--- | ---: | :--- |
| (-)-trans-Δ9-THC | `neutral_phytocannabinoid` | `CYQFCXCEBYINGO-IAGOWNOFSA-N` | 16078 / `CHEMBL465` | 0 | 5.74 | 3.31 | 0/2 | CNR2 (36.00 nM) | 1.10x | **advance** |
| (-)-trans-Δ8-THC | `neutral_phytocannabinoid` | `HCAWPGARWVBULJ-IAGOWNOFSA-N` | 638026 / `CHEMBL267227` | 0 | 5.74 | 3.31 | 0/2 | CNR2 (25.00 nM) | 1.75x | **advance** |
| (-)-CBD | `neutral_phytocannabinoid` | `QHMBSVQNZZTUGM-ZWKOTPCHSA-N` | 644019 / `CHEMBL190461` | 0 | 5.85 | 3.50 | 0/2 | CNR2 (372.00 nM) | 5.20x | **advance** |
| CBG | `neutral_phytocannabinoid` | `QXACEHWTBCFNSA-SFQUDFHCSA-N` | 5315659 / `CHEMBL497318` | 0 | 6.07 | 3.50 | 0/2 | TRPA1 (700.00 nM) | 0.94x | **advance** |
| CBC | `neutral_phytocannabinoid` | `UVOLYTDXHDXWJU-UHFFFAOYSA-N` | 30219 / `CHEMBL422704` | 0 | 6.04 | 3.31 | 0/2 | TRPA1 (90.00 nM) | 2.76x | **advance** |
| CBN | `neutral_phytocannabinoid` | `VBGLYOIFKLUMQG-UHFFFAOYSA-N` | 2543 / `CHEMBL74415` | 0 | 5.73 | 3.31 | 0/1 | CNR1 (87.50 nM) | 0.91x | **advance** |
| (-)-trans-Δ9-THCV | `neutral_phytocannabinoid` | `ZROLHBHDLIHEMS-HUUCEWRRSA-N` | 93147 / `CHEMBL2387541` | 0 | 4.96 | 3.33 | 0/1 | CNR2 (62.90 nM) | 1.20x | **advance** |
| (-)-CBDV | `neutral_phytocannabinoid` | `REOZWEGFPHTFEI-JKSUJKDBSA-N` | 11601669 / `CHEMBL2387742` | 0 | 5.07 | 3.50 | 0/1 | GPR55 (400.00 nM) | 25.63x | **advance** |
| THCA-A | `acidic_precursor_or_metabolite` | `UCONUSSAWGCZMV-HZPDHXFCSA-N` | 98523 / `CHEMBL465718` | -1 | 5.43 | 3.50 | 0/2 | CNR1 (3100.00 nM) | 0.25x | **discard** |
| CBDA | `acidic_precursor_or_metabolite` | `WVOLTBSCXRRQFR-DLBZAZTESA-N` | 160570 / `CHEMBL498672` | -1 | 5.54 | 3.17 | 0/2 | — | — | **discard** |
| CBGA | `acidic_precursor_or_metabolite` | `SEEZIOZEUUMJME-FOWTUZBSSA-N` | 6449999 / `CHEMBL463843` | -1 | 5.76 | 3.16 | 0/2 | — | — | **discard** |
| 11-OH-Δ9-THC | `acidic_precursor_or_metabolite` | `YCBKSSAWEUDACY-IAGOWNOFSA-N` | 644022 / `CHEMBL3229459` | 0 | 4.71 | 3.65 | 0/2 | UGT2B7_NON_PANEL (820.0 nM) | — | **discard** |
| 11-COOH-Δ9-THC | `acidic_precursor_or_metabolite` | `YOVRGSHRZRJTLZ-HZPDHXFCSA-N` | 108207 / `CHEMBL3263381` | -1 | 4.80 | 3.60 | 0/1 | — | — | **discard** |
| 7-OH-CBD | `acidic_precursor_or_metabolite` | `ZELUXPWDPVXUEI-ZWKOTPCHSA-N` | 11301963 / `CHEMBL5275502` | 0 | 4.82 | 3.26 | 0/2 | — | — | **discard** |
| 7-COOH-CBD | `acidic_precursor_or_metabolite` | `LQHAPFLIUQWVJR-DLBZAZTESA-N` | 146592489 / `CHEMBL6144591` | -1 | 4.91 | 3.21 | 0/2 | — | — | **discard** |
| (E)-β-caryophyllene | `terpene_or_cannflavin` | `NPNUFJAVOOONJE-GFUGXAQUSA-N` | 5281515 / `CHEMBL445740` | 0 | 4.73 | 3.14 | 0/1 | CNR2 (155.00 nM) | — | **advance** |
| α-humulene | `terpene_or_cannflavin` | `FAMPSKZZVDUYOS-HRGUGZIWSA-N` | 5281520 / `CHEMBL251280` | 0 | 5.04 | 3.00 | 0/1 | — | — | **discard** |
| D-limonene | `terpene_or_cannflavin` | `XMGQYMWWDOXHJM-JTQLQIEISA-N` | 440917 / `CHEMBL449062` | 0 | 3.31 | 4.19 | 0/1 | — | — | **discard** |
| (R)-(-)-linalool | `terpene_or_cannflavin` | `CDOSHBSSFJOMGT-JTQLQIEISA-N` | 443158 / `CHEMBL235672` | 0 | 2.67 | 4.51 | 0/1 | — | — | **discard** |
| (+)-α-pinene | `terpene_or_cannflavin` | `GRWFGVWFFZKLTI-RKDXNWHRSA-N` | 82227 / `CHEMBL1236329` | 0 | 3.00 | 4.50 | 0/1 | — | — | **discard** |
| Cannflavin A | `terpene_or_cannflavin` | `MWGFICMOCSIQMV-LZYBPNLTSA-N` | 10071695 / `CHEMBL4098732` | 0 | 5.82 | 2.28 | 0/1 | KMO_NON_PANEL (29400.0 nM) | — | **discard** |
| Cannflavin B | `terpene_or_cannflavin` | `IXCUTZUASDSIJO-UHFFFAOYSA-N` | 403815 / `CHEMBL1985794` | 0 | 4.09 | 3.22 | 0/1 | MPGES1_NON_PANEL (3700.0 nM) | — | **discard** |
| Cannflavin C | `terpene_or_cannflavin` | `PPYVSZXPYMTRKN-LZYBPNLTSA-N` | 25141335 / `CHEMBL4293650` | 0 | 5.82 | 2.28 | 0/1 | — | — | **discard** |
| JWH-133 | `cb2_selective_analogue` | `YSBFLLZNALVODA-RBUKOAKNSA-N` | 6918505 / `CHEMBL371214` | 0 | 6.38 | 3.00 | 0/1 | CNR2 (3.40 nM) | 199.12x | **advance** |
| HU-308 | `cb2_selective_analogue` | `CFMRIVODIXTERW-BDTNDASRSA-N` | 11553430 / `CHEMBL2179724` | 0 | 6.63 | 3.38 | 0/2 | CNR2 (22.70 nM) | — | **advance** |
| HU-910 | `cb2_selective_analogue` | `ORJLSGKGXZBYAI-XHCCPWGMSA-N` | 67207173 / `CHEMBL3921607` | 0 | 6.76 | 3.38 | 0/1 | CNR2 (16.20 nM) | 84.57x | **advance** |
| (R)-AM1241 | `cb2_selective_analogue` | `ZUHIXXCLLBMBDW-MRXNPFEDSA-N` | 23583507 / `CHEMBL408430` | 1 | 4.87 | 2.93 | 0/3 | CNR2 (11.49 nM) | 109.57x | **advance** |
| GW405833 | `cb2_selective_analogue` | `FSFZRNZSZYDVLI-UHFFFAOYSA-N` | 9911463 / `CHEMBL73711` | 1 | 4.83 | 3.35 | 0/0 | CNR2 (12.00 nM) | 159.75x | **advance** |
| SR141716A (Rimonabant) | `reference_antagonist` | `JZCPYUJPEARBJL-UHFFFAOYSA-N` | 104850 / `CHEMBL111` | 1 | 5.94 | 2.42 | 0/0 | CNR1 (6.18 nM) | 0.01x | **advance_reference_probe** |
| SR144528 | `reference_antagonist` | `SUGVYNSRNKFXQM-XRHWURSXSA-N` | 3081355 / `CHEMBL381791` | 0 | 6.81 | 3.00 | 0/0 | CNR2 (5.40 nM) | 80.93x | **advance_reference_probe** |
| AM630 | `reference_antagonist` | `JHOTYHDSLIUKCJ-UHFFFAOYSA-N` | 4302963 / `CHEMBL181633` | 1 | 4.13 | 3.67 | 0/1 | CNR2 (31.20 nM) | 165.13x | **advance_reference_probe** |

**Stereochemical, Assay-Rule & ADMET Positive/Negative Controls:**
- `(-)-trans-Δ9-THC` (`CYQFCXCEBYINGO-IAGOWNOFSA-N`) vs. `(-)-trans-Δ8-THC` (`HCAWPGARWVBULJ-IAGOWNOFSA-N`): identical formula `C21H30O2`, distinct canonical chiral SMILES and InChIKeys.
- `(-)-trans-Δ9-THC` vs. synthetic `(+)-trans-Δ9-THC` (`CYQFCXCEBYINGO-IRXDYDNUSA-N`): identical connectivity block (`CYQFCXCEBYINGO`), distinct stereo block.
- `THCA-A`, `CBDA`, `CBGA` vs. decarboxylated neutrals: distinct InChIKeys, exact `+43.9898 Da` CO2 delta, and pH 7.4 anionic charge `-1` vs. `0` for neutral phytocannabinoids.
- Rhodanine PAINS positive control (`O=C1NC(=S)SC1=Cc2ccccc2`) triggered 1 PAINS alert (`ene_rhod_A(235)`), whereas all 31 named library compounds had `0` PAINS alerts.
- **THCA-A Caveat & Strict Direct-Target Discard (`PMID:28861508`):** ChEMBL entries (`CHEMBL4422692`) reporting `hCB1 Ki = 24 nM` / `hCB2 Ki = 56 nM` were flagged and excluded because McPartland et al. (2017) demonstrated ~2% Δ9-THC decarboxylation contamination in a certified THCA-A reference standard (yielding apparent `hCB1 Ki ≈ 3.1 µM`, `hCB2 Ki ≈ 12.5 µM`, with the authors concluding true THCA-A affinity is even weaker). With functional `IC50_receptor` (`TRPM8` `150 nM`, `PPARG` `470 nM`) reverted out of the direct-affinity pass rule (`Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme`), `THCA-A` is **`discard`** at Gate 2.

---

## 3. Advancing Shortlist by Track & ChEMBL Congeneric Series

### A. Peripheral CB2-Selective Agonist Track (`TCGA-PAAD` / `TCGA-BRCA`) & CNS Optimization Targets

| Lead / Benchmark | Human `CNR2` (nM) | Human `CNR1` (nM) | CB2/CB1 Selectivity | CNS MPO | SA Score | PubChem Vendors | Track & Next-Phase Role |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | :--- |
| (-)-trans-Δ9-THC | 36.00 | 39.50 | 1.10x | 3.31 | 3.44 | Yes | `peripheral_or_tool_probe` |
| (-)-trans-Δ8-THC | 25.00 | 43.80 | 1.75x | 3.31 | 3.43 | Yes | `peripheral_or_tool_probe` |
| (-)-CBD | 372.00 | 1934.50 | 5.20x | 3.50 | 3.46 | Yes | `peripheral_or_tool_probe` |
| (-)-trans-Δ9-THCV | 62.90 | 75.40 | 1.20x | 3.33 | 3.50 | Yes | `peripheral_or_tool_probe` |
| (E)-β-caryophyllene | 155.00 | — | — | 3.14 | 4.17 | Yes | `peripheral_cb2_selective` |
| JWH-133 | 3.40 | 677.00 | 199.12x | 3.00 | 3.58 | Yes | `peripheral_cb2_selective_and_cns_microenv` |
| HU-308 | 22.70 | — | — | 3.38 | 4.54 | Yes | `peripheral_cb2_selective` |
| HU-910 | 16.20 | 1370.00 | 84.57x | 3.38 | 4.45 | No (custom) | `peripheral_cb2_selective_and_cns_microenv` |
| (R)-AM1241 | 11.49 | 1258.93 | 109.57x | 2.93 | 3.02 | Yes | `peripheral_cb2_selective_and_cns_microenv` |
| GW405833 | 12.00 | 1917.00 | 159.75x | 3.35 | 2.44 | Yes | `peripheral_cb2_selective_and_cns_microenv` |

### B. Dual CNS / Peripheral Non-CB1/CB2 & Phytocannabinoid Shortlist + Wet-Lab Antagonist Probes

- **Dual-Track Phytocannabinoids (Strict Direct Targets <= 1,000 nM):** `(-)-CBD` (`CNR2` 372.0 nM, `GPR55` EC50 445.0 nM; ADME flags `CYP2C19` 790 nM, `CYP3A4` 1,000 nM, `CYP2C9` 5,600 nM), `(-)-CBDV` (`GPR55` 400.0 nM, `TRPA1` 420.0 nM, `CNR2` 574.0 nM, `25.63x` CB2/CB1; `CYP2C19` 1,400 nM), `(-)-trans-Δ9-THCV` (`CNR2` 62.9 nM, `CNR1` 75.4 nM, `TRPA1` 785.0 nM, `TRPV1` 850.0 nM, `GPR55` 880.0 nM), `CBG` (`TRPA1` 700.0 nM, `CNR1` 828.5 nM, `CNR2` 880.0 nM), `CBC` (`TRPA1` 90.0 nM, `CNR2` 257.0 nM, `CNR1` 710.0 nM), `CBN` (`CNR1` 87.5 nM, `CNR2` 96.0 nM, `TRPA1` 180.0 nM).
- **GBM CNS MPO Optimization Gap:** None of the 14 advancing named leads achieve `CNS MPO >= 4.0` (range `2.93–3.50`, limited by `cLogP > 5.0`), whereas **18 of the 48** passing ChEMBL CB2-selective series compounds achieve `CNS MPO >= 4.0` (up to `5.08`), making `cLogP` reduction and `CNS MPO` elevation primary Phase 4 MMPA objectives for `TCGA-GBM`.
- **Wet-Lab Reference Antagonist / Rescue Probes (`advance_reference_probe`):** `SR141716A` (`CNR1` 6.18 nM, `CYP2C9` 5.3 nM flag), `SR144528` (`CNR2` 5.40 nM, `80.93x` CB2-selective), and `AM630` (`CNR2` 31.20 nM, `165.13x` CB2-selective).

### C. Top ChEMBL CB2-Selective Scaffolds for Phase 4 QSAR / MMPA

| Exemplar ChEMBL ID | Murcko Scaffold SMILES | Paired N | Potent Selective N | Median CB2 Ki (nM) | Median CB2/CB1 | Year Span |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `CHEMBL411631` | `O=C(c1cn(CC2CCOCC2)c2ccccc12)C1CC1` | 26 | 24 | 3.24 | 88.8x | 2008–2011 |
| `CHEMBL443842` | `c1ccc(N=C2NCC3(CCCCC3)CS2)cc1` | 15 | 15 | 2.50 | 79.2x | 2007–2007 |
| `CHEMBL2326297` | `O=S(=O)(c1ccccc1)N(Cc1ccccc1)c1ccccc1` | 15 | 14 | 5.50 | 108.7x | 2013–2013 |
| `CHEMBL2206850` | `O=C(c1cccc2ccccc12)c1c[nH]c2ccccc12` | 36 | 10 | 10.00 | 5.7x | 2008–2016 |
| `CHEMBL6142130` | `C1=CC(c2ccccc2)CCC1` | 18 | 6 | 30.55 | 6.8x | 2007–2025 |
| `CHEMBL56288` | `c1ccc(-c2ccccc2)cc1` | 37 | 6 | 56.00 | 2.2x | 1996–2016 |
| `CHEMBL1277685` | `C1=CCC2c3ccccc3OCC2C1` | 23 | 5 | 11.85 | 1.0x | 1996–2021 |
| `CHEMBL3323684` | `c1ccccc1` | 73 | 4 | 380.00 | 1.1x | 2005–2020 |
| `CHEMBL1909860` | `O=C(NC1CCCCC1)c1cc(-n2cccc2)n(-c2ccccc2)n1` | 17 | 4 | 19.10 | 0.5x | 2008–2011 |
| `CHEMBL2387533` | `O=c1oc2ccccc2cc1Cc1ccccc1` | 27 | 3 | 578.00 | 1.2x | 2012–2021 |

---

## 4. Curated Tumor Cellular `IC50_cell` Assays (All 6/6 Rejected) & Unqualified Named Compounds

| Record / Compound | Cohort / Assay | Measured Value (nM) | Antagonist/KO Rescue | Normal-Cell SI | Gate 2 Verdict | Reason & Provenance |
| :--- | :--- | ---: | :---: | :---: | :--- | :--- |
| (-)-CBD (`U87 / U373 glioma`) | `TCGA-GBM` / `IC50_cell` | 25000.0 | False | — | **reject** | Cellular IC50 25000.0 nM exceeds 5000.0 nM lipophilic artifact cutoff (`PMID:14617682`) |
| (-)-CBD (`U87 glioma (48h)`) | `TCGA-GBM` / `IC50_cell` | 26700.0 | False | — | **reject** | Cellular IC50 26700.0 nM exceeds 5000.0 nM lipophilic artifact cutoff (`PMID:42661582`) |
| (-)-CBD (`MCF-7 (48h)`) | `TCGA-BRCA` / `IC50_cell` | 17570.0 | False | — | **reject** | Cellular IC50 17570.0 nM exceeds 5000.0 nM lipophilic artifact cutoff (`PMID:42075870`) |
| (-)-CBD (`MDA-MB-231 DOX-RT 3D spheroid`) | `TCGA-BRCA` / `IC50_cell` | 25000.0 | False | — | **reject** | Cellular IC50 25000.0 nM exceeds 5000.0 nM lipophilic artifact cutoff (`PMID:38914353`) |
| (-)-trans-Δ9-THC (`MCF-7 (E2-induced proliferation)`) | `TCGA-BRCA` / `IC50_cell` | 26000.0 | False | — | **reject** | Cellular IC50 26000.0 nM exceeds 5000.0 nM lipophilic artifact cutoff (`PMID:18383828`) |
| (-)-CBD (`HepG2 / AsPC-1 / BxPC-3 free CBD comparator`) | `TCGA-PAAD` / `IC50_cell` | 14630.0 | False | — | **reject** | Cellular IC50 14630.0 nM exceeds 5000.0 nM lipophilic artifact cutoff (`PMID:39004890`) |

- **Named Library Discards (14/31):** `THCA-A`, `CBDA`, `CBGA`, `11-OH-Δ9-THC`, `11-COOH-Δ9-THC`, `7-OH-CBD`, `7-COOH-CBD`, `α-humulene`, `D-limonene`, `(R)-(-)-linalool`, `(+)-α-pinene`, `Cannflavin A`, `Cannflavin B`, `Cannflavin C`. Note that `Cannflavin A` (`mPGES-1 IC50 = 1,800 nM`, `KMO IC50 = 29,400 nM`) and `Cannflavin B` (`mPGES-1 IC50 = 3,700 nM`) exceed the `1,000 nM` Gate 2 target threshold (`PMID:32858172`, `PMID:36290320`), and `11-OH-Δ9-THC` lacks an absolute WT human nM Ki in ChEMBL despite ~1.5-fold relative CB1 affinity vs. THC (`PMID:32810571`).

---

## 5. Human Pocket Structural Context (`CNR2`, `CNR1`, `GPR55`, `TRPV1`)

| Symbol | UniProt | ChEMBL Target | Experimental PDB Entries | Representative InterPro Signatures |
| :--- | :--- | :--- | ---: | :--- |
| `CNR1` | `P21554` | `CHEMBL218` | 35 | IPR000276 (G protein-coupled receptor, rhodopsin-like), IPR000810 (Cannabinoid receptor type 1), IPR002230 (Cannabinoid receptor family) |
| `CNR2` | `P34972` | `CHEMBL253` | 14 | IPR000276 (G protein-coupled receptor, rhodopsin-like), IPR001551 (Cannabinoid receptor type 2), IPR002230 (Cannabinoid receptor family) |
| `GPR55` | `Q9Y2T6` | `CHEMBL1075322` | 9 | IPR000276 (G protein-coupled receptor, rhodopsin-like), IPR017452 (GPCR, rhodopsin-like, 7TM) |
| `TRPV1` | `Q8NER1` | `CHEMBL4794` | 16 | IPR002110 (Ankyrin repeat), IPR005821 (Ion transport domain), IPR008347 (Transient receptor potential cation channel subfamily V member 1-4) |

---

## 6. Synthesis Precedents, Decarboxylation Stoichiometry & Optional LC-MS/MS Status

- **Thermal Decarboxylation Routes (Atom-Conserved + Chiral Retention Verified):** All 3/3 (`THCA-A -> (-)-trans-Δ9-THC + CO2`, `CBDA -> (-)-CBD + CO2`, `CBGA -> CBG + CO2`) passed strict heavy-atom and hydrogen stoichiometry (`ΔC=0, ΔH=0, ΔO=0`) with stereocenter retention.
- **ORD v2 & Patent Precedents:** Evaluated 14 synthesis targets; **5** returned ORD/USPTO reaction precedents (`SR141716A` 8 hits, `GW405833` 2 hits, `(-)-trans-Δ9-THC` 10 hits, `(-)-CBD` 5 hits, `CBG` 2 hits) and **13** carried verified patent cross-references (`PubChem PatentID` / Google Patents).
- **Optional Extract LC-MS/MS Chemotyping:** `skipped_no_spectra_provided` (`spectra_files_detected = 0`). No experimental LC-MS/MS spectra provided; optional extract chemotyping skipped cleanly without fabricating spectra. RDKit theoretical `[M+H]+` and `[M-H]-` precursor masses for all 31 compounds are stored in `data/curated/3e_msms_chemotyping.json`.

---

## 7. References

1. Gertsch J, Leonti M, Raduner S, et al. Beta-caryophyllene is a dietary cannabinoid. *Proceedings of the National Academy of Sciences of the United States of America*. 2008. https://pubmed.ncbi.nlm.nih.gov/18574142/ doi:10.1073/pnas.0803601105
2. McPartland JM, MacDonald C, Young M, Grant PS, Furkert DP, Glass M. Affinity and Efficacy Studies of Tetrahydrocannabinolic Acid A at Cannabinoid Receptor Types One and Two. *Cannabis and cannabinoid research*. 2017. https://pubmed.ncbi.nlm.nih.gov/28861508/ doi:10.1089/can.2016.0032
3. Erridge S, Mangal N, Salazar O, Pacchetti B, Sodergren MH. Cannflavins - From plant to patient: A scoping review. *Fitoterapia*. 2020. https://pubmed.ncbi.nlm.nih.gov/32858172/ doi:10.1016/j.fitote.2020.104712
4. Puopolo T, Chang T, Liu C, et al. Gram-Scale Preparation of Cannflavin A from Hemp (*Cannabis sativa* L.) and Its Inhibitory Effect on Tryptophan Catabolism Enzyme Kynurenine-3-Monooxygenase. *Biology*. 2022. https://pubmed.ncbi.nlm.nih.gov/36290320/ doi:10.3390/biology11101416
5. Carracedo A, Gironella M, Lorente M, et al. Cannabinoids induce apoptosis of pancreatic tumor cells via endoplasmic reticulum stress-related genes. *Cancer research*. 2006. https://pubmed.ncbi.nlm.nih.gov/16818650/ doi:10.1158/0008-5472.CAN-06-0169
6. Ferro R, Adamska A, Lattanzio R, et al. GPR55 signalling promotes proliferation of pancreatic cancer cells and tumour growth in mice, and its inhibition increases effects of gemcitabine. *Oncogene*. 2018. https://pubmed.ncbi.nlm.nih.gov/30061636/ doi:10.1038/s41388-018-0390-1
7. Qamri Z, Preet A, Nasser MW, et al. Synthetic cannabinoid receptor agonists inhibit tumor growth and metastasis of breast cancer. *Molecular cancer therapeutics*. 2009. https://pubmed.ncbi.nlm.nih.gov/19887554/ doi:10.1158/1535-7163.MCT-09-0448
8. Pérez-Gómez E, Andradas C, Blasco-Benito S, et al. Role of cannabinoid receptor CB2 in HER2 pro-oncogenic signaling in breast cancer. *Journal of the National Cancer Institute*. 2015. https://pubmed.ncbi.nlm.nih.gov/25855725/ doi:10.1093/jnci/djv077
9. Xiong X, Chen S, Shen J, et al. Cannabis suppresses antitumor immunity by inhibiting JAK/STAT signaling in T cells through CNR2. *Signal transduction and targeted therapy*. 2022. https://pubmed.ncbi.nlm.nih.gov/35383142/ doi:10.1038/s41392-022-00918-y
10. Bar-Sela G, Cohen I, Campisi-Pinto S, et al. Cannabis Consumption Used by Cancer Patients during Immunotherapy Correlates with Poor Clinical Outcome. *Cancers*. 2020. https://pubmed.ncbi.nlm.nih.gov/32872248/ doi:10.3390/cancers12092447
11. Massi P, Vaccani A, Ceruti S, et al. Antitumor effects of cannabidiol, a nonpsychoactive cannabinoid, on human glioma cell lines. *The Journal of pharmacology and experimental therapeutics*. 2004. https://pubmed.ncbi.nlm.nih.gov/14617682/
12. Guan L, Deng X, et al. Cannabidiol Suppresses Glioma Growth and Limits Invasion Partly Through an LOXL2-Associated EMT-Like Program. *BioMed research international*. 2026. https://pubmed.ncbi.nlm.nih.gov/42661582/ doi:10.1155/bmri/6385332
13. Çifçi KU, Çelik AB, et al. The Effect of Cannabidiol on Cancer-Pathway Genes in Doxorubicin-Sensitive and Resistant Breast Cancer Cells. *Pharmaceuticals (Basel, Switzerland)*. 2026. https://pubmed.ncbi.nlm.nih.gov/42075870/ doi:10.3390/ph19040615
14. Aare M, Bagde A, et al. Enhanced oral bioavailability and in vitro evaluation of cannabidiol camel milk-derived exosome formulation in resistant MDA-MB-231 and MDA-MB-468 breast cancer cells. *International journal of pharmaceutics*. 2024. https://pubmed.ncbi.nlm.nih.gov/38914353/ doi:10.1016/j.ijpharm.2024.124375
15. von Bueren AO, Schlumpf M, et al. Delta(9)-tetrahydrocannabinol inhibits 17beta-estradiol-induced proliferation and fails to activate androgen and estrogen receptors in MCF7 human breast cancer cells. *Anticancer research*. 2008. https://pubmed.ncbi.nlm.nih.gov/18383828/
16. Li K, Ge X, et al. Synthesis and antiproliferative activity of CBD aromatic ester derivatives. *Natural product research*. 2025. https://pubmed.ncbi.nlm.nih.gov/39004890/ doi:10.1080/14786419.2024.2369914
17. Karelia D, Corey Z, Wang H, et al. Library Screening and Preliminary Characterization of Synthetic Cannabinoids Against Prostate and Pancreatic Cancer Cell Lines. *Cannabis and cannabinoid research*. 2024. https://pubmed.ncbi.nlm.nih.gov/36880938/ doi:10.1089/can.2022.0270
18. Wiley JL, Barrus DG, Farquhar CE, et al. Sex, species and age: Effects of rodent demographics on the pharmacology of ∆9-tetrahydrocanabinol. *Progress in Neuro-Psychopharmacology and Biological Psychiatry*. 2021. https://pubmed.ncbi.nlm.nih.gov/32810571/ doi:10.1016/j.pnpbp.2020.110064
19. Caffarel MM, Andradas C, Mira E, et al. Cannabinoids reduce ErbB2-driven breast cancer progression through Akt inhibition. *Molecular cancer*. 2010. https://pubmed.ncbi.nlm.nih.gov/20649976/ doi:10.1186/1476-4598-9-196
20. Andradas C, Blasco-Benito S, Castillo-Lluva S, et al. Activation of the orphan receptor GPR55 by lysophosphatidylinositol promotes metastasis in triple-negative breast cancer. *Oncotarget*. 2016. https://pubmed.ncbi.nlm.nih.gov/27340777/ doi:10.18632/oncotarget.10206
21. Elbaz M, Ahirwar D, Xiaoli Z, et al. TRPV2 is a novel biomarker and therapeutic target in triple negative breast cancer. *Oncotarget*. 2018. https://pubmed.ncbi.nlm.nih.gov/30323891/ doi:10.18632/oncotarget.9663
22. Tomko A, O'Leary L, Trask H, et al. Antitumor Activity of Abnormal Cannabidiol and Its Analog O-1602 in Taxol-Resistant Preclinical Models of Breast Cancer. *Frontiers in pharmacology*. 2019. https://pubmed.ncbi.nlm.nih.gov/31611800/ doi:10.3389/fphar.2019.01124

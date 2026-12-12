# Gate 3 Oncology Safety & Synthesizability Decision Dossier

> [!IMPORTANT]
> **STATUS: `passed_maintainer_approved` — CONFIRMED BY `jkbennitt (Jason Bennitt), maintainer` AT `2026-12-11T21:56:38Z` (`within_band_no_lock_carried_jointly`, `TCGA-PAAD` + `TCGA-BRCA` carried jointly into Phase 6 wet-lab validation).** All computational models (`g3a`, `g3b` risk scores, `g3d` rankings) are **`in_silico` / predicted** hypotheses under `license_lane: permissive_core`. Antitumor hypotheses remain separate from supportive care, preclinical models remain separate from clinical cohorts, and `GPR55` carries `gpr55_scoring_weight: 0.0`.

## 1. Executive Summary & Strict Gate 3 Picks

- **Strict Eligibility Gate:** Leads advance ONLY if C1 (`strain <= 5.0`, `CB2 <= -9.5`, **both Boltz-2 co-fold AND OpenMM CB2 MD pass**), C2 (5 calibrated endpoints + ICI caution), AND C3 (resolved stereochemistry, 100% named-vendor BBs, RDKit-executed ReactionFromSmarts product verification) all pass (**`3/15` eligible**; `vcan_01482`, `vcan_01315`, `vcan_02940`, `vcan_05933`, `vcan_01564` blocked by unassigned stereochemistry).

| Track | Lead | Eligible Within-Band (`<= 3.0` pts) | Primary Score | Status |
| --- | --- | --- | ---: | --- |
| CNS (`TCGA-GBM`) | `vcan_05934` (CONFIRMED) | `vcan_05934` | 76.23 | passed_maintainer_approved |
| Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) | `vcan_00845` (CONFIRMED) | `vcan_00845` | 73.82 | passed_maintainer_approved |

- **CNS Rationale (`TCGA-GBM`):** Proposed CNS pick vcan_05934 (eligible TCGA-GBM #1 across primary 76.23, equal-weights, and safety-heavy rankings; within-band eligible cohort=["vcan_05934"]): meets strict C1 (-11.69 kcal/mol CB2 active docking, 0.08 kcal/mol strain, Boltz-2 pass + OpenMM CB2 MD pass), C2a (3/5 AD endpoints in-domain, calibrated CYP3A4 p=0.224, BBB physicochemical heuristic=0.260, AD penalty=0.08), C2b (moderate polarity-dependent ICI caution), and C3 (stereopure trans-4-methylcyclohexylamine RDKit product-verified 5-step route; 4/4 named commercial BBs; PMID:25272206 scaffold + C6-OMe BBr3 demethylation, SA=2.44).
- **Peripheral Rationale (`TCGA-PAAD` / `TCGA-BRCA`):** Proposed peripheral pick vcan_00845 (sole Gate 3-eligible peripheral lead, composite 73.82; within-band eligible cohort=["vcan_00845"]; vcan_01482 blocked at tier_4_blocked_unassigned_stereo): meets strict C1 (-11.48 kcal/mol CB2 docking, -4.14 ddG, Boltz-2 pass + g3e OpenMM CB2 MD pass 1.659 A / 90.1% contact persistence), C3 (parent CHEMBL180465 has 33 named PubChem vendors, 5/5 named commercial BBs, RDKit product-verified 7-step chiral-pool (S)-route from PMID:16115769, SA=2.83), and carries explicit AD extrapolation warning (2/5 in-domain) plus CB2 active-state ICI caution requiring wet-lab CYP, MDCK-MDR1/BCRP efflux, and syngeneic KPC/EMT6 profiling.

- **Supplemental OpenMM 8.6.1 CB2 Active MD (`g3e`, `MD_G3_CB2_vcan_00845`):** `vcan_00845` on `OpenCL` (`AM1-BCC` charges, `50 ps` eq + `500 ps` prod) achieved mean ligand RMSD **`1.659 Å`** (`<= 2.5 Å`), pocket contact persistence **`0.9014`** (`>= 0.50`), CB2 selectivity driver contacts `["ILE110", "LEU182", "TYR25", "VAL261"]`, `md_stable_pass = true`.

### Phase 6 Entry Wet-Lab Gates (Mandatory Before Biological/ICI Arms)

- CB2 functional polarity (cAMP inhibition + beta-arrestin2 recruitment vs WIN 55,212-2 and SR144528) mandatory before any TNBC/ICI combination arm (resolving vcan_00845 high_ici_blunting_caution=0.6964)
- Recombinant human CYP3A4/CYP2C9/CYP2C19 IC50 + MDCK-MDR1 (ABCB1) / Caco-2-BCRP (ABCG2) bidirectional BA/AB substrate efflux ratios to resolve out-of-domain in silico endpoints (vcan_05934: 2/5 OOD; vcan_00845: 3/5 OOD)

### Commercial Benchmark Controls (Parallel Phase 6 Comparators)

- Peripheral commercial parent benchmark: Sch-336 (CHEMBL180465, 33 named PubChem vendors) run in parallel with vcan_00845
- CNS literature CB2 reference benchmark (HU-308 / JWH-133 + SR144528 antagonist rescue) run in parallel with Tier 3 RDKit-verified vcan_05934

## 2. Unified Per-Lead Gate 3 Decision Matrix (All 15 Candidates)

Composite weights (`0–100` scale): C1 3D Binding/MD (`0.40`) + C2a Calibrated CYP/Transporter/BBB+AD (`0.20`) + C2b Mechanistic ICI (`0.15`) + C3 Attested Synthesis (`0.25`); `GPR55` weight = `0.0`.

| Rank | Candidate | Parent | Context | C1 3D (ΔG / Strain / B2 / MD) | C2a (3A4 / ABCB1-Inh / BBB-Heur / AD) | C2b ICI Caution | C3 Synthesis (Tier / Prod / BBs / SA) | Primary Score | Eligible |
| ---: | --- | --- | --- | --- | --- | --- | --- | ---: | --- |
| 1 | `vcan_05934` | `CHEMBL3353441` | GBM | 0.945 (-11.69 kcal, 0.08 str, B2=pass, MD=pass) | 0.585 (3A4=0.22, PgpInh=0.54, BBB=0.26, AD=3/5) | 0.573 (`moderate_polarity_dependent_caution`) | 0.725 (`tier_3`, prod=true, BB=4/4, SA=2.44) | **76.23** | true |
| 2 | `vcan_00845` | `CHEMBL180465` | PAAD/BRCA | 0.994 (-11.48 kcal, 4.33 str, B2=pass, MD=pass) | 0.393 (3A4=0.35, PgpInh=0.62, BBB=0.50, AD=2/5) | 0.304 (`high_ici_blunting_caution`) | 0.866 (`tier_2`, prod=true, BB=5/5, SA=2.83) | **73.82** | true |
| 3 | `vcan_02660` | `CHEMBL1822942` | GBM | 0.785 (-10.20 kcal, 2.06 str, B2=pass, MD=pass) | 0.597 (3A4=0.32, PgpInh=0.56, BBB=0.23, AD=4/5) | 0.645 (`moderate_polarity_dependent_caution`) | 0.719 (`tier_3`, prod=true, BB=5/5, SA=2.53) | **71.00** | true |
| 4 | `vcan_01409` | `CHEMBL3353442` | GBM | 0.559 (-9.69 kcal, 0.00 str, B2=not_run, MD=not_run) | 0.679 (3A4=0.16, PgpInh=0.64, BBB=0.18, AD=4/5) | 0.750 (`moderate_polarity_dependent_caution`) | 0.716 (`tier_3`, prod=true, BB=4/4, SA=2.58) | **65.10** | false |
| 5 | `vcan_05456` | `CHEMBL2387186` | GBM | 0.551 (-10.16 kcal, 0.00 str, B2=not_run, MD=not_run) | 0.728 (3A4=0.26, PgpInh=0.64, BBB=0.00, AD=5/5) | 0.478 (`moderate_polarity_dependent_caution`) | 0.738 (`tier_3`, prod=true, BB=5/5, SA=2.24) | **62.21** | false |
| 6 | `vcan_04045` | `CHEMBL180465` | PAAD/BRCA | 0.619 (-9.87 kcal, 4.83 str, B2=not_run, MD=not_run) | 0.351 (3A4=0.40, PgpInh=0.63, BBB=0.68, AD=2/5) | 0.566 (`moderate_polarity_dependent_caution`) | 0.858 (`tier_2`, prod=true, BB=5/5, SA=2.96) | **61.70** | false |
| 7 | `vcan_00624` | `CHEMBL2387186` | GBM | 0.560 (-10.26 kcal, 1.43 str, B2=not_run, MD=not_run) | 0.670 (3A4=0.45, PgpInh=0.64, BBB=0.02, AD=5/5) | 0.478 (`moderate_polarity_dependent_caution`) | 0.729 (`tier_3`, prod=true, BB=5/5, SA=2.37) | **61.22** | false |
| 8 | `vcan_01391` | `CHEMBL1822942` | GBM | 0.548 (-10.20 kcal, 2.84 str, B2=not_run, MD=not_run) | 0.610 (3A4=0.29, PgpInh=0.56, BBB=0.21, AD=4/5) | 0.555 (`moderate_polarity_dependent_caution`) | 0.721 (`tier_3`, prod=true, BB=5/5, SA=2.50) | **60.46** | false |
| 9 | `vcan_02677` | `CHEMBL596387` | PAAD/BRCA | 0.727 (-11.36 kcal, 2.25 str, B2=not_run, MD=not_run) | 0.333 (3A4=0.30, PgpInh=0.57, BBB=0.70, AD=1/5) | 0.414 (`high_ici_blunting_caution`) | 0.689 (`tier_3`, prod=true, BB=5/5, SA=3.02) | **59.19** | false |
| 10 | `vcan_05897` | `CHEMBL1822941` | PAAD/BRCA | 0.610 (-10.27 kcal, 4.07 str, B2=not_run, MD=not_run) | 0.435 (3A4=0.49, PgpInh=0.70, BBB=0.59, AD=4/5) | 0.345 (`high_ici_blunting_caution`) | 0.717 (`tier_3`, prod=true, BB=4/4, SA=2.57) | **56.17** | false |
| 11 | `vcan_01482` | `CHEMBL596579` | PAAD/BRCA | 1.000 (-11.52 kcal, 4.91 str, B2=pass, MD=pass) | 0.360 (3A4=0.41, PgpInh=0.65, BBB=0.52, AD=1/5) | 0.307 (`high_ici_blunting_caution`) | 0.000 (`tier_4_stereo`, prod=true, BB=5/5, SA=3.95) | **51.80** | false |
| 12 | `vcan_02940` | `CHEMBL3353442` | PAAD/BRCA | 0.653 (-10.68 kcal, 0.00 str, B2=not_run, MD=not_run) | 0.487 (3A4=0.26, PgpInh=0.66, BBB=0.68, AD=2/5) | 0.700 (`moderate_polarity_dependent_caution`) | 0.000 (`tier_4_stereo`, prod=true, BB=6/6, SA=2.69) | **46.38** | false |
| 13 | `vcan_05933` | `CHEMBL3353448` | GBM | 0.555 (-11.50 kcal, 0.88 str, B2=not_run, MD=not_run) | 0.585 (3A4=0.22, PgpInh=0.54, BBB=0.26, AD=3/5) | 0.631 (`moderate_polarity_dependent_caution`) | 0.000 (`tier_4_stereo`, prod=true, BB=4/4, SA=2.44) | **43.34** | false |
| 14 | `vcan_01564` | `CHEMBL3353423` | GBM | 0.549 (-11.04 kcal, 0.08 str, B2=not_run, MD=not_run) | 0.608 (3A4=0.38, PgpInh=0.58, BBB=0.07, AD=3/5) | 0.576 (`moderate_polarity_dependent_caution`) | 0.000 (`tier_4_stereo`, prod=true, BB=4/4, SA=2.35) | **42.75** | false |
| 15 | `vcan_01315` | `CHEMBL596579` | PAAD/BRCA | 0.734 (-11.96 kcal, 3.59 str, B2=not_run, MD=not_run) | 0.361 (3A4=0.44, PgpInh=0.66, BBB=0.57, AD=2/5) | 0.373 (`high_ici_blunting_caution`) | 0.000 (`tier_4_stereo`, prod=true, BB=4/4, SA=3.84) | **42.18** | false |

## 3. Criterion 2a — Calibrated CYP450 & Transporter-Inhibition Models (`g3a`, `in_silico`)

- **Model Card (`seed=20261208`, `sklearn-1.9.1_platt-calibrated_seed-20261208`):** Features = `Morgan_ECFP4_2048bit + 16_RDKit_2D_PhysChem_Descriptors`. Trained on untruncated ChEMBL human `IC50` datasets (`g3a_cyp_efflux_training_datasets_cc_by_sa.parquet`, `license_lane: share_alike_cc_by_sa_3_0`) with 3-fold Platt sigmoid calibration (`CalibratedClassifierCV`). Transporter endpoints (`ABCB1`, `ABCG2`) predict **IC50 transporter inhibition** (DDI risk), NOT substrate efflux clearance ratio; physicochemical BBB/efflux heuristic is reported separately.

| Endpoint | N Unique | Calibrated Clf | Scaf AUC (Bleed >=0.5) | Cluster>=0.5 AUC (Bleed) | Temporal >2018 AUC (N test) | Raw->Cal Brier / ECE | Y-Scramble | pIC50 R2 (Info) |
| --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |
| `ABCB1_efflux_transporter` | 1353 | `rf_balanced` | 0.7931 (0.794) | 0.6777 (0.000) | 0.6632 (552) | 0.164->0.175 / 0.057->0.085 | 0.4924 | 0.4740 |
| `ABCG2_efflux_transporter` | 1054 | `rf_balanced` | 0.8134 (0.793) | 0.7055 (0.000) | 0.7333 (299) | 0.135->0.129 / 0.102->0.036 | 0.5067 | 0.4853 |
| `CYP2C19_inhibition` | 3474 | `rf_balanced` | 0.7771 (0.631) | 0.6585 (0.000) | 0.6481 (1063) | 0.167->0.157 / 0.121->0.059 | 0.4976 | 0.2183 |
| `CYP2C9_inhibition` | 5491 | `et_balanced` | 0.7918 (0.675) | 0.6803 (0.000) | 0.6546 (1531) | 0.181->0.169 / 0.117->0.048 | 0.4940 | 0.2527 |
| `CYP3A4_inhibition` | 9157 | `rf_balanced` | 0.8271 (0.763) | 0.7310 (0.000) | 0.7049 (2198) | 0.173->0.167 / 0.109->0.072 | 0.4966 | 0.3418 |

### Out-of-Sample Positive & Negative Drug Controls (`g3a`)

All matching `InChIKey-14` rows were excluded prior to scoring each drug control (**11/15** passing all checks). Explicit miss disclosures:

- `sulfaphenazole` (`CYP2C9_inhibition`): exp=1, cal_p=0.3416, max_tanimoto=0.7561, in_domain=true — Genuine in-domain misclassification (max_tanimoto=0.756) on CYP2C9_inhibition; likely polar functional group / pKa sensitivity near the IC50 <= 10 uM threshold.
- `fluconazole` (`CYP2C19_inhibition`): exp=1, cal_p=0.3575, max_tanimoto=0.5849, in_domain=true — Genuine in-domain misclassification (max_tanimoto=0.585) on CYP2C19_inhibition; likely polar functional group / pKa sensitivity near the IC50 <= 10 uM threshold.
- `fluvoxamine` (`CYP2C19_inhibition`): exp=1, cal_p=0.3035, max_tanimoto=0.2656, in_domain=false — Out-of-domain miss (max_tanimoto=0.266 < 0.30): low-MW polar heme-coordinating motif under-represented among larger lipophilic ChEMBL CYP2C19 IC50 scaffolds.
- `temozolomide` (`ABCG2_efflux_transporter`): exp=0, cal_p=0.5033, max_tanimoto=0.1897, in_domain=false — Out-of-domain miss (max_tanimoto=0.190 < 0.30) on ABCG2_efflux_transporter.

| Drug Control | Role | Endpoint Checks (`prob`, `AD_sim`, `in_domain`) | All Passed |
| --- | --- | --- | --- |
| `ketoconazole` | `positive_inhibitor` | ABCB1: exp=1 p=0.703 (sim=0.553, inAD=true, PASS); CYP3A4: exp=1 p=0.868 (sim=0.803, inAD=true, PASS) | true |
| `ritonavir` | `positive_inhibitor` | CYP3A4: exp=1 p=0.944 (sim=0.846, inAD=true, PASS) | true |
| `sulfaphenazole` | `positive_inhibitor` | CYP2C9: exp=1 p=0.342 (sim=0.756, inAD=true, MISS) | false |
| `miconazole` | `positive_inhibitor` | CYP2C19: exp=1 p=0.740 (sim=0.787, inAD=true, PASS); CYP2C9: exp=1 p=0.783 (sim=0.787, inAD=true, PASS); CYP3A4: exp=1 p=0.907 (sim=0.787, inAD=true, PASS) | true |
| `ticlopidine` | `positive_inhibitor` | CYP2C19: exp=1 p=0.541 (sim=0.707, inAD=true, PASS) | true |
| `fluconazole` | `positive_inhibitor` | CYP2C19: exp=1 p=0.357 (sim=0.585, inAD=true, MISS) | false |
| `fluvoxamine` | `positive_inhibitor` | CYP2C19: exp=1 p=0.303 (sim=0.266, inAD=false, MISS) | false |
| `verapamil` | `positive_inhibitor` | ABCB1: exp=1 p=0.793 (sim=0.868, inAD=true, PASS) | true |
| `elacridar` | `positive_inhibitor` | ABCB1: exp=1 p=0.858 (sim=0.725, inAD=true, PASS) | true |
| `ko143` | `positive_inhibitor` | ABCG2: exp=1 p=0.930 (sim=0.811, inAD=true, PASS) | true |
| `metformin` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.427 (sim=0.089, inAD=false, PASS); ABCG2: exp=0 p=0.400 (sim=0.095, inAD=false, PASS); CYP2C19: exp=0 p=0.276 (sim=0.139, inAD=false, PASS); CYP2C9: exp=0 p=0.139 (sim=0.139, inAD=false, PASS); CYP3A4: exp=0 p=0.120 (sim=0.139, inAD=false, PASS) | true |
| `acetaminophen` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.425 (sim=0.304, inAD=true, PASS); ABCG2: exp=0 p=0.470 (sim=0.353, inAD=true, PASS); CYP2C19: exp=0 p=0.225 (sim=0.340, inAD=true, PASS); CYP2C9: exp=0 p=0.222 (sim=0.340, inAD=true, PASS); CYP3A4: exp=0 p=0.161 (sim=0.356, inAD=true, PASS) | true |
| `caffeine` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.439 (sim=0.154, inAD=false, PASS); ABCG2: exp=0 p=0.458 (sim=0.136, inAD=false, PASS); CYP2C19: exp=0 p=0.188 (sim=0.449, inAD=true, PASS); CYP2C9: exp=0 p=0.136 (sim=0.449, inAD=true, PASS); CYP3A4: exp=0 p=0.112 (sim=0.449, inAD=true, PASS) | true |
| `temozolomide` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.462 (sim=0.176, inAD=false, PASS); ABCG2: exp=0 p=0.503 (sim=0.190, inAD=false, MISS); CYP2C19: exp=0 p=0.139 (sim=0.234, inAD=false, PASS); CYP2C9: exp=0 p=0.141 (sim=0.234, inAD=false, PASS); CYP3A4: exp=0 p=0.107 (sim=0.234, inAD=false, PASS) | false |
| `gemcitabine` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.449 (sim=0.240, inAD=false, PASS); ABCG2: exp=0 p=0.424 (sim=0.160, inAD=false, PASS); CYP2C19: exp=0 p=0.155 (sim=0.212, inAD=false, PASS); CYP2C9: exp=0 p=0.169 (sim=0.241, inAD=false, PASS); CYP3A4: exp=0 p=0.133 (sim=0.241, inAD=false, PASS) | true |

## 4. Criterion 2b — Citation-Verified Cannabinoid x ICI Evidence (`g3b`)

- **Balanced Corpus Audit:** `25` verified citations (NCBI PubMed `esummary` + CrossRef/OpenAlex): **`6` clinical** (3 observational detrimental cohorts + 3 null/no-detriment cohorts including `PMID:36535195`, `PMID:39704258`, `PMID:40184324`), **`12` preclinical `in_vivo`**, **`2` preclinical `in_vitro`**, and **`5` non-primary guidelines/reviews/critiques (`evidence_tier: null`)** excluded under Rule 6.
- **Heuristic ICI Caution Index (`heuristic_structural_polarity_index_not_calibrated_clinical_risk`):** Penalizes active-state CB2 docking bias (`6PT0` vs `5ZTY`) alongside known preclinical JAK1/STAT1 CD8+ T-cell suppression (`PMID:35383142`, `PMID:42748512`, `PMID:38888628`), while disclosing mixed/null clinical outcomes (`PMID:36535195`, `PMID:39704258`, `PMID:40184324`) and mandatory wet-lab cAMP/beta-arrestin2 + primary T-cell de-risking.

| PMID | Year | Tier | Endpoint Class | ICI Signal | Axis / Model Summary |
| --- | ---: | --- | --- | --- | --- |
| `PMID:30670598` | 2019 | `clinical` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `cannabis_mixed_cb1_cb2` — Retrospective observational cohort (N=140: 89 nivolumab alone, 51 nivolumab + cannabis); lower response rate reported in cannabis users with smoking/baseline confounding caveats (see PMID:38610922). |
| `PMID:32872248` | 2020 | `clinical` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `cannabis_mixed_cb1_cb2` — Prospective observational cohort (N=102: 68 ICI alone, 34 ICI + cannabis); shorter TTP and OS reported alongside methodological/smoking critique in PMID:40940851 and PMID:38610922. |
| `PMID:39737331` | 2024 | `clinical` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `cannabis_mixed_cb1_cb2` — Single-institution retrospective cohort of solid-tumor patients on ICI; cannabis exposure associated with worse OS, PFS, and DCR. |
| `PMID:40184324` | 2025 | `clinical` | `ici_interaction` | `no_detriment_on_dual_ici` | `cannabis_mixed_cb1_cb2` — Individual patient data pooled analysis across 4 CCTG trials (N=684: 65 any-time, 32 baseline cannabinoid users) receiving dual ICI +/- chemotherapy; no significant detriment on OS (p=0.35), iBOR (p=0.15), PFS (p=0.12), grade 1/2 irAEs (p=0.96), or grade 3/4 irAEs (p=0.65); baseline iPFS p=0.05. |
| `PMID:36535195` | 2023 | `clinical` | `ici_interaction` | `no_detriment_on_ici` | `cannabis_mixed_cb1_cb2` — Prospective/observational cohort (N=201 metastatic NSCLC on 1L monotherapy pembrolizumab: 102 cannabis, 99 naive); TTP 5.6 vs 6.1 mo (p=0.386), OS 23.6 vs 54.9 mo (p=0.08, 95% CI 0.99-2.51, non-significant on multivariate analysis; higher baseline brain metastases 15.7% vs 5%, p=0.013); paired CT26 murine anti-PD-1 + THC arm showed no attenuation (median OS 54 vs 31 days). |
| `PMID:39704258` | 2025 | `clinical` | `ici_interaction` | `no_detriment_on_ici` | `cannabis_mixed_cb1_cb2` — Single-institution retrospective cohort (N=201 R/M HNSCC patients on ICI: 47 marijuana users, 154 non-users); marijuana use OS HR 0.93 (95% CI 0.58-1.49), no statistically significant association with OS. |
| `PMID:38610922` | 2024 | `null` | `guideline_or_review` | `mixed_or_confounded` | `cannabis_mixed_cb1_cb2` — Methodological audit of retrospective (N=140) and prospective (N=102) cohorts highlighting unadjusted tobacco smoking and statistical/percentage discrepancies. |
| `PMID:35383142` | 2022 | `in_vivo` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `CNR2` — Syngeneic murine tumor models + Cnr2-/- KO & FLAG-Cnr2 knock-in; CNR2 agonism binds JAK1, suppresses STAT signaling in CD8+ T cells, and attenuates anti-PD-1 tumor-growth-inhibition signal in murine models. |
| `PMID:10861074` | 2000 | `in_vivo` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `CNR2` — Syngeneic murine lung cancer models; exogenous delta9-THC exposure suppressed antitumor immunity and accelerated tumor implant growth, reversed by CB2 antagonist. |
| `PMID:29968710` | 2018 | `in_vivo` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `CNR2` — Murine genetic/inoculated tumor models; MGLL loss raises 2-AG and drives CB2/TLR4-dependent TAM immunosuppressive polarization and CD8+ T-cell suppression. |
| `PMID:38888628` | 2024 | `in_vivo` | `ici_interaction` | `cb2_activation_suppressive_cb2_blockade_restores_immunity` | `CNR2` — Syngeneic murine GBM model; CB2 receptor inhibition counters immunosuppressive TAM infiltration and systemic CD8+ T-cell suppression (demonstrating endogenous CB2 activation is immunosuppressive in GBM TME). |
| `PMID:42748512` | 2026 | `in_vitro` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `CNR2` — Primary human CD8+ T cells; delta9-THC and selective CB2 agonist JWH-015 reduce IFN-gamma, IL-2, and TNF-alpha secretion and impair differentiation into IFN-gamma-competent CD45RO+ effectors. |
| `PMID:39226389` | 2024 | `in_vivo` | `antitumor_immunomodulation` | `context_dependent_or_synergy` | `cGAS_STING_non_CB2` — TNBC in vitro and in vivo models; CBD upregulates PD-L1 via cGAS-STING and enhances anti-PD-L1 (atezolizumab) activity (mechanistically distinct from selective CB2 agonism). |
| `PMID:37577382` | 2023 | `in_vivo` | `antitumor_immunomodulation` | `context_dependent_or_synergy` | `PI3K_AKT_macrophage_non_CB2` — Murine colon cancer xenograft + scRNA-seq; CBD inhibits alternative M2 macrophage polarization via PI3K-Akt glycolysis rewiring and enhances anti-PD-1 response. |
| `PMID:31078044` | 2019 | `in_vivo` | `antitumor_immunomodulation` | `mixed_or_descriptive` | `endocannabinoid_2ag` — Murine orthotopic PDAC model; 2-AG modulates immune cell infiltration and tumor microenvironment in PDAC. |
| `PMID:39885986` | 2024 | `in_vivo` | `antitumor_immunomodulation` | `gpr55_loss_enhances_tcell_influx` | `GPR55` — Murine PDAC Gpr55 KO model; TME GPR55 suppresses T-cell migration and alters anti-PD-1 response. |
| `PMID:40787437` | 2025 | `in_vitro` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `non_cb2_neutrophil` — Primary human neutrophils ex vivo; CBD exposure alters oxidative burst, NET formation, and cytokine release toward a pro-tumor polarization. |
| `PMID:37325437` | 2023 | `in_vivo` | `antitumor_immunomodulation` | `context_dependent_or_synergy` | `CSF1_myeloid` — Murine melanoma model; CBG reduces tumor CSF-1 secretion and reprograms regulatory myeloid cells. |
| `PMID:41151304` | 2025 | `in_vivo` | `antitumor_immunomodulation` | `context_dependent_or_synergy` | `myeloid_mdsc` — Murine tumors + human-derived myeloid cells; CBDV attenuates immunosuppressive MDSC/TAM activity in the TME. |
| `PMID:36835468` | 2023 | `in_vivo` | `antitumor_immunomodulation` | `context_dependent_or_synergy` | `CNR2` — Murine Cnr2-/- spontaneous colon cancer + human CNR2 variants; endogenous CB2 activation shifted immune balance toward antitumor immunity in colon mucosa (context-dependent contrast to systemic T-cell suppression). |
| `PMID:40307509` | 2025 | `in_vivo` | `antitumor_immunomodulation` | `context_dependent_or_synergy` | `CNR2` — ApcMin/+ mice + human CNR2-Q63R genetics; endogenous CB2 peptide agonist OGP attenuates adenoma progression via myeloid modulation. |
| `PMID:38478773` | 2024 | `null` | `supportive_care` | `supportive_care_or_guideline` | `cannabis_mixed_cb1_cb2` — ASCO 2024 Systematic Review & Clinical Practice Guideline; addresses CINV supportive care and explicitly notes insufficient evidence for antitumor claims and caution with ICIs. |
| `PMID:36872397` | 2023 | `null` | `supportive_care` | `supportive_care_or_guideline` | `cannabis_mixed_cb1_cb2` — MASCC 2023 Guideline; advises careful harm/interaction assessment for cancer patients, particularly during checkpoint-inhibitor therapy. |
| `PMID:39921765` | 2025 | `null` | `guideline_or_review` | `supportive_care_or_guideline` | `cannabis_mixed_cb1_cb2` — 2025 Systematic Review of immunomodulatory effects of cannabis with ICIs; highlights preclinical suppression vs mixed clinical observational evidence. |
| `PMID:40940851` | 2025 | `null` | `guideline_or_review` | `supportive_care_or_guideline` | `cannabis_mixed_cb1_cb2` — Published Comment on Bar-Sela et al. (2020, PMID:32872248) identifying statistical reporting errors and unadjusted smoking confounding. |

## 5. Criterion 3 — RDKit-Executed Routes, Named Vendors & Deduplicated Patents (`g3c`)

All 15 candidate routes execute atom-balanced RDKit `ReactionFromSmarts` sequences from starting materials to exact canonical target SMILES (**`15/15` RDKit product-verified**). PubChem vendors filter strictly to named suppliers (`!= "PubChem"`), patent counts are deduplicated publication numbers (`fto_status = not_assessed_separate_from_availability`), and **`5` unassigned-stereochemistry leads are blocked at `tier_4_blocked_unassigned_stereo`**, leaving **`10/15` passing synthesis attestations**.

| Candidate | Parent | Tier | Named Parent Vendors | Parent Patents (Dedup/Raw) | Commercial BBs | RDKit Steps / SA | Precedent & Stereo Scope | Scaffold Ref |
| --- | --- | --- | ---: | ---: | ---: | --- | --- | --- |
| `vcan_01482` | `CHEMBL596579` | `tier_4_stereo` | 0 (false) | 2/4 | 5/5 | 6 / 3.95 | Spiro[2.5]octan-1-amine center is unassigned/racemic in enumerated SMILES; blocked until chiral SFC separation or asymmetric synthesis specifies single enantiomer. | `PMID:20005710` |
| `vcan_00845` | `CHEMBL180465` | `tier_2` | 33 (true) | 13/19 | 5/5 | 7 / 2.83 | Single (S) stereocenter preserved from commercial chiral pool (S)-1-(4-bromophenyl)ethan-1-amine. | `PMID:16115769` |
| `vcan_05934` | `CHEMBL3353441` | `tier_3` | 0 (false) | 0/0 | 4/4 | 5 / 2.44 | Achiral trans-1,4-disubstituted cyclohexyl isomer (WGULDUJSGPVSPE-UJKQEGAGSA-N); synthesized from stereopure trans-4-methylcyclohexylamine (verify diastereopurity by 1H NMR / chiral HPLC; PubChem maps trans/cis names to mixture CID 80604 while TCI/Aldrich sell resolved trans reagent). | `PMID:25272206` |
| `vcan_01315` | `CHEMBL596579` | `tier_4_stereo` | 0 (false) | 2/4 | 4/4 | 5 / 3.84 | Spiro[2.5]octan-1-amine center is unassigned/racemic; blocked until chiral SFC separation specifies single enantiomer. | `PMID:20005710` |
| `vcan_02677` | `CHEMBL596387` | `tier_3` | 0 (false) | 1/1 | 5/5 | 6 / 3.02 | Achiral gem-disubstituted piperidine scaffold; zero stereocenters. | `PMID:20005710` |
| `vcan_02940` | `CHEMBL3353442` | `tier_4_stereo` | 0 (false) | 12/13 | 6/6 | 6 / 2.69 | Unassigned 1,4-cyclohexyl cis/trans diastereomer in enumerated SMILES; blocked until stereopure trans- or cis-4-methylcyclohexylamine is specified. | `PMID:25272206` |
| `vcan_04045` | `CHEMBL180465` | `tier_2` | 33 (true) | 13/19 | 5/5 | 7 / 2.96 | Single (S) stereocenter preserved from commercial chiral pool (S)-1-(4-bromophenyl)ethan-1-amine. | `PMID:16115769` |
| `vcan_05897` | `CHEMBL1822941` | `tier_3` | 0 (false) | 0/0 | 4/4 | 4 / 2.57 | Achiral 2-quinolone-3-carboxamide; zero stereocenters. | `PMID:21872477` |
| `vcan_02660` | `CHEMBL1822942` | `tier_3` | 0 (false) | 0/0 | 5/5 | 5 / 2.53 | Achiral N-methyl-8-hydroxy-7-methoxy-2-quinolone-3-carboxamide; zero stereocenters. | `PMID:21872477` |
| `vcan_00624` | `CHEMBL2387186` | `tier_3` | 0 (false) | 1/1 | 5/5 | 5 / 2.37 | Achiral octahydrocycloocta[b]pyridinone-3-carboxamide; zero stereocenters. | `PMID:23623258` |
| `vcan_01409` | `CHEMBL3353442` | `tier_3` | 0 (false) | 12/13 | 4/4 | 4 / 2.58 | Achiral cis-1,4-disubstituted cyclohexyl isomer (FWNMCSJUCLCGGG-RZDIXWSQSA-N); synthesized from stereopure cis-4-methylcyclohexylamine (verify diastereopurity experimentally). | `PMID:25272206` |
| `vcan_05933` | `CHEMBL3353448` | `tier_4_stereo` | 0 (false) | 0/0 | 4/4 | 5 / 2.44 | Unassigned 1,4-cyclohexyl diastereomer of vcan_05934 (UHFFFAOYSA-N); blocked until trans- or cis-4-methylcyclohexylamine is specified. | `PMID:25272206` |
| `vcan_05456` | `CHEMBL2387186` | `tier_3` | 0 (false) | 1/1 | 5/5 | 5 / 2.24 | Achiral octahydrocycloocta[b]pyridinone-3-carboxamide; zero stereocenters. | `PMID:23623258` |
| `vcan_01564` | `CHEMBL3353423` | `tier_4_stereo` | 0 (false) | 0/0 | 4/4 | 4 / 2.35 | Unassigned 1,4-cyclohexyl cis/trans diastereomer (UHFFFAOYSA-N); blocked until stereopure cis/trans amine is specified. | `PMID:25272206` |
| `vcan_01391` | `CHEMBL1822942` | `tier_3` | 0 (false) | 0/0 | 5/5 | 5 / 2.50 | Achiral N-methyl-8-hydroxy-7-methoxy-2-quinolone-3-carboxamide; zero stereocenters. | `PMID:21872477` |

## 6. Tool, License & Provenance Inventory

| Tool / Registry | Version | License | Isolation / Scope |
| --- | --- | --- | --- |
| `chembl_database` | `chembl-rest-api-v34` | `CC-BY-SA-3.0` | ChEMBL bioactivity dataset isolated in g3a_cyp_efflux_training_datasets_cc_by_sa.parquet under share_alike_cc_by_sa_3_0 lane |
| `joblib` | `1.6.0` | `BSD-3-Clause` | Permissive BSD-3-Clause deterministic artifact serialization (isolated uv script) |
| `numpy` | `2.5.5` | `BSD-3-Clause` | Permissive BSD-3-Clause numerical array dependency (isolated uv script) |
| `open_reaction_database` | `ord-v2-api` | `CC-BY-SA-4.0+Apache-2.0` | External ORD v2 REST reaction precedent query + Apache-2.0 ord-schema attribution |
| `pandas` | `3.1.2` | `BSD-3-Clause` | Permissive BSD-3-Clause tabular kernel dependency (isolated uv script) |
| `pubchem_database` | `pug-rest-v1` | `NCBI-Public-Domain-With-Third-Party-Notices` | NLM/NCBI public domain terms and third-party vendor/patent notices |
| `pubmed_database` | `eutils-v2` | `NCBI-Public-Domain-With-Publisher-Copyright` | NLM/NCBI esummary/efetch metadata only (publisher abstract prose excluded) |
| `pyarrow` | `26.0.1` | `Apache-2.0` | Permissive Apache-2.0 Parquet IPC & serialization dependency (isolated uv script) |
| `rdkit` | `2025.9.5` | `BSD-3-Clause` | Permissive BSD-3-Clause cheminformatics kernel (isolated uv script) |
| `scikit_learn` | `1.9.1` | `BSD-3-Clause` | Permissive BSD-3-Clause calibrated ML classifiers & regressors (isolated uv script) |
| `scipy` | `1.18.1` | `BSD-3-Clause` | Permissive BSD-3-Clause statistical kernel dependency (isolated uv script) |

- **Deterministic Digest (`g3d`):** `75f431ebc2f2cf20d41c16b292bd1d0d73de4c0a8772133bebefc459c18f74cd`
- **Regeneration Guide:** `docs/GATE3_REGENERATION.md`

# Gate 3 Oncology Safety & Synthesizability Decision Dossier

> [!IMPORTANT]
> **STATUS: `passed_maintainer_approved` — CONFIRMED BY `jkbennitt (Jason Bennitt), maintainer` AT `2026-12-11T18:01:59Z` (`within_band_no_lock_carried_jointly`, `TCGA-PAAD` + `TCGA-BRCA` carried jointly into Phase 6 wet-lab validation).** All computational models (`g3a`, `g3b` risk scores, `g3d` rankings) are **`in_silico` / predicted** hypotheses under `license_lane: permissive_core`. Antitumor hypotheses are strictly separated from supportive care, preclinical models are strictly separated from clinical cohorts, and `GPR55` carries `gpr55_scoring_weight: 0.0`.

## 1. Executive Summary & Confirmed Gate 3 Picks

| Track | Confirmed Pick | Within-Band Cohort (`<= 3.0` pts) | Primary Score | Disposition & Status |
| --- | --- | --- | ---: | --- |
| CNS (`TCGA-GBM`) | `vcan_05934` (CONFIRMED) | `vcan_05934` | 74.87 | `passed_maintainer_approved` (`TCGA-GBM` hard lock) |
| Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) | `vcan_00845` (CONFIRMED) | `vcan_00845, vcan_01482` | 72.00 | `passed_maintainer_approved` (`within_band_no_lock_carried_jointly`) |

- **CNS Rationale (`TCGA-GBM`):** Proposed CNS pick vcan_05934 (TCGA-GBM #1 across primary 74.87, equal-weights, and safety-heavy rankings; within-band cohort=["vcan_05934"]): combines low-strain active CB2 docking (-11.69 kcal/mol, strain 0.08 kcal/mol, CB2-over-CB1 ddG -2.69), Boltz-2 co-folding + OpenMM MD pass, low CYP/BBB-efflux composite risk (0.347 BBB index, CYP3A4 p=0.354), stereopure trans-4-methylcyclohexylamine route (PMID:25272206, SA=2.44), and requires experimental cAMP/beta-arrestin polarity + GL261/SB28 CD8+ T-cell verification prior to ICI pairing.
- **Peripheral Rationale (`TCGA-PAAD` / `TCGA-BRCA`):** Proposed peripheral pick vcan_00845 (TCGA-PAAD/TCGA-BRCA #1, composite 72.00; within-band cohort=["vcan_00845", "vcan_01482"]): leads peripheral candidates by pairing strong selective CB2 docking (-11.48 kcal/mol, ddG -4.14), Boltz-2 co-folding, commercial parent availability (CHEMBL180465 PubChem vendors=true, 19 patents), chiral-pool (S)-enantiomer synthesis (PMID:16115769, SA=2.83, 4/4 commercial building blocks), and avoids the unassigned racemic spirocycle stereocenter of vcan_01482; both top peripheral leads carry high active-state CB2 ICI-blunting caution requiring syngeneic KPC/EMT6 validation.

## 2. Unified Per-Lead Gate 3 Decision Matrix (All 15 Candidates)

Composite weights (`0–100` scale): Criterion 1 3D Binding/Physics (`0.40`) + Criterion 2a Quantified CYP/Efflux (`0.20`) + Criterion 2b Mechanistic ICI Safety (`0.15`) + Criterion 3 Attested Synthesis/Availability (`0.25`); `GPR55` weight = `0.0`.

| Rank | Candidate | Parent | Context | C1 3D (ΔG / Strain / Physics) | C2a CYP3A4 / 2C9 / BBB Efflux | C2b ICI Risk Tier | C3 Synthesis Tier (Patents / Vendors / SA) | Primary Score | Equal / Safety / DockOnly | Gate 3 Eligible |
| ---: | --- | --- | --- | --- | --- | --- | --- | ---: | --- | --- |
| 1 | `vcan_05934` | `CHEMBL3353441` | GBM | 0.945 (-11.69 kcal, 0.08 str, B2+MD) | 0.614 (3A4=0.35/3.1uM, 2C9=0.48, BBB=0.35) | 0.573 (`moderate_polarity_dependent_caution`) | 0.647 (Tier3, pat=0, vend=false, SA=2.44) | **74.87** | 72.87 (#1) / 71.35 (#1) / 66.87 (#3) | true |
| 2 | `vcan_00845` | `CHEMBL180465` | PAAD/BRCA | 0.894 (-11.48 kcal, 4.33 str, B2) | 0.502 (3A4=0.51/1.7uM, 2C9=0.54, BBB=0.48) | 0.304 (`high_ici_blunting_caution`) | 0.866 (Tier2, pat=19, vend=true, SA=2.83) | **72.00** | 72.09 (#2) / 67.09 (#4) / 68.00 (#1) | true |
| 3 | `vcan_02660` | `CHEMBL1822942` | GBM | 0.785 (-10.20 kcal, 2.06 str, B2+MD) | 0.603 (3A4=0.41/19.0uM, 2C9=0.48, BBB=0.36) | 0.645 (`moderate_polarity_dependent_caution`) | 0.692 (Tier3, pat=0, vend=false, SA=2.53) | **70.42** | 70.02 (#3) / 68.81 (#2) / 62.42 (#10) | true |
| 4 | `vcan_01482` | `CHEMBL596579` | PAAD/BRCA | 1.000 (-11.52 kcal, 4.91 str, B2+MD) | 0.513 (3A4=0.49/1.9uM, 2C9=0.58, BBB=0.47) | 0.307 (`high_ici_blunting_caution`) | 0.621 (Tier2, pat=4, vend=false, SA=3.95, stereo?) | **70.37** | 67.68 (#5) / 64.47 (#7) / 62.92 (#9) | true |
| 5 | `vcan_01409` | `CHEMBL3353442` | GBM | 0.559 (-9.69 kcal, 0.00 str, Vina) | 0.715 (3A4=0.24/8.0uM, 2C9=0.18, BBB=0.35) | 0.750 (`moderate_polarity_dependent_caution`) | 0.760 (Tier2, pat=13, vend=false, SA=2.58) | **66.89** | 68.36 (#4) / 68.63 (#3) / 66.89 (#2) | true |
| 6 | `vcan_02940` | `CHEMBL3353442` | PAAD/BRCA | 0.653 (-10.68 kcal, 0.00 str, Vina) | 0.609 (3A4=0.36/5.6uM, 2C9=0.25, BBB=0.56) | 0.700 (`moderate_polarity_dependent_caution`) | 0.699 (Tier2, pat=13, vend=false, SA=2.69, stereo?) | **66.29** | 66.90 (#7) / 66.30 (#5) / 66.29 (#4) | true |
| 7 | `vcan_05456` | `CHEMBL2387186` | GBM | 0.551 (-10.16 kcal, 0.00 str, Vina) | 0.711 (3A4=0.27/12.0uM, 2C9=0.32, BBB=0.27) | 0.478 (`moderate_polarity_dependent_caution`) | 0.875 (Tier2, pat=1, vend=false, SA=2.24) | **65.31** | 67.35 (#6) / 65.74 (#6) / 65.31 (#5) | true |
| 8 | `vcan_02677` | `CHEMBL596387` | PAAD/BRCA | 0.727 (-11.36 kcal, 2.25 str, Vina) | 0.486 (3A4=0.40/1.4uM, 2C9=0.63, BBB=0.52) | 0.414 (`high_ici_blunting_caution`) | 0.799 (Tier2, pat=1, vend=false, SA=3.02) | **64.99** | 65.87 (#10) / 62.22 (#10) / 64.99 (#6) | true |
| 9 | `vcan_04045` | `CHEMBL180465` | PAAD/BRCA | 0.619 (-9.87 kcal, 4.83 str, Vina) | 0.495 (3A4=0.51/1.7uM, 2C9=0.48, BBB=0.55) | 0.566 (`moderate_polarity_dependent_caution`) | 0.858 (Tier2, pat=19, vend=true, SA=2.96) | **64.57** | 66.89 (#8) / 63.69 (#9) / 64.57 (#7) | true |
| 10 | `vcan_00624` | `CHEMBL2387186` | GBM | 0.560 (-10.26 kcal, 1.43 str, Vina) | 0.638 (3A4=0.41/7.6uM, 2C9=0.44, BBB=0.30) | 0.478 (`moderate_polarity_dependent_caution`) | 0.867 (Tier2, pat=1, vend=false, SA=2.37) | **64.01** | 66.17 (#9) / 63.98 (#8) / 64.01 (#8) | true |
| 11 | `vcan_01315` | `CHEMBL596579` | PAAD/BRCA | 0.734 (-11.96 kcal, 3.59 str, Vina) | 0.487 (3A4=0.57/2.0uM, 2C9=0.60, BBB=0.48) | 0.373 (`high_ici_blunting_caution`) | 0.627 (Tier2, pat=4, vend=false, SA=3.84, stereo?) | **60.38** | 59.71 (#12) / 57.33 (#14) / 60.38 (#11) | true |
| 12 | `vcan_01391` | `CHEMBL1822942` | GBM | 0.548 (-10.20 kcal, 2.84 str, Vina) | 0.634 (3A4=0.40/20.0uM, 2C9=0.43, BBB=0.33) | 0.555 (`moderate_polarity_dependent_caution`) | 0.694 (Tier3, pat=0, vend=false, SA=2.50) | **60.27** | 61.21 (#11) / 60.73 (#11) / 60.27 (#12) | true |
| 13 | `vcan_01564` | `CHEMBL3353423` | GBM | 0.549 (-11.04 kcal, 0.08 str, Vina) | 0.664 (3A4=0.39/2.1uM, 2C9=0.44, BBB=0.26) | 0.576 (`moderate_polarity_dependent_caution`) | 0.583 (Tier3, pat=0, vend=false, SA=2.35, stereo?) | **58.45** | 58.40 (#14) / 59.16 (#12) / 58.45 (#13) | true |
| 14 | `vcan_05933` | `CHEMBL3353448` | GBM | 0.555 (-11.50 kcal, 0.88 str, Vina) | 0.614 (3A4=0.35/3.1uM, 2C9=0.48, BBB=0.35) | 0.631 (`moderate_polarity_dependent_caution`) | 0.578 (Tier3, pat=0, vend=false, SA=2.44, stereo?) | **58.36** | 58.48 (#13) / 59.03 (#13) / 58.36 (#14) | true |
| 15 | `vcan_05897` | `CHEMBL1822941` | PAAD/BRCA | 0.610 (-10.27 kcal, 4.07 str, Vina) | 0.465 (3A4=0.53/5.2uM, 2C9=0.47, BBB=0.60) | 0.345 (`high_ici_blunting_caution`) | 0.689 (Tier3, pat=0, vend=false, SA=2.57) | **56.08** | 56.79 (#15) / 54.04 (#15) / 56.08 (#15) | true |

## 3. Criterion 2a — Quantified CYP450 & Efflux Transporter Predictors (`g3a`, `in_silico`)

- **Model Card (`seed=20261208`, `sklearn-1.9.1_seed-20261208`):** Features = `Morgan_ECFP4_2048bit + 16_RDKit_2D_PhysChem_Descriptors`. Trained on ChEMBL human `IC50` datasets (`n=14,349` rows deduplicated per target by connectivity InChIKey) using 5-fold Murcko-scaffold-grouped CV (`StratifiedGroupKFold` for classification at `IC50 <= 10 uM`, `GroupKFold` for `pIC50` regression) and 5-seed Y-scrambling (`seeds 201..205`). Legacy qualitative flags from `5e_gate3_evidence_package.json` are preserved as `secondary_qualitative_tier`.

| Endpoint | Target | N Unique (Act / Inact) | Classifier | Scaffold-CV ROC-AUC | PR-AUC | Y-Scramble Mean AUC | Regressor (`pIC50` RMSE) |
| --- | --- | ---: | --- | ---: | ---: | ---: | --- |
| `ABCB1_efflux_transporter` | `ABCB1` (`CHEMBL4302`) | 1353 (924 / 429) | `rf_balanced` | 0.8070 | 0.8995 | 0.5040 | `rf_reg` (0.7307) |
| `ABCG2_efflux_transporter` | `ABCG2` (`CHEMBL5393`) | 1054 (835 / 219) | `rf_balanced` | 0.8286 | 0.9466 | 0.5174 | `rf_reg` (0.5986) |
| `CYP2C19_inhibition` | `CYP2C19` (`CHEMBL3622`) | 3474 (896 / 2578) | `rf_balanced` | 0.7804 | 0.5907 | 0.5067 | `ridge_reg` (0.6524) |
| `CYP2C9_inhibition` | `CYP2C9` (`CHEMBL3397`) | 4251 (1447 / 2804) | `rf_balanced` | 0.7978 | 0.6906 | 0.5152 | `ridge_reg` (0.6486) |
| `CYP3A4_inhibition` | `CYP3A4` (`CHEMBL340`) | 3862 (1802 / 2060) | `rf_balanced` | 0.8574 | 0.8506 | 0.5004 | `ridge_reg` (0.7329) |

### Out-of-Sample Positive & Negative Drug Controls (`g3a`)

All matching connectivity InChIKeys (`InChIKey-14`) were excluded from training prior to scoring each drug control. All 5 negative non-inhibitor controls (`metformin`, `acetaminophen`, `caffeine`, `temozolomide`, `gemcitabine`) passed 25/25 checks (`p < 0.50` across all 5 targets); overall 12/15 drug controls passed every check (borderline misses: `sulfaphenazole` CYP2C9 `p=0.447` / `9.0 uM`, `fluconazole` CYP2C19 `p=0.482` / `4.3 uM`, `fluvoxamine` CYP2C19 `p=0.448` / `2.9 uM`).

| Drug Control | Role | Endpoint Checks (`predicted_prob` / `IC50 uM`) | All Passed |
| --- | --- | --- | --- |
| `ketoconazole` | `positive_inhibitor` | ABCB1: exp=1 p=0.605 (4.70uM, PASS); CYP3A4: exp=1 p=0.697 (0.12uM, PASS) | true |
| `ritonavir` | `positive_inhibitor` | CYP3A4: exp=1 p=0.956 (0.13uM, PASS) | true |
| `sulfaphenazole` | `positive_inhibitor` | CYP2C9: exp=1 p=0.447 (9.00uM, MISS) | false |
| `miconazole` | `positive_inhibitor` | CYP2C19: exp=1 p=0.838 (0.23uM, PASS); CYP2C9: exp=1 p=0.739 (1.00uM, PASS); CYP3A4: exp=1 p=0.831 (0.11uM, PASS) | true |
| `ticlopidine` | `positive_inhibitor` | CYP2C19: exp=1 p=0.600 (2.60uM, PASS) | true |
| `fluconazole` | `positive_inhibitor` | CYP2C19: exp=1 p=0.482 (4.30uM, MISS) | false |
| `fluvoxamine` | `positive_inhibitor` | CYP2C19: exp=1 p=0.448 (2.90uM, MISS) | false |
| `verapamil` | `positive_inhibitor` | ABCB1: exp=1 p=0.757 (2.60uM, PASS) | true |
| `elacridar` | `positive_inhibitor` | ABCB1: exp=1 p=0.836 (0.72uM, PASS) | true |
| `ko143` | `positive_inhibitor` | ABCG2: exp=1 p=0.937 (0.39uM, PASS) | true |
| `metformin` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.217 (10.00uM, PASS); ABCG2: exp=0 p=0.307 (8.00uM, PASS); CYP2C19: exp=0 p=0.440 (6.50uM, PASS); CYP2C9: exp=0 p=0.206 (130.00uM, PASS); CYP3A4: exp=0 p=0.223 (240.00uM, PASS) | true |
| `acetaminophen` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.191 (21.00uM, PASS); ABCG2: exp=0 p=0.370 (5.60uM, PASS); CYP2C19: exp=0 p=0.330 (9.30uM, PASS); CYP2C9: exp=0 p=0.257 (10.00uM, PASS); CYP3A4: exp=0 p=0.206 (21.00uM, PASS) | true |
| `caffeine` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.213 (13.00uM, PASS); ABCG2: exp=0 p=0.411 (4.40uM, PASS); CYP2C19: exp=0 p=0.271 (19.00uM, PASS); CYP2C9: exp=0 p=0.200 (49.00uM, PASS); CYP3A4: exp=0 p=0.201 (45.00uM, PASS) | true |
| `temozolomide` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.213 (10.00uM, PASS); ABCG2: exp=0 p=0.478 (3.40uM, PASS); CYP2C19: exp=0 p=0.220 (13.00uM, PASS); CYP2C9: exp=0 p=0.176 (48.00uM, PASS); CYP3A4: exp=0 p=0.219 (50.00uM, PASS) | true |
| `gemcitabine` | `negative_non_inhibitor` | ABCB1: exp=0 p=0.242 (7.50uM, PASS); ABCG2: exp=0 p=0.378 (5.30uM, PASS); CYP2C19: exp=0 p=0.208 (22.00uM, PASS); CYP2C9: exp=0 p=0.168 (98.00uM, PASS); CYP3A4: exp=0 p=0.251 (48.00uM, PASS) | true |

## 4. Criterion 2b — Citation-Verified Cannabinoid x ICI Evidence & Paradox (`g3b`)

- **Corpus Audit:** `23` verified citations (NCBI PubMed `esummary` + CrossRef/OpenAlex): **`4` clinical** observational/pooled-IPD studies, **`12` preclinical `in_vivo`**, **`2` preclinical `in_vitro`**, and **`5` non-primary guidelines/reviews/comments (`evidence_tier: null`)** strictly excluded from primary counts.
- **Core Mechanistic Paradox:** Selective CB2 agonism can drive tumor-intrinsic apoptosis while simultaneously binding JAK1 in host CD8+ T cells to suppress STAT1/IFN-gamma signaling and blunt anti-PD-1/PD-L1 immunity (`PMID:35383142`, `PMID:42748512`, `PMID:38888628`). Conversely, CB2-independent CBD/CBDV myeloid modulation (`PMID:39226389`, `PMID:37577382`, `PMID:41151304`) and a 684-patient dual-ICI IPD pooled analysis (`PMID:40184324`) show context-dependent non-detriment or synergy.

| PMID | Year | Tier | Endpoint Class | ICI Signal | Axis / Model Summary |
| --- | ---: | --- | --- | --- | --- |
| `PMID:30670598` | 2019 | `clinical` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `cannabis_mixed_cb1_cb2` — Retrospective observational cohort (N=140: 89 nivolumab alone, 51 nivolumab + cannabis); lower response rate reported in cannabis users with smoking/baseline confounding caveats (see PMID:38610922). |
| `PMID:32872248` | 2020 | `clinical` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `cannabis_mixed_cb1_cb2` — Prospective observational cohort (N=102: 68 ICI alone, 34 ICI + cannabis); shorter TTP and OS reported alongside methodological/smoking critique in PMID:40940851 and PMID:38610922. |
| `PMID:39737331` | 2024 | `clinical` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `cannabis_mixed_cb1_cb2` — Single-institution retrospective cohort of solid-tumor patients on ICI; cannabis exposure associated with worse OS, PFS, and DCR. |
| `PMID:40184324` | 2025 | `clinical` | `ici_interaction` | `no_detriment_on_dual_ici` | `cannabis_mixed_cb1_cb2` — Individual patient data pooled analysis across 4 CCTG trials (N=684) receiving dual ICI +/- chemotherapy; no significant OS or grade 3/4 irAE detriment (p=0.96, p=0.65). |
| `PMID:38610922` | 2024 | `null` | `guideline_or_review` | `mixed_or_confounded` | `cannabis_mixed_cb1_cb2` — Methodological audit of retrospective (N=140) and prospective (N=102) cohorts highlighting unadjusted tobacco smoking and statistical/percentage discrepancies. |
| `PMID:35383142` | 2022 | `in_vivo` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `CNR2` — Syngeneic murine tumor models + Cnr2-/- KO & FLAG-Cnr2 knock-in; CNR2 agonism binds JAK1, suppresses STAT signaling in CD8+ T cells, and blunts anti-PD-1 efficacy. |
| `PMID:10861074` | 2000 | `in_vivo` | `ici_interaction` | `potential_blunting_or_worse_outcome` | `CNR2` — Syngeneic murine lung cancer models; delta9-THC (5 mg/kg i.p.) suppressed antitumor immunity and accelerated tumor implant growth, reversed by CB2 antagonist. |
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

## 5. Criterion 3 — Synthetic Route, Patent, ORD & Commercial Availability (`g3c`)

Phase 5 flagged all 15 candidates with `ORD=0 / vendor=false`. Gate 3c resolves this explicitly across all 15 leads: **`15/15` RDKit-validated routes**, **`15/15` peer-reviewed synthesis literature precedents**, **`9/15` parent-patented scaffolds**, **`2/15` commercial parent availability (`CHEMBL180465`)**, and **2 leads (`vcan_00624`, `vcan_05456`) with 4 live ORD similarity hits (`>= 0.60`)** (`9` `tier_2_attested_patent_ord_or_commercial_parent`, `6` `tier_3_literature_scaffold_wetlab_plan`, `0` blocked).

| Candidate | Parent | Tier | Parent Patents | Parent Vendors | ORD Sim (`>=0.60`) | Commercial BBs | Steps / SA | Stereochemical Note | Synthesis Ref |
| --- | --- | --- | ---: | --- | ---: | ---: | --- | --- | --- |
| `vcan_01482` | `CHEMBL596579` | `tier_2` | 4 | false | 0 | 3/3 | 5 / 3.95 | Spiro[2.5]octan-1-amine center is unassigned/racemic in enumerated SMILES; chiral SFC separation or asymmetric cyclopropanation required prior to stereospecific profiling. | `PMID:20005710` |
| `vcan_00845` | `CHEMBL180465` | `tier_2` | 19 | true | 0 | 4/4 | 4 / 2.83 | Single (S) stereocenter preserved from commercial chiral pool starting material (S)-1-(4-bromophenyl)ethan-1-amine. | `PMID:16115769` |
| `vcan_05934` | `CHEMBL3353441` | `tier_3` | 0 | false | 0 | 3/4 | 5 / 2.44 | Achiral trans-1,4-disubstituted cyclohexyl isomer (WGULDUJSGPVSPE-UJKQEGAGSA-N); synthesized stereospecifically from commercial trans-4-methylcyclohexylamine. | `PMID:25272206` |
| `vcan_01315` | `CHEMBL596579` | `tier_2` | 4 | false | 0 | 3/3 | 5 / 3.84 | Spiro[2.5]octan-1-amine center is unassigned/racemic; chiral SFC resolution required prior to stereospecific assays. | `PMID:20005710` |
| `vcan_02677` | `CHEMBL596387` | `tier_2` | 1 | false | 0 | 3/3 | 5 / 3.02 | Achiral gem-dimethyl/methyl-piperidinyl scaffold; zero stereocenters. | `PMID:20005710` |
| `vcan_02940` | `CHEMBL3353442` | `tier_2` | 13 | false | 0 | 4/4 | 5 / 2.69 | Unassigned 1,4-cyclohexyl cis/trans diastereomer in enumerated SMILES; specify trans- or cis-4-methylcyclohexylamine at amide coupling. | `PMID:25272206` |
| `vcan_04045` | `CHEMBL180465` | `tier_2` | 19 | true | 0 | 3/3 | 4 / 2.96 | Single (S) stereocenter preserved from commercial chiral pool (S)-1-(4-bromophenyl)ethan-1-amine. | `PMID:16115769` |
| `vcan_05897` | `CHEMBL1822941` | `tier_3` | 0 | false | 0 | 3/3 | 5 / 2.57 | Achiral 2-quinolone-3-carboxamide; zero stereocenters. | `PMID:21872477` |
| `vcan_02660` | `CHEMBL1822942` | `tier_3` | 0 | false | 0 | 3/3 | 5 / 2.53 | Achiral N-methyl-8-hydroxy-7-methoxy-2-quinolone-3-carboxamide; zero stereocenters. | `PMID:21872477` |
| `vcan_00624` | `CHEMBL2387186` | `tier_2` | 1 | false | 4 | 3/3 | 4 / 2.37 | Achiral hexahydrocyclohepta[b]pyridinone-3-carboxamide; zero stereocenters. | `PMID:23623258` |
| `vcan_01409` | `CHEMBL3353442` | `tier_2` | 13 | false | 0 | 2/3 | 4 / 2.58 | Stereospecific cis-1,4-disubstituted cyclohexyl isomer (FWNMCSJUCLCGGG-RZDIXWSQSA-N); synthesized from cis-4-methylcyclohexylamine. | `PMID:25272206` |
| `vcan_05933` | `CHEMBL3353448` | `tier_3` | 0 | false | 0 | 3/3 | 5 / 2.44 | Unassigned 1,4-cyclohexyl diastereomer of vcan_05934 (UHFFFAOYSA-N); use stereopure trans-4-methylcyclohexylamine to match vcan_05934. | `PMID:25272206` |
| `vcan_05456` | `CHEMBL2387186` | `tier_2` | 1 | false | 4 | 3/3 | 4 / 2.24 | Achiral hexahydrocyclohepta[b]pyridinone-3-carboxamide; zero stereocenters. | `PMID:23623258` |
| `vcan_01564` | `CHEMBL3353423` | `tier_3` | 0 | false | 0 | 4/4 | 4 / 2.35 | Unassigned 1,4-cyclohexyl cis/trans diastereomer (UHFFFAOYSA-N); resolve or couple stereopure cis/trans-4-methylcyclohexylamine. | `PMID:25272206` |
| `vcan_01391` | `CHEMBL1822942` | `tier_3` | 0 | false | 0 | 3/3 | 5 / 2.50 | Achiral N-methyl-8-hydroxy-7-methoxy-2-quinolone-3-carboxamide; zero stereocenters. | `PMID:21872477` |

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

- **Deterministic Digest (`g3d`):** `985448db84c075179cd0a444f9d4d3e1474faab7a066342495920936b341f65b`
- **Regeneration Guide:** `docs/GATE3_REGENERATION.md`

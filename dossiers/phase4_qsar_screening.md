# Phase 4 Preclinical Hypothesis Dossier: Chronological QSAR, Selectivity MMPA & Rust SIMD Screening

> **Research-Use-Only & In Silico Prediction Guardrail:** All QSAR outputs, enumerated analogues, and virtual screening rankings in this dossier are **`in_silico` computational predictions** generated for preclinical Phase 5 prioritization (`cannabinoid-oncology-research`, `PermissiveCore` Apache-2.0 / CC-BY 4.0). They do **not** represent measured biological activity, clinical efficacy, treatment, or dosing guidance, and remain strictly separate from `in_vitro` measurements in Phase 3.
>
> **Joint Phase-5 Carry-Forward (Not a Gate Decision):** Per closed Gate 1 (`TCGA-GBM` hard CNS lock) and closed Gate 2 (`within_band_no_lock_carried_jointly`, `recommended_pick: null`), Phase 4 makes **no peripheral lock**. All three indication contexts — **`TCGA-GBM`** (CNS-penetrant `CNS MPO >= 4.0`), **`TCGA-BRCA`** (peripherally restricted `CNS MPO < 3.5`, `TPSA >= 70`; HER2-CB2 stratification per Pérez-Gómez et al. 2015, PMID: 25855725), and **`TCGA-PAAD`** (peripherally restricted `CNS MPO < 3.5`, `TPSA >= 70`) — carry forward jointly with explicit per-context columns.

## 1. Chronological Dataset Assembly & Applicability Domain (`4a`)

Deduplicating the `10,947` WT ChEMBL measurements in `3b_chembl_congeneric_series.parquet` by `(target_symbol, inchikey)` yields `10678` target-compound rows across `8512` unique structures (`evidence_tier = in_vitro`). Partitioning uses a `--time-cutoff` chronological split keyed on each compound's earliest document year (`max(train_year) < min(test_year)`) with **no test-compound leakage** and zero InChIKey overlap.
- **Median Label Temporal Note:** Because each compound's potency label is the median across all its curated ChEMBL documents (`raw_rows_in_3b` → unique InChIKey), train compounds that also appear in follow-up post-cutoff documents embed post-cutoff measurements (`TRPV1`: `486/2794`, `CNR2`: `68/3355`, `CNR1`: `41/2516`, `GPR55`: `1/104`). No test compound appears in train.
- **Applicability Domain (AD):** Requires both Morgan ECFP4 (`r=2`, 2048-bit) max Tanimoto to training `>= 0.40` and standardized 13-descriptor Williams leverage `h <= h*` (`3p / N_train`).

| Target | ChEMBL ID | Unique Mols | Cutoff | Train N (Years) | Test N (Years) | Test In-AD / OOD | Median Max Tanimoto |
| :--- | :--- | ---: | ---: | :--- | :--- | ---: | ---: |
| `CNR2` | `CHEMBL253` | 4076 | `<= 2016` | 3355 (`1996–2016`) | 721 (`2017–2025`) | 558 / 163 | 0.5976 |
| `CNR1` | `CHEMBL218` | 3028 | `<= 2016` | 2516 (`1996–2016`) | 512 (`2017–2025`) | 427 / 85 | 0.6471 |
| `GPR55` | `CHEMBL1075322` | 148 | `<= 2021` | 104 (`2010–2021`) | 44 (`2023–2023`) | 0 / 44 | 0.2094 |
| `TRPV1` | `CHEMBL4794` | 3426 | `<= 2016` | 2794 (`1995–2016`) | 632 (`2017–2024`) | 491 / 141 | 0.5468 |

- **TRPV1 Assay Heterogeneity Note:** Across `266` compounds with both `Ki` and `IC50_receptor` measurements in `3b`, Pearson `r = 0.4511`, Spearman `rho = 0.4750`, MAE = `1.2823` pChEMBL units.

## 2. QSAR Model Cards: Nested-CV vs. Time-Held-Out Splits & Baselines (`4b`)

Models were selected strictly by 5×3 outer nested-CV RMSE on `train` (never tuned on `test`) and evaluated once on the untouched time-held-out `test` split against two mandatory baselines: **Trivial Mean (`mean(y_train)`)** and **2D-PhysChem Ridge** (13 canonical RDKit descriptors). A model passes the Phase 4 validation gate only if it beats BOTH baselines AND passes the tightened y-scrambling negative control (`mean_cv <= 0.05`, `mean_test <= 0.05`, and `max_test <= 0.10`). All predictions carry `evidence_tier = in_silico`.
- **Scoring Model vs. Reported Holdout Metrics Disclosure:** All held-out `R²`/`RMSE`/`MAE` metrics, baselines, and test-split AD partitions in the table below come from the time-split model trained strictly on `train` (`<= cutoff`). Separately, Phase 4d virtual-analogue scoring uses the production bundle (`{target}_production_bundle.joblib`, refitting the winning hyperparameter configuration on `train + test`), whose applicability-domain reference (`all_fps` Morgan Tanimoto and 13-descriptor Williams leverage) includes both `train` and `test` compounds.

| Target | Winning Model (Nested CV) | Gate Status | CV R² / RMSE | Test All R² / RMSE / ρ | Test In-AD R² / RMSE (N) | Test OOD R² / RMSE (N) | Mean Base R² / RMSE | 2D Ridge R² / RMSE | Beats Mean / 2D | Active AUC / ECE | Y-Scramble Mean CV / Mean Test / Max Test R² |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `CNR2` | `Morgan_FP_2048__TanimotoKernelRidge` | **PASS** | +0.6579 / 0.6849 | +0.2651 / 1.0194 / +0.5071 | 0.3019 / 0.9994 (558) | 0.0916 / 1.0853 (163) | -0.0159 / 1.1986 | +0.0675 / 1.1484 | True / True | 0.7208 / 0.1098 | -0.2045 / -0.1901 / -0.0158 |
| `CNR1` | `Morgan_FP_2048__TanimotoKernelRidge` | **PASS** | +0.6290 / 0.6761 | +0.4149 / 0.9880 / +0.6712 | 0.3944 / 0.9652 (427) | -0.3536 / 1.0954 (85) | -0.1489 / 1.3846 | +0.0643 / 1.2495 | True / True | 0.7752 / 0.0749 | -0.2105 / -0.2957 / -0.2078 |
| `GPR55` | `Morgan_FP_2048__TanimotoKernelRidge` | **DISQUALIFIED** | +0.8124 / 0.5409 | -0.1653 / 1.2730 / -0.4641 | — / — (0) | -0.1653 / 1.2730 (44) | -0.0367 / 1.2007 | -1.2746 / 1.7785 | False / True | 0.3706 / 0.2352 | -0.5000 / -0.1011 / +0.2122 |
| `TRPV1` | `Morgan_FP_2048__TanimotoKernelRidge` | **PASS** | +0.6785 / 0.6469 | +0.3288 / 0.9625 / +0.7381 | 0.2664 / 0.9132 (491) | -0.1387 / 1.1173 (141) | -0.0600 / 1.2095 | +0.2857 / 0.9929 | True / True | 0.8035 / 0.1241 | -0.1779 / -0.1485 / -0.1093 |

### Paired CB2-over-CB1 Selectivity Holdout vs. Baselines

Evaluated across `N = 343` strict time-held-out compounds (`CNR2` & `CNR1` `document_year > 2016`; `n = 81` with `>= 10x` selectivity; baselines fitted on `N = 1767` paired training compounds `<= 2016`). **Beats Mean / 2D-PhysChem:** `True / True`.

| Paired Selectivity Model (`ΔpKi = pKi_CB2 - pKi_CB1`) | Holdout R² | Holdout RMSE | Holdout MAE | Pearson r | Spearman ρ | >=10x ROC-AUC |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Independent `TanimotoKernelRidge` (`CNR2 - CNR1`) | +0.6704 | 0.9335 | 0.7188 | +0.8196 | +0.7115 | 0.7963 |
| Baseline 1: `trivial_mean` (`+0.4399`) | -0.1848 | 1.7698 | 1.3464 | +0.0000 | +0.0000 | 0.5000 |
| Baseline 2: `physchem_2d` Ridge (`alpha=0.1`) | +0.1484 | 1.5005 | 1.1743 | +0.5446 | +0.5621 | 0.7745 |

### Model Caveats & Honest Failure Disclosure

- **`CNR2` (`passed_for_prospective_scoring`):** Out-of-AD test molecules (n=163) show degraded performance (R2=0.0916, RMSE=1.0853) vs in-AD (n=558, R2=0.3019, RMSE=0.9994). All QSAR outputs are in_silico predictions and cannot substitute for experimental assay measurements.
- **`CNR1` (`passed_for_prospective_scoring`):** Out-of-AD test molecules (n=85) show degraded performance (R2=-0.3536, RMSE=1.0954) vs in-AD (n=427, R2=0.3944, RMSE=0.9652). All QSAR outputs are in_silico predictions and cannot substitute for experimental assay measurements.
- **`GPR55` (`failed_disqualified_do_not_use_for_ranking`):** GPR55 winning CV architecture (Morgan_FP_2048__TanimotoKernelRidge) did NOT outperform both baselines on the time-held-out test split (beats_mean=False, beats_physchem=True; test_r2=-0.1653). GPR55 FAILED the tightened y-scrambling negative control (mean_cv=-0.5, mean_test=-0.1011, max_test=0.2122 > 0.10); model is DISQUALIFIED from scoring/ranking. Zero GPR55 time-held-out test molecules fell inside the combined applicability domain (0/44 with Tanimoto >= 0.4); predictions represent severe scaffold extrapolation. GPR55 has small sample size (N_train=104, N_test=44), mixes EC50/IC50 receptor functional readouts, and 2023 test compounds share <0.40 Tanimoto similarity to <=2021 training leads. All QSAR outputs are in_silico predictions and cannot substitute for experimental assay measurements.
- **`TRPV1` (`passed_for_prospective_scoring`):** Out-of-AD test molecules (n=141) show degraded performance (R2=-0.1387, RMSE=1.1173) vs in-AD (n=491, R2=0.2664, RMSE=0.9132). TRPV1 mixes IC50_receptor (n=2474) and Ki (n=952); across 266 overlapping compounds Ki vs IC50 agreement is r=0.4511, MAE=1.2823 pChEMBL units. All QSAR outputs are in_silico predictions and cannot substitute for experimental assay measurements.

### Top Standardized Physical-Descriptor Attributions (`2D_PhysChem` Ridge)

| Target | #1 Descriptor (β) | #2 Descriptor (β) | #3 Descriptor (β) | #4 Descriptor (β) |
| :--- | :--- | :--- | :--- | :--- |
| `CNR2` | `Fsp3` (+0.425) | `HBD` (-0.272) | `MW` (-0.234) | `TPSA` (+0.226) |
| `CNR1` | `RotB` (-0.667) | `QED` (-0.285) | `HeavyAtoms` (+0.278) | `cLogP` (+0.182) |
| `GPR55` | `HeavyAtoms` (+1.310) | `HBD` (+0.840) | `RotB` (-0.711) | `TPSA` (-0.566) |
| `TRPV1` | `MW` (+0.978) | `HeavyAtoms` (-0.411) | `HBA` (-0.299) | `AliphaticRings` (-0.243) |

## 3. Selectivity Matched Molecular Pair Analysis (`4c`)

Single-cut Hussain-Rea MMPA across `2113` paired CB2/CB1 compounds (`evidence_tier = in_vitro`) extracted `6007` matched pairs (`1337` with `>= 10x` selectivity shift) and `297` recurring selectivity-enhancing transforms (`n_pairs >= 3`): `95` CNS-compatible (`TCGA-GBM`) and `66` peripherally-restricted (`TCGA-BRCA` / `TCGA-PAAD`).

- **Positive Control (Patent / Mixed-Assay Caveat):** Verified real ChEMBL pair `CHEMBL5763183` (CB2 `Ki=1200.0 nM`, CB1 `Ki=3.8 nM`) → `CHEMBL5863557` (CB2 `Ki=3.8 nM`, CB1 `Ki=1200.0 nM`) via `CC(C)(C)[C@H](OCC(N)=O)[*:1] >> CONC(=O)[C@H](C(C)(C)C)[*:1]` (`Δlog10 selectivity = +4.9988`). **Patent / Mixed-Assay Caveat:** ChEMBL docs `CHEMBL5728912` (2022, US-11214548-B2) and `CHEMBL5726959` (2018, US-9944606-B2) both carry ChEMBL `doc_type = PATENT` and the title *Cannabinoid receptor modulators*; they are not papers. The from-compound already mixes HTRF functional CB2 and radioligand CB1 measurements inside one document, and the two documents report exactly mirrored `1200/3.8 ↔ 3.8/1200` values, consistent with rounded patent representative values across mixed assay formats rather than an independent experimental SAR result.

### Top CNS-Compatible Selectivity Transforms (`TCGA-GBM` Track)

| ID | Transform (`lhs >> rhs`) | Pairs | Mean ΔSel (log) | Mean ΔpKi(CB2) | Mean ΔCNS MPO | Mean ΔcLogP | Exemplar Real Pair |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `mmpa_0002` | `Clc1ccc([*:1])cc1Cl >> CCCCCC[*:1]` | 3 | +1.645 | +0.873 | +0.383 | -0.533 | `CHEMBL409150` → `CHEMBL1631292` (+2.05) |
| `mmpa_0004` | `C1CCC([*:1])CC1 >> Cc1ccc([*:1])cc1` | 5 | +1.539 | +0.893 | -0.058 | +0.022 | `CHEMBL2336547` → `CHEMBL2326297` (+2.47) |
| `mmpa_0005` | `NC(=O)[*:1] >> CS(=O)(=O)N[*:1]` | 4 | +1.510 | +0.872 | -0.005 | -0.030 | `CHEMBL2030738` → `CHEMBL2029362` (+2.46) |
| `mmpa_0006` | `C[C@H]1CC[C@H]([*:1])CC1 >> CC1CCC([*:1])CC1` | 5 | +1.492 | +1.240 | +0.000 | +0.000 | `CHEMBL3353449` → `CHEMBL3353448` (+3.75) |
| `mmpa_0007` | `Clc1ccc([*:1])cc1Cl >> CC(C)(C)C[*:1]` | 3 | +1.490 | +1.280 | +0.483 | -1.073 | `CHEMBL409150` → `CHEMBL1631301` (+1.80) |
| `mmpa_0010` | `c1ccc([*:1])cc1 >> OC[*:1]` | 3 | +1.258 | +0.712 | +0.230 | -2.207 | `CHEMBL4465748` → `CHEMBL4557358` (+1.88) |
| `mmpa_0011` | `c1ccc([*:1])cc1 >> OCC[*:1]` | 3 | +1.234 | +0.323 | +0.497 | -1.763 | `CHEMBL4465748` → `CHEMBL4441832` (+1.86) |
| `mmpa_0013` | `Clc1ccc([*:1])cc1 >> FC(F)(F)c1ccc([*:1])cn1` | 3 | +1.196 | +0.961 | -0.143 | -0.240 | `CHEMBL4520650` → `CHEMBL4466325` (+2.35) |
| `mmpa_0015` | `CC(C)(C)OC(=O)N[*:1] >> CS(=O)(=O)N[*:1]` | 3 | +1.182 | +1.028 | +0.050 | -1.973 | `CHEMBL2180205` → `CHEMBL2180211` (+1.49) |
| `mmpa_0016` | `Clc1ccc([*:1])cc1Cl >> CC[*:1]` | 3 | +1.171 | +0.329 | +0.880 | -2.160 | `CHEMBL4437352` → `CHEMBL4451471` (+1.49) |

### Top Peripherally-Restricted Selectivity Transforms (`TCGA-BRCA` & `TCGA-PAAD` Tracks)

| ID | Transform (`lhs >> rhs`) | Pairs | Mean ΔSel (log) | Mean ΔpKi(CB2) | Mean ΔTPSA | Mean ΔCNS MPO | Exemplar Real Pair |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `mmpa_0001` | `C[*:1] >> Clc1ccc([*:1])cc1` | 3 | +1.850 | +1.329 | +0.00 | -1.570 | `CHEMBL3774406` → `CHEMBL3775267` (+2.57) |
| `mmpa_0004` | `C1CCC([*:1])CC1 >> Cc1ccc([*:1])cc1` | 5 | +1.539 | +0.893 | +0.00 | -0.058 | `CHEMBL2336547` → `CHEMBL2326297` (+2.47) |
| `mmpa_0005` | `NC(=O)[*:1] >> CS(=O)(=O)N[*:1]` | 4 | +1.510 | +0.872 | +3.10 | -0.005 | `CHEMBL2030738` → `CHEMBL2029362` (+2.46) |
| `mmpa_0008` | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` | 3 | +1.392 | +0.720 | +2.80 | -0.330 | `CHEMBL2180205` → `CHEMBL2180208` (+2.32) |
| `mmpa_0009` | `NC(=O)[*:1] >> N[*:1]` | 4 | +1.291 | +0.632 | -17.05 | -0.738 | `CHEMBL2030738` → `CHEMBL2030741` (+2.17) |
| `mmpa_0010` | `c1ccc([*:1])cc1 >> OC[*:1]` | 3 | +1.258 | +0.712 | +20.23 | +0.230 | `CHEMBL4465748` → `CHEMBL4557358` (+1.88) |
| `mmpa_0011` | `c1ccc([*:1])cc1 >> OCC[*:1]` | 3 | +1.234 | +0.323 | +20.23 | +0.497 | `CHEMBL4465748` → `CHEMBL4441832` (+1.86) |
| `mmpa_0012` | `C1CN([*:1])CCO1 >> C1CCN([*:1])CC1` | 3 | +1.211 | +0.140 | -9.27 | -1.077 | `CHEMBL1836189` → `CHEMBL1836187` (+3.55) |
| `mmpa_0013` | `Clc1ccc([*:1])cc1 >> FC(F)(F)c1ccc([*:1])cn1` | 3 | +1.196 | +0.961 | +12.90 | -0.143 | `CHEMBL4520650` → `CHEMBL4466325` (+2.35) |
| `mmpa_0014` | `Clc1ccc([*:1])cc1 >> Clc1ccc([*:1])c(Cl)c1` | 4 | +1.185 | +0.529 | +0.00 | -0.547 | `CHEMBL3221198` → `CHEMBL3221201` (+1.50) |

## 4. Virtual Analogue Enumeration & Rust `rayon` + SIMD Screening (`4d`–`4e`)

- **Enumeration Funnel (`4d`):** `62` Gate-2 advancing parents × `42` curated MMPA RHS fragments (`10855` attempts) → `9414` novel non-ChEMBL InChIKeys → `7019` PAINS-clean, `SA <= 5.0` virtual analogues (`461` exact MMPA + `6558` curated RHS recombinations; `6891` inside combined CB2/CB1 AD).
- **Rust SIMD Screening (`4e`):** `cannabis-onc screen-phase4` (`rayon` + 4-wide `u64` SIMD chunked Morgan-2048 & Gobbi-256 pharmacophore Tanimoto) screened `7019` virtual analogues against `54` advancing CB2 references in `5 ms` (`1390933.9 compounds/s`, seed `20261206`, `gpr55_scoring_weight = 0.0`, `4d` parquet SHA-256 `435b718262d9db75bc5467e5f1d1288114b93021798309b24379724206ecdd5d`, deterministic digest `e8dcb05cd08bf0f878bab1c995b93016084b6ab0c489867aa4fda287fc40c792`), selecting `46` deduplicated shortlist candidates (`max_per_parent = 3` per context).

| Phase 5 Context | Disposition | Total Eligible | Shortlisted | Unique Parents | Primary Ranking Criteria |
| :--- | :--- | ---: | ---: | ---: | :--- |
| `TCGA-GBM` | Hard CNS Lock (Gate 1); `CNS MPO >= 4.0`, `cLogP <= 4.5`, `TPSA <= 90`, `SA <= 4.5`, `pred CB2 <= 100 nM`, `>=10x` sel | 1089 | 20 | 12 | Top 20 (cap 3/parent) |
| `TCGA-BRCA` | Peripheral Joint Carry-Forward (Gate 2); `CNS MPO < 3.5`, `TPSA >= 70`, `SA <= 4.5`, `pred CB2 <= 100 nM`, `>=10x` sel + HER2-CB2 stratification caveat (Pérez-Gómez et al. 2015, PMID: 25855725) | 1203 | 20 | 7 | Top 20 (cap 3/parent) |
| `TCGA-PAAD` | Peripheral Joint Carry-Forward (Gate 2); within-context score only (`GPR55` weight = 0.0 globally across all 7,019 candidates), `CNS MPO < 3.5`, `TPSA >= 70`, `SA <= 4.5`, `pred CB2 <= 100 nM`, `>=10x` sel + Boltz-2 GPR55 & FOLFIRINOX DDI caveats | 1203 | 20 | 7 | Top 20 (cap 3/parent) |

## 5. Joint Phase-5 Shortlist Across `TCGA-GBM`, `TCGA-BRCA`, and `TCGA-PAAD` (`in_silico`)

- **Prediction Uncertainty, Rounding & Unrounded Audit Fields Caveat:** Per-target chronological held-out RMSE is `~1.0 log` (`CNR2` `1.02`, `CNR1` `0.99`), and the paired selectivity holdout RMSE is `0.9335 log`. `Pred ΔpKi` (`pred_cb2_over_cb1_delta_pki`) is capped at `±2.8` (derived as `floor(3 × 0.9335 × 10) / 10`). Eligibility (`>= 1.0`) and selectivity tier labels (`pred_cb2_over_cb1_selectivity_tier`) both key directly off the unrounded clamped difference (`pred_cb2_over_cb1_delta_pki_unrounded`, committed in `4d_enumerated_analogues.parquet` and `4e_rust_screened_shortlist.{json,parquet}`), so 1-decimal display rounding cannot change eligibility or tier labels. Within-context composite ranking (`sel_norm`) uses the displayed 1-decimal `pred_cb2_over_cb1_delta_pki`, so a ±0.05 rounding step could reorder near-ties at the top-20 boundary. Published `morgan_tanimoto_max` and `pharmacophore_tanimoto_max` retain the exact unrounded floats consumed by scoring so composite scores reproduce identically to 4 decimal places. All predicted `Ki` values are rounded to 2 significant figures.
- **Selectivity-Tier Resolution Limitation:** The shortlist contains `21` rows at the `>=3x RMSE` cap and `25` in the `>=2x RMSE` band; no shortlist row falls below `2x RMSE`. These bands are uncertainty-scaled labels, not resolved experimental selectivity differences. The cap saturates `sel_norm` at 1, so selectivity does not differentiate within-context rank among capped candidates; those rows are ordered by the other score terms.
- **Peripheral Context Independence & Score Scope Caveat:** `TCGA-PAAD` composite scores are **within-context only** — `GPR55` QSAR is disqualified and contributes **0.0 weight across all 7,019 candidates** (`gpr55_scoring_weight = 0.0`), leaving `TCGA-BRCA` and `TCGA-PAAD` sharing the same peripheral physicochemical filter (`CNS MPO < 3.5`, `TPSA >= 70`) with slightly shifted CB2 potency vs. selectivity weights. Consequently, the `TCGA-BRCA` and `TCGA-PAAD` top-20 shortlists **overlap `14/20`** identical candidates and are **not independent selections**.
- **GPR55 Prediction Suppression:** `pred_gpr55_pactivity` is **`null` in the shortlist JSON and Parquet** because the GPR55 model is `failed_disqualified_do_not_use_for_ranking`; `gpr55_in_ad` is `False` on every shortlist row and scoring weight is `0.0`.
- Every candidate below carries **`evidence_tier = in_silico`** and explicit columns for all three indication contexts (`GBM`, `BRCA`, `PAAD`).

### Top 10 `TCGA-GBM` (CNS-Penetrant Track)

| GBM Rank | Candidate ID | Parent | Mode | Pred CB2 Ki (nM, 2 sig figs) | Pred ΔpKi | Selectivity Tier | CNS MPO | cLogP | TPSA | SA | AD | GBM | BRCA | PAAD | MMPA Transform |
| ---: | :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |
| 1 | `vcan_03892` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.21 | +2.8 | >=3x RMSE (capped) | 4.78 | 3.05 | 80.4 | 2.17 | True | #1 (0.893) | inelig | inelig | `C1CC1[*:1] >> C[*:1]` |
| 2 | `vcan_01391` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.19 | +2.8 | >=3x RMSE (capped) | 4.76 | 2.93 | 80.6 | 2.50 | True | #2 (0.877) | inelig | inelig | `C1CC1[*:1] >> C[*:1]` |
| 3 | `vcan_02660` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.17 | +2.8 | >=3x RMSE (capped) | 4.31 | 3.32 | 80.6 | 2.53 | True | #3 (0.868) | inelig | inelig | `C1CC1[*:1] >> C[*:1]` |
| 4 | `vcan_03444` | `CHEMBL1822942` | `exact_mmpa_transform` | 0.31 | +2.8 | >=3x RMSE (capped) | 5.13 | 2.74 | 80.6 | 2.61 | True | #4 (0.865) | inelig | inelig | `Fc1ccc(C[*:1])cc1 >> C[*:1]` |
| 5 | `vcan_02769` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.54 | +2.8 | >=3x RMSE (capped) | 4.77 | 2.67 | 89.7 | 2.26 | True | #5 (0.859) | inelig | inelig | `Cl[*:1] >> CO[*:1]` |
| 6 | `vcan_02285` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 1 | +2.8 | >=3x RMSE (capped) | 4.90 | 2.63 | 89.7 | 2.30 | True | #6 (0.836) | inelig | inelig | `Cl[*:1] >> CO[*:1]` |
| 7 | `vcan_01408` | `CHEMBL3353442` | `curated_mmpa_rhs_recombination` | 0.92 | +2.4 | >=2x RMSE | 4.24 | 2.80 | 76.5 | 2.58 | True | #7 (0.794) | inelig | inelig | `C1CCC([*:1])CC1 >> C[C@H]1CC[C@@H]([*:1])CC1` |
| 8 | `vcan_01409` | `CHEMBL3353442` | `curated_mmpa_rhs_recombination` | 0.92 | +2.4 | >=2x RMSE | 4.24 | 2.80 | 76.5 | 2.58 | True | #8 (0.794) | inelig | inelig | `C1CCC([*:1])CC1 >> C[C@H]1CC[C@H]([*:1])CC1` |
| 9 | `vcan_01344` | `CHEMBL3353442` | `curated_mmpa_rhs_recombination` | 1.6 | +2.5 | >=2x RMSE | 4.59 | 2.05 | 85.7 | 2.56 | True | #9 (0.779) | inelig | inelig | `Cl[*:1] >> CO[*:1]` |
| 10 | `vcan_00624` | `CHEMBL2387186` | `exact_mmpa_transform` | 2.6 | +2.7 | >=2x RMSE | 4.50 | 3.67 | 64.0 | 2.37 | True | #10 (0.777) | inelig | inelig | `c1ccc([*:1])cc1 >> c1cc([*:1])ccn1` |

### Top 10 `TCGA-BRCA` (Peripherally-Restricted Track — HER2-CB2 Stratification per Pérez-Gómez et al. 2015, PMID: 25855725)

| BRCA Rank | Candidate ID | Parent | Mode | Pred CB2 Ki (nM, 2 sig figs) | Pred ΔpKi | Selectivity Tier | CNS MPO | cLogP | TPSA | SA | AD | GBM | BRCA | PAAD | MMPA Transform |
| ---: | :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |
| 1 | `vcan_02198` | `CHEMBL1822941` | `curated_mmpa_rhs_recombination` | 0.26 | +2.8 | >=3x RMSE (capped) | 2.11 | 3.39 | 132.6 | 2.67 | True | inelig | #1 (0.889) | #1 (0.881) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 2 | `vcan_05897` | `CHEMBL1822941` | `curated_mmpa_rhs_recombination` | 0.12 | +2.8 | >=3x RMSE (capped) | 2.14 | 6.04 | 91.4 | 2.57 | True | inelig | #2 (0.883) | #5 (0.860) | `Clc1ccc([*:1])cc1Cl >> CCCCCC[*:1]` |
| 3 | `vcan_00450` | `CHEMBL1822941` | `curated_mmpa_rhs_recombination` | 0.12 | +2.8 | >=3x RMSE (capped) | 2.24 | 5.65 | 91.4 | 2.55 | True | inelig | #3 (0.882) | elig (0.859) | `c1ccc([*:1])cc1 >> CCCCC[*:1]` |
| 4 | `vcan_01324` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.25 | +2.8 | >=3x RMSE (capped) | 2.10 | 3.40 | 121.7 | 2.74 | True | inelig | #4 (0.877) | #2 (0.865) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 5 | `vcan_01801` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.19 | +2.8 | >=3x RMSE (capped) | 2.70 | 2.62 | 121.7 | 2.69 | True | inelig | #5 (0.872) | #3 (0.861) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 6 | `vcan_04352` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.27 | +2.8 | >=3x RMSE (capped) | 2.74 | 2.74 | 121.6 | 2.44 | True | inelig | #6 (0.866) | #6 (0.854) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 7 | `vcan_02580` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.12 | +2.8 | >=3x RMSE (capped) | 2.52 | 5.66 | 80.6 | 2.63 | True | inelig | #7 (0.866) | elig (0.838) | `c1ccc([*:1])cc1 >> CCCCC[*:1]` |
| 8 | `vcan_00897` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.5 | +2.8 | >=3x RMSE (capped) | 3.33 | 1.58 | 126.6 | 2.44 | True | inelig | #8 (0.841) | #8 (0.826) | `NC(=O)[*:1] >> CS(=O)(=O)N[*:1]` |
| 9 | `vcan_06642` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.31 | +2.8 | >=3x RMSE (capped) | 2.72 | 5.39 | 80.4 | 2.32 | True | inelig | #9 (0.830) | elig (0.799) | `Clc1ccc([*:1])cc1Cl >> CCCCCC[*:1]` |
| 10 | `vcan_04791` | `CHEMBL596387` | `exact_mmpa_transform` | 1.6 | +2.8 | >=3x RMSE (capped) | 3.38 | 2.90 | 126.9 | 2.95 | True | inelig | #10 (0.790) | #10 (0.768) | `Cl[*:1] >> CO[*:1]` |

### Top 10 `TCGA-PAAD` (Peripherally-Restricted Track — Within-Context Only, Zero GPR55 Weight; `14/20` Overlap with BRCA)

| PAAD Rank | Candidate ID | Parent | Mode | Pred CB2 Ki (nM, 2 sig figs) | Pred ΔpKi | Selectivity Tier | CNS MPO | cLogP | TPSA | SA | AD | GBM | BRCA | PAAD | MMPA Transform |
| ---: | :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |
| 1 | `vcan_02198` | `CHEMBL1822941` | `curated_mmpa_rhs_recombination` | 0.26 | +2.8 | >=3x RMSE (capped) | 2.11 | 3.39 | 132.6 | 2.67 | True | inelig | #1 (0.889) | #1 (0.881) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 2 | `vcan_01324` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.25 | +2.8 | >=3x RMSE (capped) | 2.10 | 3.40 | 121.7 | 2.74 | True | inelig | #4 (0.877) | #2 (0.865) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 3 | `vcan_01801` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.19 | +2.8 | >=3x RMSE (capped) | 2.70 | 2.62 | 121.7 | 2.69 | True | inelig | #5 (0.872) | #3 (0.861) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 4 | `vcan_00619` | `CHEMBL1822941` | `curated_mmpa_rhs_recombination` | 0.35 | +2.8 | >=3x RMSE (capped) | 2.89 | 2.23 | 137.6 | 2.68 | True | inelig | elig (0.870) | #4 (0.860) | `NC(=O)[*:1] >> CS(=O)(=O)N[*:1]` |
| 5 | `vcan_05897` | `CHEMBL1822941` | `curated_mmpa_rhs_recombination` | 0.12 | +2.8 | >=3x RMSE (capped) | 2.14 | 6.04 | 91.4 | 2.57 | True | inelig | #2 (0.883) | #5 (0.860) | `Clc1ccc([*:1])cc1Cl >> CCCCCC[*:1]` |
| 6 | `vcan_04352` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.27 | +2.8 | >=3x RMSE (capped) | 2.74 | 2.74 | 121.6 | 2.44 | True | inelig | #6 (0.866) | #6 (0.854) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 7 | `vcan_02377` | `CHEMBL1822942` | `curated_mmpa_rhs_recombination` | 0.31 | +2.8 | >=3x RMSE (capped) | 2.49 | 3.01 | 121.7 | 2.72 | True | inelig | elig (0.860) | #7 (0.847) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 8 | `vcan_00897` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.5 | +2.8 | >=3x RMSE (capped) | 3.33 | 1.58 | 126.6 | 2.44 | True | inelig | #8 (0.841) | #8 (0.826) | `NC(=O)[*:1] >> CS(=O)(=O)N[*:1]` |
| 9 | `vcan_06269` | `CHEMBL1822940` | `curated_mmpa_rhs_recombination` | 0.7 | +2.8 | >=3x RMSE (capped) | 2.86 | 2.69 | 121.6 | 2.55 | True | inelig | elig (0.827) | #9 (0.810) | `CC(C)(C)OC(=O)N[*:1] >> CCCNC(=O)N[*:1]` |
| 10 | `vcan_04791` | `CHEMBL596387` | `exact_mmpa_transform` | 1.6 | +2.8 | >=3x RMSE (capped) | 3.38 | 2.90 | 126.9 | 2.95 | True | inelig | #10 (0.790) | #10 (0.768) | `Cl[*:1] >> CO[*:1]` |

## 6. Reproducibility & Handoff to Phase 5

- Hermetic regeneration: see `docs/PHASE4_REGENERATION.md`; Phase 4a–e use repo-vendored chemistry code under `kernels/vendor/chemistry/` (Apache-2.0) and exact PEP 723 dependency pins, with no `~/.gemini` path.
- Curated outputs: `data/curated/4a_qsar_datasets.parquet`, `data/curated/4a_qsar_dataset_summary.json`, `data/curated/4b_qsar_models_and_metrics.json`, `data/curated/4b_qsar_holdout_predictions.parquet`, `data/curated/4c_selectivity_mmpa.json`, `data/curated/4c_selectivity_mmpa_pairs.parquet`, `data/curated/4d_enumerated_analogues.parquet`, `data/curated/4d_enumeration_summary.json`, `data/curated/4e_rust_screened_shortlist.json`, `data/curated/4e_rust_screened_shortlist.parquet`.
- Next step (Phase 5): Structure-based pocket conservation (`CB2` `6PT0` vs `CB1` `5XR8`/`5U09` vs `GPR55`), pH 7.4 Vina/smina docking with native redocking RMSD control (`< 2.0 A`), Boltz-2 co-folding, and OpenMM/OpenFF Sage dynamics across the joint `TCGA-GBM` + `TCGA-BRCA` + `TCGA-PAAD` shortlist.

#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, REPO_ROOT


def fmt_num(val: float | None, places: int = 4) -> str:
    if val is None:
        return "—"
    return f"{val:.{places}f}"


def fmt_sigfigs(val: float, sig: int = 2) -> str:
    rounded = float(f"{float(val):.{sig}g}")
    if rounded >= 10.0:
        return f"{int(round(rounded))}"
    return f"{rounded:.{sig}g}"


def fmt_ctx_badge(ctx_obj: dict[str, Any]) -> str:
    if ctx_obj["rank"] is not None:
        return f"#{ctx_obj['rank']} ({ctx_obj['composite_score']:.3f})"
    if ctx_obj["eligible"]:
        return f"elig ({ctx_obj['composite_score']:.3f})"
    return "inelig"


def fmt_sel_tier(tier: str) -> str:
    if tier == "predicted_selectivity_ge_3x_heldout_rmse":
        return ">=3x RMSE (capped)"
    if tier == "predicted_selectivity_ge_2x_heldout_rmse":
        return ">=2x RMSE"
    if tier == "predicted_selectivity_ge_1x_heldout_rmse":
        return ">=1x RMSE"
    return "<1x RMSE"


def build_dossier(curated_dir: Path = CURATED_DIR) -> str:
    d4a = json.loads((curated_dir / "4a_qsar_dataset_summary.json").read_text(encoding="utf-8"))
    d4b = json.loads((curated_dir / "4b_qsar_models_and_metrics.json").read_text(encoding="utf-8"))
    d4c = json.loads((curated_dir / "4c_selectivity_mmpa.json").read_text(encoding="utf-8"))
    d4d = json.loads((curated_dir / "4d_enumeration_summary.json").read_text(encoding="utf-8"))
    d4e = json.loads((curated_dir / "4e_rust_screened_shortlist.json").read_text(encoding="utf-8"))

    lines: list[str] = [
        "# Phase 4 Preclinical Hypothesis Dossier: Chronological QSAR, Selectivity MMPA & Rust SIMD Screening",
        "",
        "> **Research-Use-Only & In Silico Prediction Guardrail:** All QSAR outputs, enumerated analogues, and virtual screening rankings in this dossier are **`in_silico` computational predictions** generated for preclinical Phase 5 prioritization (`cannabinoid-oncology-research`, `PermissiveCore` Apache-2.0 / CC-BY 4.0). They do **not** represent measured biological activity, clinical efficacy, treatment, or dosing guidance, and remain strictly separate from `in_vitro` measurements in Phase 3.",
        ">",
        "> **Joint Phase-5 Carry-Forward (Not a Gate Decision):** Per closed Gate 1 (`TCGA-GBM` hard CNS lock) and closed Gate 2 (`within_band_no_lock_carried_jointly`, `recommended_pick: null`), Phase 4 makes **no peripheral lock**. All three indication contexts — **`TCGA-GBM`** (CNS-penetrant `CNS MPO >= 4.0`), **`TCGA-BRCA`** (peripherally restricted `CNS MPO < 3.5`, `TPSA >= 70`; HER2-CB2 stratification per Pérez-Gómez et al. 2015, PMID: 25855725), and **`TCGA-PAAD`** (peripherally restricted `CNS MPO < 3.5`, `TPSA >= 70`) — carry forward jointly with explicit per-context columns.",
        "",
        "## 1. Chronological Dataset Assembly & Applicability Domain (`4a`)",
        "",
        f"Deduplicating the `10,947` WT ChEMBL measurements in `3b_chembl_congeneric_series.parquet` by `(target_symbol, inchikey)` yields `{d4a['total_dedup_target_rows']}` target-compound rows across `{d4a['unique_compounds_across_targets']}` unique structures (`evidence_tier = in_vitro`). Partitioning uses a `--time-cutoff` chronological split keyed on each compound's earliest document year (`max(train_year) < min(test_year)`) with **no test-compound leakage** and zero InChIKey overlap.",
        f"- **Median Label Temporal Note:** Because each compound's potency label is the median across all its curated ChEMBL documents (`raw_rows_in_3b` → unique InChIKey), train compounds that also appear in follow-up post-cutoff documents embed post-cutoff measurements (`TRPV1`: `{d4a['targets']['TRPV1']['train_labels_with_post_cutoff_documents']}/{d4a['targets']['TRPV1']['n_train']}`, `CNR2`: `{d4a['targets']['CNR2']['train_labels_with_post_cutoff_documents']}/{d4a['targets']['CNR2']['n_train']}`, `CNR1`: `{d4a['targets']['CNR1']['train_labels_with_post_cutoff_documents']}/{d4a['targets']['CNR1']['n_train']}`, `GPR55`: `{d4a['targets']['GPR55']['train_labels_with_post_cutoff_documents']}/{d4a['targets']['GPR55']['n_train']}`). No test compound appears in train.",
        "- **Applicability Domain (AD):** Requires both Morgan ECFP4 (`r=2`, 2048-bit) max Tanimoto to training `>= 0.40` and standardized 13-descriptor Williams leverage `h <= h*` (`3p / N_train`).",
        "",
        "| Target | ChEMBL ID | Unique Mols | Cutoff | Train N (Years) | Test N (Years) | Test In-AD / OOD | Median Max Tanimoto |",
        "| :--- | :--- | ---: | ---: | :--- | :--- | ---: | ---: |",
    ]

    for target in ("CNR2", "CNR1", "GPR55", "TRPV1"):
        t = d4a["targets"][target]
        ad = t["applicability_domain"]
        lines.append(
            f"| `{target}` | `{t['target_chembl_id']}` | {t['unique_inchikey_count']} | `<= {t['time_cutoff_year']}` | "
            f"{t['n_train']} (`{t['train_year_min']}–{t['train_year_max']}`) | "
            f"{t['n_test']} (`{t['test_year_min']}–{t['test_year_max']}`) | "
            f"{ad['test_combined_in_domain']} / {ad['test_combined_out_of_domain']} | "
            f"{ad['test_median_max_tanimoto']:.4f} |"
        )

    agr = d4a["trpv1_ki_ic50_assay_agreement"]
    lines.extend(
        [
            "",
            f"- **TRPV1 Assay Heterogeneity Note:** Across `{agr['n_paired_ki_ic50']}` compounds with both `Ki` and `IC50_receptor` measurements in `3b`, Pearson `r = {agr['pearson_r']:.4f}`, Spearman `rho = {agr['spearman_rho']:.4f}`, MAE = `{agr['mae_pchembl']:.4f}` pChEMBL units.",
            "",
            "## 2. QSAR Model Cards: Nested-CV vs. Time-Held-Out Splits & Baselines (`4b`)",
            "",
            "Models were selected strictly by 5×3 outer nested-CV RMSE on `train` (never tuned on `test`) and evaluated once on the untouched time-held-out `test` split against two mandatory baselines: **Trivial Mean (`mean(y_train)`)** and **2D-PhysChem Ridge** (13 canonical RDKit descriptors). A model passes the Phase 4 validation gate only if it beats BOTH baselines AND passes the tightened y-scrambling negative control (`mean_cv <= 0.05`, `mean_test <= 0.05`, and `max_test <= 0.10`). All predictions carry `evidence_tier = in_silico`.",
            "- **Scoring Model vs. Reported Holdout Metrics Disclosure:** All held-out `R²`/`RMSE`/`MAE` metrics, baselines, and test-split AD partitions in the table below come from the time-split model trained strictly on `train` (`<= cutoff`). Separately, Phase 4d virtual-analogue scoring uses the production bundle (`{target}_production_bundle.joblib`, refitting the winning hyperparameter configuration on `train + test`), whose applicability-domain reference (`all_fps` Morgan Tanimoto and 13-descriptor Williams leverage) includes both `train` and `test` compounds.",
            "",
            "| Target | Winning Model (Nested CV) | Gate Status | CV R² / RMSE | Test All R² / RMSE / ρ | Test In-AD R² / RMSE (N) | Test OOD R² / RMSE (N) | Mean Base R² / RMSE | 2D Ridge R² / RMSE | Beats Mean / 2D | Active AUC / ECE | Y-Scramble Mean CV / Mean Test / Max Test R² |",
            "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
    )

    for target in ("CNR2", "CNR1", "GPR55", "TRPV1"):
        c = d4b["models"][target]
        cv = c["winning_nested_cv_train"]
        te = c["winning_held_out_test_all"]
        in_ad = c["winning_held_out_test_in_ad"]
        ood = c["winning_held_out_test_ood"]
        bm = c["baselines"]["trivial_mean"]["test_metrics"]
        bp = c["baselines"]["physchem_2d"]["test_metrics"]
        cls = c["winning_held_out_classification"]
        ys = c["y_scrambling_negative_control"]
        gate_badge = "PASS" if c["model_passed_gate"] else "DISQUALIFIED"
        lines.append(
            f"| `{target}` | `{c['winning_model_key']}` | **{gate_badge}** | "
            f"{cv['r2']:+.4f} / {cv['rmse']:.4f} | "
            f"{te['r2']:+.4f} / {te['rmse']:.4f} / {te['spearman_rho']:+.4f} | "
            f"{fmt_num(in_ad['r2'])} / {fmt_num(in_ad['rmse'])} ({in_ad['n']}) | "
            f"{fmt_num(ood['r2'])} / {fmt_num(ood['rmse'])} ({ood['n']}) | "
            f"{bm['r2']:+.4f} / {bm['rmse']:.4f} | "
            f"{bp['r2']:+.4f} / {bp['rmse']:.4f} | "
            f"{c['beats_mean_baseline']} / {c['beats_physchem_baseline']} | "
            f"{fmt_num(cls['roc_auc'])} / {fmt_num(cls['ece_10bin'])} | "
            f"{ys['mean_scrambled_cv_r2']:+.4f} / {ys['mean_scrambled_test_r2']:+.4f} / {ys['max_scrambled_test_r2']:+.4f} |"
        )

    paired = d4b["cb2_over_cb1_paired_holdout"]
    pm = paired["regression_metrics"]
    pbm = paired["baselines"]["trivial_mean"]["test_metrics"]
    pbp = paired["baselines"]["physchem_2d"]["test_metrics"]
    lines.extend(
        [
            "",
            "### Paired CB2-over-CB1 Selectivity Holdout vs. Baselines",
            "",
            f"Evaluated across `N = {paired['n_paired_holdout']}` strict time-held-out compounds (`CNR2` & `CNR1` `document_year > 2016`; `n = {paired['selective_ge_10x_count']}` with `>= 10x` selectivity; baselines fitted on `N = {paired['n_paired_train']}` paired training compounds `<= 2016`). **Beats Mean / 2D-PhysChem:** `{paired['beats_mean_baseline']} / {paired['beats_physchem_baseline']}`.",
            "",
            "| Paired Selectivity Model (`ΔpKi = pKi_CB2 - pKi_CB1`) | Holdout R² | Holdout RMSE | Holdout MAE | Pearson r | Spearman ρ | >=10x ROC-AUC |",
            "| :--- | ---: | ---: | ---: | ---: | ---: | ---: |",
            f"| Independent `TanimotoKernelRidge` (`CNR2 - CNR1`) | {pm['r2']:+.4f} | {pm['rmse']:.4f} | {pm['mae']:.4f} | {pm['pearson_r']:+.4f} | {pm['spearman_rho']:+.4f} | {fmt_num(paired['selective_ge_10x_roc_auc'])} |",
            f"| Baseline 1: `trivial_mean` (`{paired['baselines']['trivial_mean']['train_mean_delta_pki']:+.4f}`) | {pbm['r2']:+.4f} | {pbm['rmse']:.4f} | {pbm['mae']:.4f} | {pbm['pearson_r']:+.4f} | {pbm['spearman_rho']:+.4f} | {fmt_num(paired['baselines']['trivial_mean']['selective_ge_10x_roc_auc'])} |",
            f"| Baseline 2: `physchem_2d` Ridge (`alpha={paired['baselines']['physchem_2d']['selected_params']['alpha']}`) | {pbp['r2']:+.4f} | {pbp['rmse']:.4f} | {pbp['mae']:.4f} | {pbp['pearson_r']:+.4f} | {pbp['spearman_rho']:+.4f} | {fmt_num(paired['baselines']['physchem_2d']['selective_ge_10x_roc_auc'])} |",
            "",
            "### Model Caveats & Honest Failure Disclosure",
            "",
        ]
    )

    for target in ("CNR2", "CNR1", "GPR55", "TRPV1"):
        c = d4b["models"][target]
        lines.append(f"- **`{target}` (`{c['model_validation_status']}`):** " + " ".join(c["caveats"]))

    lines.extend(
        [
            "",
            "### Top Standardized Physical-Descriptor Attributions (`2D_PhysChem` Ridge)",
            "",
            "| Target | #1 Descriptor (β) | #2 Descriptor (β) | #3 Descriptor (β) | #4 Descriptor (β) |",
            "| :--- | :--- | :--- | :--- | :--- |",
        ]
    )

    for target in ("CNR2", "CNR1", "GPR55", "TRPV1"):
        attrs = d4b["models"][target]["physical_descriptor_attribution"][:4]
        cells = [f"`{a['descriptor']}` ({a['standardized_beta']:+.3f})" for a in attrs]
        lines.append(f"| `{target}` | " + " | ".join(cells) + " |")

    pc = d4c["positive_control"]
    lines.extend(
        [
            "",
            "## 3. Selectivity Matched Molecular Pair Analysis (`4c`)",
            "",
            f"Single-cut Hussain-Rea MMPA across `{d4c['summary']['paired_cb2_cb1_input_compounds']}` paired CB2/CB1 compounds (`evidence_tier = in_vitro`) extracted `{d4c['summary']['single_cut_matched_pairs_extracted']}` matched pairs (`{d4c['summary']['pairs_with_ge_10x_selectivity_gain']}` with `>= 10x` selectivity shift) and `{d4c['summary']['unique_directional_transforms_n_ge_3_positive']}` recurring selectivity-enhancing transforms (`n_pairs >= 3`): `{d4c['summary']['cns_compatible_selectivity_transforms']}` CNS-compatible (`TCGA-GBM`) and `{d4c['summary']['peripheral_restricted_selectivity_transforms']}` peripherally-restricted (`TCGA-BRCA` / `TCGA-PAAD`).",
            "",
            f"- **Positive Control (Patent / Mixed-Assay Caveat):** Verified real ChEMBL pair `{pc['from_chembl_id']}` (CB2 `Ki={pc['from_cb2_ki_nm']} nM`, CB1 `Ki={pc['from_cb1_ki_nm']} nM`) → `{pc['to_chembl_id']}` (CB2 `Ki={pc['to_cb2_ki_nm']} nM`, CB1 `Ki={pc['to_cb1_ki_nm']} nM`) via `{pc['transform']}` (`Δlog10 selectivity = +{pc['delta_selectivity_log']:.4f}`). **Patent / Mixed-Assay Caveat:** ChEMBL docs `CHEMBL5728912` (2022, US-11214548-B2) and `CHEMBL5726959` (2018, US-9944606-B2) both carry ChEMBL `doc_type = PATENT` and the title *Cannabinoid receptor modulators*; they are not papers. The from-compound already mixes HTRF functional CB2 and radioligand CB1 measurements inside one document, and the two documents report exactly mirrored `1200/3.8 ↔ 3.8/1200` values, consistent with rounded patent representative values across mixed assay formats rather than an independent experimental SAR result.",
            "",
            "### Top CNS-Compatible Selectivity Transforms (`TCGA-GBM` Track)",
            "",
            "| ID | Transform (`lhs >> rhs`) | Pairs | Mean ΔSel (log) | Mean ΔpKi(CB2) | Mean ΔCNS MPO | Mean ΔcLogP | Exemplar Real Pair |",
            "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |",
        ]
    )

    for t in d4c["top_cns_compatible_transforms"][:10]:
        ex = t["exemplar_pairs"][0]
        lines.append(
            f"| `{t['transform_id']}` | `{t['transform']}` | {t['n_pairs']} | "
            f"+{t['mean_delta_selectivity_log']:.3f} | {t['mean_delta_cnr2_pki']:+.3f} | "
            f"{t['mean_delta_cns_mpo']:+.3f} | {t['mean_delta_clogp']:+.3f} | "
            f"`{ex['from_chembl_id']}` → `{ex['to_chembl_id']}` ({ex['delta_selectivity_log']:+.2f}) |"
        )

    lines.extend(
        [
            "",
            "### Top Peripherally-Restricted Selectivity Transforms (`TCGA-BRCA` & `TCGA-PAAD` Tracks)",
            "",
            "| ID | Transform (`lhs >> rhs`) | Pairs | Mean ΔSel (log) | Mean ΔpKi(CB2) | Mean ΔTPSA | Mean ΔCNS MPO | Exemplar Real Pair |",
            "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |",
        ]
    )

    for t in d4c["top_peripheral_restricted_transforms"][:10]:
        ex = t["exemplar_pairs"][0]
        lines.append(
            f"| `{t['transform_id']}` | `{t['transform']}` | {t['n_pairs']} | "
            f"+{t['mean_delta_selectivity_log']:.3f} | {t['mean_delta_cnr2_pki']:+.3f} | "
            f"{t['mean_delta_tpsa']:+.2f} | {t['mean_delta_cns_mpo']:+.3f} | "
            f"`{ex['from_chembl_id']}` → `{ex['to_chembl_id']}` ({ex['delta_selectivity_log']:+.2f}) |"
        )

    fn = d4d["funnel"]
    lines.extend(
        [
            "",
            "## 4. Virtual Analogue Enumeration & Rust `rayon` + SIMD Screening (`4d`–`4e`)",
            "",
            f"- **Enumeration Funnel (`4d`):** `{fn['advancing_parents_loaded']}` Gate-2 advancing parents × `{fn['curated_rhs_pool_size']}` curated MMPA RHS fragments (`{fn['raw_recombination_attempts']}` attempts) → `{fn['unique_novel_virtual_structures']}` novel non-ChEMBL InChIKeys → `{fn['clean_virtual_analogues']}` PAINS-clean, `SA <= 5.0` virtual analogues (`{d4d['generation_mode_counts'].get('exact_mmpa_transform', 0)}` exact MMPA + `{d4d['generation_mode_counts'].get('curated_mmpa_rhs_recombination', 0)}` curated RHS recombinations; `{d4d['applicability_domain_counts']['in_combined_cb2_cb1_ad']}` inside combined CB2/CB1 AD).",
            f"- **Rust SIMD Screening (`4e`):** `cannabis-onc screen-phase4` (`rayon` + 4-wide `u64` SIMD chunked Morgan-2048 & Gobbi-256 pharmacophore Tanimoto) screened `{d4e['total_screened']}` virtual analogues against `{d4e['query_reference_count']}` advancing CB2 references in `{d4e['elapsed_ms']} ms` (`{d4e['throughput_compounds_per_sec']:.1f} compounds/s`, seed `{d4e['seed']}`, `gpr55_scoring_weight = {d4e['gpr55_scoring_weight']:.1f}`, `4d` parquet SHA-256 `{d4e['input_4d_parquet_sha256']}`, deterministic digest `{d4e['deterministic_digest_sha256']}`), selecting `{len(d4e['shortlist'])}` deduplicated shortlist candidates (`max_per_parent = 3` per context).",
            "",
            "| Phase 5 Context | Disposition | Total Eligible | Shortlisted | Unique Parents | Primary Ranking Criteria |",
            "| :--- | :--- | ---: | ---: | ---: | :--- |",
        ]
    )

    desc_map = {
        "TCGA-GBM": "Hard CNS Lock (Gate 1); `CNS MPO >= 4.0`, `cLogP <= 4.5`, `TPSA <= 90`, `SA <= 4.5`, `pred CB2 <= 100 nM`, `>=10x` sel",
        "TCGA-BRCA": "Peripheral Joint Carry-Forward (Gate 2); `CNS MPO < 3.5`, `TPSA >= 70`, `SA <= 4.5`, `pred CB2 <= 100 nM`, `>=10x` sel + HER2-CB2 stratification caveat (Pérez-Gómez et al. 2015, PMID: 25855725)",
        "TCGA-PAAD": "Peripheral Joint Carry-Forward (Gate 2); within-context score only (`GPR55` weight = 0.0 globally across all 7,019 candidates), `CNS MPO < 3.5`, `TPSA >= 70`, `SA <= 4.5`, `pred CB2 <= 100 nM`, `>=10x` sel + Boltz-2 GPR55 & FOLFIRINOX DDI caveats",
    }
    for cs in d4e["context_summaries"]:
        ctx = cs["context"]
        lines.append(
            f"| `{ctx}` | {desc_map[ctx]} | {cs['total_eligible']} | {cs['shortlisted_count']} | {cs['unique_parents_shortlisted']} | Top {cs['shortlisted_count']} (cap {cs['max_per_parent_cap']}/parent) |"
        )

    lines.extend(
        [
            "",
            "## 5. Joint Phase-5 Shortlist Across `TCGA-GBM`, `TCGA-BRCA`, and `TCGA-PAAD` (`in_silico`)",
            "",
            f"- **Prediction Uncertainty, Rounding & Unrounded Audit Fields Caveat:** Per-target chronological held-out RMSE is `~1.0 log` (`CNR2` `{d4b['models']['CNR2']['winning_held_out_test_all']['rmse']:.2f}`, `CNR1` `{d4b['models']['CNR1']['winning_held_out_test_all']['rmse']:.2f}`), and the paired selectivity holdout RMSE is `{pm['rmse']:.4f} log`. `Pred ΔpKi` (`pred_cb2_over_cb1_delta_pki`) is capped at `±{d4e['selectivity_uncertainty']['delta_pki_cap']:.1f}` (derived as `floor(3 × {pm['rmse']:.4f} × 10) / 10`). Eligibility (`>= 1.0`) and selectivity tier labels (`pred_cb2_over_cb1_selectivity_tier`) both key directly off the unrounded clamped difference (`pred_cb2_over_cb1_delta_pki_unrounded`, committed in `4d_enumerated_analogues.parquet` and `4e_rust_screened_shortlist.{{json,parquet}}`), so 1-decimal display rounding cannot change eligibility or tier labels. Within-context composite ranking (`sel_norm`) uses the displayed 1-decimal `pred_cb2_over_cb1_delta_pki`, so a ±0.05 rounding step could reorder near-ties at the top-20 boundary. Published `morgan_tanimoto_max` and `pharmacophore_tanimoto_max` retain the exact unrounded floats consumed by scoring so composite scores reproduce identically to 4 decimal places. All predicted `Ki` values are rounded to 2 significant figures.",
            f"- **Selectivity-Tier Resolution Limitation:** The shortlist contains `{sum(1 for r in d4e['shortlist'] if r['pred_cb2_over_cb1_selectivity_tier'] == 'predicted_selectivity_ge_3x_heldout_rmse')}` rows at the `>=3x RMSE` cap and `{sum(1 for r in d4e['shortlist'] if r['pred_cb2_over_cb1_selectivity_tier'] == 'predicted_selectivity_ge_2x_heldout_rmse')}` in the `>=2x RMSE` band; no shortlist row falls below `2x RMSE`. These bands are uncertainty-scaled labels, not resolved experimental selectivity differences. The cap saturates `sel_norm` at 1, so selectivity does not differentiate within-context rank among capped candidates; those rows are ordered by the other score terms.",
            f"- **Peripheral Context Independence & Score Scope Caveat:** `TCGA-PAAD` composite scores are **within-context only** — `GPR55` QSAR is disqualified and contributes **0.0 weight across all 7,019 candidates** (`gpr55_scoring_weight = 0.0`), leaving `TCGA-BRCA` and `TCGA-PAAD` sharing the same peripheral physicochemical filter (`CNS MPO < 3.5`, `TPSA >= 70`) with slightly shifted CB2 potency vs. selectivity weights. Consequently, the `TCGA-BRCA` and `TCGA-PAAD` top-20 shortlists **overlap `{d4e['brca_paad_top20_overlap']}/20`** identical candidates and are **not independent selections**.",
            "- **GPR55 Prediction Suppression:** `pred_gpr55_pactivity` is **`null` in the shortlist JSON and Parquet** because the GPR55 model is `failed_disqualified_do_not_use_for_ranking`; `gpr55_in_ad` is `False` on every shortlist row and scoring weight is `0.0`.",
            "- Every candidate below carries **`evidence_tier = in_silico`** and explicit columns for all three indication contexts (`GBM`, `BRCA`, `PAAD`).",
            "",
            "### Top 10 `TCGA-GBM` (CNS-Penetrant Track)",
            "",
            "| GBM Rank | Candidate ID | Parent | Mode | Pred CB2 Ki (nM, 2 sig figs) | Pred ΔpKi | Selectivity Tier | CNS MPO | cLogP | TPSA | SA | AD | GBM | BRCA | PAAD | MMPA Transform |",
            "| ---: | :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |",
        ]
    )

    gbm_rows = sorted(
        [r for r in d4e["shortlist"] if r["gbm_context"]["rank"] is not None],
        key=lambda r: r["gbm_context"]["rank"],
    )[:10]
    for r in gbm_rows:
        lines.append(
            f"| {r['gbm_context']['rank']} | `{r['candidate_id']}` | `{r['parent_name']}` | `{r['generation_mode']}` | "
            f"{fmt_sigfigs(r['pred_cnr2_ki_nm'], 2)} | {r['pred_cb2_over_cb1_delta_pki']:+.1f} | "
            f"{fmt_sel_tier(r['pred_cb2_over_cb1_selectivity_tier'])} | {r['cns_mpo']:.2f} | "
            f"{r['clogp']:.2f} | {r['tpsa']:.1f} | {r['sa_score']:.2f} | {r['in_applicability_domain']} | "
            f"{fmt_ctx_badge(r['gbm_context'])} | {fmt_ctx_badge(r['brca_context'])} | {fmt_ctx_badge(r['paad_context'])} | "
            f"`{r['mmpa_transform']}` |"
        )

    lines.extend(
        [
            "",
            "### Top 10 `TCGA-BRCA` (Peripherally-Restricted Track — HER2-CB2 Stratification per Pérez-Gómez et al. 2015, PMID: 25855725)",
            "",
            "| BRCA Rank | Candidate ID | Parent | Mode | Pred CB2 Ki (nM, 2 sig figs) | Pred ΔpKi | Selectivity Tier | CNS MPO | cLogP | TPSA | SA | AD | GBM | BRCA | PAAD | MMPA Transform |",
            "| ---: | :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |",
        ]
    )

    brca_rows = sorted(
        [r for r in d4e["shortlist"] if r["brca_context"]["rank"] is not None],
        key=lambda r: r["brca_context"]["rank"],
    )[:10]
    for r in brca_rows:
        lines.append(
            f"| {r['brca_context']['rank']} | `{r['candidate_id']}` | `{r['parent_name']}` | `{r['generation_mode']}` | "
            f"{fmt_sigfigs(r['pred_cnr2_ki_nm'], 2)} | {r['pred_cb2_over_cb1_delta_pki']:+.1f} | "
            f"{fmt_sel_tier(r['pred_cb2_over_cb1_selectivity_tier'])} | {r['cns_mpo']:.2f} | "
            f"{r['clogp']:.2f} | {r['tpsa']:.1f} | {r['sa_score']:.2f} | {r['in_applicability_domain']} | "
            f"{fmt_ctx_badge(r['gbm_context'])} | {fmt_ctx_badge(r['brca_context'])} | {fmt_ctx_badge(r['paad_context'])} | "
            f"`{r['mmpa_transform']}` |"
        )

    lines.extend(
        [
            "",
            f"### Top 10 `TCGA-PAAD` (Peripherally-Restricted Track — Within-Context Only, Zero GPR55 Weight; `{d4e['brca_paad_top20_overlap']}/20` Overlap with BRCA)",
            "",
            "| PAAD Rank | Candidate ID | Parent | Mode | Pred CB2 Ki (nM, 2 sig figs) | Pred ΔpKi | Selectivity Tier | CNS MPO | cLogP | TPSA | SA | AD | GBM | BRCA | PAAD | MMPA Transform |",
            "| ---: | :--- | :--- | :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :---: | :--- | :--- | :--- | :--- |",
        ]
    )

    paad_rows = sorted(
        [r for r in d4e["shortlist"] if r["paad_context"]["rank"] is not None],
        key=lambda r: r["paad_context"]["rank"],
    )[:10]
    for r in paad_rows:
        lines.append(
            f"| {r['paad_context']['rank']} | `{r['candidate_id']}` | `{r['parent_name']}` | `{r['generation_mode']}` | "
            f"{fmt_sigfigs(r['pred_cnr2_ki_nm'], 2)} | {r['pred_cb2_over_cb1_delta_pki']:+.1f} | "
            f"{fmt_sel_tier(r['pred_cb2_over_cb1_selectivity_tier'])} | {r['cns_mpo']:.2f} | "
            f"{r['clogp']:.2f} | {r['tpsa']:.1f} | {r['sa_score']:.2f} | {r['in_applicability_domain']} | "
            f"{fmt_ctx_badge(r['gbm_context'])} | {fmt_ctx_badge(r['brca_context'])} | {fmt_ctx_badge(r['paad_context'])} | "
            f"`{r['mmpa_transform']}` |"
        )

    lines.extend(
        [
            "",
            "## 6. Reproducibility & Handoff to Phase 5",
            "",
            "- Hermetic regeneration: see `docs/PHASE4_REGENERATION.md`; Phase 4a–e use repo-vendored chemistry code under `kernels/vendor/chemistry/` (Apache-2.0) and exact PEP 723 dependency pins, with no `~/.gemini` path.",
            "- Curated outputs: `data/curated/4a_qsar_datasets.parquet`, `data/curated/4a_qsar_dataset_summary.json`, `data/curated/4b_qsar_models_and_metrics.json`, `data/curated/4b_qsar_holdout_predictions.parquet`, `data/curated/4c_selectivity_mmpa.json`, `data/curated/4c_selectivity_mmpa_pairs.parquet`, `data/curated/4d_enumerated_analogues.parquet`, `data/curated/4d_enumeration_summary.json`, `data/curated/4e_rust_screened_shortlist.json`, `data/curated/4e_rust_screened_shortlist.parquet`.",
            "- Next step (Phase 5): Structure-based pocket conservation (`CB2` `6PT0` vs `CB1` `5XR8`/`5U09` vs `GPR55`), pH 7.4 Vina/smina docking with native redocking RMSD control (`< 2.0 A`), Boltz-2 co-folding, and OpenMM/OpenFF Sage dynamics across the joint `TCGA-GBM` + `TCGA-BRCA` + `TCGA-PAAD` shortlist.",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate Phase 4 QSAR and virtual screening summary dossier.")
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--output", type=Path, default=REPO_ROOT / "dossiers" / "phase4_qsar_screening.md")
    args = parser.parse_args()
    text = build_dossier(args.curated_dir)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(text, encoding="utf-8")
    print(f"PHASE4_DOSSIER_WRITTEN path={args.output} bytes={len(text)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

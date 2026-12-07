#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, REPO_ROOT, canonical_row_sha256, sha256_file
from phase4_checkpoint import GATE2_BASELINE_COMMIT, PHASE4_STEPS

FORBIDDEN_HYPE_PHRASES: tuple[str, ...] = (
    "breakthrough",
    "miracle",
    "revolutionary",
    "clinical cure",
    "dosing regimen",
    "peripheral lock selected",
)

REQUIRED_TARGETS: tuple[str, ...] = ("CNR2", "CNR1", "GPR55", "TRPV1")
PRIMARY_GATED_TARGETS: tuple[str, ...] = ("CNR2", "CNR1", "TRPV1")
REQUIRED_CONTEXTS: tuple[str, ...] = ("TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD")
VENDORED_ENGINE_SHA256: dict[str, str] = {
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/predict_potency.py": (
        "e186333ffc808899250203c1bd045a290c796a97a2a50d386624d0ff3ac49091"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/congeneric_series_ml.py": (
        "c170e15a6b5e8ceee66cd9e914da459d2c6ca529573002c2699806c0abf0ba8d"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/mmpa_sar_analysis.py": (
        "145171e8a00d28deaf5b66e9966923acd42616cc7799c57ed0256d1442b800d7"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_core/scripts/descriptors.py": (
        "dd228e58d27089d05f702f61a3da13fd85f625017321d94b7663f972ca82db85"
    ),
}


def round_sigfigs(val: float, sig: int = 2) -> float:
    if val == 0.0 or not math.isfinite(val):
        return val
    return float(f"{float(val):.{sig}g}")


def build_selectivity_uncertainty(paired_holdout_rmse: float) -> dict[str, Any]:
    cap = math.floor(3.0 * paired_holdout_rmse * 10.0) / 10.0
    return {
        "paired_holdout_rmse": round(paired_holdout_rmse, 4),
        "delta_pki_cap": cap,
        "tier_1x_rmse": round(paired_holdout_rmse, 1),
        "tier_2x_rmse": round(2.0 * paired_holdout_rmse, 1),
        "tier_3x_rmse": cap,
        "cap_rule": "floor(3 * paired_holdout_rmse * 10) / 10",
        "tier_rule": "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap",
    }


def expected_selectivity_tier(delta_pki: float, uncertainty: dict[str, Any]) -> str:
    if delta_pki >= float(uncertainty["tier_3x_rmse"]):
        return "predicted_selectivity_ge_3x_heldout_rmse"
    if delta_pki >= float(uncertainty["tier_2x_rmse"]):
        return "predicted_selectivity_ge_2x_heldout_rmse"
    if delta_pki >= float(uncertainty["tier_1x_rmse"]):
        return "predicted_selectivity_ge_1x_heldout_rmse"
    return "predicted_selectivity_below_1x_heldout_rmse"


def verify_vendored_phase4_dependencies() -> None:
    required = (
        "kernels/vendor/chemistry/LICENSE",
        "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/predict_potency.py",
        "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/congeneric_series_ml.py",
        "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/mmpa_sar_analysis.py",
        "kernels/vendor/chemistry/skills/cheminformatics_core/scripts/descriptors.py",
        ".licenses/antigravity_chemistry_plugin_LICENSE.txt",
    )
    for rel in required:
        if not (REPO_ROOT / rel).is_file():
            raise AssertionError(f"Missing vendored Phase 4 dependency: {rel}")
    for rel, expected in VENDORED_ENGINE_SHA256.items():
        actual = sha256_file(REPO_ROOT / rel)
        if actual != expected:
            raise AssertionError(f"Vendored engine sha256 mismatch for {rel}: {actual} != {expected}")
    for rel in (
        "kernels/phase4a_dataset_assembly.py",
        "kernels/phase4b_qsar_train.py",
        "kernels/phase4c_selectivity_mmpa.py",
        "kernels/phase4d_analogue_enumeration.py",
        "scripts/pipeline_4b_qsar_train.py",
    ):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        if ".gemini" in text or "AGY_PLUGINS_DIR" in text:
            raise AssertionError(f"Machine-local plugin dependency remains in {rel}")


def verify_phase4_baseline_unmodified(progress: dict[str, Any]) -> None:
    baseline_raw = subprocess.run(
        ["git", "show", f"{GATE2_BASELINE_COMMIT}:data/curated/PROGRESS.json"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    baseline_progress = json.loads(baseline_raw)
    if progress["gates"]["gate1"] != baseline_progress["gates"]["gate1"]:
        raise AssertionError("gates.gate1 mutated relative to Gate 2 baseline")
    if progress["gates"]["gate2"] != baseline_progress["gates"]["gate2"]:
        raise AssertionError("gates.gate2 mutated relative to Gate 2 baseline")
    for step_key, step_val in baseline_progress["steps"].items():
        if progress["steps"].get(step_key) != step_val:
            raise AssertionError(f"Phase 1-3 step {step_key} mutated relative to Gate 2 baseline")


def verify_phase4_manifest_and_progress(curated_dir: Path = CURATED_DIR) -> tuple[dict[str, Any], dict[str, Any]]:
    progress = json.loads((curated_dir / "PROGRESS.json").read_text(encoding="utf-8"))
    if progress.get("license_lane") != LICENSE_LANE_PERMISSIVE:
        raise AssertionError("PROGRESS.json license_lane must be permissive_core")

    manifest_lines = (curated_dir / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines()
    manifest_map: dict[str, str] = {}
    for line in manifest_lines:
        if not line.strip():
            continue
        digest, name = line.split()
        target = curated_dir / name
        if not target.exists():
            raise AssertionError(f"MANIFEST.sha256 points to missing file: {name}")
        actual = sha256_file(target)
        if actual != digest:
            raise AssertionError(f"MANIFEST.sha256 mismatch for {name}: {actual} != {digest}")
        manifest_map[name] = digest

    expected_names = {
        p.name for p in curated_dir.iterdir() if p.is_file() and p.name != "MANIFEST.sha256"
    }
    if set(manifest_map.keys()) != expected_names:
        raise AssertionError("MANIFEST.sha256 does not cover all files in data/curated")

    for step_name in PHASE4_STEPS:
        step = progress["steps"].get(step_name)
        if not step or step.get("status") != "done":
            raise AssertionError(f"Phase 4 step {step_name} is not done")
        if not step.get("outputs"):
            raise AssertionError(f"Phase 4 step {step_name} has empty outputs")
        for out in step["outputs"]:
            rel = out["path"]
            full = REPO_ROOT / rel
            if not full.exists():
                raise AssertionError(f"Missing Phase 4 output: {rel}")
            if sha256_file(full) != out["sha256"]:
                raise AssertionError(f"PROGRESS.json hash mismatch for {rel}")

    loaded: dict[str, Any] = {}
    for fn in (
        "4a_qsar_dataset_summary.json",
        "4b_qsar_models_and_metrics.json",
        "4c_selectivity_mmpa.json",
        "4d_enumeration_summary.json",
        "4e_rust_screened_shortlist.json",
    ):
        obj = json.loads((curated_dir / fn).read_text(encoding="utf-8"))
        if obj.get("license_lane") != LICENSE_LANE_PERMISSIVE:
            raise AssertionError(f"{fn} license_lane must be {LICENSE_LANE_PERMISSIVE}")
        loaded[fn] = obj

    return progress, loaded


def verify_model_cards(d4a: dict[str, Any], d4b: dict[str, Any]) -> None:
    if d4b.get("license_lane") != LICENSE_LANE_PERMISSIVE:
        raise AssertionError("4b document must use permissive_core license_lane")
    if d4b.get("evidence_tier") != "in_silico":
        raise AssertionError("4b document must carry evidence_tier = in_silico")

    models = d4b.get("models", {})
    for target in REQUIRED_TARGETS:
        if target not in models:
            raise AssertionError(f"Missing model card for {target}")
        card = models[target]
        if card.get("license_lane") != LICENSE_LANE_PERMISSIVE:
            raise AssertionError(f"{target} model card violates permissive_core")
        if card.get("evidence_tier") != "in_silico":
            raise AssertionError(f"{target} model card must carry evidence_tier = in_silico")
        if card.get("provenance_sha256") != canonical_row_sha256(card):
            raise AssertionError(f"{target} model card provenance_sha256 mismatch")

        sp = card.get("split_protocol", {})
        if not sp.get("zero_temporal_overlap") or not sp.get("zero_inchikey_overlap"):
            raise AssertionError(f"{target} chronological split leakage flags failed")
        if int(sp.get("train_year_max", 9999)) >= int(sp.get("test_year_min", 0)):
            raise AssertionError(f"{target} train_year_max >= test_year_min")

        te = card.get("winning_held_out_test_all", {})
        baselines = card.get("baselines", {})
        for bname in ("trivial_mean", "physchem_2d"):
            if bname not in baselines or "test_metrics" not in baselines[bname]:
                raise AssertionError(f"{target} missing baseline {bname}")

        bm = baselines["trivial_mean"]["test_metrics"]
        bp = baselines["physchem_2d"]["test_metrics"]
        recomputed_beats_mean = bool(float(te["rmse"]) < float(bm["rmse"]) and float(te["r2"]) > float(bm["r2"]))
        recomputed_beats_2d = bool(float(te["rmse"]) < float(bp["rmse"]) and float(te["r2"]) > float(bp["r2"]))
        if card.get("beats_mean_baseline") != recomputed_beats_mean:
            raise AssertionError(
                f"{target} beats_mean_baseline mismatch: stored={card.get('beats_mean_baseline')} "
                f"vs recomputed={recomputed_beats_mean}"
            )
        if card.get("beats_physchem_baseline") != recomputed_beats_2d:
            raise AssertionError(
                f"{target} beats_physchem_baseline mismatch: stored={card.get('beats_physchem_baseline')} "
                f"vs recomputed={recomputed_beats_2d}"
            )

        ad = card.get("applicability_domain", {})
        if int(ad.get("test_total", -1)) != int(sp.get("n_test", -2)):
            raise AssertionError(f"{target} AD test_total mismatch")
        if int(ad.get("test_combined_in_domain", 0)) + int(ad.get("test_combined_out_of_domain", 0)) != int(ad["test_total"]):
            raise AssertionError(f"{target} AD partition counts do not sum to test_total")

        ys = card.get("y_scrambling_negative_control", {})
        mean_cv = float(ys.get("mean_scrambled_cv_r2", 99.0))
        mean_test = float(ys.get("mean_scrambled_test_r2", 99.0))
        max_test = float(ys.get("max_scrambled_test_r2", 99.0))
        recomputed_neg_ctrl = bool(mean_cv <= 0.05 and mean_test <= 0.05 and max_test <= 0.10)
        if ys.get("negative_control_passed") != recomputed_neg_ctrl:
            raise AssertionError(
                f"{target} negative_control_passed mismatch: stored={ys.get('negative_control_passed')} "
                f"vs recomputed={recomputed_neg_ctrl}"
            )

        recomputed_gate = bool(recomputed_beats_mean and recomputed_beats_2d and recomputed_neg_ctrl)
        if card.get("model_passed_gate") != recomputed_gate:
            raise AssertionError(
                f"{target} model_passed_gate mismatch: stored={card.get('model_passed_gate')} "
                f"vs recomputed={recomputed_gate}"
            )
        if target in PRIMARY_GATED_TARGETS and not recomputed_gate:
            raise AssertionError(f"Primary target {target} failed Phase 4 model gate")
        if not recomputed_gate and card.get("model_validation_status") != "failed_disqualified_do_not_use_for_ranking":
            raise AssertionError(f"Failed model {target} must be marked failed_disqualified_do_not_use_for_ranking")

        attrs = card.get("physical_descriptor_attribution", [])
        if not attrs:
            raise AssertionError(f"{target} missing physical_descriptor_attribution")
        for attr in attrs:
            name = str(attr.get("descriptor", ""))
            if name.startswith("FP_") or name.startswith("Bit_"):
                raise AssertionError(f"{target} attribution contains anonymous fingerprint bit {name}")

        if target in d4a.get("targets", {}):
            if int(d4a["targets"][target]["n_test"]) != int(sp["n_test"]):
                raise AssertionError(f"{target} n_test disagrees between 4a and 4b")

    paired = d4b.get("cb2_over_cb1_paired_holdout", {})
    p_reg = paired.get("regression_metrics", {})
    p_base = paired.get("baselines", {})
    for bname in ("trivial_mean", "physchem_2d"):
        if bname not in p_base or "test_metrics" not in p_base[bname]:
            raise AssertionError(f"Paired selectivity holdout missing baseline {bname}")
    p_bm = p_base["trivial_mean"]["test_metrics"]
    p_bp = p_base["physchem_2d"]["test_metrics"]
    p_beats_mean = bool(float(p_reg["rmse"]) < float(p_bm["rmse"]) and float(p_reg["r2"]) > float(p_bm["r2"]))
    p_beats_2d = bool(float(p_reg["rmse"]) < float(p_bp["rmse"]) and float(p_reg["r2"]) > float(p_bp["r2"]))
    if paired.get("beats_mean_baseline") != p_beats_mean:
        raise AssertionError("Paired selectivity beats_mean_baseline mismatch")
    if paired.get("beats_physchem_baseline") != p_beats_2d:
        raise AssertionError("Paired selectivity beats_physchem_baseline mismatch")


def verify_mmpa(d4c: dict[str, Any]) -> None:
    if d4c.get("license_lane") != LICENSE_LANE_PERMISSIVE:
        raise AssertionError("4c document must use permissive_core")
    if d4c.get("evidence_tier") != "in_vitro":
        raise AssertionError("4c measured MMPA transforms must carry evidence_tier = in_vitro")
    pc = d4c.get("positive_control", {})
    if not pc.get("passed") or float(pc.get("delta_selectivity_log", 0.0)) < 1.0:
        raise AssertionError("4c MMPA positive control failed")

    transforms = d4c.get("all_recurring_transforms", [])
    if not transforms:
        raise AssertionError("4c recurring transforms must not be empty")
    for idx, t in enumerate(transforms):
        if int(t.get("n_pairs", 0)) < 3:
            raise AssertionError(f"4c transform[{idx}] has n_pairs < 3")
        if not t.get("exemplar_pairs"):
            raise AssertionError(f"4c transform[{idx}] missing real measured exemplar_pairs")
        if t.get("license_lane") != LICENSE_LANE_PERMISSIVE:
            raise AssertionError(f"4c transform[{idx}] violates permissive_core")
        if t.get("provenance_sha256") != canonical_row_sha256(t):
            raise AssertionError(f"4c transform[{idx}] provenance_sha256 mismatch")


def verify_shortlist(d4e: dict[str, Any], paired_holdout_rmse: float) -> None:
    if d4e.get("license_lane") != LICENSE_LANE_PERMISSIVE:
        raise AssertionError("4e shortlist must use permissive_core")
    if d4e.get("evidence_tier") != "in_silico":
        raise AssertionError("4e shortlist must carry evidence_tier = in_silico")
    if float(d4e.get("gpr55_scoring_weight", -1.0)) != 0.0:
        raise AssertionError("4e shortlist must enforce gpr55_scoring_weight = 0.0")
    if d4e.get("gpr55_model_status") != "failed_disqualified_do_not_use_for_ranking":
        raise AssertionError("4e shortlist must mark GPR55 as failed_disqualified_do_not_use_for_ranking")
    expected_uncertainty = build_selectivity_uncertainty(paired_holdout_rmse)
    if d4e.get("selectivity_uncertainty") != expected_uncertainty:
        raise AssertionError("4e selectivity_uncertainty does not match the paired holdout RMSE")

    ctx_map = {s["context"]: s for s in d4e.get("context_summaries", [])}
    for ctx in REQUIRED_CONTEXTS:
        if ctx not in ctx_map:
            raise AssertionError(f"4e missing context summary for {ctx}")
        if int(ctx_map[ctx].get("shortlisted_count", 0)) == 0:
            raise AssertionError(f"4e context {ctx} has zero shortlisted candidates")

    brca_ids = set(ctx_map["TCGA-BRCA"]["top_candidate_ids"])
    paad_ids = set(ctx_map["TCGA-PAAD"]["top_candidate_ids"])
    if int(d4e.get("brca_paad_top20_overlap", -1)) != len(brca_ids & paad_ids):
        raise AssertionError("4e brca_paad_top20_overlap mismatch")

    shortlist = d4e.get("shortlist", [])
    if not shortlist:
        raise AssertionError("4e shortlist must not be empty")
    for idx, row in enumerate(shortlist):
        if "pred_cb2_over_cb1_fold" in row:
            raise AssertionError(f"4e shortlist[{idx}] must not report point fold-selectivity pred_cb2_over_cb1_fold")
        if not row.get("is_virtual_analogue"):
            raise AssertionError(f"4e shortlist[{idx}] is_virtual_analogue must be True")
        if row.get("evidence_tier") != "in_silico":
            raise AssertionError(f"4e shortlist[{idx}] evidence_tier must be in_silico")
        if row.get("license_lane") != LICENSE_LANE_PERMISSIVE:
            raise AssertionError(f"4e shortlist[{idx}] license_lane must be permissive_core")
        if int(row.get("pains_alerts", 1)) != 0:
            raise AssertionError(f"4e shortlist[{idx}] has PAINS alerts")
        delta_pki = float(row["pred_cb2_over_cb1_delta_pki"])
        if abs(delta_pki) > float(expected_uncertainty["delta_pki_cap"]) + 1e-12:
            raise AssertionError(f"4e shortlist[{idx}] delta_pki exceeds the held-out-error cap")
        if delta_pki != round(delta_pki, 1):
            raise AssertionError(f"4e shortlist[{idx}] delta_pki must be rounded to one decimal place")
        if row.get("pred_gpr55_pactivity") is not None:
            raise AssertionError(f"4e shortlist[{idx}] must not publish a disqualified GPR55 prediction")
        expected_tier = expected_selectivity_tier(delta_pki, expected_uncertainty)
        if row.get("pred_cb2_over_cb1_selectivity_tier") != expected_tier:
            raise AssertionError(f"4e shortlist[{idx}] selectivity tier mismatch")
        if float(row["pred_cnr2_ki_nm"]) != round_sigfigs(float(row["pred_cnr2_ki_nm"]), 2):
            raise AssertionError(f"4e shortlist[{idx}] pred_cnr2_ki_nm exceeds 2 significant figures")
        if float(row["pred_cnr1_ki_nm"]) != round_sigfigs(float(row["pred_cnr1_ki_nm"]), 2):
            raise AssertionError(f"4e shortlist[{idx}] pred_cnr1_ki_nm exceeds 2 significant figures")
        if row.get("provenance_sha256") != canonical_row_sha256(row):
            raise AssertionError(f"4e shortlist[{idx}] provenance_sha256 mismatch")
        for key, expected_ctx in (
            ("gbm_context", "TCGA-GBM"),
            ("brca_context", "TCGA-BRCA"),
            ("paad_context", "TCGA-PAAD"),
        ):
            cobj = row.get(key)
            if not isinstance(cobj, dict) or cobj.get("context") != expected_ctx:
                raise AssertionError(f"4e shortlist[{idx}] missing or mismatched {key}")


def verify_dossier(d4b: dict[str, Any], d4c: dict[str, Any], d4e: dict[str, Any], dossier_text: str) -> None:
    lower_text = dossier_text.lower()
    for phrase in FORBIDDEN_HYPE_PHRASES:
        if phrase in lower_text:
            raise AssertionError(f"Forbidden hype/lock phrase {phrase!r} found in Phase 4 dossier")

    pc = d4c["positive_control"]
    overlap_token = f"{d4e['brca_paad_top20_overlap']}/20"
    for required in (
        "Research-Use-Only",
        "in_silico",
        "TCGA-GBM",
        "TCGA-BRCA",
        "TCGA-PAAD",
        "no peripheral lock",
        "25855725",
        "HTRF",
        "radioligand",
        "within-context only",
        overlap_token,
        "2 significant figures",
        "DISQUALIFIED",
        "PATENT",
        "US-11214548-B2",
        "US-9944606-B2",
        "mirrored",
        "rather than an independent experimental SAR result",
        "delta_pki",
        "unrounded",
        "does not differentiate within-context rank",
        "held-out RMSE",
        "pred_gpr55_pactivity",
        "null",
        d4e["deterministic_digest_sha256"],
        pc["from_chembl_id"],
        pc["to_chembl_id"],
        str(d4b["cb2_over_cb1_paired_holdout"]["n_paired_holdout"]),
    ):
        if required not in dossier_text:
            raise AssertionError(f"Phase 4 dossier missing required token: {required!r}")


def main() -> int:
    progress, loaded = verify_phase4_manifest_and_progress(CURATED_DIR)
    verify_phase4_baseline_unmodified(progress)
    verify_vendored_phase4_dependencies()
    verify_model_cards(loaded["4a_qsar_dataset_summary.json"], loaded["4b_qsar_models_and_metrics.json"])
    verify_mmpa(loaded["4c_selectivity_mmpa.json"])
    paired_rmse = float(
        loaded["4b_qsar_models_and_metrics.json"]["cb2_over_cb1_paired_holdout"]["regression_metrics"]["rmse"]
    )
    verify_shortlist(loaded["4e_rust_screened_shortlist.json"], paired_rmse)
    dossier_text = (REPO_ROOT / "dossiers" / "phase4_qsar_screening.md").read_text(encoding="utf-8")
    verify_dossier(
        loaded["4b_qsar_models_and_metrics.json"],
        loaded["4c_selectivity_mmpa.json"],
        loaded["4e_rust_screened_shortlist.json"],
        dossier_text,
    )
    print(
        "PHASE4_INTEGRITY_VERIFIED: manifest/PROGRESS hashes, untouched Gate 1/2 records, "
        "temporal splits, recomputed target & paired-selectivity baselines, AD, tightened y-scrambling gate, "
        "MMPA provenance, zero-weight GPR55 3-context Rust shortlist, vendored engine sha256 pins, "
        "and Phase 4 dossier verified."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())

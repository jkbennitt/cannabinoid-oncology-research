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
    "kernels/vendor/chemistry/LICENSE": (
        "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
    ),
    "kernels/vendor/chemistry/SKILL_LICENSES.md": (
        "59e7720129723ea6f21b1bacaaf81a99c868296c0e6bc31e3735d17634bbea29"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_core/scripts/descriptors.py": (
        "3bba8e0e62b65240717e1e7a22a5bf73801d5b1d106a8ae4cf608e09103cab3c"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_core/scripts/filter_catalogs.py": (
        "92d902214f9fcd23b16b2775e88f7cfd6405f52be9bb1bfa19918dd5ec042763"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_core/scripts/standardize_physiological_ionization.py": (
        "c6d1efe550d984c241c2199ecb721fdbfc9c2df8ecd178fe8ff877dcfa8861dc"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_core/scripts/synthetic_accessibility_scorer.py": (
        "bd9b4049af391fc2dfabd26f2f36d599ebe4c6fcd01ef73f6312d11565e10fa5"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/__init__.py": (
        "1a7fc9c820bc2189cc0cddabcf7e5a0ff04e9b6f497c94fa084118749510b28d"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/congeneric_series_ml.py": (
        "36305b4e3927a7de640684eb1ef9b67963d3a02ade90e2fd5ff99fbdc2550143"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/mmpa_sar_analysis.py": (
        "f3da74cd5dada46b8940e8ea6a3506dee9c6df8cfc5e2bfcfb55da4fb137bdd4"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/plot_archetypes.py": (
        "5cda26447661d818019b0d5da4c0c0fd27c55a05aae34906dc102840b5493c00"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/predict_potency.py": (
        "30a0fdcf70c55b1487c82827e7335c2f22f5c6c416501dd841e9b766d172d542"
    ),
    "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/scaffold_splitter.py": (
        "27af267d5a77ef043ac6345b50d5a6795d2463eb4f3a775f332886788fb2bbd4"
    ),
    "kernels/vendor/chemistry/skills/rdkit_general/scripts/compat.py": (
        "77908809ad85a57f66a7c2349f23849d231cec367b9f5db3e013bd63d40ad185"
    ),
    "kernels/vendor/chemistry/skills/rdkit_general/scripts/skill_paths.py": (
        "10099916b52dcffdef23574a2cac0fdeb231baba6c990d53dd874e3635e9d023"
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
        "kernels/vendor/VENDOR.md",
        "kernels/vendor/chemistry/LICENSE",
        "kernels/vendor/chemistry/SKILL_LICENSES.md",
        ".licenses/antigravity_chemistry_plugin_LICENSE.txt",
        *sorted(k for k in VENDORED_ENGINE_SHA256 if k.endswith(".py")),
    )
    for rel in required:
        if not (REPO_ROOT / rel).is_file():
            raise AssertionError(f"Missing vendored Phase 4 dependency: {rel}")

    vendor_py_rels = sorted(
        p.relative_to(REPO_ROOT).as_posix()
        for p in (REPO_ROOT / "kernels" / "vendor" / "chemistry" / "skills").rglob("*.py")
    )
    if len(vendor_py_rels) != 12:
        raise AssertionError(f"Expected 12 vendored Python files, found {len(vendor_py_rels)}")
    for rel in vendor_py_rels:
        if rel not in VENDORED_ENGINE_SHA256:
            raise AssertionError(f"Vendored Python file {rel} is not SHA-pinned in VENDORED_ENGINE_SHA256")
        if "Modified from upstream Chemistry plugin 1.0.2" not in (REPO_ROOT / rel).read_text(encoding="utf-8"):
            raise AssertionError(f"Vendored Python file {rel} missing Apache-2.0 §4(b) modification header")

    vendor_md = (REPO_ROOT / "kernels" / "vendor" / "VENDOR.md").read_text(encoding="utf-8")
    for token in ("community mirror", "THIRD-PARTY-NOTICES.md", "no named copyright holder", "SKILL_LICENSES.md"):
        if token not in vendor_md:
            raise AssertionError(f"kernels/vendor/VENDOR.md missing required attribution token: {token!r}")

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
        if "zero_temporal_overlap" in sp:
            raise AssertionError(f"{target} split_protocol must not overclaim zero_temporal_overlap")
        if sp.get("method") != "chronological_split_no_test_compound_leakage":
            raise AssertionError(f"{target} split_protocol method must be chronological_split_no_test_compound_leakage")
        if not sp.get("no_test_compound_leakage") or not sp.get("zero_inchikey_overlap"):
            raise AssertionError(f"{target} chronological split leakage flags failed")
        if int(sp.get("train_labels_with_post_cutoff_documents", -1)) < 0:
            raise AssertionError(f"{target} missing train_labels_with_post_cutoff_documents count")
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
            t4a = d4a["targets"][target]
            if "zero_temporal_overlap" in t4a or not t4a.get("no_test_compound_leakage"):
                raise AssertionError(f"{target} 4a summary split flags inaccurate")
            if int(t4a["n_test"]) != int(sp["n_test"]):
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


def recompute_context_scores(row: dict[str, Any], uncertainty: dict[str, Any]) -> tuple[float, float, float]:
    def clamp01(x: float) -> float:
        return min(max(float(x), 0.0), 1.0)

    def round4(x: float) -> float:
        return math.floor(float(x) * 10000.0 + 0.5) / 10000.0

    sim = clamp01(0.6 * float(row["morgan_tanimoto_max"]) + 0.4 * float(row["pharmacophore_tanimoto_max"]))
    sa_norm = clamp01((5.0 - float(row["sa_score"])) / 3.0)
    prec = (
        1.0
        if (
            bool(row.get("parent_has_pubchem_vendors"))
            or int(row.get("parent_ord_hits", 0)) > 0
            or int(row.get("parent_patent_hits", 0)) > 0
        )
        else 0.0
    )
    sa_prec = 0.75 * sa_norm + 0.25 * prec
    sel_norm = clamp01(float(row["pred_cb2_over_cb1_delta_pki"]) / float(uncertainty["delta_pki_cap"]))
    pot = clamp01((float(row["pred_cnr2_pki"]) - 6.0) / 4.0)
    cns_mpo = float(row["cns_mpo"])
    tpsa = float(row["tpsa"])
    mpo_norm = clamp01(cns_mpo / 6.0)
    periph_norm = clamp01(0.5 * (1.0 - cns_mpo / 6.0) + 0.5 * ((tpsa - 60.0) / 70.0))

    gbm = (
        round4(0.30 * pot + 0.25 * sel_norm + 0.20 * mpo_norm + 0.15 * sim + 0.10 * sa_prec)
        if row["gbm_context"]["eligible"]
        else 0.0
    )
    brca = (
        round4(0.30 * pot + 0.30 * sel_norm + 0.15 * periph_norm + 0.15 * sim + 0.10 * sa_prec)
        if row["brca_context"]["eligible"]
        else 0.0
    )
    paad = (
        round4(0.35 * pot + 0.25 * sel_norm + 0.20 * periph_norm + 0.10 * sim + 0.10 * sa_prec)
        if row["paad_context"]["eligible"]
        else 0.0
    )
    return gbm, brca, paad


def verify_shortlist(
    d4e: dict[str, Any],
    paired_holdout_rmse: float,
    curated_dir: Path = CURATED_DIR,
) -> None:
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

    expected_4d_pq_sha = sha256_file(curated_dir / "4d_enumerated_analogues.parquet")
    expected_4d_sum_sha = sha256_file(curated_dir / "4d_enumeration_summary.json")
    if d4e.get("input_4d_parquet_sha256") != expected_4d_pq_sha:
        raise AssertionError("4e input_4d_parquet_sha256 does not match 4d_enumerated_analogues.parquet")
    if d4e.get("input_4d_summary_sha256") != expected_4d_sum_sha:
        raise AssertionError("4e input_4d_summary_sha256 does not match 4d_enumeration_summary.json")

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
        if "pred_cb2_over_cb1_delta_pki_unrounded" not in row:
            raise AssertionError(f"4e shortlist[{idx}] missing pred_cb2_over_cb1_delta_pki_unrounded")
        raw_delta_pki = float(row["pred_cb2_over_cb1_delta_pki_unrounded"])
        if not math.isfinite(raw_delta_pki) or abs(raw_delta_pki) > float(expected_uncertainty["delta_pki_cap"]) + 1e-12:
            raise AssertionError(f"4e shortlist[{idx}] unrounded delta_pki exceeds the held-out-error cap")
        delta_pki = float(row["pred_cb2_over_cb1_delta_pki"])
        if abs(delta_pki) > float(expected_uncertainty["delta_pki_cap"]) + 1e-12:
            raise AssertionError(f"4e shortlist[{idx}] delta_pki exceeds the held-out-error cap")
        if delta_pki != round(delta_pki, 1):
            raise AssertionError(f"4e shortlist[{idx}] delta_pki must be rounded to one decimal place")
        if abs(delta_pki - raw_delta_pki) > 0.05 + 1e-9:
            raise AssertionError(f"4e shortlist[{idx}] display delta_pki diverges from unrounded value")
        if row.get("pred_gpr55_pactivity") is not None:
            raise AssertionError(f"4e shortlist[{idx}] must not publish a disqualified GPR55 prediction")
        expected_tier = expected_selectivity_tier(raw_delta_pki, expected_uncertainty)
        if row.get("pred_cb2_over_cb1_selectivity_tier") != expected_tier:
            raise AssertionError(f"4e shortlist[{idx}] selectivity tier mismatch")
        re_gbm, re_brca, re_paad = recompute_context_scores(row, expected_uncertainty)
        for ctx_key, expected_score in (
            ("gbm_context", re_gbm),
            ("brca_context", re_brca),
            ("paad_context", re_paad),
        ):
            got_score = float(row[ctx_key]["composite_score"])
            if not math.isclose(got_score, expected_score, rel_tol=1e-12, abs_tol=1e-12):
                raise AssertionError(
                    f"4e shortlist[{idx}] {ctx_key} composite_score {got_score} != recomputed {expected_score}"
                )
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
    for phrase in FORBIDDEN_HYPE_PHRASES + ("zero temporal overlap", "cannot change shortlist membership"):
        if phrase in lower_text:
            raise AssertionError(f"Forbidden hype/overclaim phrase {phrase!r} found in Phase 4 dossier")

    pc = d4c["positive_control"]
    overlap_token = f"{d4e['brca_paad_top20_overlap']}/20"
    for required in (
        "Research-Use-Only",
        "in_silico",
        "TCGA-GBM",
        "TCGA-BRCA",
        "TCGA-PAAD",
        "no peripheral lock",
        "no test-compound leakage",
        "earliest document year",
        "train + test",
        "applicability-domain reference",
        "cannot change eligibility",
        "pred_cb2_over_cb1_delta_pki_unrounded",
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
        d4e["input_4d_parquet_sha256"],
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

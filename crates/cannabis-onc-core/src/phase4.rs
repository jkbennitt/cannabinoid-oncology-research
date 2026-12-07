use crate::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, is_close, py_round, sha256_file,
};
use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::fs;
use std::path::Path;
use std::process::Command;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Phase4Config {
    pub schema_version: String,
    pub gate2_baseline_commit: String,
    pub phase4_steps: Vec<String>,
    pub required_targets: Vec<String>,
    pub primary_gated_targets: Vec<String>,
    pub required_contexts: Vec<String>,
    pub forbidden_hype_phrases: Vec<String>,
    pub required_non_py_dependencies: Vec<String>,
    pub vendored_engine_sha256: BTreeMap<String, String>,
}

pub fn load_phase4_config(repo_root: &Path) -> Result<Phase4Config> {
    let path = repo_root
        .join("data")
        .join("config")
        .join("phase4_vendored_pins.json");
    let text = fs::read_to_string(&path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("failed to parse {}", path.display()))
}

pub fn round_sigfigs(val: f64, sig: i32) -> f64 {
    if val == 0.0 || !val.is_finite() {
        return val;
    }
    let exp = val.abs().log10().floor() as i32;
    let ndigits = sig - 1 - exp;
    py_round(val, ndigits)
}

pub fn build_selectivity_uncertainty(paired_holdout_rmse: f64) -> Value {
    let cap = (3.0 * paired_holdout_rmse * 10.0).floor() / 10.0;
    json!({
        "paired_holdout_rmse": py_round(paired_holdout_rmse, 4),
        "delta_pki_cap": cap,
        "tier_1x_rmse": py_round(paired_holdout_rmse, 1),
        "tier_2x_rmse": py_round(2.0 * paired_holdout_rmse, 1),
        "tier_3x_rmse": cap,
        "cap_rule": "floor(3 * paired_holdout_rmse * 10) / 10",
        "tier_rule": "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap",
    })
}

pub fn expected_selectivity_tier(delta_pki: f64, uncertainty: &Value) -> &'static str {
    let t3 = uncertainty["tier_3x_rmse"].as_f64().unwrap();
    let t2 = uncertainty["tier_2x_rmse"].as_f64().unwrap();
    let t1 = uncertainty["tier_1x_rmse"].as_f64().unwrap();
    if delta_pki >= t3 {
        "predicted_selectivity_ge_3x_heldout_rmse"
    } else if delta_pki >= t2 {
        "predicted_selectivity_ge_2x_heldout_rmse"
    } else if delta_pki >= t1 {
        "predicted_selectivity_ge_1x_heldout_rmse"
    } else {
        "predicted_selectivity_below_1x_heldout_rmse"
    }
}

fn collect_py_files(dir: &Path, repo_root: &Path, out: &mut Vec<String>) -> Result<()> {
    if !dir.exists() {
        return Ok(());
    }
    let mut entries: Vec<_> = fs::read_dir(dir)?
        .filter_map(|e| e.ok().map(|x| x.path()))
        .collect();
    entries.sort();
    for p in entries {
        if p.is_dir() {
            collect_py_files(&p, repo_root, out)?;
        } else if p.extension().and_then(|s| s.to_str()) == Some("py") {
            let rel = p
                .strip_prefix(repo_root)
                .unwrap_or(&p)
                .to_string_lossy()
                .replace('\\', "/");
            out.push(rel);
        }
    }
    Ok(())
}

pub fn verify_vendored_phase4_dependencies(repo_root: &Path) -> Result<()> {
    let config = load_phase4_config(repo_root)?;
    for rel in &config.required_non_py_dependencies {
        if !repo_root.join(rel).is_file() {
            bail!("Missing vendored Phase 4 dependency: {rel}");
        }
    }
    for rel in config
        .vendored_engine_sha256
        .keys()
        .filter(|k| k.ends_with(".py"))
    {
        if !repo_root.join(rel).is_file() {
            bail!("Missing vendored Phase 4 dependency: {rel}");
        }
    }

    let mut vendor_py_rels = Vec::new();
    collect_py_files(
        &repo_root
            .join("kernels")
            .join("vendor")
            .join("chemistry")
            .join("skills"),
        repo_root,
        &mut vendor_py_rels,
    )?;
    vendor_py_rels.sort();
    if vendor_py_rels.len() != 12 {
        bail!(
            "Expected 12 vendored Python files, found {}",
            vendor_py_rels.len()
        );
    }
    for rel in &vendor_py_rels {
        if !config.vendored_engine_sha256.contains_key(rel) {
            bail!("Vendored Python file {rel} is not SHA-pinned in vendored_engine_sha256");
        }
        let content = fs::read_to_string(repo_root.join(rel))?;
        if !content.contains("Modified from upstream Chemistry plugin 1.0.2") {
            bail!("Vendored Python file {rel} missing Apache-2.0 §4(b) modification header");
        }
    }

    let vendor_md =
        fs::read_to_string(repo_root.join("kernels").join("vendor").join("VENDOR.md"))?;
    for token in [
        "community mirror",
        "THIRD-PARTY-NOTICES.md",
        "no named copyright holder",
        "SKILL_LICENSES.md",
    ] {
        if !vendor_md.contains(token) {
            bail!("kernels/vendor/VENDOR.md missing required attribution token: {token:?}");
        }
    }

    for (rel, expected) in &config.vendored_engine_sha256 {
        let actual = sha256_file(&repo_root.join(rel))?;
        if &actual != expected {
            bail!("Vendored engine sha256 mismatch for {rel}: {actual} != {expected}");
        }
    }

    for rel in [
        "kernels/phase4a_dataset_assembly.py",
        "kernels/phase4b_qsar_train.py",
        "kernels/phase4c_selectivity_mmpa.py",
        "kernels/phase4d_analogue_enumeration.py",
    ] {
        let text = fs::read_to_string(repo_root.join(rel))?;
        if text.contains(".gemini") || text.contains("AGY_PLUGINS_DIR") {
            bail!("Machine-local plugin dependency remains in {rel}");
        }
    }
    let legacy_4b = repo_root.join("scripts").join("pipeline_4b_qsar_train.py");
    if legacy_4b.exists() {
        let text = fs::read_to_string(&legacy_4b)?;
        if text.contains(".gemini") || text.contains("AGY_PLUGINS_DIR") {
            bail!("Machine-local plugin dependency remains in scripts/pipeline_4b_qsar_train.py");
        }
    }

    Ok(())
}

pub fn verify_phase4_baseline_unmodified(repo_root: &Path, progress: &Value) -> Result<()> {
    let config = load_phase4_config(repo_root)?;
    let spec = format!("{}:data/curated/PROGRESS.json", config.gate2_baseline_commit);
    let out = Command::new("git")
        .args(["show", &spec])
        .current_dir(repo_root)
        .output()
        .context("failed to run git show for Gate 2 baseline PROGRESS.json")?;
    if !out.status.success() {
        bail!(
            "git show {spec} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    let baseline_progress: Value = serde_json::from_slice(&out.stdout)?;
    if progress["gates"]["gate1"] != baseline_progress["gates"]["gate1"] {
        bail!("gates.gate1 mutated relative to Gate 2 baseline");
    }
    if progress["gates"]["gate2"] != baseline_progress["gates"]["gate2"] {
        bail!("gates.gate2 mutated relative to Gate 2 baseline");
    }
    for (step_key, step_val) in baseline_progress["steps"]
        .as_object()
        .context("baseline steps must be object")?
    {
        if progress["steps"].get(step_key) != Some(step_val) {
            bail!("Phase 1-3 step {step_key} mutated relative to Gate 2 baseline");
        }
    }
    Ok(())
}

fn read_json(path: &Path) -> Result<Value> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("failed to parse {}", path.display()))
}

pub fn verify_phase4_manifest_and_progress(
    repo_root: &Path,
    curated_dir: &Path,
) -> Result<(Value, BTreeMap<String, Value>)> {
    let config = load_phase4_config(repo_root)?;
    let progress = read_json(&curated_dir.join("PROGRESS.json"))?;
    if progress["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("PROGRESS.json license_lane must be permissive_core");
    }

    let manifest_lines = fs::read_to_string(curated_dir.join("MANIFEST.sha256"))?;
    let mut manifest_map: BTreeMap<String, String> = BTreeMap::new();
    for line in manifest_lines.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let digest = parts.next().context("bad manifest line")?;
        let name = parts.next().context("bad manifest name")?;
        let target = curated_dir.join(name);
        if !target.exists() {
            bail!("MANIFEST.sha256 points to missing file: {name}");
        }
        let actual = sha256_file(&target)?;
        if actual != digest {
            bail!("MANIFEST.sha256 mismatch for {name}: {actual} != {digest}");
        }
        manifest_map.insert(name.to_string(), digest.to_string());
    }

    let mut expected_names = BTreeSet::new();
    for entry in fs::read_dir(curated_dir)? {
        let p = entry?.path();
        if p.is_file()
            && let Some(name) = p.file_name().and_then(|s| s.to_str())
            && name != "MANIFEST.sha256"
        {
            expected_names.insert(name.to_string());
        }
    }
    if manifest_map.keys().cloned().collect::<BTreeSet<_>>() != expected_names {
        bail!("MANIFEST.sha256 does not cover all files in data/curated");
    }

    for step_name in &config.phase4_steps {
        let step = progress["steps"]
            .get(step_name)
            .with_context(|| format!("Phase 4 step {step_name} missing"))?;
        if step["status"].as_str() != Some("done") {
            bail!("Phase 4 step {step_name} is not done");
        }
        let outputs = step["outputs"]
            .as_array()
            .filter(|a| !a.is_empty())
            .with_context(|| format!("Phase 4 step {step_name} has empty outputs"))?;
        for out in outputs {
            let rel = out["path"].as_str().context("missing output path")?;
            let full = repo_root.join(rel);
            if !full.exists() {
                bail!("Missing Phase 4 output: {rel}");
            }
            let expected_sha = out["sha256"].as_str().context("missing output sha256")?;
            if sha256_file(&full)? != expected_sha {
                bail!("PROGRESS.json hash mismatch for {rel}");
            }
        }
    }

    let files = [
        "4a_qsar_dataset_summary.json",
        "4b_qsar_models_and_metrics.json",
        "4c_selectivity_mmpa.json",
        "4d_enumeration_summary.json",
        "4e_rust_screened_shortlist.json",
    ];
    let mut loaded = BTreeMap::new();
    for fn_name in files {
        let obj = read_json(&curated_dir.join(fn_name))?;
        if obj["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("{fn_name} license_lane must be {LICENSE_LANE_PERMISSIVE}");
        }
        loaded.insert(fn_name.to_string(), obj);
    }

    Ok((progress, loaded))
}

pub fn verify_model_cards(repo_root: &Path, d4a: &Value, d4b: &Value) -> Result<()> {
    let config = load_phase4_config(repo_root)?;
    if d4b["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("4b document must use permissive_core license_lane");
    }
    if d4b["evidence_tier"].as_str() != Some("in_silico") {
        bail!("4b document must carry evidence_tier = in_silico");
    }

    let models = d4b["models"]
        .as_object()
        .context("missing models object in 4b")?;
    for target in &config.required_targets {
        let card = models
            .get(target)
            .with_context(|| format!("Missing model card for {target}"))?;
        let card_obj = card.as_object().context("model card must be object")?;
        if card["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("{target} model card violates permissive_core");
        }
        if card["evidence_tier"].as_str() != Some("in_silico") {
            bail!("{target} model card must carry evidence_tier = in_silico");
        }
        if card["provenance_sha256"].as_str() != Some(canonical_row_sha256(card_obj).as_str()) {
            bail!("{target} model card provenance_sha256 mismatch");
        }

        let sp = card["split_protocol"]
            .as_object()
            .context("missing split_protocol")?;
        if sp.contains_key("zero_temporal_overlap") {
            bail!("{target} split_protocol must not overclaim zero_temporal_overlap");
        }
        if sp.get("method").and_then(|v| v.as_str())
            != Some("chronological_split_no_test_compound_leakage")
        {
            bail!(
                "{target} split_protocol method must be chronological_split_no_test_compound_leakage"
            );
        }
        if !sp
            .get("no_test_compound_leakage")
            .and_then(|v| v.as_bool())
            .unwrap_or(false)
            || !sp
                .get("zero_inchikey_overlap")
                .and_then(|v| v.as_bool())
                .unwrap_or(false)
        {
            bail!("{target} chronological split leakage flags failed");
        }
        if sp
            .get("train_labels_with_post_cutoff_documents")
            .and_then(|v| v.as_i64())
            .unwrap_or(-1)
            < 0
        {
            bail!("{target} missing train_labels_with_post_cutoff_documents count");
        }
        let train_max = sp
            .get("train_year_max")
            .and_then(|v| v.as_i64())
            .unwrap_or(9999);
        let test_min = sp
            .get("test_year_min")
            .and_then(|v| v.as_i64())
            .unwrap_or(0);
        if train_max >= test_min {
            bail!("{target} train_year_max >= test_year_min");
        }

        let te = &card["winning_held_out_test_all"];
        let baselines = card["baselines"]
            .as_object()
            .context("missing baselines")?;
        for bname in ["trivial_mean", "physchem_2d"] {
            let b = baselines
                .get(bname)
                .with_context(|| format!("{target} missing baseline {bname}"))?;
            if b.get("test_metrics").is_none() {
                bail!("{target} missing baseline {bname} test_metrics");
            }
        }
        let bm = &baselines["trivial_mean"]["test_metrics"];
        let bp = &baselines["physchem_2d"]["test_metrics"];
        let te_rmse = te["rmse"].as_f64().unwrap();
        let te_r2 = te["r2"].as_f64().unwrap();
        let recomputed_beats_mean =
            te_rmse < bm["rmse"].as_f64().unwrap() && te_r2 > bm["r2"].as_f64().unwrap();
        let recomputed_beats_2d =
            te_rmse < bp["rmse"].as_f64().unwrap() && te_r2 > bp["r2"].as_f64().unwrap();
        if card["beats_mean_baseline"].as_bool() != Some(recomputed_beats_mean) {
            bail!(
                "{target} beats_mean_baseline mismatch: stored={} vs recomputed={recomputed_beats_mean}",
                card["beats_mean_baseline"]
            );
        }
        if card["beats_physchem_baseline"].as_bool() != Some(recomputed_beats_2d) {
            bail!(
                "{target} beats_physchem_baseline mismatch: stored={} vs recomputed={recomputed_beats_2d}",
                card["beats_physchem_baseline"]
            );
        }

        let ad = &card["applicability_domain"];
        let ad_total = ad["test_total"].as_i64().unwrap_or(-1);
        let sp_n_test = sp.get("n_test").and_then(|v| v.as_i64()).unwrap_or(-2);
        if ad_total != sp_n_test {
            bail!("{target} AD test_total mismatch");
        }
        let in_dom = ad["test_combined_in_domain"].as_i64().unwrap_or(0);
        let out_dom = ad["test_combined_out_of_domain"].as_i64().unwrap_or(0);
        if in_dom + out_dom != ad_total {
            bail!("{target} AD partition counts do not sum to test_total");
        }

        let ys = &card["y_scrambling_negative_control"];
        let mean_cv = ys["mean_scrambled_cv_r2"].as_f64().unwrap_or(99.0);
        let mean_test = ys["mean_scrambled_test_r2"].as_f64().unwrap_or(99.0);
        let max_test = ys["max_scrambled_test_r2"].as_f64().unwrap_or(99.0);
        let recomputed_neg_ctrl = mean_cv <= 0.05 && mean_test <= 0.05 && max_test <= 0.10;
        if ys["negative_control_passed"].as_bool() != Some(recomputed_neg_ctrl) {
            bail!(
                "{target} negative_control_passed mismatch: stored={} vs recomputed={recomputed_neg_ctrl}",
                ys["negative_control_passed"]
            );
        }

        let recomputed_gate = recomputed_beats_mean && recomputed_beats_2d && recomputed_neg_ctrl;
        if card["model_passed_gate"].as_bool() != Some(recomputed_gate) {
            bail!(
                "{target} model_passed_gate mismatch: stored={} vs recomputed={recomputed_gate}",
                card["model_passed_gate"]
            );
        }
        if config.primary_gated_targets.contains(target) && !recomputed_gate {
            bail!("Primary target {target} failed Phase 4 model gate");
        }
        if !recomputed_gate
            && card["model_validation_status"].as_str()
                != Some("failed_disqualified_do_not_use_for_ranking")
        {
            bail!("Failed model {target} must be marked failed_disqualified_do_not_use_for_ranking");
        }

        let attrs = card["physical_descriptor_attribution"]
            .as_array()
            .filter(|a| !a.is_empty())
            .with_context(|| format!("{target} missing physical_descriptor_attribution"))?;
        for attr in attrs {
            let name = attr["descriptor"].as_str().unwrap_or("");
            if name.starts_with("FP_") || name.starts_with("Bit_") {
                bail!("{target} attribution contains anonymous fingerprint bit {name}");
            }
        }

        if let Some(t4a) = d4a["targets"].get(target) {
            let t4a_obj = t4a.as_object().unwrap();
            if t4a_obj.contains_key("zero_temporal_overlap")
                || !t4a["no_test_compound_leakage"].as_bool().unwrap_or(false)
            {
                bail!("{target} 4a summary split flags inaccurate");
            }
            if t4a["n_test"].as_i64() != Some(sp_n_test) {
                bail!("{target} n_test disagrees between 4a and 4b");
            }
        }
    }

    let paired = &d4b["cb2_over_cb1_paired_holdout"];
    let p_reg = &paired["regression_metrics"];
    let p_base = paired["baselines"]
        .as_object()
        .context("Paired selectivity holdout missing baselines")?;
    for bname in ["trivial_mean", "physchem_2d"] {
        let b = p_base
            .get(bname)
            .with_context(|| format!("Paired selectivity holdout missing baseline {bname}"))?;
        if b.get("test_metrics").is_none() {
            bail!("Paired selectivity holdout missing baseline {bname} test_metrics");
        }
    }
    let p_bm = &p_base["trivial_mean"]["test_metrics"];
    let p_bp = &p_base["physchem_2d"]["test_metrics"];
    let p_rmse = p_reg["rmse"].as_f64().unwrap();
    let p_r2 = p_reg["r2"].as_f64().unwrap();
    let p_beats_mean =
        p_rmse < p_bm["rmse"].as_f64().unwrap() && p_r2 > p_bm["r2"].as_f64().unwrap();
    let p_beats_2d =
        p_rmse < p_bp["rmse"].as_f64().unwrap() && p_r2 > p_bp["r2"].as_f64().unwrap();
    if paired["beats_mean_baseline"].as_bool() != Some(p_beats_mean) {
        bail!("Paired selectivity beats_mean_baseline mismatch");
    }
    if paired["beats_physchem_baseline"].as_bool() != Some(p_beats_2d) {
        bail!("Paired selectivity beats_physchem_baseline mismatch");
    }

    Ok(())
}

pub fn verify_mmpa(d4c: &Value) -> Result<()> {
    if d4c["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("4c document must use permissive_core");
    }
    if d4c["evidence_tier"].as_str() != Some("in_vitro") {
        bail!("4c measured MMPA transforms must carry evidence_tier = in_vitro");
    }
    let pc = &d4c["positive_control"];
    if !pc["passed"].as_bool().unwrap_or(false)
        || pc["delta_selectivity_log"].as_f64().unwrap_or(0.0) < 1.0
    {
        bail!("4c MMPA positive control failed");
    }
    let transforms = d4c["all_recurring_transforms"]
        .as_array()
        .filter(|a| !a.is_empty())
        .context("4c recurring transforms must not be empty")?;
    for (idx, t) in transforms.iter().enumerate() {
        let obj = t.as_object().unwrap();
        if t["n_pairs"].as_u64().unwrap_or(0) < 3 {
            bail!("4c transform[{idx}] has n_pairs < 3");
        }
        if t["exemplar_pairs"]
            .as_array()
            .is_none_or(|a| a.is_empty())
        {
            bail!("4c transform[{idx}] missing real measured exemplar_pairs");
        }
        if t["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("4c transform[{idx}] violates permissive_core");
        }
        if t["provenance_sha256"].as_str() != Some(canonical_row_sha256(obj).as_str()) {
            bail!("4c transform[{idx}] provenance_sha256 mismatch");
        }
    }
    Ok(())
}

pub fn recompute_context_scores(row: &Value, uncertainty: &Value) -> Result<(f64, f64, f64)> {
    let clamp01 = |x: f64| -> f64 { x.clamp(0.0, 1.0) };
    let round4 = |x: f64| -> f64 { (x * 10_000.0 + 0.5).floor() / 10_000.0 };

    let sim = clamp01(
        0.6 * row["morgan_tanimoto_max"].as_f64().unwrap()
            + 0.4 * row["pharmacophore_tanimoto_max"].as_f64().unwrap(),
    );
    let sa_norm = clamp01((5.0 - row["sa_score"].as_f64().unwrap()) / 3.0);
    let prec = if row["parent_has_pubchem_vendors"].as_bool().unwrap_or(false)
        || row["parent_ord_hits"].as_u64().unwrap_or(0) > 0
        || row["parent_patent_hits"].as_u64().unwrap_or(0) > 0
    {
        1.0
    } else {
        0.0
    };
    let sa_prec = 0.75 * sa_norm + 0.25 * prec;
    let sel_norm = clamp01(
        row["pred_cb2_over_cb1_delta_pki"].as_f64().unwrap()
            / uncertainty["delta_pki_cap"].as_f64().unwrap(),
    );
    let pot = clamp01((row["pred_cnr2_pki"].as_f64().unwrap() - 6.0) / 4.0);
    let cns_mpo = row["cns_mpo"].as_f64().unwrap();
    let tpsa = row["tpsa"].as_f64().unwrap();
    let mpo_norm = clamp01(cns_mpo / 6.0);
    let periph_norm = clamp01(0.5 * (1.0 - cns_mpo / 6.0) + 0.5 * ((tpsa - 60.0) / 70.0));

    let gbm = if row["gbm_context"]["eligible"].as_bool().unwrap_or(false) {
        round4(0.30 * pot + 0.25 * sel_norm + 0.20 * mpo_norm + 0.15 * sim + 0.10 * sa_prec)
    } else {
        0.0
    };
    let brca = if row["brca_context"]["eligible"].as_bool().unwrap_or(false) {
        round4(0.30 * pot + 0.30 * sel_norm + 0.15 * periph_norm + 0.15 * sim + 0.10 * sa_prec)
    } else {
        0.0
    };
    let paad = if row["paad_context"]["eligible"].as_bool().unwrap_or(false) {
        round4(0.35 * pot + 0.25 * sel_norm + 0.20 * periph_norm + 0.10 * sim + 0.10 * sa_prec)
    } else {
        0.0
    };
    Ok((gbm, brca, paad))
}

pub fn verify_shortlist(
    repo_root: &Path,
    d4e: &Value,
    paired_holdout_rmse: f64,
    curated_dir: &Path,
) -> Result<()> {
    let config = load_phase4_config(repo_root)?;
    if d4e["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("4e shortlist must use permissive_core");
    }
    if d4e["evidence_tier"].as_str() != Some("in_silico") {
        bail!("4e shortlist must carry evidence_tier = in_silico");
    }
    if d4e["gpr55_scoring_weight"].as_f64().unwrap_or(-1.0) != 0.0 {
        bail!("4e shortlist must enforce gpr55_scoring_weight = 0.0");
    }
    if d4e["gpr55_model_status"].as_str() != Some("failed_disqualified_do_not_use_for_ranking") {
        bail!("4e shortlist must mark GPR55 as failed_disqualified_do_not_use_for_ranking");
    }
    let expected_uncertainty = build_selectivity_uncertainty(paired_holdout_rmse);
    if d4e["selectivity_uncertainty"] != expected_uncertainty {
        bail!("4e selectivity_uncertainty does not match the paired holdout RMSE");
    }

    let expected_4d_pq_sha = sha256_file(&curated_dir.join("4d_enumerated_analogues.parquet"))?;
    let expected_4d_sum_sha = sha256_file(&curated_dir.join("4d_enumeration_summary.json"))?;
    if d4e["input_4d_parquet_sha256"].as_str() != Some(expected_4d_pq_sha.as_str()) {
        bail!("4e input_4d_parquet_sha256 does not match 4d_enumerated_analogues.parquet");
    }
    if d4e["input_4d_summary_sha256"].as_str() != Some(expected_4d_sum_sha.as_str()) {
        bail!("4e input_4d_summary_sha256 does not match 4d_enumeration_summary.json");
    }

    let mut ctx_map: BTreeMap<&str, &Value> = BTreeMap::new();
    for s in d4e["context_summaries"].as_array().unwrap() {
        ctx_map.insert(s["context"].as_str().unwrap(), s);
    }
    for ctx in &config.required_contexts {
        let s = ctx_map
            .get(ctx.as_str())
            .with_context(|| format!("4e missing context summary for {ctx}"))?;
        if s["shortlisted_count"].as_u64().unwrap_or(0) == 0 {
            bail!("4e context {ctx} has zero shortlisted candidates");
        }
    }
    let brca_ids: HashSet<&str> = ctx_map["TCGA-BRCA"]["top_candidate_ids"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    let paad_ids: HashSet<&str> = ctx_map["TCGA-PAAD"]["top_candidate_ids"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    let overlap = brca_ids.intersection(&paad_ids).count() as u64;
    if d4e["brca_paad_top20_overlap"].as_u64() != Some(overlap) {
        bail!("4e brca_paad_top20_overlap mismatch");
    }

    let cap = expected_uncertainty["delta_pki_cap"].as_f64().unwrap();
    let shortlist = d4e["shortlist"]
        .as_array()
        .filter(|a| !a.is_empty())
        .context("4e shortlist must not be empty")?;
    for (idx, row) in shortlist.iter().enumerate() {
        let obj = row.as_object().unwrap();
        if obj.contains_key("pred_cb2_over_cb1_fold") {
            bail!("4e shortlist[{idx}] must not report point fold-selectivity pred_cb2_over_cb1_fold");
        }
        if !row["is_virtual_analogue"].as_bool().unwrap_or(false) {
            bail!("4e shortlist[{idx}] is_virtual_analogue must be True");
        }
        if row["evidence_tier"].as_str() != Some("in_silico") {
            bail!("4e shortlist[{idx}] evidence_tier must be in_silico");
        }
        if row["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("4e shortlist[{idx}] license_lane must be permissive_core");
        }
        if row["pains_alerts"].as_u64().unwrap_or(1) != 0 {
            bail!("4e shortlist[{idx}] has PAINS alerts");
        }
        let raw_delta_pki = obj
            .get("pred_cb2_over_cb1_delta_pki_unrounded")
            .and_then(|v| v.as_f64())
            .with_context(|| format!("4e shortlist[{idx}] missing pred_cb2_over_cb1_delta_pki_unrounded"))?;
        if !raw_delta_pki.is_finite() || raw_delta_pki.abs() > cap + 1e-12 {
            bail!("4e shortlist[{idx}] unrounded delta_pki exceeds the held-out-error cap");
        }
        let delta_pki = row["pred_cb2_over_cb1_delta_pki"].as_f64().unwrap();
        if delta_pki.abs() > cap + 1e-12 {
            bail!("4e shortlist[{idx}] delta_pki exceeds the held-out-error cap");
        }
        if delta_pki != py_round(delta_pki, 1) {
            bail!("4e shortlist[{idx}] delta_pki must be rounded to one decimal place");
        }
        if (delta_pki - raw_delta_pki).abs() > 0.05 + 1e-9 {
            bail!("4e shortlist[{idx}] display delta_pki diverges from unrounded value");
        }
        if !row["pred_gpr55_pactivity"].is_null() {
            bail!("4e shortlist[{idx}] must not publish a disqualified GPR55 prediction");
        }
        let expected_tier = expected_selectivity_tier(raw_delta_pki, &expected_uncertainty);
        if row["pred_cb2_over_cb1_selectivity_tier"].as_str() != Some(expected_tier) {
            bail!("4e shortlist[{idx}] selectivity tier mismatch");
        }
        let (re_gbm, re_brca, re_paad) = recompute_context_scores(row, &expected_uncertainty)?;
        for (ctx_key, expected_score) in [
            ("gbm_context", re_gbm),
            ("brca_context", re_brca),
            ("paad_context", re_paad),
        ] {
            let got_score = row[ctx_key]["composite_score"].as_f64().unwrap();
            if !is_close(got_score, expected_score, 1e-12, 1e-12) {
                bail!(
                    "4e shortlist[{idx}] {ctx_key} composite_score {got_score} != recomputed {expected_score}"
                );
            }
        }
        let ki2 = row["pred_cnr2_ki_nm"].as_f64().unwrap();
        if ki2 != round_sigfigs(ki2, 2) {
            bail!("4e shortlist[{idx}] pred_cnr2_ki_nm exceeds 2 significant figures");
        }
        let ki1 = row["pred_cnr1_ki_nm"].as_f64().unwrap();
        if ki1 != round_sigfigs(ki1, 2) {
            bail!("4e shortlist[{idx}] pred_cnr1_ki_nm exceeds 2 significant figures");
        }
        if row["provenance_sha256"].as_str() != Some(canonical_row_sha256(obj).as_str()) {
            bail!("4e shortlist[{idx}] provenance_sha256 mismatch");
        }
        for (key, expected_ctx) in [
            ("gbm_context", "TCGA-GBM"),
            ("brca_context", "TCGA-BRCA"),
            ("paad_context", "TCGA-PAAD"),
        ] {
            let cobj = row[key].as_object().with_context(|| {
                format!("4e shortlist[{idx}] missing or mismatched {key}")
            })?;
            if cobj.get("context").and_then(|v| v.as_str()) != Some(expected_ctx) {
                bail!("4e shortlist[{idx}] missing or mismatched {key}");
            }
        }
    }

    Ok(())
}

pub fn verify_dossier(
    repo_root: &Path,
    d4b: &Value,
    d4c: &Value,
    d4e: &Value,
    dossier_text: &str,
) -> Result<()> {
    let config = load_phase4_config(repo_root)?;
    let lower_text = dossier_text.to_lowercase();
    for phrase in config
        .forbidden_hype_phrases
        .iter()
        .map(String::as_str)
        .chain(["zero temporal overlap", "cannot change shortlist membership"])
    {
        if lower_text.contains(phrase) {
            bail!("Forbidden hype/overclaim phrase {phrase:?} found in Phase 4 dossier");
        }
    }

    let pc = &d4c["positive_control"];
    let overlap_token = format!("{}/20", d4e["brca_paad_top20_overlap"].as_u64().unwrap());
    let n_paired = d4b["cb2_over_cb1_paired_holdout"]["n_paired_holdout"]
        .as_u64()
        .unwrap()
        .to_string();

    for required in [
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
        overlap_token.as_str(),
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
        d4e["input_4d_parquet_sha256"].as_str().unwrap(),
        d4e["deterministic_digest_sha256"].as_str().unwrap(),
        pc["from_chembl_id"].as_str().unwrap(),
        pc["to_chembl_id"].as_str().unwrap(),
        n_paired.as_str(),
    ] {
        if !dossier_text.contains(required) {
            bail!("Phase 4 dossier missing required token: {required:?}");
        }
    }

    Ok(())
}

pub fn verify_phase4_integrity(repo_root: &Path) -> Result<()> {
    let curated_dir = repo_root.join("data").join("curated");
    let (progress, loaded) = verify_phase4_manifest_and_progress(repo_root, &curated_dir)?;
    verify_phase4_baseline_unmodified(repo_root, &progress)?;
    verify_vendored_phase4_dependencies(repo_root)?;
    verify_model_cards(
        repo_root,
        &loaded["4a_qsar_dataset_summary.json"],
        &loaded["4b_qsar_models_and_metrics.json"],
    )?;
    verify_mmpa(&loaded["4c_selectivity_mmpa.json"])?;
    let paired_rmse = loaded["4b_qsar_models_and_metrics.json"]["cb2_over_cb1_paired_holdout"]
        ["regression_metrics"]["rmse"]
        .as_f64()
        .context("missing paired holdout rmse")?;
    verify_shortlist(
        repo_root,
        &loaded["4e_rust_screened_shortlist.json"],
        paired_rmse,
        &curated_dir,
    )?;
    let dossier_text =
        fs::read_to_string(repo_root.join("dossiers").join("phase4_qsar_screening.md"))?;
    verify_dossier(
        repo_root,
        &loaded["4b_qsar_models_and_metrics.json"],
        &loaded["4c_selectivity_mmpa.json"],
        &loaded["4e_rust_screened_shortlist.json"],
        &dossier_text,
    )?;
    Ok(())
}

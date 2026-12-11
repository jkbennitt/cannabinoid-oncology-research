use crate::gate1::verify_gate1_decision_record;
use crate::provenance::{sha256_file, utc_now_iso};
use anyhow::{Context, Result, bail};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use std::process::Command;

pub const PHASE3_STEPS: &[&str] = &[
    "3a_library_build",
    "3b_bioactivity_curation",
    "3c_admet_physchem",
    "3d_synthesis_precedents",
    "3e_msms_chemotyping",
    "3f_gate2_filter",
    "3g_gate2_dossier",
];

pub const PHASE4_STEPS: &[&str] = &[
    "4a_qsar_dataset_assembly",
    "4b_qsar_training",
    "4c_selectivity_mmpa",
    "4d_analogue_enumeration",
    "4e_rust_simd_screening",
    "4f_phase4_shortlist",
];

pub const PHASE5_STEPS: &[&str] = &[
    "5a_pocket_selectivity_map",
    "5b_docking_and_strain",
    "5c_boltz2_cofolding_plif",
    "5d_openmm_md_stability",
    "5e_3d_visualization",
    "5f_phase5_gate3_evidence_dossier",
];

pub const GATE3_STEPS: &[&str] = &[
    "g3a_cyp_efflux_predictions",
    "g3b_ici_interaction_evidence",
    "g3c_synthesis_attestations",
    "g3e_supplemental_md_stability",
    "g3d_gate3_decision_package",
];

pub const GATE1_BASELINE_COMMIT: &str = "7b0ab651c7400a9a2ec949a433bc34d2d7205e33";
pub const GATE2_BASELINE_COMMIT: &str = "c35fbc4bf9a56caa35f450bab2b25c3022a43510";
pub const GATE2_SOURCE_COMMIT: &str = "1e34ab1ec01640740e61f3663896f71d927a9970";
pub const PHASE4_BASELINE_COMMIT: &str = "f1b832105c1761ea13ed52d2982abd81456d6401";
pub const PHASE5_BASELINE_COMMIT: &str = "35ee9f311f5d45bad8724cbec035642d93d98bf0";

pub fn current_git_head(repo_root: &Path) -> String {
    match Command::new("git")
        .args(["rev-parse", "HEAD"])
        .current_dir(repo_root)
        .output()
    {
        Ok(out) if out.status.success() => {
            let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
            if s.is_empty() {
                GATE2_SOURCE_COMMIT.to_string()
            } else {
                s
            }
        }
        _ => GATE2_SOURCE_COMMIT.to_string(),
    }
}

pub fn write_manifest(curated_dir: &Path) -> Result<()> {
    let mut entries: Vec<_> = fs::read_dir(curated_dir)?
        .filter_map(|e| e.ok().map(|x| x.path()))
        .filter(|p| {
            p.is_file()
                && p.file_name()
                    .and_then(|s| s.to_str())
                    .is_some_and(|n| n != "MANIFEST.sha256")
        })
        .collect();
    entries.sort();
    let mut lines = Vec::with_capacity(entries.len());
    for p in entries {
        let name = p
            .file_name()
            .and_then(|s| s.to_str())
            .context("invalid filename")?;
        let digest = sha256_file(&p)?;
        lines.push(format!("{digest}  {name}"));
    }
    let body = if lines.is_empty() {
        String::new()
    } else {
        format!("{}\n", lines.join("\n"))
    };
    fs::write(curated_dir.join("MANIFEST.sha256"), body)?;
    Ok(())
}

pub fn load_progress(curated_dir: &Path) -> Result<Value> {
    let text = fs::read_to_string(curated_dir.join("PROGRESS.json"))?;
    serde_json::from_str(&text).context("failed to parse PROGRESS.json")
}

pub fn save_progress(progress: &mut Value, curated_dir: &Path) -> Result<()> {
    progress["updated_utc"] = json!(utc_now_iso());
    let rendered = format!("{}\n", serde_json::to_string_pretty(progress)?);
    fs::write(curated_dir.join("PROGRESS.json"), rendered)?;
    write_manifest(curated_dir)?;
    Ok(())
}

fn verify_manifest_and_step_outputs(repo_root: &Path, curated_dir: &Path, progress: &Value) -> Result<()> {
    let manifest_text = fs::read_to_string(curated_dir.join("MANIFEST.sha256"))?;
    let mut manifest_map: BTreeMap<String, String> = BTreeMap::new();
    for line in manifest_text.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let digest = parts.next().context("malformed MANIFEST.sha256 line")?;
        let name = parts.next().context("missing name in MANIFEST.sha256")?;
        let actual = sha256_file(&curated_dir.join(name))?;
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
    let manifest_keys: BTreeSet<String> = manifest_map.keys().cloned().collect();
    if manifest_keys != expected_names {
        let missing: Vec<_> = expected_names.difference(&manifest_keys).collect();
        let extra: Vec<_> = manifest_keys.difference(&expected_names).collect();
        bail!("MANIFEST.sha256 coverage mismatch: missing={missing:?}, extra={extra:?}");
    }

    for (step_name, step) in progress["steps"]
        .as_object()
        .context("PROGRESS.steps must be object")?
    {
        for output in step["outputs"]
            .as_array()
            .context("step outputs must be array")?
        {
            let rel_path = output["path"].as_str().context("missing output path")?;
            let full_path = repo_root.join(rel_path);
            if !full_path.exists() {
                bail!("Missing output for {step_name}: {rel_path}");
            }
            let actual = sha256_file(&full_path)?;
            let expected = output["sha256"].as_str().context("missing output sha256")?;
            if actual != expected {
                bail!("PROGRESS.json hash mismatch for {rel_path}");
            }
        }
    }
    Ok(())
}

fn load_baseline_progress(repo_root: &Path, commit: &str) -> Result<Value> {
    let spec = format!("{commit}:data/curated/PROGRESS.json");
    let out = Command::new("git")
        .args(["show", &spec])
        .current_dir(repo_root)
        .output()
        .with_context(|| format!("failed to execute git show {spec}"))?;
    if !out.status.success() {
        bail!(
            "git show {spec} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    serde_json::from_slice(&out.stdout).context("failed to parse baseline PROGRESS.json")
}

pub fn verify_phase3_checkpoint(repo_root: &Path, curated_dir: &Path) -> Result<()> {
    let progress = load_progress(curated_dir)?;
    let d2e_text = fs::read_to_string(curated_dir.join("2e_gate1_ranking_table.json"))?;
    let d2e: Value = serde_json::from_str(&d2e_text)?;
    let mirror_text =
        fs::read_to_string(repo_root.join("docs").join("gate_decisions").join("gate1.md"))?;
    verify_gate1_decision_record(&progress, &d2e, &mirror_text)?;

    let baseline = load_baseline_progress(repo_root, GATE1_BASELINE_COMMIT)?;
    if progress["gates"]["gate1"] != baseline["gates"]["gate1"] {
        bail!("gates.gate1 mutated relative to Gate 1 baseline commit");
    }
    for (step_key, step_val) in baseline["steps"]
        .as_object()
        .context("baseline steps must be object")?
    {
        if progress["steps"].get(step_key) != Some(step_val) {
            bail!("Phase 1-2 step {step_key} mutated relative to Gate 1 baseline");
        }
    }

    verify_manifest_and_step_outputs(repo_root, curated_dir, &progress)?;
    Ok(())
}

pub fn verify_phase4_checkpoint(repo_root: &Path, curated_dir: &Path) -> Result<()> {
    let progress = load_progress(curated_dir)?;
    let baseline = load_baseline_progress(repo_root, GATE2_BASELINE_COMMIT)?;
    if progress["gates"]["gate1"] != baseline["gates"]["gate1"] {
        bail!("gates.gate1 mutated relative to Gate 2 baseline commit");
    }
    if progress["gates"]["gate2"] != baseline["gates"]["gate2"] {
        bail!("gates.gate2 mutated relative to Gate 2 baseline commit");
    }
    for (step_key, step_val) in baseline["steps"]
        .as_object()
        .context("baseline steps must be object")?
    {
        if progress["steps"].get(step_key) != Some(step_val) {
            bail!("Phase 1-3 step {step_key} mutated relative to Gate 2 baseline");
        }
    }
    verify_manifest_and_step_outputs(repo_root, curated_dir, &progress)?;
    Ok(())
}

pub fn verify_pending_gate3_lock(gate3: &Value) -> Result<()> {
    if gate3.get("gate_id").and_then(|v| v.as_str()) != Some("gate3") {
        bail!("gates.gate3.gate_id must be 'gate3'");
    }
    if gate3.get("status").and_then(|v| v.as_str()) != Some("pending_maintainer_review") {
        bail!("gates.gate3.status must remain pending_maintainer_review until maintainer flips it");
    }
    if !gate3.get("recommended_pick").is_some_and(Value::is_null) {
        bail!("gates.gate3.recommended_pick must remain null before maintainer review");
    }
    if !gate3.get("decided_by").is_some_and(Value::is_null) {
        bail!("gates.gate3.decided_by must remain null before maintainer review");
    }
    if !gate3.get("decision_utc").is_some_and(Value::is_null) {
        bail!("gates.gate3.decision_utc must remain null before maintainer review");
    }
    Ok(())
}

pub fn verify_gate3_decision_lock(gate3: &Value) -> Result<()> {
    if gate3.get("gate_id").and_then(|v| v.as_str()) != Some("gate3") {
        bail!("gates.gate3.gate_id must be 'gate3'");
    }
    if gate3.get("status").and_then(|v| v.as_str()) != Some("passed_maintainer_approved") {
        bail!("gates.gate3.status must be 'passed_maintainer_approved'");
    }
    if gate3.get("decided_by").and_then(|v| v.as_str())
        != Some("jkbennitt (Jason Bennitt), maintainer")
    {
        bail!("gates.gate3.decided_by must name maintainer jkbennitt");
    }
    let decision_utc = gate3
        .get("decision_utc")
        .and_then(|v| v.as_str())
        .unwrap_or("");
    if decision_utc.is_empty() || !decision_utc.ends_with('Z') {
        bail!("gates.gate3.decision_utc must be a UTC ISO-8601 timestamp ending with Z");
    }
    let pick = gate3
        .get("recommended_pick")
        .and_then(Value::as_object)
        .context("gates.gate3.recommended_pick must be a structured object")?;
    if pick.get("cns_gbm").and_then(Value::as_str) != Some("vcan_05934") {
        bail!("gates.gate3.recommended_pick.cns_gbm must be 'vcan_05934'");
    }
    if pick.get("peripheral_paad_brca").and_then(Value::as_str) != Some("vcan_00845") {
        bail!("gates.gate3.recommended_pick.peripheral_paad_brca must be 'vcan_00845'");
    }
    if gate3["cns_track"]["gdc_project"].as_str() != Some("TCGA-GBM")
        || gate3["cns_track"]["lock"].as_str() != Some("hard")
        || gate3["cns_track"]["selected_lead"].as_str() != Some("vcan_05934")
    {
        bail!("gates.gate3.cns_track must lock TCGA-GBM lead vcan_05934");
    }
    if gate3["peripheral_track"]["disposition"].as_str() != Some("within_band_no_lock_carried_jointly")
        || gate3["peripheral_track"]["lock"].as_str() != Some("unlocked_by_maintainer_decision")
        || gate3["peripheral_track"]["selected_lead"].as_str() != Some("vcan_00845")
        || gate3["peripheral_track"]["carried_cohorts"] != json!(["TCGA-PAAD", "TCGA-BRCA"])
    {
        bail!("gates.gate3.peripheral_track must carry TCGA-PAAD and TCGA-BRCA jointly within band for vcan_00845");
    }
    let gpr55_w = gate3
        .get("gpr55_scoring_weight")
        .and_then(Value::as_f64)
        .context("gates.gate3.gpr55_scoring_weight missing")?;
    if (gpr55_w - 0.0).abs() > 1e-12 {
        bail!("gates.gate3.gpr55_scoring_weight must remain 0.0, got {gpr55_w}");
    }
    Ok(())
}

pub fn verify_phase5_checkpoint(repo_root: &Path, curated_dir: &Path) -> Result<()> {
    let progress = load_progress(curated_dir)?;
    let baseline = load_baseline_progress(repo_root, PHASE4_BASELINE_COMMIT)?;
    if progress["gates"]["gate1"] != baseline["gates"]["gate1"] {
        bail!("gates.gate1 mutated relative to Phase 4 baseline commit");
    }
    if progress["gates"]["gate2"] != baseline["gates"]["gate2"] {
        bail!("gates.gate2 mutated relative to Phase 4 baseline commit");
    }
    if let Some(g3) = progress["gates"].get("gate3") {
        verify_gate3_decision_lock(g3)?;
    }
    for (step_key, step_val) in baseline["steps"]
        .as_object()
        .context("baseline steps must be object")?
    {
        if progress["steps"].get(step_key) != Some(step_val) {
            bail!("Phase 1-4 step {step_key} mutated relative to Phase 4 baseline");
        }
    }
    verify_manifest_and_step_outputs(repo_root, curated_dir, &progress)?;
    Ok(())
}

pub fn verify_gate3_checkpoint(repo_root: &Path, curated_dir: &Path) -> Result<()> {
    let progress = load_progress(curated_dir)?;
    let baseline = load_baseline_progress(repo_root, PHASE5_BASELINE_COMMIT)?;
    if progress["gates"]["gate1"] != baseline["gates"]["gate1"] {
        bail!("gates.gate1 mutated relative to Phase 5 baseline commit");
    }
    if progress["gates"]["gate2"] != baseline["gates"]["gate2"] {
        bail!("gates.gate2 mutated relative to Phase 5 baseline commit");
    }
    if let Some(g3) = progress["gates"].get("gate3") {
        verify_gate3_decision_lock(g3)?;
    }
    for (step_key, step_val) in baseline["steps"]
        .as_object()
        .context("baseline steps must be object")?
    {
        if progress["steps"].get(step_key) != Some(step_val) {
            bail!("Phase 1-5 step {step_key} mutated relative to Phase 5 baseline");
        }
    }
    verify_manifest_and_step_outputs(repo_root, curated_dir, &progress)?;
    Ok(())
}

pub fn valid_steps_for_phase(phase: u8) -> Result<&'static [&'static str]> {
    match phase {
        3 => Ok(PHASE3_STEPS),
        4 => Ok(PHASE4_STEPS),
        5 => Ok(PHASE5_STEPS),
        6 => Ok(GATE3_STEPS),
        _ => bail!("unsupported checkpoint phase {phase}; expected 3, 4, 5, or 6"),
    }
}

pub fn init_phase(repo_root: &Path, curated_dir: &Path, phase: u8) -> Result<()> {
    let valid_steps = valid_steps_for_phase(phase)?;
    let mut progress = load_progress(curated_dir)?;
    let steps = progress["steps"]
        .as_object_mut()
        .context("PROGRESS.steps must be object")?;
    let mut changed = false;
    for step_name in valid_steps {
        if !steps.contains_key(*step_name) {
            steps.insert(
                (*step_name).to_string(),
                json!({"status": "pending", "outputs": []}),
            );
            changed = true;
        }
    }
    if changed {
        save_progress(&mut progress, curated_dir)?;
    } else {
        write_manifest(curated_dir)?;
    }
    verify_phase_checkpoint(repo_root, curated_dir, phase)?;
    Ok(())
}

pub fn start_step(repo_root: &Path, curated_dir: &Path, phase: u8, step_name: &str) -> Result<()> {
    let valid_steps = valid_steps_for_phase(phase)?;
    if !valid_steps.contains(&step_name) {
        bail!("Unknown Phase {phase} step: {step_name}");
    }
    let mut progress = load_progress(curated_dir)?;
    let existing_outputs = progress["steps"]
        .get(step_name)
        .and_then(|s| s.get("outputs"))
        .cloned()
        .unwrap_or_else(|| json!([]));
    progress["steps"][step_name] = json!({
        "status": "in_progress",
        "started_utc": utc_now_iso(),
        "outputs": existing_outputs,
    });
    save_progress(&mut progress, curated_dir)?;
    verify_phase_checkpoint(repo_root, curated_dir, phase)?;
    Ok(())
}

pub fn complete_step(
    repo_root: &Path,
    curated_dir: &Path,
    phase: u8,
    step_name: &str,
    outputs: &[String],
) -> Result<()> {
    let valid_steps = valid_steps_for_phase(phase)?;
    if !valid_steps.contains(&step_name) {
        bail!("Unknown Phase {phase} step: {step_name}");
    }
    if outputs.is_empty() {
        bail!("--outputs must list at least one output path");
    }
    let mut progress = load_progress(curated_dir)?;
    let mut entries = Vec::with_capacity(outputs.len());
    for rel_path in outputs {
        let full_path = repo_root.join(rel_path);
        if !full_path.exists() {
            bail!("Output file does not exist: {rel_path}");
        }
        entries.push(json!({
            "path": rel_path,
            "sha256": sha256_file(&full_path)?,
        }));
    }
    progress["steps"][step_name] = json!({
        "status": "done",
        "completed_utc": utc_now_iso(),
        "outputs": entries,
    });
    save_progress(&mut progress, curated_dir)?;
    verify_phase_checkpoint(repo_root, curated_dir, phase)?;
    Ok(())
}

pub fn verify_phase_checkpoint(repo_root: &Path, curated_dir: &Path, phase: u8) -> Result<()> {
    match phase {
        3 => verify_phase3_checkpoint(repo_root, curated_dir),
        4 => verify_phase4_checkpoint(repo_root, curated_dir),
        5 => verify_phase5_checkpoint(repo_root, curated_dir),
        6 => verify_gate3_checkpoint(repo_root, curated_dir),
        _ => bail!("unsupported checkpoint phase {phase}; expected 3, 4, 5, or 6"),
    }
}

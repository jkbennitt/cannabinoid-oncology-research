use crate::gate3::{
    Gate3ScoringConfig, render_gate3_decision_mirror, render_gate3_dossier, round4,
    score_gate3_from_inputs,
};
use crate::phase5_cofolding::compute_pdb_complex_plif;
use crate::phase5_md::{MdStabilityReport, evaluate_md_stability, recompute_md_digest};
use crate::phase5_verify::verify_immutable_record_vs_baseline;
use anyhow::{Context, Result, bail};
use cannabis_onc_core::LicenseLane;
use cannabis_onc_core::checkpoint::{
    PHASE5_BASELINE_COMMIT, verify_gate3_checkpoint, verify_gate3_decision_lock,
};
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, LICENSE_LANE_SHARE_ALIKE_CC_BY_SA, canonical_json_ascii,
    canonical_row_sha256, is_close, sha256_bytes, sha256_file,
};
use cannabis_onc_core::tabular;
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::Path;
use std::process::Command;

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3ToolPinsConfig {
    pub schema_version: String,
    pub gate3_steps: Vec<String>,
    pub phase5_baseline_commit: String,
    pub deterministic_seed: u64,
    pub y_scramble_seeds: Vec<u64>,
    pub pep723_python_pins: BTreeMap<String, String>,
    pub forbidden_clinical_or_hype_phrases: Vec<String>,
    pub required_license_files: Vec<String>,
    pub pinned_tools: BTreeMap<String, Value>,
}

fn load_json(path: &Path) -> Result<Value> {
    let raw = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    serde_json::from_str(&raw).with_context(|| format!("parsing {}", path.display()))
}

pub fn load_gate3_tool_pins(repo_root: &Path) -> Result<Gate3ToolPinsConfig> {
    let path = repo_root
        .join("data")
        .join("config")
        .join("gate3_tool_pins.json");
    let raw = fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))?;
    serde_json::from_str(&raw).with_context(|| format!("parsing {}", path.display()))
}

fn check_row_sha256(val: &Value, label: &str) -> Result<()> {
    let obj = val
        .as_object()
        .with_context(|| format!("{label} must be JSON object"))?;
    let rec = obj
        .get("provenance_sha256")
        .and_then(|v| v.as_str())
        .with_context(|| format!("{label} missing provenance_sha256"))?;
    let exp = canonical_row_sha256(obj);
    if rec != exp {
        bail!("{label} provenance_sha256 mismatch: {rec} != {exp}");
    }
    Ok(())
}

fn scan_forbidden_phrases(text: &str, label: &str, phrases: &[String]) -> Result<()> {
    let lower = text.to_ascii_lowercase();
    for phrase in phrases {
        if phrase.starts_with('/') && phrase.ends_with('/') {
            if text.contains(phrase.as_str()) {
                bail!("{label} contains machine-local path fragment '{phrase}'");
            }
        } else if lower.contains(&phrase.to_ascii_lowercase()) {
            bail!("{label} contains forbidden clinical/hype phrase '{phrase}'");
        }
    }
    Ok(())
}

fn validate_named_vendors(
    has_vendors: bool,
    named_count: usize,
    sample: &[Value],
    label: &str,
) -> Result<()> {
    for entry in sample {
        let s = entry
            .as_str()
            .with_context(|| format!("{label} non-string vendor_sample entry"))?;
        let trimmed = s.trim();
        if trimmed.eq_ignore_ascii_case("PubChem")
            || trimmed.eq_ignore_ascii_case("PubChem Compound")
            || trimmed.eq_ignore_ascii_case("ChemIDplus")
        {
            bail!("{label} contains non-vendor source name '{trimmed}' in vendor_sample");
        }
    }
    if has_vendors && (sample.is_empty() || named_count < sample.len()) {
        bail!(
            "{label} has_pubchem_vendors=true requires non-empty named vendor_sample and named_vendor_count >= sample.len()"
        );
    }
    if !has_vendors && (named_count > 0 || !sample.is_empty()) {
        bail!("{label} has_pubchem_vendors=false inconsistent with non-empty named vendors");
    }
    Ok(())
}

fn verify_licenses_pins_and_isolation(
    repo_root: &Path,
    pins: &Gate3ToolPinsConfig,
) -> Result<()> {
    let required_set: BTreeSet<&str> = pins
        .required_license_files
        .iter()
        .map(String::as_str)
        .collect();
    for rel in &pins.required_license_files {
        let p = repo_root.join(rel);
        if !p.is_file() {
            bail!("missing required Gate 3 license file: {rel}");
        }
        let sz = fs::metadata(&p)?.len();
        if sz < 80 {
            bail!("Gate 3 license file {rel} too small ({sz} bytes)");
        }
    }
    for (tool, info) in &pins.pinned_tools {
        let scope = info["license_scope"]
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("pinned_tools.{tool} missing license_scope"))?;
        let _ = scope;
        let _ver = info["version"]
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("pinned_tools.{tool} missing version"))?;
        let _lic = info["license"]
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("pinned_tools.{tool} missing license"))?;
        let files = info["license_files"]
            .as_array()
            .filter(|a| !a.is_empty())
            .with_context(|| format!("pinned_tools.{tool} missing license_files"))?;
        for f in files {
            let fs_rel = f
                .as_str()
                .with_context(|| format!("pinned_tools.{tool} non-string license_files entry"))?;
            if !required_set.contains(fs_rel) {
                bail!("pinned_tools.{tool} references {fs_rel} missing from required_license_files");
            }
        }
    }

    let scoring_raw = fs::read_to_string(
        repo_root
            .join("data")
            .join("config")
            .join("gate3_scoring_config.json"),
    )?;
    let scoring_cfg: Gate3ScoringConfig = serde_json::from_str(&scoring_raw)?;
    let w = &scoring_cfg.primary_weights;
    let w_sum = w.criterion_1_3d_binding
        + w.criterion_2a_cyp_efflux
        + w.criterion_2b_ici_safety
        + w.criterion_3_synthesizability;
    if !is_close(scoring_cfg.gpr55_scoring_weight, 0.0, 1e-12, 1e-12)
        || !is_close(scoring_cfg.within_band_points, 3.0, 1e-12, 1e-12)
        || !is_close(w_sum, 1.0, 1e-12, 1e-12)
        || !is_close(w.criterion_1_3d_binding, 0.40, 1e-12, 1e-12)
        || !is_close(w.criterion_2a_cyp_efflux, 0.20, 1e-12, 1e-12)
        || !is_close(w.criterion_2b_ici_safety, 0.15, 1e-12, 1e-12)
        || !is_close(w.criterion_3_synthesizability, 0.25, 1e-12, 1e-12)
    {
        bail!("gate3_scoring_config.json weights, gpr55_scoring_weight, or within_band_points tampered");
    }

    let cyp_py = repo_root.join("kernels").join("gate3_cyp_efflux_predictor.py");
    let route_py = repo_root.join("kernels").join("gate3_route_validator.py");
    let cyp_txt = fs::read_to_string(&cyp_py)?;
    let route_txt = fs::read_to_string(&route_py)?;

    for (pkg, ver) in &pins.pep723_python_pins {
        let pin = format!("\"{pkg}=={ver}\"");
        if !cyp_txt.contains(&pin) {
            bail!("gate3_cyp_efflux_predictor.py missing exact PEP 723 pin {pin}");
        }
        if pkg == "rdkit" && !route_txt.contains(&pin) {
            bail!("gate3_route_validator.py missing exact PEP 723 pin {pin}");
        }
    }

    for (name, txt) in [
        ("kernels/gate3_cyp_efflux_predictor.py", cyp_txt.as_str()),
        ("kernels/gate3_route_validator.py", route_txt.as_str()),
    ] {
        for forbidden in [
            "import openbabel",
            "from openbabel",
            "import meeko",
            "from meeko",
            "import pybel",
            "from pybel",
        ] {
            if txt.contains(forbidden) {
                bail!("{name} violates GPL/LGPL subprocess isolation ({forbidden})");
            }
        }
    }

    for rel in [
        "data/curated/g3a_cyp_efflux_predictions.json",
        "data/curated/g3b_ici_interaction_evidence.json",
        "data/curated/g3c_synthesis_availability_attestations.json",
        "data/curated/g3d_gate3_decision_package.json",
        "data/curated/g3e_supplemental_md_stability.json",
        "dossiers/gate3_oncology_safety_synthesizability.md",
        "docs/gate_decisions/gate3.md",
        "docs/GATE3_REGENERATION.md",
    ] {
        let raw = fs::read_to_string(repo_root.join(rel))
            .with_context(|| format!("reading {rel} for phrase scan"))?;
        scan_forbidden_phrases(&raw, rel, &pins.forbidden_clinical_or_hype_phrases)?;
    }
    Ok(())
}

fn verify_g3a_cyp_efflux(
    repo_root: &Path,
    curated: &Path,
    pins: &Gate3ToolPinsConfig,
    leads_5e: &BTreeMap<String, Value>,
) -> Result<()> {
    let g3a_path = curated.join("g3a_cyp_efflux_predictions.json");
    let g3a = load_json(&g3a_path)?;
    if g3a["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("g3a license_lane must be {LICENSE_LANE_PERMISSIVE}");
    }
    if g3a["training_data_license_lane"].as_str() != Some(LICENSE_LANE_SHARE_ALIKE_CC_BY_SA) {
        bail!("g3a training_data_license_lane must be {LICENSE_LANE_SHARE_ALIKE_CC_BY_SA}");
    }
    if g3a["training_parquet"].as_str()
        != Some("data/curated/g3a_cyp_efflux_training_datasets_cc_by_sa.parquet")
    {
        bail!("g3a training_parquet path must point to g3a_cyp_efflux_training_datasets_cc_by_sa.parquet");
    }
    if g3a["evidence_tier"].as_str() != Some("in_silico") {
        bail!("g3a evidence_tier must be in_silico");
    }
    let g3a_guard = g3a["scope_guardrail"]
        .as_str()
        .context("g3a missing scope_guardrail")?;
    if !g3a_guard.to_ascii_lowercase().contains("preclinical") {
        bail!("g3a scope_guardrail must retain preclinical scope statement");
    }
    if g3a["deterministic_seed"].as_u64() != Some(pins.deterministic_seed) {
        bail!(
            "g3a deterministic_seed mismatch: {:?}",
            g3a["deterministic_seed"]
        );
    }

    let train_pq = curated.join("g3a_cyp_efflux_training_datasets_cc_by_sa.parquet");
    let train_batches = tabular::read_parquet_batches(&train_pq)?;
    let tr_ep = tabular::extract_string_column(&train_batches, "endpoint_id")?;
    let tr_mol = tabular::extract_string_column(&train_batches, "molecule_chembl_id")?;
    let tr_lane = tabular::extract_string_column(&train_batches, "license_lane")?;
    let tr_rel = tabular::extract_string_column(&train_batches, "standard_relation")?;
    let tr_exact = tabular::extract_bool_column(&train_batches, "exact_ic50")?;
    let tr_ic50 = tabular::extract_f64_column(&train_batches, "ic50_nm")?;
    let tr_pic50 = tabular::extract_f64_column(&train_batches, "pic50")?;
    let tr_act = tabular::extract_i64_column(&train_batches, "active_le_10um")?;
    if tr_ep.len() < 18_000 {
        bail!(
            "g3a training parquet expected >= 18000 untruncated rows, got {}",
            tr_ep.len()
        );
    }
    let mut ep_mols: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for i in 0..tr_ep.len() {
        if tr_lane[i] != LICENSE_LANE_SHARE_ALIKE_CC_BY_SA {
            bail!("g3a training parquet invalid license_lane '{}' at row {i}", tr_lane[i]);
        }
        let act = tr_act[i].with_context(|| format!("g3a training null active row {i}"))?;
        if act != 0 && act != 1 {
            bail!("g3a training parquet invalid active_le_10um {act} at row {i}");
        }
        let is_exact =
            tr_exact[i].with_context(|| format!("g3a training null exact_ic50 row {i}"))?;
        if tr_rel[i] != "=" && is_exact {
            bail!("g3a training parquet non-'=' relation '{}' marked exact_ic50 row {i}", tr_rel[i]);
        }
        if is_exact {
            let ic50 = tr_ic50[i]
                .with_context(|| format!("g3a training null ic50_nm on exact row {i}"))?;
            let pic50 = tr_pic50[i]
                .with_context(|| format!("g3a training null pic50 on exact row {i}"))?;
            if !ic50.is_finite() || ic50 <= 0.0 || !pic50.is_finite() {
                bail!("g3a training parquet invalid ic50/pic50 at row {i}");
            }
            let exp_ic50 = (10f64.powf(9.0 - pic50) * 1000.0).round() / 1000.0;
            if !is_close(ic50, exp_ic50, 1e-4, 0.002) {
                bail!("g3a training parquet ic50/pic50 mismatch row {i}: ic50={ic50}, exp={exp_ic50}, pic50={pic50}");
            }
            let exp_act = if ic50 <= 10_000.0 { 1 } else { 0 };
            if act != exp_act {
                bail!("g3a training parquet active_le_10um mismatch row {i}: {act} != {exp_act}");
            }
        } else if (tr_rel[i] == ">" || tr_rel[i] == ">=")
            && let Some(ic50) = tr_ic50[i]
            && ic50 >= 10_000.0
            && act != 0
        {
            bail!("g3a training parquet censored inactive row {i} has active_le_10um={act}");
        }
        ep_mols
            .entry(tr_ep[i].clone())
            .or_default()
            .insert(tr_mol[i].clone());
    }

    let expected_eps = [
        "CYP3A4_inhibition",
        "CYP2C9_inhibition",
        "CYP2C19_inhibition",
        "ABCB1_efflux_transporter",
        "ABCG2_efflux_transporter",
    ];
    let ep_models = g3a["endpoint_models"]
        .as_object()
        .context("g3a endpoint_models missing")?;
    for ep in expected_eps {
        let em = ep_models
            .get(ep)
            .with_context(|| format!("g3a endpoint_models missing {ep}"))?;
        let n_uniq = em["n_unique_compounds"].as_u64().unwrap_or(0) as usize;
        if n_uniq == 0 {
            bail!("g3a endpoint {ep} has n_unique_compounds == 0");
        }
        let pq_uniq = ep_mols.get(ep).map(BTreeSet::len).unwrap_or(0);
        if pq_uniq == 0 || n_uniq > pq_uniq {
            bail!(
                "g3a endpoint {ep} n_unique_compounds={n_uniq} inconsistent with parquet unique mols={pq_uniq}"
            );
        }
        if em["calibration_method"].as_str() != Some("sigmoid_platt_3fold") {
            bail!("g3a endpoint {ep} must use sigmoid_platt_3fold calibration");
        }
        for brier_k in [
            "scaffold_cv_raw_brier",
            "scaffold_cv_calibrated_brier",
            "scaffold_cv_raw_ece",
            "scaffold_cv_calibrated_ece",
        ] {
            let v = em[brier_k]
                .as_f64()
                .with_context(|| format!("g3a endpoint {ep} missing {brier_k}"))?;
            if !v.is_finite() || v < 0.0 || v > 1.0 {
                bail!("g3a endpoint {ep} invalid {brier_k}={v}");
            }
        }
        let cluster_bleed = em["cluster_cv_test_nn_ge_050_fraction"]
            .as_f64()
            .with_context(|| format!("g3a endpoint {ep} missing cluster_cv_test_nn_ge_050_fraction"))?;
        let cluster_auc = em["cluster_cv_roc_auc"]
            .as_f64()
            .with_context(|| format!("g3a endpoint {ep} missing cluster_cv_roc_auc"))?;
        let temp_auc = em["temporal_roc_auc"]
            .as_f64()
            .with_context(|| format!("g3a endpoint {ep} missing temporal_roc_auc"))?;
        let temp_n = em["temporal_n_test"]
            .as_u64()
            .with_context(|| format!("g3a endpoint {ep} missing temporal_n_test"))?;
        if cluster_bleed > 0.01 {
            bail!("g3a endpoint {ep} cluster_cv bleed {cluster_bleed} > 0.01");
        }
        if cluster_auc < 0.60 {
            bail!("g3a endpoint {ep} cluster_cv_roc_auc {cluster_auc} < 0.60");
        }
        if temp_auc < 0.55 || temp_n < 30 {
            bail!("g3a endpoint {ep} insufficient temporal validation ({temp_auc}, n={temp_n})");
        }
        let auc = em["scaffold_cv_roc_auc"]
            .as_f64()
            .context("missing scaffold_cv_roc_auc")?;
        let scr = em["y_scramble_mean_roc_auc"]
            .as_f64()
            .context("missing y_scramble_mean_roc_auc")?;
        let margin = em["y_scramble_auc_margin"]
            .as_f64()
            .context("missing y_scramble_auc_margin")?;
        if auc < 0.70 {
            bail!("g3a endpoint {ep} scaffold_cv_roc_auc {auc} < 0.70");
        }
        if scr > 0.58 {
            bail!("g3a endpoint {ep} y_scramble_mean_roc_auc {scr} > 0.58");
        }
        if auc - scr < 0.15 {
            bail!("g3a endpoint {ep} AUC-scramble margin < 0.15");
        }
        if !is_close(margin, round4(auc - scr), 1e-12, 2e-4) {
            bail!("g3a endpoint {ep} y_scramble_auc_margin mismatch: {margin}");
        }
        if em["evidence_tier"].as_str() != Some("in_silico") {
            bail!("g3a endpoint {ep} evidence_tier must be in_silico");
        }
    }

    let cyp_cfg = load_json(
        &repo_root
            .join("data")
            .join("config")
            .join("gate3_cyp_efflux_config.json"),
    )?;
    let cfg_ctrls = cyp_cfg["drug_controls"]
        .as_array()
        .context("gate3_cyp_efflux_config.json missing drug_controls")?;
    let mut cfg_ctrl_map: HashMap<String, &Value> = HashMap::new();
    for cc in cfg_ctrls {
        let cid = cc["control_id"]
            .as_str()
            .context("config drug_control missing control_id")?;
        cfg_ctrl_map.insert(cid.to_string(), cc);
    }

    let ctrls = g3a["drug_control_results"]
        .as_array()
        .context("g3a drug_control_results missing")?;
    if ctrls.len() != cfg_ctrl_map.len() || ctrls.len() < 10 {
        bail!(
            "g3a expected {} config drug controls, got {}",
            cfg_ctrl_map.len(),
            ctrls.len()
        );
    }
    let mut pos_ctrls = 0usize;
    let mut neg_ctrls = 0usize;
    for ctrl in ctrls {
        let cid = ctrl["control_id"].as_str().unwrap_or("unknown");
        let cfg_c = cfg_ctrl_map
            .get(cid)
            .with_context(|| format!("g3a control {cid} absent from gate3_cyp_efflux_config.json"))?;
        check_row_sha256(ctrl, &format!("g3a control {cid}"))?;
        if ctrl["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE)
            || ctrl["evidence_tier"].as_str() != Some("in_silico")
        {
            bail!("g3a control {cid} invalid license_lane or evidence_tier");
        }
        if ctrl["control_role"] != cfg_c["control_role"]
            || ctrl["pubchem_cid"] != cfg_c["pubchem_cid"]
            || ctrl["inchikey"] != cfg_c["inchikey"]
        {
            bail!("g3a control {cid} metadata drifted from gate3_cyp_efflux_config.json");
        }
        match ctrl["control_role"].as_str() {
            Some("positive_inhibitor") => pos_ctrls += 1,
            Some("negative_non_inhibitor") => neg_ctrls += 1,
            other => bail!("g3a control {cid} unexpected role {other:?}"),
        }
        let cfg_exp = cfg_c["expected_classes"]
            .as_object()
            .with_context(|| format!("config control {cid} missing expected_classes"))?;
        let checks = ctrl["endpoint_checks"]
            .as_object()
            .with_context(|| format!("g3a control {cid} missing endpoint_checks"))?;
        if checks.len() != cfg_exp.len() {
            bail!("g3a control {cid} endpoint_checks count differs from config");
        }
        let mut exp_all = true;
        for (ep_k, chk) in checks {
            let cfg_cls = cfg_exp
                .get(ep_k)
                .and_then(|v| v.as_i64())
                .with_context(|| format!("config control {cid} missing expected_classes.{ep_k}"))?;
            let exp_cls = chk["expected_class"]
                .as_i64()
                .with_context(|| format!("control {cid}.{ep_k} missing expected_class"))?;
            if exp_cls != cfg_cls {
                bail!("g3a control {cid}.{ep_k} expected_class={exp_cls} tampered vs config={cfg_cls}");
            }
            let prob = chk["predicted_probability"]
                .as_f64()
                .with_context(|| format!("control {cid}.{ep_k} missing predicted_probability"))?;
            let recorded_pass = chk["passed"]
                .as_bool()
                .with_context(|| format!("control {cid}.{ep_k} missing passed"))?;
            let exp_pass = if exp_cls == 1 {
                prob >= 0.50
            } else {
                prob < 0.50
            };
            if recorded_pass != exp_pass {
                bail!(
                    "g3a control {cid}.{ep_k} falsified passed={recorded_pass} for prob={prob}, expected_class={exp_cls}"
                );
            }
            if !exp_pass {
                exp_all = false;
            }
        }
        if ctrl["all_expected_checks_passed"].as_bool() != Some(exp_all) {
            bail!("g3a control {cid} all_expected_checks_passed mismatch");
        }
    }
    if pos_ctrls == 0 || neg_ctrls == 0 {
        bail!("g3a controls must include both positive and negative classes");
    }

    let pred_pq = curated.join("g3a_cyp_efflux_predictions.parquet");
    let pred_batches = tabular::read_parquet_batches(&pred_pq)?;
    let pq_cid = tabular::extract_string_column(&pred_batches, "candidate_id")?;
    let pq_ep = tabular::extract_string_column(&pred_batches, "endpoint_id")?;
    let pq_sym = tabular::extract_string_column(&pred_batches, "target_symbol")?;
    let pq_prob =
        tabular::extract_f64_column(&pred_batches, "predicted_inhibition_probability")?;
    let pq_pic50 = tabular::extract_f64_column(&pred_batches, "predicted_pic50")?;
    let pq_ic50 = tabular::extract_f64_column(&pred_batches, "predicted_ic50_um")?;
    let pq_ci_lo = tabular::extract_f64_column(&pred_batches, "ic50_ci90_low_um")?;
    let pq_ci_hi = tabular::extract_f64_column(&pred_batches, "ic50_ci90_high_um")?;
    let pq_tier = tabular::extract_string_column(&pred_batches, "liability_tier")?;
    let pq_sim = tabular::extract_f64_column(&pred_batches, "max_tanimoto_train")?;
    let pq_indom = tabular::extract_bool_column(&pred_batches, "in_domain")?;
    let pq_cls = tabular::extract_string_column(&pred_batches, "classifier_model")?;
    let pq_reg = tabular::extract_string_column(&pred_batches, "regressor_model")?;
    let pq_seed = tabular::extract_i64_column(&pred_batches, "seed")?;
    let pq_ev = tabular::extract_string_column(&pred_batches, "evidence_tier")?;

    let expected_pq_rows = leads_5e.len() * expected_eps.len();
    if pq_cid.len() != expected_pq_rows {
        bail!(
            "g3a predictions parquet expected {expected_pq_rows} rows, got {}",
            pq_cid.len()
        );
    }
    let mut pq_index: HashMap<(String, String), usize> = HashMap::new();
    for i in 0..pq_cid.len() {
        let key = (pq_cid[i].clone(), pq_ep[i].clone());
        if pq_index.insert(key, i).is_some() {
            bail!("duplicate (candidate_id, endpoint_id) in g3a predictions parquet at row {i}");
        }
    }

    let leads = g3a["lead_predictions"]
        .as_array()
        .context("g3a lead_predictions missing")?;
    if leads.len() != leads_5e.len() {
        bail!(
            "g3a expected {} leads, got {}",
            leads_5e.len(),
            leads.len()
        );
    }

    for lead in leads {
        let cid = lead["candidate_id"]
            .as_str()
            .context("g3a lead missing candidate_id")?;
        check_row_sha256(lead, &format!("g3a lead {cid}"))?;
        if lead["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE)
            || lead["evidence_tier"].as_str() != Some("in_silico")
        {
            bail!("g3a lead {cid} invalid license_lane or evidence_tier");
        }
        let c5e = leads_5e
            .get(cid)
            .with_context(|| format!("g3a lead {cid} missing from 5e"))?;
        let q_cns = lead["secondary_qualitative_tier"]["cns_efflux_tpsa_hbd_flag"].as_bool();
        let e_cns = c5e["cyp_efflux_safety_flags"]["cns_efflux_tpsa_hbd_flag"].as_bool();
        let q_lip =
            lead["secondary_qualitative_tier"]["lipophilic_cyp3a4_2c9_screening_flag"].as_bool();
        let e_lip =
            c5e["cyp_efflux_safety_flags"]["lipophilic_cyp3a4_2c9_screening_flag"].as_bool();
        if q_cns != e_cns || q_lip != e_lip {
            bail!("g3a lead {cid} secondary_qualitative_tier drifted from 5e");
        }

        let qe = lead["quantified_endpoints"]
            .as_object()
            .with_context(|| format!("g3a lead {cid} missing quantified_endpoints"))?;
        let mut cyp_probs = Vec::with_capacity(3);
        let mut abcb1_p = 0.0;
        let mut abcg2_p = 0.0;
        let mut in_dom_cnt = 0u64;

        for ep in expected_eps {
            let ep_obj = qe
                .get(ep)
                .with_context(|| format!("g3a lead {cid} missing endpoint {ep}"))?;
            let row_idx = *pq_index
                .get(&(cid.to_string(), ep.to_string()))
                .with_context(|| format!("g3a parquet missing ({cid}, {ep})"))?;
            let j_prob = ep_obj["predicted_inhibition_probability"]
                .as_f64()
                .context("missing predicted_inhibition_probability")?;
            let j_pic50 = ep_obj["predicted_pic50_informational"]
                .as_f64()
                .context("missing predicted_pic50_informational")?;
            let j_ic50 = ep_obj["predicted_ic50_um_informational"]
                .as_f64()
                .context("missing predicted_ic50_um_informational")?;
            let j_lo = ep_obj["ic50_ci90_low_um"]
                .as_f64()
                .context("missing ic50_ci90_low_um")?;
            let j_hi = ep_obj["ic50_ci90_high_um"]
                .as_f64()
                .context("missing ic50_ci90_high_um")?;
            let j_sim = ep_obj["applicability_domain"]["max_tanimoto_train"]
                .as_f64()
                .context("missing max_tanimoto_train")?;
            let j_indom = ep_obj["applicability_domain"]["in_domain"]
                .as_bool()
                .context("missing in_domain")?;
            if j_indom {
                in_dom_cnt += 1;
            }

            let p_prob = pq_prob[row_idx].context("parquet null prob")?;
            let p_pic50 = pq_pic50[row_idx].context("parquet null pic50")?;
            let p_ic50 = pq_ic50[row_idx].context("parquet null ic50")?;
            let p_lo = pq_ci_lo[row_idx].context("parquet null ci_lo")?;
            let p_hi = pq_ci_hi[row_idx].context("parquet null ci_hi")?;
            let p_sim = pq_sim[row_idx].context("parquet null max_sim")?;

            if !is_close(j_prob, p_prob, 1e-12, 1e-12)
                || !is_close(j_pic50, p_pic50, 1e-12, 1e-12)
                || !is_close(j_ic50, p_ic50, 1e-12, 1e-12)
                || !is_close(j_lo, p_lo, 1e-12, 1e-12)
                || !is_close(j_hi, p_hi, 1e-12, 1e-12)
                || !is_close(j_sim, p_sim, 1e-12, 1e-12)
            {
                bail!("g3a parquet float drift for ({cid}, {ep})");
            }
            if ep_obj["target_symbol"].as_str() != Some(pq_sym[row_idx].as_str())
                || ep_obj["liability_tier"].as_str() != Some(pq_tier[row_idx].as_str())
                || Some(j_indom) != pq_indom[row_idx]
                || ep_obj["classifier_model"].as_str() != Some(pq_cls[row_idx].as_str())
                || ep_obj["regressor_model"].as_str() != Some(pq_reg[row_idx].as_str())
                || pq_seed[row_idx] != Some(pins.deterministic_seed as i64)
                || pq_ev[row_idx] != "in_silico"
            {
                bail!("g3a parquet metadata drift for ({cid}, {ep})");
            }
            match ep {
                "CYP3A4_inhibition" | "CYP2C9_inhibition" | "CYP2C19_inhibition" => {
                    cyp_probs.push(j_prob);
                }
                "ABCB1_efflux_transporter" => abcb1_p = j_prob,
                "ABCG2_efflux_transporter" => abcg2_p = j_prob,
                _ => {}
            }
        }

        let tr = &lead["transporter_inhibition_summary"];
        let tr_b1 = tr["abcb1_inhibition_probability"]
            .as_f64()
            .context("missing abcb1_inhibition_probability")?;
        let tr_g2 = tr["abcg2_inhibition_probability"]
            .as_f64()
            .context("missing abcg2_inhibition_probability")?;
        let tr_max = tr["max_transporter_inhibition_probability"]
            .as_f64()
            .context("missing max_transporter_inhibition_probability")?;
        let tr_mean = tr["mean_transporter_inhibition_probability"]
            .as_f64()
            .context("missing mean_transporter_inhibition_probability")?;
        if !is_close(tr_b1, abcb1_p, 1e-12, 2e-4)
            || !is_close(tr_g2, abcg2_p, 1e-12, 2e-4)
            || !is_close(tr_max, abcb1_p.max(abcg2_p), 1e-12, 2e-4)
            || !is_close(tr_mean, 0.5 * (abcb1_p + abcg2_p), 1e-12, 2e-4)
        {
            bail!("g3a lead {cid} transporter_inhibition_summary recomputation mismatch");
        }

        let desc = &lead["physicochemical_descriptors"];
        let tpsa = desc["TPSA"].as_f64().context("g3a missing TPSA")?;
        let hbd = desc["HBD"].as_f64().context("g3a missing HBD")?;
        let mw = desc["MW"].as_f64().context("g3a missing MW")?;
        let cns_mpo = lead["cns_mpo"].as_f64().context("g3a missing cns_mpo")?;
        let exp_bbb = round4(
            0.35 * ((tpsa - 60.0) / 80.0).clamp(0.0, 1.0)
                + 0.30 * ((hbd - 1.0) / 3.0).clamp(0.0, 1.0)
                + 0.20 * ((mw - 380.0) / 220.0).clamp(0.0, 1.0)
                + 0.15 * ((4.5 - cns_mpo) / 2.5).clamp(0.0, 1.0),
        );
        let rec_bbb = lead["bbb_physicochemical_efflux_heuristic"]
            ["physicochemical_bbb_efflux_score"]
            .as_f64()
            .context("g3a missing physicochemical_bbb_efflux_score")?;
        if !is_close(rec_bbb, exp_bbb, 1e-12, 2e-4) {
            bail!(
                "g3a lead {cid} physicochemical_bbb_efflux_score tampered: {rec_bbb} != {exp_bbb}"
            );
        }

        let ad_sum = &lead["applicability_domain_summary"];
        if ad_sum["in_domain_endpoint_count"].as_u64() != Some(in_dom_cnt)
            || ad_sum["out_of_domain_endpoint_count"].as_u64() != Some(5 - in_dom_cnt)
            || ad_sum["total_endpoints"].as_u64() != Some(5)
            || ad_sum["extrapolation_warning"].as_bool() != Some(in_dom_cnt < 5)
        {
            bail!("g3a lead {cid} applicability_domain_summary mismatch");
        }

        let max_cyp = cyp_probs.iter().copied().fold(0.0_f64, f64::max);
        let mean_cyp = cyp_probs.iter().sum::<f64>() / 3.0;
        let hi_cnt = cyp_probs.iter().filter(|&&p| p >= 0.65).count() as u64;
        let mod_cnt = cyp_probs
            .iter()
            .filter(|&&p| (0.35..0.65).contains(&p))
            .count() as u64;
        let ddi = &lead["cyp_ddi_summary"];
        if !is_close(
            ddi["max_cyp_inhibition_probability"].as_f64().unwrap_or(-1.0),
            max_cyp,
            1e-12,
            2e-4,
        ) || !is_close(
            ddi["mean_cyp_inhibition_probability"].as_f64().unwrap_or(-1.0),
            mean_cyp,
            1e-12,
            2e-4,
        ) || ddi["high_risk_cyp_count"].as_u64() != Some(hi_cnt)
            || ddi["moderate_risk_cyp_count"].as_u64() != Some(mod_cnt)
        {
            bail!("g3a lead {cid} cyp_ddi_summary recomputation mismatch");
        }
    }

    let digest_payload = json!({
        "endpoint_models": g3a["endpoint_models"],
        "drug_control_results": g3a["drug_control_results"],
        "control_miss_disclosures": g3a["control_miss_disclosures"],
        "lead_predictions": g3a["lead_predictions"],
    });
    let expected_digest = sha256_bytes(canonical_json_ascii(&digest_payload).as_bytes());
    if g3a["deterministic_digest_sha256"].as_str() != Some(expected_digest.as_str()) {
        bail!("g3a deterministic_digest_sha256 mismatch");
    }
    Ok(())
}

fn verify_g3b_ici_evidence(curated: &Path, leads_5e: &BTreeMap<String, Value>) -> Result<()> {
    let g3b = load_json(&curated.join("g3b_ici_interaction_evidence.json"))?;
    if g3b["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("g3b license_lane must be {LICENSE_LANE_PERMISSIVE}");
    }
    let g3b_guard = g3b["scope_guardrail"]
        .as_str()
        .context("g3b missing scope_guardrail")?;
    if !g3b_guard.to_ascii_lowercase().contains("preclinical") {
        bail!("g3b scope_guardrail must retain preclinical scope statement");
    }
    let recs = g3b["citation_records"]
        .as_array()
        .context("g3b citation_records missing")?;
    if recs.len() < 15 {
        bail!("g3b expected >= 15 citation records, got {}", recs.len());
    }

    let excluded_pubtypes = [
        "Review",
        "Systematic Review",
        "Scoping Review",
        "Practice Guideline",
        "Guideline",
        "Comment",
        "Editorial",
        "Letter",
        "Published Erratum",
        "Meta-Analysis",
        "Retracted Publication",
        "Retraction of Publication",
    ];
    let mut tier_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut cls_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut sig_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut clin_primary = 0usize;
    let mut invivo_primary = 0usize;
    let mut invitro_primary = 0usize;
    let mut excluded_non_primary = 0usize;

    for r in recs {
        let rid = r["record_id"].as_str().unwrap_or("unknown");
        check_row_sha256(r, &format!("g3b citation {rid}"))?;
        if r["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("g3b citation {rid} invalid license_lane");
        }
        if r["citation_verified"].as_bool() != Some(true) {
            bail!("g3b citation {rid} citation_verified must be true");
        }
        if r.get("abstract").is_some() || r.get("abstract_text").is_some() {
            bail!("g3b citation {rid} must omit abstract text");
        }
        let pmid = r["pmid"].as_str().unwrap_or("");
        let doi = r["doi"].as_str().unwrap_or("");
        if pmid.trim().is_empty() || doi.trim().is_empty() {
            bail!("g3b citation {rid} missing pmid or doi");
        }
        let pubtypes = r["pubmed_pubtype"]
            .as_array()
            .with_context(|| format!("g3b citation {rid} missing pubmed_pubtype"))?;
        let has_excluded_pubtype = pubtypes.iter().any(|pt| {
            pt.as_str()
                .is_some_and(|s| excluded_pubtypes.contains(&s))
        });
        let included = r["included_in_primary_ici_counts"]
            .as_bool()
            .with_context(|| format!("g3b citation {rid} missing included_in_primary_ici_counts"))?;
        let tier_opt = r["evidence_tier"].as_str();
        if has_excluded_pubtype {
            if tier_opt.is_some() || included {
                bail!("Rule 6 violation on g3b citation {rid}: non-primary pubtype must have evidence_tier=null and included_in_primary_ici_counts=false");
            }
            excluded_non_primary += 1;
            *tier_counts.entry("null".to_string()).or_insert(0) += 1;
        } else if let Some(t) = tier_opt {
            if !included {
                bail!("g3b citation {rid} primary evidence_tier={t} must set included_in_primary_ici_counts=true");
            }
            *tier_counts.entry(t.to_string()).or_insert(0) += 1;
            match t {
                "clinical" => clin_primary += 1,
                "in_vivo" => invivo_primary += 1,
                "in_vitro" => invitro_primary += 1,
                other => bail!("g3b citation {rid} invalid evidence_tier {other}"),
            }
        } else {
            if included {
                bail!("g3b citation {rid} null evidence_tier cannot set included_in_primary_ici_counts=true");
            }
            excluded_non_primary += 1;
            *tier_counts.entry("null".to_string()).or_insert(0) += 1;
        }
        let ep_cls = r["endpoint_class"].as_str().unwrap_or("unknown");
        let sig = r["ici_signal"].as_str().unwrap_or("unknown");
        *cls_counts.entry(ep_cls.to_string()).or_insert(0) += 1;
        *sig_counts.entry(sig.to_string()).or_insert(0) += 1;
    }

    let sc = &g3b["summary_counts"];
    if sc["total_records"].as_u64() != Some(recs.len() as u64)
        || sc["clinical_primary_count"].as_u64() != Some(clin_primary as u64)
        || sc["preclinical_in_vivo_count"].as_u64() != Some(invivo_primary as u64)
        || sc["preclinical_in_vitro_count"].as_u64() != Some(invitro_primary as u64)
        || sc["excluded_non_primary_count"].as_u64() != Some(excluded_non_primary as u64)
        || sc["all_citations_verified"].as_bool() != Some(true)
        || json!(tier_counts) != sc["counts_by_evidence_tier"]
        || json!(cls_counts) != sc["counts_by_endpoint_class"]
        || json!(sig_counts) != sc["counts_by_ici_signal"]
    {
        bail!("g3b summary_counts drifted from recomputed citation_records counts");
    }

    let doc5b = load_json(&curated.join("5b_docking_rankings.json"))?;
    let mut dock_map: HashMap<String, &Value> = HashMap::new();
    for r in doc5b["candidates"]
        .as_array()
        .context("5b candidates missing")?
    {
        if let Some(cid) = r["candidate_id"].as_str() {
            dock_map.insert(cid.to_string(), r);
        }
    }

    let per_lead = g3b["per_lead_mechanistic_risk"]
        .as_array()
        .context("g3b per_lead_mechanistic_risk missing")?;
    if per_lead.len() != leads_5e.len() {
        bail!(
            "g3b per_lead_mechanistic_risk expected {}, got {}",
            leads_5e.len(),
            per_lead.len()
        );
    }
    for row in per_lead {
        let cid = row["candidate_id"]
            .as_str()
            .context("g3b lead missing candidate_id")?;
        check_row_sha256(row, &format!("g3b lead {cid}"))?;
        if row["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE)
            || row["evidence_tier"].as_str() != Some("in_silico")
        {
            bail!("g3b lead {cid} invalid license_lane or evidence_tier");
        }
        if row["risk_model_type"].as_str()
            != Some("heuristic_structural_polarity_index_not_calibrated_clinical_risk")
        {
            bail!("g3b lead {cid} must explicitly label heuristic risk_model_type");
        }
        let dock = dock_map
            .get(cid)
            .with_context(|| format!("g3b lead {cid} missing from 5b"))?;
        let d_act = dock["receptor_poses"]["CNR2_active_agonist"]["affinity_kcal_mol"]
            .as_f64()
            .context("5b missing CNR2_active_agonist")?;
        let d_inact = dock["receptor_poses"]["CNR2_inactive_antagonist"]["affinity_kcal_mol"]
            .as_f64()
            .context("5b missing CNR2_inactive_antagonist")?;
        let d_cb1 = dock["receptor_poses"]["CNR1_active_agonist"]["affinity_kcal_mol"]
            .as_f64()
            .context("5b missing CNR1_active_agonist")?;

        let r_act = row["cb2_active_dg_kcal"]
            .as_f64()
            .context("g3b missing cb2_active_dg_kcal")?;
        let r_inact = row["cb2_inactive_dg_kcal"]
            .as_f64()
            .context("g3b missing cb2_inactive_dg_kcal")?;
        let r_gap = row["cb2_active_minus_inactive_kcal"]
            .as_f64()
            .context("g3b missing cb2_active_minus_inactive_kcal")?;
        let r_ddg = row["cb2_over_cb1_active_ddg_kcal"]
            .as_f64()
            .context("g3b missing cb2_over_cb1_active_ddg_kcal")?;
        let state_gap = round4(d_act - d_inact);
        if !is_close(r_act, d_act, 1e-12, 1e-4)
            || !is_close(r_inact, d_inact, 1e-12, 1e-4)
            || !is_close(r_gap, state_gap, 1e-12, 1e-3)
            || !is_close(r_ddg, round4(d_act - d_cb1), 1e-12, 1e-3)
        {
            bail!("g3b lead {cid} 3D energy drift against 5b_docking_rankings.json");
        }

        let c5e = leads_5e
            .get(cid)
            .with_context(|| format!("g3b lead {cid} missing from 5e"))?;
        let gbm_el = c5e["gbm_eligible"].as_bool().unwrap_or(false);
        let paad_el = c5e["paad_eligible"].as_bool().unwrap_or(false);
        let brca_el = c5e["brca_eligible"].as_bool().unwrap_or(false);
        let parent_pol = row["parent_functional_polarity"]
            .as_str()
            .unwrap_or("unknown");
        let state_risk = ((-state_gap).clamp(0.0, 2.5)) / 2.5;
        let polarity_risk = if parent_pol == "agonist_reported_in_parent_chembl" {
            0.90
        } else if parent_pol == "inverse_agonist_or_antagonist_reported_in_parent_chembl" {
            0.25
        } else {
            0.55
        };
        let ctx_weight = if brca_el {
            0.85
        } else if gbm_el {
            0.65
        } else if paad_el {
            0.40
        } else {
            0.50
        };
        let exp_risk = round4(0.40 * state_risk + 0.35 * polarity_risk + 0.25 * ctx_weight);
        let rec_risk = row["mechanistic_ici_risk_score"]
            .as_f64()
            .context("g3b missing mechanistic_ici_risk_score")?;
        if !is_close(rec_risk, exp_risk, 1e-12, 2e-4) {
            bail!(
                "g3b lead {cid} mechanistic_ici_risk_score tampered: {rec_risk} != {exp_risk}"
            );
        }
        let exp_tier = if state_gap <= -1.0 && brca_el {
            "high_ici_blunting_caution"
        } else if exp_risk >= 0.60 || state_gap <= -1.0 {
            "elevated_ici_blunting_caution"
        } else {
            "moderate_polarity_dependent_caution"
        };
        if row["mechanistic_ici_risk_tier"].as_str() != Some(exp_tier) {
            bail!(
                "g3b lead {cid} mechanistic_ici_risk_tier tampered: {:?} != {exp_tier}",
                row["mechanistic_ici_risk_tier"]
            );
        }

        if row["supporting_citation_pmids"]
            .as_array()
            .map(Vec::len)
            .unwrap_or(0)
            == 0
            || row["required_wetlab_derisking_assays"]
                .as_array()
                .map(Vec::len)
                .unwrap_or(0)
                == 0
        {
            bail!("g3b lead {cid} missing supporting_citation_pmids or required_wetlab_derisking_assays");
        }
    }

    let digest_payload = json!({
        "citation_records": g3b["citation_records"],
        "per_lead_mechanistic_risk": g3b["per_lead_mechanistic_risk"],
    });
    let expected_digest = sha256_bytes(serde_json::to_string(&digest_payload)?.as_bytes());
    if g3b["deterministic_digest_sha256"].as_str() != Some(expected_digest.as_str()) {
        bail!("g3b deterministic_digest_sha256 mismatch");
    }
    Ok(())
}

fn recompute_attestation_tier(att: &Value) -> (&'static str, bool) {
    if att["has_unassigned_stereochemistry_flag"].as_bool() != Some(false) {
        return ("tier_4_blocked_unassigned_stereo", false);
    }
    let rdkit_ok = att["rdkit_route_valid"].as_bool() == Some(true);
    let prod_ok = att["rdkit_product_verified"].as_bool() == Some(true);
    let all_bbs = att["all_building_blocks_consumed"].as_bool() == Some(true);
    let tot_bb = att["total_building_blocks"].as_u64().unwrap_or(0);
    let ver_bb = att["commercial_building_blocks_verified"]
        .as_u64()
        .unwrap_or(0);
    if !(rdkit_ok && prod_ok && all_bbs && tot_bb >= 2 && ver_bb == tot_bb) {
        return ("tier_4_unattested_blocked", false);
    }
    if att["candidate_has_pubchem_vendors"].as_bool() == Some(true) {
        return ("tier_1_direct_commercial", true);
    }
    if att["parent_has_pubchem_vendors"].as_bool() == Some(true)
        || att["candidate_ord_exact_hits"].as_u64().unwrap_or(0) > 0
        || att["parent_ord_exact_hits"].as_u64().unwrap_or(0) > 0
    {
        return ("tier_2_commercial_parent_or_ord_plus_verified_route", true);
    }
    if att["literature_synthesis_pmid"]
        .as_str()
        .is_some_and(|s| !s.trim().is_empty())
    {
        return ("tier_3_rdkit_verified_scaffold_wetlab_plan", true);
    }
    ("tier_4_unattested_blocked", false)
}

fn verify_g3c_synthesis(
    curated: &Path,
    leads_5e: &BTreeMap<String, Value>,
) -> Result<BTreeMap<String, String>> {
    let g3c = load_json(&curated.join("g3c_synthesis_availability_attestations.json"))?;
    if g3c["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("g3c license_lane must be {LICENSE_LANE_PERMISSIVE}");
    }
    let atts = g3c["lead_attestations"]
        .as_array()
        .context("g3c lead_attestations missing")?;
    if atts.len() != leads_5e.len() {
        bail!("g3c expected {} leads, got {}", leads_5e.len(), atts.len());
    }

    let mut tier_map = BTreeMap::new();
    let mut tier_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut pass_cnt = 0usize;
    let mut pat_cnt = 0usize;
    let mut vend_cnt = 0usize;
    let mut lit_cnt = 0usize;
    let mut blocked_stereo_cnt = 0usize;
    let mut all_rdkit = true;
    let mut all_prod_verified = true;

    for att in atts {
        let cid = att["candidate_id"]
            .as_str()
            .context("g3c lead missing candidate_id")?;
        check_row_sha256(att, &format!("g3c lead {cid}"))?;
        if att["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE)
            || att["evidence_tier"].as_str() != Some("in_silico")
        {
            bail!("g3c lead {cid} invalid license_lane or evidence_tier");
        }
        let c5e = leads_5e
            .get(cid)
            .with_context(|| format!("g3c lead {cid} missing from 5e"))?;
        if att["parent_id"].as_str() != c5e["parent_id"].as_str()
            || att["isomeric_smiles"].as_str() != c5e["isomeric_smiles"].as_str()
        {
            bail!("g3c lead {cid} parent_id or isomeric_smiles drifted from 5e");
        }

        let cand_sample = att["candidate_vendor_sample"]
            .as_array()
            .with_context(|| format!("g3c lead {cid} missing candidate_vendor_sample"))?;
        validate_named_vendors(
            att["candidate_has_pubchem_vendors"].as_bool() == Some(true),
            att["candidate_named_vendor_count"].as_u64().unwrap_or(0) as usize,
            cand_sample,
            &format!("g3c {cid} candidate"),
        )?;
        let par_sample = att["parent_vendor_sample"]
            .as_array()
            .with_context(|| format!("g3c lead {cid} missing parent_vendor_sample"))?;
        validate_named_vendors(
            att["parent_has_pubchem_vendors"].as_bool() == Some(true),
            att["parent_named_vendor_count"].as_u64().unwrap_or(0) as usize,
            par_sample,
            &format!("g3c {cid} parent"),
        )?;

        let bbs = att["building_blocks"]
            .as_array()
            .with_context(|| format!("g3c lead {cid} missing building_blocks"))?;
        for (bi, bb) in bbs.iter().enumerate() {
            let bb_sample = bb["vendor_sample"]
                .as_array()
                .with_context(|| format!("g3c {cid} bb[{bi}] missing vendor_sample"))?;
            validate_named_vendors(
                bb["has_pubchem_vendors"].as_bool() == Some(true),
                bb["named_vendor_count"].as_u64().unwrap_or(0) as usize,
                bb_sample,
                &format!("g3c {cid} bb[{bi}]"),
            )?;
        }
        let rec_bb = att["commercial_building_blocks_verified"]
            .as_u64()
            .context("missing commercial_building_blocks_verified")? as usize;
        let exp_bb = bbs
            .iter()
            .filter(|b| b["has_pubchem_vendors"].as_bool() == Some(true))
            .count();
        if rec_bb != exp_bb || att["total_building_blocks"].as_u64() != Some(bbs.len() as u64) {
            bail!("g3c lead {cid} building block counts drifted: {rec_bb} != {exp_bb}");
        }

        let unassigned = att["unassigned_chiral_centers"]
            .as_array()
            .with_context(|| format!("g3c lead {cid} missing unassigned_chiral_centers"))?;
        let ik = att["inchikey"].as_str().unwrap_or("");
        let ik_stereo = ik.split('-').nth(1).unwrap_or("");
        let iso = att["isomeric_smiles"].as_str().unwrap_or("");
        let exp_stereo_flag = !unassigned.is_empty()
            || (ik_stereo == "UHFFFAOYSA"
                && (iso.contains("CC1CCC(")
                    || iso.contains("1CCC(C)CC1")
                    || iso.contains("CC3(CC2)")));
        let stereo_flag = att["has_unassigned_stereochemistry_flag"].as_bool();
        if stereo_flag != Some(exp_stereo_flag) {
            bail!("g3c lead {cid} has_unassigned_stereochemistry_flag inconsistent");
        }

        let (exp_tier, exp_pass) = recompute_attestation_tier(att);
        if att["attestation_tier"].as_str() != Some(exp_tier)
            || att["gate3_synthesis_pass"].as_bool() != Some(exp_pass)
        {
            bail!(
                "g3c lead {cid} attestation_tier or gate3_synthesis_pass drifted from rule: expected ({exp_tier}, {exp_pass})"
            );
        }

        tier_map.insert(cid.to_string(), exp_tier.to_string());
        *tier_counts.entry(exp_tier.to_string()).or_insert(0) += 1;
        if exp_pass {
            pass_cnt += 1;
        }
        if exp_tier == "tier_4_blocked_unassigned_stereo" {
            blocked_stereo_cnt += 1;
        }
        if att["parent_patent_count"].as_u64().unwrap_or(0) > 0 {
            pat_cnt += 1;
        }
        if att["parent_has_pubchem_vendors"].as_bool() == Some(true) {
            vend_cnt += 1;
        }
        if att["literature_synthesis_pmid"].is_string() {
            lit_cnt += 1;
        }
        if att["rdkit_route_valid"].as_bool() != Some(true) {
            all_rdkit = false;
        }
        if att["rdkit_product_verified"].as_bool() != Some(true) {
            all_prod_verified = false;
        }
    }

    let sum = &g3c["summary"];
    if sum["total_leads"].as_u64() != Some(atts.len() as u64)
        || sum["passing_synthesis_attestation"].as_u64() != Some(pass_cnt as u64)
        || sum["blocked_unassigned_stereo_count"].as_u64() != Some(blocked_stereo_cnt as u64)
        || sum["parent_patented_count"].as_u64() != Some(pat_cnt as u64)
        || sum["parent_commercial_vendor_count"].as_u64() != Some(vend_cnt as u64)
        || sum["literature_verified_count"].as_u64() != Some(lit_cnt as u64)
        || sum["all_routes_rdkit_valid"].as_bool() != Some(all_rdkit)
        || sum["all_routes_rdkit_product_verified"].as_bool() != Some(all_prod_verified)
        || json!(tier_counts) != sum["tier_counts"]
    {
        bail!("g3c summary counts drifted");
    }

    let expected_digest = sha256_bytes(serde_json::to_string(&g3c["lead_attestations"])?.as_bytes());
    if g3c["deterministic_digest_sha256"].as_str() != Some(expected_digest.as_str()) {
        bail!("g3c deterministic_digest_sha256 mismatch");
    }
    Ok(tier_map)
}

fn verify_g3e_md(repo_root: &Path, curated: &Path) -> Result<()> {
    let s5a = load_json(&curated.join("5a_pocket_selectivity_map.json"))?;
    let one_to_three = |aa: char| -> Option<&'static str> {
        match aa {
            'A' => Some("ALA"),
            'R' => Some("ARG"),
            'N' => Some("ASN"),
            'D' => Some("ASP"),
            'C' => Some("CYS"),
            'Q' => Some("GLN"),
            'E' => Some("GLU"),
            'G' => Some("GLY"),
            'H' => Some("HIS"),
            'I' => Some("ILE"),
            'L' => Some("LEU"),
            'K' => Some("LYS"),
            'M' => Some("MET"),
            'F' => Some("PHE"),
            'P' => Some("PRO"),
            'S' => Some("SER"),
            'T' => Some("THR"),
            'W' => Some("TRP"),
            'Y' => Some("TYR"),
            'V' => Some("VAL"),
            _ => None,
        }
    };
    let mut cb2_driver_labels: BTreeSet<String> = BTreeSet::new();
    for col in s5a["pocket_selectivity_columns"]
        .as_array()
        .context("5a missing pocket_selectivity_columns")?
    {
        if col["conservation_class"].as_str() == Some("cb2_cb1_selectivity_driver")
            && let Some(lbl) = col["cb2_label"].as_str()
            && let Some(c0) = lbl.chars().next()
            && let Some(aa3) = one_to_three(c0)
        {
            cb2_driver_labels.insert(format!("{aa3}{}", &lbl[1..]));
        }
    }

    let g3e_path = curated.join("g3e_supplemental_md_stability.json");
    let raw = fs::read_to_string(&g3e_path)?;
    let report: MdStabilityReport = serde_json::from_str(&raw)?;
    if report.license_lane != LicenseLane::PermissiveCore {
        bail!("g3e_supplemental_md_stability.json license_lane must be permissive_core");
    }
    if !is_close(report.gpr55_scoring_weight, 0.0, 1e-12, 1e-12) {
        bail!("g3e_supplemental_md_stability.json gpr55_scoring_weight must be 0.0");
    }
    let g3e_guard_lower = report.scope_guardrail.to_ascii_lowercase();
    if !g3e_guard_lower.contains("in silico") || !g3e_guard_lower.contains("not clinical efficacy") {
        bail!("g3e scope_guardrail must retain in silico / non-clinical framing");
    }
    let exp_digest = recompute_md_digest(&report)?;
    if report.deterministic_digest_sha256 != exp_digest {
        bail!("g3e deterministic_digest_sha256 mismatch");
    }
    if report.trajectories.is_empty() || report.total_complexes != report.trajectories.len() {
        bail!("g3e trajectories count mismatch");
    }
    let mut stable_cnt = 0usize;
    let mut vcan_00845_ok = false;
    for traj in &report.trajectories {
        let row_val = serde_json::to_value(traj)?;
        check_row_sha256(&row_val, &format!("g3e trajectory {}", traj.complex_id))?;
        if traj.license_lane != LicenseLane::PermissiveCore {
            bail!("g3e trajectory {} invalid license_lane", traj.complex_id);
        }
        let pdb_path = repo_root.join(&traj.medoid_pdb_relpath);
        let actual_sha = sha256_file(&pdb_path)?;
        if actual_sha != traj.medoid_pdb_sha256 {
            bail!(
                "g3e medoid PDB SHA mismatch for {}: {} != {}",
                traj.medoid_pdb_relpath,
                actual_sha,
                traj.medoid_pdb_sha256
            );
        }
        let recomputed_plif = compute_pdb_complex_plif(&pdb_path)?;
        if recomputed_plif != traj.medoid_plif {
            bail!("g3e medoid_plif drifted from {}", traj.medoid_pdb_relpath);
        }
        let exp_drivers: Vec<String> = if traj.receptor_symbol == "CNR2" {
            recomputed_plif
                .interacting_residues
                .iter()
                .filter(|r| cb2_driver_labels.contains(*r))
                .cloned()
                .collect()
        } else {
            Vec::new()
        };
        if exp_drivers != traj.cb2_driver_contacts {
            bail!("g3e cb2_driver_contacts drifted from PDB PLIF");
        }
        let exp_pass = evaluate_md_stability(
            traj.ligand_rmsd_mean_angstrom,
            traj.pocket_contact_persistence,
            traj.final_potential_energy_kj_mol,
        );
        if exp_pass != traj.md_stable_pass {
            bail!("g3e md_stable_pass mismatch for {}", traj.complex_id);
        }
        if exp_pass {
            stable_cnt += 1;
        }
        if traj.ligand_id == "vcan_00845" && traj.receptor_symbol == "CNR2" && exp_pass {
            vcan_00845_ok = true;
        }
    }
    if report.stable_complex_count != stable_cnt || !vcan_00845_ok {
        bail!("g3e stable_complex_count or vcan_00845 CNR2 MD pass check failed");
    }
    Ok(())
}

fn verify_g3d_decision_and_dossiers(
    repo_root: &Path,
    curated: &Path,
    tier_map: &BTreeMap<String, String>,
    gate3_prog: &Value,
) -> Result<Value> {
    let g3d_path = curated.join("g3d_gate3_decision_package.json");
    let g3d = load_json(&g3d_path)?;
    if g3d["gate_id"].as_str() != Some("gate3")
        || g3d["gate3_decision_status"].as_str() != Some("passed_maintainer_approved")
        || g3d["gate3_decision_status"] != gate3_prog["status"]
        || g3d["recommended_pick"] != gate3_prog["recommended_pick"]
        || g3d["decided_by"] != gate3_prog["decided_by"]
        || g3d["decision_utc"] != gate3_prog["decision_utc"]
        || g3d["phase6_entry_wetlab_gates"] != gate3_prog["phase6_entry_wetlab_gates"]
        || g3d["commercial_benchmark_controls"] != gate3_prog["commercial_benchmark_controls"]
        || g3d["peripheral_cohort_disposition"] != gate3_prog["peripheral_track"]["disposition"]
        || g3d["carried_peripheral_cohorts"] != gate3_prog["peripheral_track"]["carried_cohorts"]
        || g3d["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE)
        || g3d["evidence_tier"].as_str() != Some("in_silico")
    {
        bail!("g3d_gate3_decision_package.json decision metadata drifted from PROGRESS.json gates.gate3");
    }
    if g3d["phase6_entry_wetlab_gates"]
        .as_array()
        .is_none_or(Vec::is_empty)
        || g3d["commercial_benchmark_controls"]
            .as_array()
            .is_none_or(Vec::is_empty)
    {
        bail!("g3d must retain non-empty phase6_entry_wetlab_gates and commercial_benchmark_controls");
    }
    let g3d_guard = g3d["scope_guardrail"]
        .as_str()
        .context("g3d missing scope_guardrail")?;
    let gpr55_note = g3d["gpr55_role_note"]
        .as_str()
        .context("g3d missing gpr55_role_note")?;
    if !g3d_guard.to_ascii_lowercase().contains("preclinical") || !gpr55_note.contains("0.0") {
        bail!("g3d scope_guardrail or gpr55_role_note weakened or tampered");
    }
    let gpr55_w = g3d["gpr55_scoring_weight"]
        .as_f64()
        .context("g3d missing gpr55_scoring_weight")?;
    if !is_close(gpr55_w, 0.0, 1e-12, 1e-12) {
        bail!("g3d gpr55_scoring_weight must be 0.0, got {gpr55_w}");
    }

    let gen_utc = g3d["generated_utc"].as_str();
    let recomputed = score_gate3_from_inputs(repo_root, gen_utc)?;
    if g3d["deterministic_digest_sha256"] != recomputed["deterministic_digest_sha256"] {
        bail!("g3d deterministic_digest_sha256 does not match recomputation from inputs");
    }

    let rec_cands = g3d["ranked_candidates"]
        .as_array()
        .context("g3d ranked_candidates missing")?;
    let exp_cands = recomputed["ranked_candidates"]
        .as_array()
        .context("recomputed ranked_candidates missing")?;
    if rec_cands.len() != exp_cands.len() {
        bail!("g3d ranked_candidates length mismatch");
    }
    for (rec, exp) in rec_cands.iter().zip(exp_cands.iter()) {
        let cid = rec["candidate_id"].as_str().unwrap_or("unknown");
        check_row_sha256(rec, &format!("g3d ranked candidate {cid}"))?;
        if rec["candidate_id"] != exp["candidate_id"]
            || rec["gate3_eligible"] != exp["gate3_eligible"]
            || rec["ranks"] != exp["ranks"]
            || rec["provenance_sha256"] != exp["provenance_sha256"]
        {
            bail!("g3d candidate {cid} structural or rank mismatch");
        }
        let tier = tier_map.get(cid).map(String::as_str).unwrap_or("");
        let stereo_blocked = rec["criterion_3_synthesizability"]["has_unassigned_stereochemistry_flag"]
            .as_bool()
            != Some(false);
        let prod_ok =
            rec["criterion_3_synthesizability"]["rdkit_product_verified"].as_bool() == Some(true);
        let bb_ok =
            rec["criterion_3_synthesizability"]["all_building_blocks_consumed"].as_bool()
                == Some(true);
        let b2_ok = rec["criterion_1_3d_binding"]["boltz2_cnr2_status"].as_str() == Some("pass");
        let md_ok =
            rec["criterion_1_3d_binding"]["openmm_md_cnr2_status"].as_str() == Some("pass");
        if (tier.starts_with("tier_4_") || stereo_blocked || !prod_ok || !bb_ok || !b2_ok || !md_ok)
            && rec["gate3_eligible"].as_bool() == Some(true)
        {
            bail!(
                "blocked or C1/C3-incomplete candidate {cid} (tier={tier}, stereo={stereo_blocked}, prod={prod_ok}, bb={bb_ok}, b2={b2_ok}, md={md_ok}) cannot be marked gate3_eligible"
            );
        }
        for (sec, keys) in [
            (
                "criterion_1_3d_binding",
                vec![
                    "base_structural_score",
                    "cb2_active_dg_kcal",
                    "cb2_active_strain_kcal",
                    "ddg_cb2_over_cb1_active",
                    "docking_only_score",
                    "physics_depth_bonus",
                    "score",
                ],
            ),
            (
                "criterion_2_oncology_safety",
                vec![
                    "abcb1_inhibition_prob",
                    "abcg2_inhibition_prob",
                    "bbb_physicochemical_efflux_score",
                    "ad_extrapolation_penalty",
                    "c2a_cyp_efflux_score",
                    "c2b_ici_safety_score",
                    "cb2_active_minus_inactive_kcal",
                    "cyp2c19_prob",
                    "cyp2c9_prob",
                    "cyp3a4_ic50_um_informational",
                    "cyp3a4_prob",
                    "mechanistic_ici_risk_score",
                ],
            ),
            (
                "criterion_3_synthesizability",
                vec!["rdkit_sa_score", "score"],
            ),
            (
                "composite_scores",
                vec![
                    "primary_weighted",
                    "equal_weights",
                    "safety_heavy",
                    "docking_only_equal_depth",
                ],
            ),
        ] {
            for k in keys {
                let rv = rec[sec][k]
                    .as_f64()
                    .with_context(|| format!("g3d candidate {cid} missing {sec}.{k}"))?;
                let ev = exp[sec][k]
                    .as_f64()
                    .with_context(|| format!("recomputed candidate {cid} missing {sec}.{k}"))?;
                if !is_close(rv, ev, 1e-12, 1e-12) {
                    bail!("g3d candidate {cid} {sec}.{k} drift: {rv} != {ev}");
                }
            }
        }
    }

    if g3d["summary"] != recomputed["summary"]
        || g3d["sensitivity_summary"] != recomputed["sensitivity_summary"]
        || g3d["proposal_awaiting_maintainer"] != recomputed["proposal_awaiting_maintainer"]
    {
        bail!("g3d summary/sensitivity/proposal mismatch against recomputation");
    }

    let expected_dossier = render_gate3_dossier(repo_root)?;
    let disk_dossier = fs::read_to_string(
        repo_root
            .join("dossiers")
            .join("gate3_oncology_safety_synthesizability.md"),
    )?;
    if disk_dossier != expected_dossier {
        bail!("dossiers/gate3_oncology_safety_synthesizability.md does not match deterministic render");
    }
    let expected_mirror = render_gate3_decision_mirror(repo_root)?;
    let disk_mirror = fs::read_to_string(
        repo_root
            .join("docs")
            .join("gate_decisions")
            .join("gate3.md"),
    )?;
    if disk_mirror != expected_mirror {
        bail!("docs/gate_decisions/gate3.md does not match deterministic render");
    }

    Ok(json!({
        "status": "validated",
        "candidates": rec_cands.len(),
        "gate3_eligible": g3d["summary"]["gate3_eligible_count"],
        "proposed_cns_pick": g3d["proposal_awaiting_maintainer"]["proposed_cns_pick"],
        "proposed_peripheral_pick": g3d["proposal_awaiting_maintainer"]["proposed_peripheral_pick"],
        "recommended_pick": g3d["recommended_pick"],
        "decided_by": g3d["decided_by"],
        "decision_utc": g3d["decision_utc"],
        "peripheral_cohort_disposition": g3d["peripheral_cohort_disposition"],
        "gate3_decision_status": g3d["gate3_decision_status"],
        "digest": g3d["deterministic_digest_sha256"]
    }))
}

pub fn validate_gate3_offline(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    let pins = load_gate3_tool_pins(repo_root)?;
    verify_licenses_pins_and_isolation(repo_root, &pins)?;

    let progress = load_json(&curated.join("PROGRESS.json"))?;
    let gate3_prog = progress["gates"]
        .get("gate3")
        .context("PROGRESS.json missing gates.gate3")?;
    verify_gate3_decision_lock(gate3_prog)?;
    if !is_close(
        gate3_prog["gpr55_scoring_weight"].as_f64().unwrap_or(-1.0),
        0.0,
        1e-12,
        1e-12,
    ) {
        bail!("PROGRESS.json gates.gate3.gpr55_scoring_weight must be 0.0");
    }

    let pkg5e = load_json(&curated.join("5e_gate3_evidence_package.json"))?;
    let mut leads_5e = BTreeMap::new();
    for c in pkg5e["lead_gate3_evidence_candidates"]
        .as_array()
        .context("5e lead_gate3_evidence_candidates missing")?
    {
        let cid = c["candidate_id"]
            .as_str()
            .context("5e lead missing candidate_id")?;
        leads_5e.insert(cid.to_string(), c.clone());
    }

    verify_g3e_md(repo_root, &curated)?;
    verify_g3a_cyp_efflux(repo_root, &curated, &pins, &leads_5e)?;
    verify_g3b_ici_evidence(&curated, &leads_5e)?;
    let tier_map = verify_g3c_synthesis(&curated, &leads_5e)?;
    verify_g3d_decision_and_dossiers(repo_root, &curated, &tier_map, gate3_prog)
}

fn verify_prior_gates_and_phases_immutable(repo_root: &Path) -> Result<()> {
    verify_immutable_record_vs_baseline(repo_root)?;
    let mut protected = vec![
        "docs/gate_decisions/gate1.md".to_string(),
        "docs/gate_decisions/gate2.md".to_string(),
        "dossiers/gate1_pancancer_ranking.md".to_string(),
        "dossiers/gate2_specificity_filter.md".to_string(),
        "dossiers/phase4_qsar_screening.md".to_string(),
        "dossiers/phase5_3d_physics_gate3_evidence.md".to_string(),
    ];
    for entry in fs::read_dir(repo_root.join("data").join("curated"))? {
        let p = entry?.path();
        let Some(name) = p.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        if matches!(
            name.as_bytes().first(),
            Some(b'1' | b'2' | b'3' | b'4' | b'5')
        ) {
            protected.push(format!("data/curated/{name}"));
        }
    }
    let out = Command::new("git")
        .arg("diff")
        .arg("--name-only")
        .arg(PHASE5_BASELINE_COMMIT)
        .arg("--")
        .args(&protected)
        .current_dir(repo_root)
        .output()
        .context("running git diff immutability check vs Phase 5 baseline")?;
    if !out.status.success() {
        bail!(
            "git diff against {PHASE5_BASELINE_COMMIT} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    let changed = String::from_utf8_lossy(&out.stdout);
    if !changed.trim().is_empty() {
        bail!(
            "Immutable Gate 1/2 or Phase 3/4/5 curated files modified relative to {PHASE5_BASELINE_COMMIT}:\n{changed}"
        );
    }
    Ok(())
}

pub fn verify_gate3_integrity(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    let mut summary = validate_gate3_offline(repo_root)?;
    verify_gate3_checkpoint(repo_root, &curated)?;
    if repo_root.join(".git").exists() {
        verify_prior_gates_and_phases_immutable(repo_root)?;
    }
    if let Some(obj) = summary.as_object_mut() {
        obj.insert("checkpoint_and_manifest_verified".to_string(), Value::Bool(true));
        obj.insert(
            "prior_phases_immutability_verified".to_string(),
            Value::Bool(repo_root.join(".git").exists()),
        );
    }
    Ok(summary)
}

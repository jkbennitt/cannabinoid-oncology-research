use crate::{VirtualScreenReport, load_and_verify_manifest};
use crate::phase5_cofolding::{CofoldingReport, compute_pdb_complex_plif, recompute_cofolding_digest};
use crate::phase5_docking::{
    DECOY_MIN_GAP_KCAL, DockingRankingsReport, REDOCK_MAX_RMSD_ANGSTROM, classify_strain_tier,
    compute_structural_score, recompute_docking_digest,
};
use crate::phase5_md::{MdStabilityReport, evaluate_md_stability, recompute_md_digest};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::checkpoint::{PHASE4_BASELINE_COMMIT, PHASE5_STEPS, verify_phase5_checkpoint};
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, is_close, py_round, sha256_file, utc_now_iso,
};
use cannabis_onc_core::{EvidenceTier, LicenseLane, tabular};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use std::process::Command;

const PNG_MAGIC: &[u8; 8] = b"\x89PNG\r\n\x1a\n";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Phase5ToolPinsConfig {
    pub schema_version: String,
    pub phase5_steps: Vec<String>,
    pub phase4_baseline_commit: String,
    pub forbidden_clinical_or_hype_phrases: Vec<String>,
    pub required_license_files: Vec<String>,
    pub pinned_tools: BTreeMap<String, Value>,
}

pub fn load_phase5_tool_pins(repo_root: &Path) -> Result<Phase5ToolPinsConfig> {
    let path = repo_root
        .join("data")
        .join("config")
        .join("phase5_tool_pins.json");
    let raw = fs::read_to_string(&path)
        .with_context(|| format!("reading {}", path.display()))?;
    serde_json::from_str(&raw).with_context(|| format!("parsing {}", path.display()))
}

fn check_forbidden_phrases(text: &str, label: &str, phrases: &[String]) -> Result<()> {
    let lower = text.to_ascii_lowercase();
    for phrase in phrases {
        if phrase == "/Users/" {
            if text.contains("/Users/") {
                bail!("{label} contains machine-local /Users/ path");
            }
        } else if lower.contains(&phrase.to_ascii_lowercase()) {
            bail!("{label} contains forbidden clinical/hype phrase '{phrase}'");
        }
    }
    Ok(())
}

fn verify_row_hash(val: &Value, label: &str) -> Result<()> {
    let obj = val
        .as_object()
        .with_context(|| format!("{label} must be JSON object"))?;
    let recorded = obj
        .get("provenance_sha256")
        .and_then(|v| v.as_str())
        .with_context(|| format!("{label} missing provenance_sha256"))?;
    let expected = canonical_row_sha256(obj);
    if recorded != expected {
        bail!("{label} provenance_sha256 mismatch: {recorded} != {expected}");
    }
    Ok(())
}

pub fn verify_immutable_record_vs_baseline(repo_root: &Path) -> Result<()> {
    if repo_root
        .join("docs")
        .join("gate_decisions")
        .join("gate3.md")
        .exists()
    {
        bail!("docs/gate_decisions/gate3.md must not exist; Gate 3 is maintainer-only");
    }
    let immutable_paths = [
        "docs/gate_decisions/gate1.md",
        "docs/gate_decisions/gate2.md",
        "dossiers/gate1_pancancer_ranking.md",
        "dossiers/gate2_specificity_filter.md",
        "dossiers/phase4_qsar_screening.md",
    ];
    for rel in immutable_paths {
        let spec = format!("{PHASE4_BASELINE_COMMIT}:{rel}");
        let out = Command::new("git")
            .args(["show", &spec])
            .current_dir(repo_root)
            .output()
            .with_context(|| format!("running git show {spec}"))?;
        if !out.status.success() {
            bail!(
                "git show {spec} failed: {}",
                String::from_utf8_lossy(&out.stderr)
            );
        }
        let disk = fs::read(repo_root.join(rel))
            .with_context(|| format!("reading immutable file {rel}"))?;
        if disk != out.stdout {
            bail!("immutable record {rel} drifted from Phase 4 baseline commit {PHASE4_BASELINE_COMMIT}");
        }
    }
    Ok(())
}

pub fn validate_phase5_offline(repo_root: &Path) -> Result<Value> {
    let pins = load_phase5_tool_pins(repo_root)?;
    for rel in &pins.required_license_files {
        let lp = repo_root.join(rel);
        if !lp.is_file() {
            bail!("missing required Phase 5 license file: {rel}");
        }
        let sz = fs::metadata(&lp)?.len();
        if sz < 80 {
            bail!("license file {rel} is unexpectedly empty ({sz} bytes)");
        }
    }

    let curated = repo_root.join("data").join("curated");

    let s5a_raw = fs::read_to_string(curated.join("5a_pocket_selectivity_map.json"))?;
    let s5a: Value = serde_json::from_str(&s5a_raw)?;
    if s5a["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("5a license_lane must be permissive_core");
    }
    if s5a["evidence_tier"].as_str() != Some("in_silico") {
        bail!("5a evidence_tier must be in_silico");
    }
    let s5a_obj = s5a.as_object().context("5a root must be object")?;
    let rec_5a_dig = s5a["deterministic_digest_sha256"]
        .as_str()
        .context("5a missing deterministic_digest_sha256")?;
    let mut s5a_stripped = s5a_obj.clone();
    s5a_stripped.remove("deterministic_digest_sha256");
    if canonical_row_sha256(&s5a_stripped) != rec_5a_dig {
        bail!("5a deterministic_digest_sha256 mismatch");
    }
    for (idx, t) in s5a["targets"]
        .as_array()
        .context("5a targets must be array")?
        .iter()
        .enumerate()
    {
        verify_row_hash(t, &format!("5a.targets[{idx}]"))?;
        let af_rel = t["alphafold_clean_pdb_relpath"]
            .as_str()
            .context("5a target missing alphafold_clean_pdb_relpath")?;
        let af_sha = t["alphafold_clean_pdb_sha256"]
            .as_str()
            .context("5a target missing alphafold_clean_pdb_sha256")?;
        if sha256_file(&repo_root.join(af_rel))? != af_sha {
            bail!("5a AlphaFold PDB SHA mismatch for {af_rel}");
        }
    }
    for (idx, tpl) in s5a["experimental_templates"]
        .as_array()
        .context("5a experimental_templates must be array")?
        .iter()
        .enumerate()
    {
        verify_row_hash(tpl, &format!("5a.experimental_templates[{idx}]"))?;
        let rec_rel = tpl["clean_receptor_pdb_relpath"]
            .as_str()
            .context("5a template missing clean_receptor_pdb_relpath")?;
        let rec_sha = tpl["clean_receptor_pdb_sha256"]
            .as_str()
            .context("5a template missing clean_receptor_pdb_sha256")?;
        if sha256_file(&repo_root.join(rec_rel))? != rec_sha {
            bail!("5a receptor PDB SHA mismatch for {rec_rel}");
        }
        let lig_rel = tpl["clean_ligand_pdb_relpath"]
            .as_str()
            .context("5a template missing clean_ligand_pdb_relpath")?;
        let lig_sha = tpl["clean_ligand_pdb_sha256"]
            .as_str()
            .context("5a template missing clean_ligand_pdb_sha256")?;
        if sha256_file(&repo_root.join(lig_rel))? != lig_sha {
            bail!("5a ligand PDB SHA mismatch for {lig_rel}");
        }
    }
    for (idx, col) in s5a["pocket_selectivity_columns"]
        .as_array()
        .context("5a pocket_selectivity_columns must be array")?
        .iter()
        .enumerate()
    {
        verify_row_hash(col, &format!("5a.pocket_selectivity_columns[{idx}]"))?;
    }
    let pc5a = &s5a["positive_controls"];
    let tm_cb1 = pc5a["cb2_cb1_shared_7tm_fold_tm_gt_0_70"]
        .as_f64()
        .context("5a missing cb2_cb1 TM score")?;
    let tm_gpr55 = pc5a["cb2_gpr55_distant_orphan_tm_gt_0_50"]
        .as_f64()
        .context("5a missing cb2_gpr55 TM score")?;
    let id_gpr55 = pc5a["cb2_gpr55_seq_identity_lt_0_25"]
        .as_f64()
        .context("5a missing cb2_gpr55 seq identity")?;
    let drv_cnt = pc5a["cb2_selectivity_driver_count"]
        .as_u64()
        .context("5a missing driver count")?;
    let recomputed_5a_pc = tm_cb1 >= 0.70
        && tm_gpr55 >= 0.50
        && id_gpr55 < 0.25
        && drv_cnt > 0
        && !s5a["cb2_selectivity_driver_residues"]
            .as_array()
            .context("5a missing driver list")?
            .is_empty();
    if pc5a["all_passed"].as_bool() != Some(recomputed_5a_pc) || !recomputed_5a_pc {
        bail!("5a positive controls recomputation failed");
    }

    let s5b_raw = fs::read_to_string(curated.join("5b_docking_rankings.json"))?;
    let s5b: DockingRankingsReport = serde_json::from_str(&s5b_raw)?;
    if s5b.license_lane != LicenseLane::PermissiveCore {
        bail!("5b license_lane must be permissive_core");
    }
    if s5b.evidence_tier != EvidenceTier::InSilico {
        bail!("5b evidence_tier must be in_silico");
    }
    if s5b.gpr55_scoring_weight != 0.0 {
        bail!("5b gpr55_scoring_weight must be 0.0");
    }
    if s5b.total_shortlist_candidates != 46 || s5b.candidates.len() != 46 {
        bail!("5b must cover all 46 Phase 4 shortlist candidates");
    }
    let (pq_rows, _) = tabular::parquet_metadata_summary(&curated.join("5b_docking_poses.parquet"))?;
    if pq_rows < 300 {
        bail!("5b_docking_poses.parquet expected >= 300 pose rows, got {pq_rows}");
    }
    for pc in &s5b.positive_controls {
        let exp_pass = pc.heavy_atom_rmsd_angstrom <= REDOCK_MAX_RMSD_ANGSTROM;
        if pc.passed != exp_pass || !exp_pass {
            bail!(
                "5b positive control {} on {} failed recomputation (rmsd={})",
                pc.ligand_id,
                pc.receptor_key,
                pc.heavy_atom_rmsd_angstrom
            );
        }
    }
    for nc in &s5b.negative_controls {
        let exp_delta = py_round(
            nc.decoy_best_affinity_kcal_mol - nc.native_best_affinity_kcal_mol,
            3,
        );
        if !is_close(nc.delta_affinity_kcal_mol, exp_delta, 1e-12, 1e-6) {
            bail!("5b negative control delta mismatch for {}", nc.decoy_id);
        }
        let exp_pass = nc.delta_affinity_kcal_mol >= DECOY_MIN_GAP_KCAL;
        if nc.passed != exp_pass || !exp_pass {
            bail!(
                "5b negative control {} on {} failed recomputation (delta={})",
                nc.decoy_id,
                nc.receptor_key,
                nc.delta_affinity_kcal_mol
            );
        }
    }

    let mut recomputed_strain_ok = 0usize;
    for cand in &s5b.candidates {
        if cand.license_lane != LicenseLane::PermissiveCore || cand.evidence_tier != EvidenceTier::InSilico {
            bail!("5b candidate {} violates lane/tier", cand.candidate_id);
        }
        if cand.gpr55_scoring_weight != 0.0 {
            bail!("5b candidate {} has non-zero gpr55_scoring_weight", cand.candidate_id);
        }
        let (exp_tier, exp_pass) = classify_strain_tier(cand.cb2_active_strain_kcal);
        if cand.cb2_active_strain_tier != exp_tier || cand.cb2_active_strain_pass != exp_pass {
            bail!("5b strain tier/pass mismatch for {}", cand.candidate_id);
        }
        if exp_pass {
            recomputed_strain_ok += 1;
        }
        let exp_ddg = py_round(cand.cb2_active_dg - cand.cb1_active_dg, 3);
        if !is_close(cand.ddg_cb2_over_cb1_active, exp_ddg, 1e-12, 1e-6) {
            bail!("5b ddg_cb2_over_cb1_active mismatch for {}", cand.candidate_id);
        }
        let exp_ag_ant = py_round(cand.cb2_active_dg - cand.cb2_inactive_dg, 3);
        if !is_close(cand.ddg_cb2_agonist_over_antagonist, exp_ag_ant, 1e-12, 1e-6) {
            bail!("5b ddg_cb2_agonist_over_antagonist mismatch for {}", cand.candidate_id);
        }
        let exp_score = compute_structural_score(
            cand.cb2_active_dg,
            cand.ddg_cb2_over_cb1_active,
            cand.cb2_active_strain_kcal,
            cand.cb2_driver_contact_count,
            cand.cb2_active_strain_pass,
        );
        if !is_close(cand.structural_score, exp_score, 1e-12, 1e-6) {
            bail!(
                "5b structural_score mismatch for {}: {} != {exp_score}",
                cand.candidate_id,
                cand.structural_score
            );
        }
        let cand_val = serde_json::to_value(cand)?;
        verify_row_hash(&cand_val, &format!("5b.candidates.{}", cand.candidate_id))?;
    }
    if recomputed_strain_ok != s5b.strain_qualified_cb2_active_count {
        bail!(
            "5b strain_qualified_cb2_active_count mismatch: {recomputed_strain_ok} != {}",
            s5b.strain_qualified_cb2_active_count
        );
    }
    for (ctx_name, elig_fn, rank_fn) in [
        (
            "gbm",
            (|c: &crate::phase5_docking::CandidateDockingSummary| c.gbm_eligible)
                as fn(&crate::phase5_docking::CandidateDockingSummary) -> bool,
            (|c: &crate::phase5_docking::CandidateDockingSummary| c.gbm_structural_rank)
                as fn(&crate::phase5_docking::CandidateDockingSummary) -> Option<usize>,
        ),
        (
            "brca",
            |c| c.brca_eligible,
            |c| c.brca_structural_rank,
        ),
        (
            "paad",
            |c| c.paad_eligible,
            |c| c.paad_structural_rank,
        ),
    ] {
        let mut sorted: Vec<_> = s5b.candidates.iter().filter(|c| elig_fn(c)).collect();
        sorted.sort_by(|a, b| {
            b.structural_score
                .total_cmp(&a.structural_score)
                .then_with(|| a.cb2_active_dg.total_cmp(&b.cb2_active_dg))
                .then_with(|| a.candidate_id.cmp(&b.candidate_id))
        });
        for (i, c) in sorted.iter().enumerate() {
            if rank_fn(c) != Some(i + 1) {
                bail!("5b {ctx_name} rank mismatch for {}", c.candidate_id);
            }
        }
    }
    if recompute_docking_digest(&s5b)? != s5b.deterministic_digest_sha256 {
        bail!("5b deterministic_digest_sha256 mismatch");
    }

    let s5c_raw = fs::read_to_string(curated.join("5c_cofolding_plif.json"))?;
    let s5c: CofoldingReport = serde_json::from_str(&s5c_raw)?;
    if s5c.license_lane != LicenseLane::PermissiveCore || s5c.evidence_tier != EvidenceTier::InSilico {
        bail!("5c violates PermissiveCore or in_silico tier");
    }
    if s5c.engine != "boltz2" || s5c.engine_license != "MIT" || s5c.gpr55_scoring_weight != 0.0 {
        bail!("5c must enforce MIT boltz2 engine and zero GPR55 weight");
    }
    if s5c.total_complexes != s5c.complexes.len() {
        bail!(
            "5c total_complexes mismatch: {} != {}",
            s5c.total_complexes,
            s5c.complexes.len()
        );
    }
    let mut recomputed_gpr55 = 0usize;
    let mut c5_ctrl_count = 0usize;
    let mut c5_ctrl_ok = true;
    for entry in &s5c.complexes {
        if entry.engine != "boltz2" || entry.engine_license != "MIT" {
            bail!("5c entry {} violates MIT boltz2 rule", entry.complex_id);
        }
        if entry.receptor_symbol == "GPR55" {
            recomputed_gpr55 += 1;
        }
        if entry.role == "structural_positive_control" {
            c5_ctrl_count += 1;
            let pass = entry.complex_plddt >= 0.70
                && entry
                    .receptor_ca_rmsd_vs_crystal_angstrom
                    .is_some_and(|r| r <= 3.5);
            if !pass {
                c5_ctrl_ok = false;
            }
        }
        let pdb_path = repo_root.join(&entry.cofolded_pdb_relpath);
        if sha256_file(&pdb_path)? != entry.cofolded_pdb_sha256 {
            bail!("5c PDB SHA mismatch for {}", entry.cofolded_pdb_relpath);
        }
        let recomputed_plif = compute_pdb_complex_plif(&pdb_path)?;
        if recomputed_plif != entry.plif {
            bail!("5c Rust-recomputed 3D PLIF mismatch for {}", entry.complex_id);
        }
        let eval = serde_json::to_value(entry)?;
        verify_row_hash(&eval, &format!("5c.complexes.{}", entry.complex_id))?;
    }
    if recomputed_gpr55 != s5c.gpr55_complex_count || recomputed_gpr55 == 0 {
        bail!(
            "5c gpr55_complex_count recomputation failed: {recomputed_gpr55} vs {}",
            s5c.gpr55_complex_count
        );
    }
    if c5_ctrl_count == 0 || !c5_ctrl_ok || !s5c.positive_controls_passed {
        bail!("5c positive_controls_passed recomputation failed");
    }
    if recompute_cofolding_digest(&s5c)? != s5c.deterministic_digest_sha256 {
        bail!("5c deterministic_digest_sha256 mismatch");
    }

    let s5d_raw = fs::read_to_string(curated.join("5d_md_stability.json"))?;
    let s5d: MdStabilityReport = serde_json::from_str(&s5d_raw)?;
    if s5d.license_lane != LicenseLane::PermissiveCore || s5d.evidence_tier != EvidenceTier::InSilico {
        bail!("5d violates PermissiveCore or in_silico tier");
    }
    if s5d.gpr55_scoring_weight != 0.0 {
        bail!("5d must keep gpr55_scoring_weight == 0.0");
    }
    if s5d.total_complexes != s5d.trajectories.len() {
        bail!(
            "5d total_complexes mismatch: {} != {}",
            s5d.total_complexes,
            s5d.trajectories.len()
        );
    }
    let mut recomputed_md_ok = 0usize;
    let mut md_ctrl_count = 0usize;
    let mut md_ctrl_ok = true;
    for tr in &s5d.trajectories {
        let pdb_path = repo_root.join(&tr.medoid_pdb_relpath);
        if sha256_file(&pdb_path)? != tr.medoid_pdb_sha256 {
            bail!("5d medoid PDB SHA mismatch for {}", tr.medoid_pdb_relpath);
        }
        let recomputed_plif = compute_pdb_complex_plif(&pdb_path)?;
        if recomputed_plif != tr.medoid_plif {
            bail!("5d Rust-recomputed medoid PLIF mismatch for {}", tr.complex_id);
        }
        let exp_stable = evaluate_md_stability(
            tr.ligand_rmsd_mean_angstrom,
            tr.pocket_contact_persistence,
            tr.final_potential_energy_kj_mol,
        );
        if tr.md_stable_pass != exp_stable {
            bail!("5d md_stable_pass recomputation mismatch for {}", tr.complex_id);
        }
        if tr.role == "positive_control" {
            md_ctrl_count += 1;
            if !exp_stable {
                md_ctrl_ok = false;
            }
        }
        if exp_stable {
            recomputed_md_ok += 1;
        }
        let tval = serde_json::to_value(tr)?;
        verify_row_hash(&tval, &format!("5d.trajectories.{}", tr.complex_id))?;
    }
    if recomputed_md_ok != s5d.stable_complex_count {
        bail!("5d stable_complex_count mismatch");
    }
    if md_ctrl_count == 0 || !md_ctrl_ok || !s5d.positive_control_stable {
        bail!("5d positive_control_stable recomputation failed");
    }
    if recompute_md_digest(&s5d)? != s5d.deterministic_digest_sha256 {
        bail!("5d deterministic_digest_sha256 mismatch");
    }

    let s5e_raw = fs::read_to_string(curated.join("5e_gate3_evidence_package.json"))?;
    check_forbidden_phrases(
        &s5e_raw,
        "5e_gate3_evidence_package.json",
        &pins.forbidden_clinical_or_hype_phrases,
    )?;
    let s5e: Value = serde_json::from_str(&s5e_raw)?;
    if s5e["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("5e license_lane must be permissive_core");
    }
    if s5e["evidence_tier"].as_str() != Some("in_silico") {
        bail!("5e evidence_tier must be in_silico");
    }
    if s5e["gpr55_scoring_weight"].as_f64() != Some(0.0) {
        bail!("5e gpr55_scoring_weight must be 0.0");
    }
    if s5e["gate3_decision_status"].as_str() != Some("pending_maintainer_review")
        || !s5e["recommended_pick"].is_null()
    {
        bail!("5e Gate 3 decision must remain unlocked and pending_maintainer_review");
    }
    let rec_5e_dig = s5e["deterministic_digest_sha256"]
        .as_str()
        .context("5e missing deterministic_digest_sha256")?;
    let mut s5e_stripped = s5e.as_object().context("5e must be object")?.clone();
    s5e_stripped.remove("deterministic_digest_sha256");
    if canonical_row_sha256(&s5e_stripped) != rec_5e_dig {
        bail!("5e deterministic_digest_sha256 mismatch");
    }
    for fig in s5e["figures"].as_array().context("5e figures must be array")? {
        let rel = fig["relpath"].as_str().context("figure missing relpath")?;
        let sha = fig["sha256"].as_str().context("figure missing sha256")?;
        let fpath = repo_root.join(rel);
        let bytes = fs::read(&fpath).with_context(|| format!("missing figure {rel}"))?;
        if bytes.len() < 1000 || &bytes[..8] != PNG_MAGIC {
            bail!("figure {rel} is not a valid rendered PNG");
        }
        if sha256_file(&fpath)? != sha {
            bail!("figure {rel} SHA-256 mismatch");
        }
    }

    let dossier_path = repo_root
        .join("dossiers")
        .join("phase5_3d_physics_gate3_evidence.md");
    let dossier_text = fs::read_to_string(&dossier_path)
        .with_context(|| format!("reading {}", dossier_path.display()))?;
    check_forbidden_phrases(
        &dossier_text,
        "dossiers/phase5_3d_physics_gate3_evidence.md",
        &pins.forbidden_clinical_or_hype_phrases,
    )?;

    Ok(json!({
        "status": "PHASE5_OFFLINE_VALIDATED",
        "shortlist_candidates": s5b.total_shortlist_candidates,
        "strain_qualified_cb2_active": s5b.strain_qualified_cb2_active_count,
        "docking_poses_parquet_rows": pq_rows,
        "boltz2_complexes": s5c.total_complexes,
        "boltz2_gpr55_complexes": s5c.gpr55_complex_count,
        "openmm_md_trajectories": s5d.total_complexes,
        "openmm_md_stable": s5d.stable_complex_count,
        "figures_verified": s5e["figures"].as_array().map(|a| a.len()).unwrap_or(0),
        "gate3_status": s5e["gate3_decision_status"],
    }))
}

pub fn verify_phase5_integrity(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    verify_phase5_checkpoint(repo_root, &curated)?;
    verify_immutable_record_vs_baseline(repo_root)?;

    let progress_raw = fs::read_to_string(curated.join("PROGRESS.json"))?;
    let progress: Value = serde_json::from_str(&progress_raw)?;
    for step_name in PHASE5_STEPS {
        let st = progress["steps"]
            .get(*step_name)
            .with_context(|| format!("missing Phase 5 step {step_name} in PROGRESS.json"))?;
        if st["status"].as_str() != Some("done") {
            bail!("Phase 5 step {step_name} status must be done");
        }
    }

    let shards_dir = repo_root.join("data").join("manifests").join("shards");
    let mut shard_files = BTreeSet::new();
    for entry in fs::read_dir(&shards_dir)? {
        let p = entry?.path();
        if p.extension().and_then(|s| s.to_str()) == Some("json") {
            let _ = load_and_verify_manifest(&p)?;
            if let Some(name) = p.file_name().and_then(|s| s.to_str()) {
                shard_files.insert(name.to_string());
            }
        }
    }
    for req in [
        "phase5_vina_CNR2_active_agonist.json",
        "phase5_vina_CNR2_inactive_antagonist.json",
        "phase5_vina_CNR1_active_agonist.json",
        "phase5_vina_CNR1_inactive_antagonist.json",
        "phase5_vina_GPR55_active_agonist.json",
        "phase5_boltz2_all46.json",
        "phase5_openmm_popc.json",
    ] {
        if !shard_files.contains(req) {
            bail!("missing required Phase 5 shard manifest: {req}");
        }
    }

    let summary = validate_phase5_offline(repo_root)?;

    let expected_dossier = render_phase5_dossier(repo_root)?;
    let actual_dossier = fs::read_to_string(
        repo_root
            .join("dossiers")
            .join("phase5_3d_physics_gate3_evidence.md"),
    )?;
    if expected_dossier != actual_dossier {
        bail!("dossiers/phase5_3d_physics_gate3_evidence.md drifted from deterministic renderer");
    }

    Ok(summary)
}

pub fn build_gate3_evidence_package(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    let s5a: Value = serde_json::from_str(&fs::read_to_string(curated.join("5a_pocket_selectivity_map.json"))?)?;
    let s5b: DockingRankingsReport = serde_json::from_str(&fs::read_to_string(curated.join("5b_docking_rankings.json"))?)?;
    let s5c: CofoldingReport = serde_json::from_str(&fs::read_to_string(curated.join("5c_cofolding_plif.json"))?)?;
    let s5d: MdStabilityReport = serde_json::from_str(&fs::read_to_string(curated.join("5d_md_stability.json"))?)?;
    let s4e: VirtualScreenReport = serde_json::from_str(&fs::read_to_string(curated.join("4e_rust_screened_shortlist.json"))?)?;
    let s1d: Value = serde_json::from_str(&fs::read_to_string(curated.join("1d_openfda_labels_ddi.json"))?)?;
    let s1c_sum: Value = serde_json::from_str(&fs::read_to_string(curated.join("1c_literature_summary.json"))?)?;
    let s1c_recs: Value = serde_json::from_str(&fs::read_to_string(curated.join("1c_literature_mechanisms_ici.json"))?)?;
    let s3d: Value = serde_json::from_str(&fs::read_to_string(curated.join("3d_synthesis_precedents.json"))?)?;
    let pins = load_phase5_tool_pins(repo_root)?;

    let s4e_by_id: BTreeMap<String, _> = s4e
        .shortlist
        .iter()
        .map(|c| (c.candidate_id.clone(), c.clone()))
        .collect();
    let mut cofold_by_lig: BTreeMap<String, Vec<_>> = BTreeMap::new();
    for entry in &s5c.complexes {
        cofold_by_lig
            .entry(entry.ligand_id.clone())
            .or_default()
            .push(entry.clone());
    }
    let mut md_by_lig: BTreeMap<String, Vec<_>> = BTreeMap::new();
    for tr in &s5d.trajectories {
        md_by_lig
            .entry(tr.ligand_id.clone())
            .or_default()
            .push(tr.clone());
    }

    let mut cyp_efflux_baseline = Vec::new();
    if let Some(labels) = s1d["labels"].as_array() {
        for lbl in labels {
            cyp_efflux_baseline.push(json!({
                "brand_name": lbl["brand_name"],
                "generic_name": lbl["generic_name"],
                "cyp_and_transporter_flags": lbl["cyp_and_transporter_flags"],
                "source_id": lbl["source_id"],
            }));
        }
    }

    let mut ici_records = Vec::new();
    if let Some(recs) = s1c_recs.as_array() {
        for r in recs {
            let ec = r["endpoint_class"].as_str();
            let sig = r["ici_signal"].as_str();
            if ec == Some("ici_interaction") || sig.is_some_and(|s| s != "not_applicable") {
                ici_records.push(json!({
                    "pmid": r["pmid"],
                    "title": r["title"],
                    "ici_signal": r["ici_signal"],
                    "evidence_tier": r["evidence_tier"],
                    "endpoint_class": r["endpoint_class"],
                }));
            }
        }
    }

    let mut lead_evidence = Vec::new();
    let mut sorted_cands = s5b.candidates.clone();
    sorted_cands.sort_by(|a, b| {
        b.structural_score
            .total_cmp(&a.structural_score)
            .then_with(|| a.candidate_id.cmp(&b.candidate_id))
    });
    for c in sorted_cands.iter().take(15) {
        let s4_cand = &s4e_by_id[&c.candidate_id];
        let cf_list = cofold_by_lig.get(&c.candidate_id).cloned().unwrap_or_default();
        let md_list = md_by_lig.get(&c.candidate_id).cloned().unwrap_or_default();
        let lipophilic_cyp_flag = s4_cand.clogp > 3.5 || s4_cand.mw > 400.0;
        let efflux_bbb_flag = c.gbm_eligible && (s4_cand.tpsa > 90.0 || s4_cand.hbd > 2);
        lead_evidence.push(json!({
            "candidate_id": c.candidate_id,
            "parent_id": c.parent_id,
            "isomeric_smiles": c.isomeric_smiles,
            "gbm_eligible": c.gbm_eligible,
            "brca_eligible": c.brca_eligible,
            "paad_eligible": c.paad_eligible,
            "gbm_structural_rank": c.gbm_structural_rank,
            "brca_structural_rank": c.brca_structural_rank,
            "paad_structural_rank": c.paad_structural_rank,
            "structural_score": c.structural_score,
            "cb2_active_dg": c.cb2_active_dg,
            "cb1_active_dg": c.cb1_active_dg,
            "ddg_cb2_over_cb1_active": c.ddg_cb2_over_cb1_active,
            "cb2_active_strain_kcal": c.cb2_active_strain_kcal,
            "cb2_active_strain_tier": c.cb2_active_strain_tier,
            "cb2_driver_contacts": c.cb2_driver_contacts,
            "cns_mpo": s4_cand.cns_mpo,
            "clogp": s4_cand.clogp,
            "tpsa": s4_cand.tpsa,
            "sa_score": s4_cand.sa_score,
            "mmpa_transform": s4_cand.mmpa_transform,
            "parent_has_pubchem_vendors": s4_cand.parent_has_pubchem_vendors,
            "parent_ord_hits": s4_cand.parent_ord_hits,
            "parent_patent_hits": s4_cand.parent_patent_hits,
            "route_accessibility_note": format!(
                "SA score {:.2} via {} from ChEMBL parent {}; parent PubChem vendors={}, ORD hits={}, patent hits={} (analog synthesis validation deferred to Gate 3 wet-lab chemistry plan)",
                s4_cand.sa_score,
                s4_cand.mmpa_transform,
                c.parent_id,
                s4_cand.parent_has_pubchem_vendors,
                s4_cand.parent_ord_hits,
                s4_cand.parent_patent_hits
            ),
            "cyp_efflux_safety_flags": {
                "lipophilic_cyp3a4_2c9_screening_flag": lipophilic_cyp_flag,
                "cns_efflux_tpsa_hbd_flag": efflux_bbb_flag,
                "fda_cannabinoid_class_cyp_baseline": ["CYP2C9", "CYP2C19", "CYP3A4", "ABCB1", "ABCG2"],
                "ici_checkpoint_blunting_caution": "Observe clinical cannabis-ICI observational association (PMID 30670598, 32872248) and preclinical CB2 macrophage/T-cell immunomodulation; verify non-immunosuppressive window in syngeneic models prior to ICI combination.",
            },
            "boltz2_cofold_count": cf_list.len(),
            "boltz2_complexes": cf_list.iter().map(|x| json!({
                "receptor": x.receptor_symbol,
                "iptm": x.iptm,
                "complex_plddt": x.complex_plddt,
                "vina_rmsd": x.ligand_rmsd_vs_vina_angstrom,
            })).collect::<Vec<_>>(),
            "openmm_md_count": md_list.len(),
            "openmm_md_runs": md_list.iter().map(|x| json!({
                "receptor": x.receptor_symbol,
                "ligand_rmsd_mean_angstrom": x.ligand_rmsd_mean_angstrom,
                "pocket_contact_persistence": x.pocket_contact_persistence,
                "md_stable_pass": x.md_stable_pass,
            })).collect::<Vec<_>>(),
            "evidence_tier": "in_silico",
            "license_lane": "permissive_core",
        }));
    }

    let figure_rels = [
        ("pocket_selectivity", "dossiers/figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png"),
        ("top_gbm_cb2_complex", "dossiers/figures/phase5_top_gbm_cb2_complex.png"),
        ("top_peripheral_cb2_complex", "dossiers/figures/phase5_top_peripheral_cb2_complex.png"),
        ("gpr55_boltz2_cofold", "dossiers/figures/phase5_gpr55_boltz2_cofold.png"),
    ];
    let mut figures = Vec::new();
    for (fig_id, rel) in figure_rels {
        let p = repo_root.join(rel);
        let sha = sha256_file(&p)?;
        figures.push(json!({
            "figure_id": fig_id,
            "relpath": rel,
            "sha256": sha,
        }));
    }

    let now_utc = utc_now_iso();
    let mut pkg = json!({
        "schema_version": "1.0",
        "generated_utc": now_utc,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_silico",
        "scope_guardrail": "Research and preclinical hypothesis generation only. Every Phase 5 output is in_silico / predicted; Gate 3 decision remains open for maintainer review.",
        "gate3_decision_status": "pending_maintainer_review",
        "recommended_pick": Value::Null,
        "gpr55_scoring_weight": 0.0,
        "gpr55_role_note": "Structural selectivity and Boltz-2 co-folding / OpenMM MD target only; remains QSAR-disqualified (weight 0.0) from Phase 4.",
        "phase5_summary_metrics": {
            "pocket_selectivity_columns": s5a["pocket_selectivity_columns"].as_array().map(|a| a.len()).unwrap_or(0),
            "cb2_selectivity_drivers": s5a["cb2_selectivity_driver_residues"].clone(),
            "docking_shortlist_total": s5b.total_shortlist_candidates,
            "docking_strain_qualified_cb2": s5b.strain_qualified_cb2_active_count,
            "docking_positive_controls_passed": s5b.positive_controls.iter().all(|c| c.passed),
            "docking_negative_controls_passed": s5b.negative_controls.iter().all(|c| c.passed),
            "boltz2_complexes": s5c.total_complexes,
            "boltz2_gpr55_complexes": s5c.gpr55_complex_count,
            "boltz2_positive_controls_passed": s5c.positive_controls_passed,
            "openmm_md_trajectories": s5d.total_complexes,
            "openmm_md_stable_count": s5d.stable_complex_count,
            "openmm_positive_control_stable": s5d.positive_control_stable,
        },
        "oncology_safety_context": {
            "fda_cannabinoid_labels": cyp_efflux_baseline,
            "ici_checkpoint_counts": s1c_sum["counts_by_ici_signal"],
            "ici_interaction_records": ici_records,
            "indication_regimen_notes": {
                "TCGA-GBM": "CNS penetrant target (CNS MPO >= 4); assess temozolomide + CYP3A4/2C9/ABCG2 compatibility.",
                "TCGA-BRCA": "Peripheral restriction desired (CNS MPO < 3.5); HER2+ CB2 pro-oncogenic subtype caveat (PMID 25855725) restricts hypothesis to HER2-negative / TNBC; check CYP3A4/2C8/ABCB1 vs taxanes, CDK4/6i, PARPi.",
                "TCGA-PAAD": "Peripheral restriction desired (CNS MPO < 3.5); gemcitabine uses non-CYP CDA clearance, whereas FOLFIRINOX irinotecan requires UGT1A1/CYP3A4/ABCG2 check; ICI restricted to MSI-H/dMMR subset."
            }
        },
        "synthesis_precedents_summary": s3d["summary"],
        "lead_gate3_evidence_candidates": lead_evidence,
        "figures": figures,
        "tool_and_license_inventory": pins.pinned_tools,
        "deterministic_digest_sha256": ""
    });

    if let Some(obj) = pkg.as_object_mut() {
        obj.remove("deterministic_digest_sha256");
        let dig = canonical_row_sha256(obj);
        obj.insert("deterministic_digest_sha256".to_string(), json!(dig));
    }

    let out_path = curated.join("5e_gate3_evidence_package.json");
    fs::write(&out_path, format!("{}\n", serde_json::to_string_pretty(&pkg)?))?;
    Ok(pkg)
}

pub fn render_phase5_dossier(repo_root: &Path) -> Result<String> {
    let curated = repo_root.join("data").join("curated");
    let s5a: Value = serde_json::from_str(&fs::read_to_string(curated.join("5a_pocket_selectivity_map.json"))?)?;
    let s5b: DockingRankingsReport = serde_json::from_str(&fs::read_to_string(curated.join("5b_docking_rankings.json"))?)?;
    let s5c: CofoldingReport = serde_json::from_str(&fs::read_to_string(curated.join("5c_cofolding_plif.json"))?)?;
    let s5d: MdStabilityReport = serde_json::from_str(&fs::read_to_string(curated.join("5d_md_stability.json"))?)?;
    let s5e: Value = serde_json::from_str(&fs::read_to_string(curated.join("5e_gate3_evidence_package.json"))?)?;

    let mut md = String::new();
    md.push_str("# Phase 5 3D Structural Selectivity, Docking, Co-Folding & Molecular Dynamics Evidence Dossier\n\n");
    md.push_str("> [!IMPORTANT]\n");
    md.push_str("> **Preclinical Research Scope Only (`evidence_tier: in_silico` | `license_lane: permissive_core`):** ");
    md.push_str("All Phase 5 energies, poses, Boltz-2 co-folds, and OpenMM trajectories are **in silico computational hypotheses** for experimental wet-lab prioritization. ");
    md.push_str("They do not establish biological activity, clinical efficacy, safety, or treatment protocols. ");
    md.push_str("Antitumor hypotheses remain strictly separated from supportive care, preclinical models remain separated from clinical studies, and **Gate 3 remains pending maintainer review (`recommended_pick: null`)**.\n\n");

    md.push_str("## 1. Stage 5a — Pocket Conservation & Selectivity Mapping (CB2 vs CB1 vs GPR55)\n\n");
    md.push_str("- **Targets (`UniProt` / `AlphaFold DB` / `InterPro`):** `CNR2` (`P34972`, 360 aa), `CNR1` (`P21554`, 472 aa), `GPR55` (`Q9Y2T6`, 319 aa).\n");
    md.push_str(&format!(
        "- **Sequence & Structural Divergence:** Clustal Omega 1.2.4 pairwise overlap identity CB2 vs CB1 = `{:.1}%` (Foldseek TM-score `6PT0` vs `5XRA` = `{:.4}`, Kabsch Cα RMSD = `{:.2} Å`); CB2 vs GPR55 = `{:.1}%` (Foldseek TM-score `6PT0` vs `9GE2` = `{:.4}`).\n",
        s5a["msa"]["pairwise_identity"]["CB2_vs_CB1"]["overlap_identity"].as_f64().unwrap_or(0.0) * 100.0,
        s5a["positive_controls"]["cb2_cb1_shared_7tm_fold_tm_gt_0_70"].as_f64().unwrap_or(0.0),
        s5a["kabsch_ca_superpositions"][1]["ca_rmsd_angstrom"].as_f64().unwrap_or(0.0),
        s5a["msa"]["pairwise_identity"]["CB2_vs_GPR55"]["overlap_identity"].as_f64().unwrap_or(0.0) * 100.0,
        s5a["positive_controls"]["cb2_gpr55_distant_orphan_tm_gt_0_50"].as_f64().unwrap_or(0.0),
    ));
    md.push_str("- **Non-Conserved Orthosteric Selectivity Drivers (`CB2` vs `CB1` / `GPR55`):**\n\n");
    md.push_str("| CB2 Residue | Aligned CB1 | Aligned GPR55 | CB2 Active Pocket (6PT0) | CB2 Inactive Pocket (5ZTY) | Min Dist (Å) |\n");
    md.push_str("| --- | --- | --- | --- | --- | ---: |\n");
    if let Some(drivers) = s5a["cb2_selectivity_driver_residues"].as_array() {
        for d in drivers {
            md.push_str(&format!(
                "| `{}` | `{}` | `{}` | {} | {} | {:.3} |\n",
                d["cb2"].as_str().unwrap_or("-"),
                d["cb1"].as_str().unwrap_or("-"),
                d["gpr55"].as_str().unwrap_or("-"),
                d["cb2_in_active_pocket"].as_bool().unwrap_or(false),
                d["cb2_in_inactive_pocket"].as_bool().unwrap_or(false),
                d["cb2_min_dist_angstrom"].as_f64().unwrap_or(0.0),
            ));
        }
    }
    md.push_str("\n![CB2 vs CB1 vs GPR55 Orthosteric Pocket Selectivity](figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png)\n\n");

    md.push_str("## 2. Stage 5b — pH 7.4 Protonation, AutoDock Vina Docking & Strain Controls\n\n");
    md.push_str(&format!(
        "- **Coverage:** All **{}** Phase 4 shortlist candidates + 5 native co-crystallized positive controls + 7 cannabinoid benchmarks + 2 negative decoys (`60` ligands × `5` receptors = `300` AutoDock Vina v1.2.7 dockings via native Rust shard driver).\n",
        s5b.total_shortlist_candidates
    ));
    md.push_str(&format!(
        "- **Strain Qualification:** `{}/{}` shortlist candidates pass the MMFF94s bound-conformational strain filter (`<= {:.1} kcal/mol` low-strain / `<= {:.1} kcal/mol` moderate-caution).\n\n",
        s5b.strain_qualified_cb2_active_count,
        s5b.total_shortlist_candidates,
        s5b.strain_cutoffs_kcal_mol.get("low_strain_max_kcal_mol").copied().unwrap_or(5.0),
        s5b.strain_cutoffs_kcal_mol.get("moderate_strain_max_kcal_mol").copied().unwrap_or(8.0),
    ));

    md.push_str("### Redocking Positive Controls & Negative Decoy Discrimination\n\n");
    md.push_str("| Receptor Key | PDB | Native Ligand | Best Vina ΔG (kcal/mol) | Heavy-Atom RMSD (Å) | Status |\n");
    md.push_str("| --- | --- | --- | ---: | ---: | --- |\n");
    for pc in &s5b.positive_controls {
        md.push_str(&format!(
            "| `{}` | `{}` | {} | {:.2} | {:.3} | {} |\n",
            pc.receptor_key,
            pc.pdb_id,
            pc.ligand_name,
            pc.best_affinity_kcal_mol,
            pc.heavy_atom_rmsd_angstrom,
            if pc.passed { "PASS" } else { "FAIL" }
        ));
    }
    md.push_str("\n| Receptor Key | Negative Decoy | Decoy ΔG (kcal/mol) | Native ΔG (kcal/mol) | ΔΔG Gap (kcal/mol) | Status |\n");
    md.push_str("| --- | --- | ---: | ---: | ---: | --- |\n");
    for nc in &s5b.negative_controls {
        md.push_str(&format!(
            "| `{}` | {} | {:.2} | {:.2} | +{:.2} | {} |\n",
            nc.receptor_key,
            nc.decoy_name,
            nc.decoy_best_affinity_kcal_mol,
            nc.native_best_affinity_kcal_mol,
            nc.delta_affinity_kcal_mol,
            if nc.passed { "PASS" } else { "FAIL" }
        ));
    }

    md.push_str("\n### Top Per-Context Strain-Qualified Candidates (`in_silico`)\n\n");
    md.push_str("| Candidate | Context Eligibility | CB2 ΔG (kcal/mol) | CB1 ΔG (kcal/mol) | ΔΔG (CB2-CB1) | Strain (kcal/mol) | Driver Contacts | Structural Score |\n");
    md.push_str("| --- | --- | ---: | ---: | ---: | ---: | --- | ---: |\n");
    let mut ranked = s5b.candidates.clone();
    ranked.sort_by(|a, b| {
        b.structural_score
            .total_cmp(&a.structural_score)
            .then_with(|| a.candidate_id.cmp(&b.candidate_id))
    });
    for c in ranked.iter().take(12) {
        let mut ctxs = Vec::new();
        if let Some(r) = c.gbm_structural_rank {
            ctxs.push(format!("GBM #{r}"));
        }
        if let Some(r) = c.brca_structural_rank {
            ctxs.push(format!("BRCA #{r}"));
        }
        if let Some(r) = c.paad_structural_rank {
            ctxs.push(format!("PAAD #{r}"));
        }
        let drv = if c.cb2_driver_contacts.is_empty() {
            "-".to_string()
        } else {
            c.cb2_driver_contacts.join(", ")
        };
        md.push_str(&format!(
            "| `{}` | {} | {:.2} | {:.2} | {:.2} | {:.2} ({}) | {} | {:.4} |\n",
            c.candidate_id,
            ctxs.join(", "),
            c.cb2_active_dg,
            c.cb1_active_dg,
            c.ddg_cb2_over_cb1_active,
            c.cb2_active_strain_kcal,
            c.cb2_active_strain_tier,
            drv,
            c.structural_score
        ));
    }
    md.push_str("\n![Top TCGA-GBM Lead in CB2 Active Pocket](figures/phase5_top_gbm_cb2_complex.png)\n\n");
    md.push_str("![Top Peripheral BRCA/PAAD Lead in CB2 Active Pocket](figures/phase5_top_peripheral_cb2_complex.png)\n\n");

    md.push_str("## 3. Stage 5c — Boltz-2 (MIT) Joint Co-Folding & Native Rust 3D PLIF\n\n");
    md.push_str(&format!(
        "- **Engine & License:** `Boltz-2 {}` (`{}` license, `accelerator={}`); **{}** complexes co-folded including **{}** complexes on the orphan receptor **GPR55** (`gpr55_scoring_weight = 0.0` preserved).\n\n",
        s5c.engine_version, s5c.engine_license, s5c.complexes[0].accelerator, s5c.total_complexes, s5c.gpr55_complex_count
    ));
    md.push_str("| Complex ID | Target | Ligand | Role | ipTM | Complex pLDDT | Cα RMSD vs Ref (Å) | Vina RMSD (Å) | Rust PLIF (HB / Hyd / π) |\n");
    md.push_str("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |\n");
    for x in &s5c.complexes {
        let ca_rmsd = x
            .receptor_ca_rmsd_vs_crystal_angstrom
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "-".to_string());
        let vina_rmsd = x
            .ligand_rmsd_vs_vina_angstrom
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "-".to_string());
        md.push_str(&format!(
            "| `{}` | `{}` | `{}` | {} | {:.3} | {:.3} | {} | {} | {} / {} / {} |\n",
            x.complex_id,
            x.receptor_symbol,
            x.ligand_id,
            x.role,
            x.iptm,
            x.complex_plddt,
            ca_rmsd,
            vina_rmsd,
            x.plif.hbond_count,
            x.plif.hydrophobic_count,
            x.plif.pi_stacking_count,
        ));
    }
    md.push_str("\n![Boltz-2 Co-Folded GPR55 Complex vs Experimental 9GE2](figures/phase5_gpr55_boltz2_cofold.png)\n\n");

    md.push_str("## 4. Stage 5d — OpenMM + OpenFF Sage Molecular Dynamics Stability\n\n");
    let tr0 = &s5d.trajectories[0];
    md.push_str(&format!(
        "- **Protocol:** `{}` protein + `{}` (OpenFF Sage) ligand in `{}` implicit solvent (`{:.0} K`, `{:.0} fs` HMR, `{}` charges, OpenMM `platform={}`, non-pocket transmembrane Cα backbone restraint, pocket sidechains & ligand 100% unrestrained). Stable pass rule: `mean_ligand_rmsd <= {:.1} Å` and `contact_persistence >= {:.2}`.\n\n",
        tr0.force_field_protein,
        tr0.force_field_ligand,
        tr0.solvent_model,
        tr0.temperature_k,
        tr0.timestep_fs,
        tr0.charge_method,
        tr0.platform,
        s5d.stability_thresholds.max_mean_ligand_rmsd_angstrom,
        s5d.stability_thresholds.min_pocket_contact_persistence,
    ));
    md.push_str("| Complex ID | Target | Ligand | Role | Prod (ps) | Mean Lig RMSD (Å) | Pocket Cα RMSD (Å) | Contact Persistence | Stable |\n");
    md.push_str("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |\n");
    for tr in &s5d.trajectories {
        md.push_str(&format!(
            "| `{}` | `{}` | `{}` | {} | {:.0} | {:.3} ± {:.3} | {:.3} | {:.1}% | {} |\n",
            tr.complex_id,
            tr.receptor_symbol,
            tr.ligand_id,
            tr.role,
            tr.production_ps,
            tr.ligand_rmsd_mean_angstrom,
            tr.ligand_rmsd_sd_angstrom,
            tr.pocket_ca_rmsd_mean_angstrom,
            tr.pocket_contact_persistence * 100.0,
            if tr.md_stable_pass { "PASS" } else { "CAUTION" }
        ));
    }

    md.push_str("\n## 5. Gate 3 Evidence Summary (Maintainer Decision Pending)\n\n");
    md.push_str(&format!(
        "- **Gate 3 Status:** `{}` (`recommended_pick: null`).\n",
        s5e["gate3_decision_status"].as_str().unwrap_or("pending_maintainer_review")
    ));
    md.push_str("- **Oncology Safety & Regimen Compatibility Notes:**\n");
    md.push_str("  - *CYP / Efflux Baseline (`1d_openfda_labels_ddi.json`):* Approved cannabinoid class flags `CYP2C9`, `CYP2C19`, `CYP3A4`, `UGT1A9`, `UGT2B7`, `ABCB1` (P-gp), and `ABCG2` (BCRP). Candidates with `cLogP > 3.5` or `MW > 400` carry a lipophilic CYP inhibition screening flag requiring recombinant CYP3A4/2C9 IC50 profiling.\n");
    md.push_str("  - *Checkpoint Immunotherapy (`1c_literature_mechanisms_ici.json`):* Observational human studies (PMID `30670598`, PMID `32872248`) and preclinical `CNR2` signaling warrant explicit syngeneic T-cell/macrophage safety controls before any anti-PD-1/PD-L1 combination testing.\n");
    md.push_str("  - *Indication-Specific Caveats:* `TCGA-GBM` requires CNS penetration (`CNS MPO >= 4`); `TCGA-BRCA` excludes `HER2+` due to conflicting pro-oncogenic CB2 literature (PMID `25855725`); `TCGA-PAAD` contrasts non-CYP gemcitabine vs CYP3A4/ABCG2-sensitive FOLFIRINOX.\n");
    md.push_str("- **Tool, Data & Model License Inventory:**\n\n");
    md.push_str("| Component | Version | License | Scope |\n");
    md.push_str("| --- | --- | --- | --- |\n");
    if let Some(tools) = s5e["tool_and_license_inventory"].as_object() {
        for (name, info) in tools {
            md.push_str(&format!(
                "| `{}` | `{}` | `{}` | Permissive/Open-Science Phase 5 |\n",
                name,
                info["version"].as_str().unwrap_or("-"),
                info["license"].as_str().unwrap_or("-"),
            ));
        }
    }

    md.push_str("\n## 6. Primary Citations & Structural Provenance\n\n");
    md.push_str("- CB2 active cryo-EM (`6PT0`, WIN 55,212-2; `6KPF`, AM12033) and inactive crystal (`5ZTY`, AM10257): RCSB PDB.\n");
    md.push_str("- CB1 active crystal (`5XRA`, AM11542) and inactive crystal (`5TGZ`, AM6538): RCSB PDB.\n");
    md.push_str("- GPR55 cryo-EM (`9GE2`, ML184; `8ZX5`, AM251; `8ZX4`, LPI) and AlphaFold DB (`AF-Q9Y2T6-F1`): RCSB PDB & EBI AlphaFold DB.\n");
    md.push_str("- Clinical ICI observational cohorts: Taha et al. (2019, PMID `30670598`), Bar-Sela et al. (2020, PMID `32872248`).\n");
    md.push_str("- HER2+ CB2 subtype stratification caveat: Pérez-Gómez et al. (2015, PMID `25855725`).\n");

    Ok(md)
}

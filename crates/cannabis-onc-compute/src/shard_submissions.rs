use crate::phase5_verify::{Phase5ToolPinsConfig, load_phase5_tool_pins};
use crate::structure3d::Structure3D;
use crate::{
    ComputeEngine, DockingBox, DockingTaskResult, ShardManifest, ShardResultBundle, ShardTask,
    ToolProvenance, load_and_verify_manifest, parse_pdbqt_vina_remarks, sha256_file_hex,
};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{canonical_row_sha256, is_close, sha256_bytes};
use cannabis_onc_core::{EvidenceTier, LicenseLane};
use chrono::DateTime;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Component, Path, PathBuf};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VinaPlatformPin {
    pub asset_name: String,
    pub url: String,
    pub size_bytes: u64,
    pub sha256: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PinnedInputFile {
    pub relpath: String,
    pub sha256: String,
    #[serde(default)]
    pub smiles_inchikey: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PinnedInputsConfig {
    pub receptors: BTreeMap<String, PinnedInputFile>,
    pub ligands: BTreeMap<String, PinnedInputFile>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VinaSanityBounds {
    pub min_affinity_kcal_mol: f64,
    pub max_affinity_kcal_mol: f64,
    pub min_exhaustiveness: u32,
    pub max_exhaustiveness: u32,
    pub min_num_modes: u32,
    pub max_num_modes: u32,
    pub min_energy_range: f64,
    pub max_energy_range: f64,
    pub max_rmsd_ub_angstrom: f64,
    pub box_coord_tolerance_angstrom: f64,
    pub pose_box_margin_angstrom: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Boltz2SanityBounds {
    pub min_recycling_steps: u64,
    pub min_sampling_steps: u64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OpenMmSanityBounds {
    pub max_ligand_rmsd_angstrom: f64,
    pub max_ligand_rmsd_sd_angstrom: f64,
    pub min_temperature_k: f64,
    pub max_temperature_k: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SanityBoundsConfig {
    pub vina: VinaSanityBounds,
    pub boltz2: Boltz2SanityBounds,
    pub openmm: OpenMmSanityBounds,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReferenceTaskBound {
    pub reference_affinity_kcal_mol: f64,
    pub max_abs_delta_kcal_mol: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VolunteerShardPinsConfig {
    pub schema_version: String,
    pub license_lane: LicenseLane,
    pub vina_version: String,
    pub vina_license: String,
    pub vina_license_file: String,
    pub vina_platforms: BTreeMap<String, VinaPlatformPin>,
    pub receptor_pdb_to_box_key: BTreeMap<String, String>,
    pub pinned_inputs: PinnedInputsConfig,
    pub sanity_bounds: SanityBoundsConfig,
    pub reference_task_bounds: BTreeMap<String, ReferenceTaskBound>,
    pub forbidden_submission_phrases: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VerifiedBundleSummary {
    pub shard_id: String,
    pub engine: ComputeEngine,
    pub bundle_relpath: String,
    pub manifest_sha256: String,
    pub bundle_blake3: String,
    pub provenance_sha256: String,
    pub task_count: usize,
    pub host_arch: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SubmissionVerificationReport {
    pub status: String,
    pub verified_bundles: usize,
    pub verified_tasks: usize,
    pub bundles: Vec<VerifiedBundleSummary>,
}

pub fn load_volunteer_shard_pins(repo_root: &Path) -> Result<VolunteerShardPinsConfig> {
    let path = repo_root
        .join("data")
        .join("config")
        .join("volunteer_shard_pins.json");
    let raw = fs::read_to_string(&path)
        .with_context(|| format!("reading {}", path.display()))?;
    serde_json::from_str(&raw).with_context(|| format!("parsing {}", path.display()))
}

fn is_hex_sha256(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

fn validate_safe_relpath(raw: &str, label: &str) -> Result<PathBuf> {
    if raw.trim().is_empty() || raw.contains('\\') || raw.contains(':') {
        bail!("{label} must be a non-empty forward-slash relative path, got '{raw}'");
    }
    let p = Path::new(raw);
    if p.is_absolute() {
        bail!("{label} must not be an absolute path: '{raw}'");
    }
    for comp in p.components() {
        match comp {
            Component::Normal(_) | Component::CurDir => {}
            Component::ParentDir | Component::RootDir | Component::Prefix(_) => {
                bail!("{label} contains disallowed path traversal: '{raw}'");
            }
        }
    }
    Ok(p.to_path_buf())
}

fn check_forbidden_submission_phrases(
    text: &str,
    label: &str,
    phrases: &[String],
) -> Result<()> {
    let lower = text.to_ascii_lowercase();
    for phrase in phrases {
        if phrase == "/Users/" || phrase == "C:\\Users\\" || phrase == "/home/" {
            if text.contains(phrase) {
                bail!("{label} contains machine-local host path '{phrase}'");
            }
        } else if lower.contains(&phrase.to_ascii_lowercase()) {
            bail!("{label} contains forbidden clinical/hype phrase '{phrase}'");
        }
    }
    Ok(())
}

pub fn verify_volunteer_pins_and_inputs(repo_root: &Path) -> Result<()> {
    let pins = load_volunteer_shard_pins(repo_root)?;
    let p5_pins = load_phase5_tool_pins(repo_root)?;
    if pins.license_lane != LicenseLane::PermissiveCore {
        bail!("volunteer_shard_pins.json must use permissive_core license_lane");
    }
    let lic_path = repo_root.join(&pins.vina_license_file);
    if !lic_path.is_file() || fs::metadata(&lic_path)?.len() < 200 {
        bail!(
            "missing or truncated AutoDock Vina license file {}",
            pins.vina_license_file
        );
    }
    let lic_lower = fs::read_to_string(&lic_path)?.to_ascii_lowercase();
    if !lic_lower.contains("apache license") {
        bail!("{} does not contain Apache License text", pins.vina_license_file);
    }
    for required_plat in [
        "linux-x86_64",
        "linux-aarch64",
        "macos-x86_64",
        "macos-aarch64",
        "windows-x86_64",
    ] {
        let entry = pins
            .vina_platforms
            .get(required_plat)
            .with_context(|| format!("missing vina_platforms.{required_plat}"))?;
        if !is_hex_sha256(&entry.sha256) || !entry.url.starts_with("https://") {
            bail!("invalid Vina platform pin for {required_plat}");
        }
    }
    if let Some(p5_sha) = p5_pins.pinned_tools["autodock_vina"]["binary_sha256"].as_str() {
        let mac_arm_sha = &pins.vina_platforms["macos-aarch64"].sha256;
        if mac_arm_sha != p5_sha {
            bail!(
                "macos-aarch64 Vina SHA-256 mismatch vs phase5_tool_pins.json: {mac_arm_sha} != {p5_sha}"
            );
        }
    }
    for (rec_id, pinned) in &pins.pinned_inputs.receptors {
        let rel = validate_safe_relpath(&pinned.relpath, &format!("pinned receptor {rec_id}"))?;
        let full = repo_root.join(&rel);
        if !full.is_file() {
            bail!("missing pinned receptor input {}", pinned.relpath);
        }
        let actual = sha256_file_hex(&full)?;
        if actual != pinned.sha256 {
            bail!(
                "pinned receptor {} SHA-256 mismatch: {actual} != {}",
                pinned.relpath,
                pinned.sha256
            );
        }
    }
    for (lig_id, pinned) in &pins.pinned_inputs.ligands {
        let rel = validate_safe_relpath(&pinned.relpath, &format!("pinned ligand {lig_id}"))?;
        let full = repo_root.join(&rel);
        if !full.is_file() {
            bail!("missing pinned ligand input {}", pinned.relpath);
        }
        let actual = sha256_file_hex(&full)?;
        if actual != pinned.sha256 {
            bail!(
                "pinned ligand {} SHA-256 mismatch: {actual} != {}",
                pinned.relpath,
                pinned.sha256
            );
        }
    }
    Ok(())
}

fn resolve_manifest_for_bundle(
    repo_root: &Path,
    bundle: &ShardResultBundle,
    manifest_override: Option<&Path>,
) -> Result<(ShardManifest, String, PathBuf)> {
    if let Some(override_path) = manifest_override {
        let (manifest, sha) = load_and_verify_manifest(override_path)?;
        return Ok((manifest, sha, override_path.to_path_buf()));
    }
    if let Some(rel_str) = bundle.manifest_relpath.as_deref() {
        let rel = validate_safe_relpath(rel_str, "manifest_relpath")?;
        if !rel_str.starts_with("data/manifests/shards/") {
            bail!("manifest_relpath must reside under data/manifests/shards/, got '{rel_str}'");
        }
        let full = repo_root.join(rel);
        let (manifest, sha) = load_and_verify_manifest(&full)?;
        return Ok((manifest, sha, full));
    }
    let shards_dir = repo_root.join("data").join("manifests").join("shards");
    for entry in fs::read_dir(&shards_dir)? {
        let p = entry?.path();
        if p.extension().and_then(|s| s.to_str()) == Some("json") {
            let (manifest, sha) = load_and_verify_manifest(&p)?;
            if manifest.shard_id == bundle.shard_id {
                return Ok((manifest, sha, p));
            }
        }
    }
    bail!(
        "no shard manifest found matching shard_id '{}'",
        bundle.shard_id
    )
}

fn canonical_box_for_shard(
    repo_root: &Path,
    pins: &VolunteerShardPinsConfig,
    manifest: &ShardManifest,
) -> Result<DockingBox> {
    let pocket_path = repo_root
        .join("data")
        .join("curated")
        .join("5a_pocket_selectivity_map.json");
    let raw = fs::read_to_string(&pocket_path)?;
    let doc: Value = serde_json::from_str(&raw)?;
    let boxes = doc["docking_boxes"]
        .as_object()
        .context("5a_pocket_selectivity_map.json missing docking_boxes")?;
    if let Some(b) = boxes.get(&manifest.shard_id) {
        return Ok(serde_json::from_value(b.clone())?);
    }
    let pdb = manifest
        .tasks
        .first()
        .map(|t| t.receptor_pdb_or_af.as_str())
        .unwrap_or("");
    let box_key = pins
        .receptor_pdb_to_box_key
        .get(pdb)
        .with_context(|| format!("missing receptor_pdb_to_box_key entry for '{pdb}'"))?;
    let b = boxes
        .get(box_key)
        .with_context(|| format!("missing docking_boxes.{box_key}"))?;
    Ok(serde_json::from_value(b.clone())?)
}

fn validate_tool_provenance(
    repo_root: &Path,
    bundle: &ShardResultBundle,
    manifest: &ShardManifest,
    pins: &VolunteerShardPinsConfig,
    p5_pins: &Phase5ToolPinsConfig,
) -> Result<(Option<DockingBox>, u32)> {
    let prov = bundle
        .tool_provenance
        .as_ref()
        .context("submission bundle missing tool_provenance")?;
    if prov.tool_version.trim().is_empty()
        || prov.tool_version_raw.trim().is_empty()
        || prov.accelerator.trim().is_empty()
    {
        bail!("tool_provenance must declare non-empty tool_version, tool_version_raw, and accelerator");
    }

    match bundle.engine {
        ComputeEngine::AutoDockVina | ComputeEngine::Smina => {
            if prov.accelerator != "cpu" {
                bail!("CPU docking submission must declare accelerator = 'cpu'");
            }
            let bin_sha = prov
                .binary_sha256
                .as_deref()
                .context("CPU docking tool_provenance missing binary_sha256")?;
            if !is_hex_sha256(bin_sha) {
                bail!("invalid tool_provenance.binary_sha256 '{bin_sha}'");
            }
            if bundle.engine == ComputeEngine::AutoDockVina {
                if prov.tool_name != "autodock_vina" {
                    bail!("expected tool_name 'autodock_vina', got '{}'", prov.tool_name);
                }
                if prov.tool_version != pins.vina_version {
                    bail!(
                        "AutoDock Vina version mismatch: got '{}', expected '{}'",
                        prov.tool_version,
                        pins.vina_version
                    );
                }
                let allowed_shas: BTreeSet<&str> = pins
                    .vina_platforms
                    .values()
                    .map(|p| p.sha256.as_str())
                    .collect();
                if !allowed_shas.contains(bin_sha) {
                    bail!("AutoDock Vina binary_sha256 '{bin_sha}' is not in pinned vina_platforms");
                }
            } else if prov.tool_name != "smina" {
                bail!("expected tool_name 'smina', got '{}'", prov.tool_name);
            }

            let box_val = prov
                .parameters
                .get("docking_box")
                .context("docking tool_provenance.parameters missing docking_box")?;
            let sub_box: DockingBox = serde_json::from_value(box_val.clone())
                .context("invalid tool_provenance.parameters.docking_box")?;
            sub_box.validate()?;
            let expected_box = canonical_box_for_shard(repo_root, pins, manifest)?;
            let tol = pins.sanity_bounds.vina.box_coord_tolerance_angstrom;
            if (sub_box.center_x - expected_box.center_x).abs() > tol
                || (sub_box.center_y - expected_box.center_y).abs() > tol
                || (sub_box.center_z - expected_box.center_z).abs() > tol
                || (sub_box.size_x - expected_box.size_x).abs() > tol
                || (sub_box.size_y - expected_box.size_y).abs() > tol
                || (sub_box.size_z - expected_box.size_z).abs() > tol
            {
                bail!(
                    "docking_box mismatch vs canonical 5a_pocket_selectivity_map.json for shard {}",
                    manifest.shard_id
                );
            }

            let exh = prov
                .parameters
                .get("exhaustiveness")
                .and_then(|v| v.as_u64())
                .context("docking tool_provenance.parameters missing exhaustiveness")?
                as u32;
            let num_modes = prov
                .parameters
                .get("num_modes")
                .and_then(|v| v.as_u64())
                .context("docking tool_provenance.parameters missing num_modes")?
                as u32;
            let energy_range = prov
                .parameters
                .get("energy_range")
                .and_then(|v| v.as_f64())
                .context("docking tool_provenance.parameters missing energy_range")?;

            let vb = &pins.sanity_bounds.vina;
            if exh < vb.min_exhaustiveness || exh > vb.max_exhaustiveness {
                bail!("exhaustiveness {exh} outside allowed bounds [{}, {}]", vb.min_exhaustiveness, vb.max_exhaustiveness);
            }
            if num_modes < vb.min_num_modes || num_modes > vb.max_num_modes {
                bail!("num_modes {num_modes} outside allowed bounds [{}, {}]", vb.min_num_modes, vb.max_num_modes);
            }
            if !energy_range.is_finite()
                || energy_range < vb.min_energy_range
                || energy_range > vb.max_energy_range
            {
                bail!("energy_range {energy_range} outside allowed bounds");
            }
            Ok((Some(sub_box), num_modes))
        }
        ComputeEngine::Boltz2Mit => {
            if prov.tool_name != "boltz2" {
                bail!("expected tool_name 'boltz2', got '{}'", prov.tool_name);
            }
            let expected_ver = p5_pins.pinned_tools["boltz2"]["version"]
                .as_str()
                .context("missing pinned boltz2 version")?;
            if prov.tool_version != expected_ver {
                bail!(
                    "Boltz-2 version mismatch: got '{}', expected '{expected_ver}'",
                    prov.tool_version
                );
            }
            for (weight_name, exp_sha) in &p5_pins.boltz2_weight_sha256 {
                let got_sha = prov
                    .weight_sha256s
                    .get(weight_name)
                    .with_context(|| format!("missing Boltz-2 weight SHA-256 for '{weight_name}'"))?;
                if got_sha != exp_sha {
                    bail!("Boltz-2 weight '{weight_name}' SHA-256 mismatch: {got_sha} != {exp_sha}");
                }
            }
            let rec_steps = prov
                .parameters
                .get("recycling_steps")
                .and_then(|v| v.as_u64())
                .context("Boltz-2 tool_provenance.parameters missing recycling_steps")?;
            let samp_steps = prov
                .parameters
                .get("sampling_steps")
                .and_then(|v| v.as_u64())
                .context("Boltz-2 tool_provenance.parameters missing sampling_steps")?;
            if rec_steps < pins.sanity_bounds.boltz2.min_recycling_steps
                || samp_steps < pins.sanity_bounds.boltz2.min_sampling_steps
            {
                bail!("Boltz-2 recycling/sampling steps below minimum pinned protocol");
            }
            Ok((None, 0))
        }
        ComputeEngine::OpenMmSage => {
            if prov.tool_name != "openmm" {
                bail!("expected tool_name 'openmm', got '{}'", prov.tool_name);
            }
            let expected_ver = p5_pins.pinned_tools["openmm"]["version"]
                .as_str()
                .context("missing pinned openmm version")?;
            if prov.tool_version != expected_ver {
                bail!(
                    "OpenMM version mismatch: got '{}', expected '{expected_ver}'",
                    prov.tool_version
                );
            }
            let ff_prot = prov
                .force_fields
                .get("protein")
                .map(String::as_str)
                .unwrap_or("");
            let ff_lig = prov
                .force_fields
                .get("ligand")
                .map(String::as_str)
                .unwrap_or("");
            let expected_sage = p5_pins.pinned_tools["openff_toolkit"]["force_field"]
                .as_str()
                .context("missing pinned openff force_field")?;
            if ff_prot != "amber14-all.xml" || ff_lig != expected_sage {
                bail!(
                    "OpenMM force field mismatch: protein='{ff_prot}' ligand='{ff_lig}', expected amber14-all.xml + {expected_sage}"
                );
            }
            Ok((None, 0))
        }
    }
}

fn verify_pdbqt_atoms_in_box(
    pdbqt_text: &str,
    box_spec: &DockingBox,
    margin: f64,
    task_id: &str,
) -> Result<()> {
    let mut atom_count = 0usize;
    for line in pdbqt_text.lines() {
        if !(line.starts_with("ATOM  ") || line.starts_with("HETATM")) {
            continue;
        }
        if line.len() < 54 {
            bail!("malformed PDBQT coordinate line in task {task_id}");
        }
        let x: f64 = line[30..38]
            .trim()
            .parse()
            .with_context(|| format!("invalid PDBQT x coord in {task_id}"))?;
        let y: f64 = line[38..46]
            .trim()
            .parse()
            .with_context(|| format!("invalid PDBQT y coord in {task_id}"))?;
        let z: f64 = line[46..54]
            .trim()
            .parse()
            .with_context(|| format!("invalid PDBQT z coord in {task_id}"))?;
        if !x.is_finite() || !y.is_finite() || !z.is_finite() {
            bail!("non-finite PDBQT coordinate in {task_id}");
        }
        let half_x = box_spec.size_x / 2.0 + margin;
        let half_y = box_spec.size_y / 2.0 + margin;
        let half_z = box_spec.size_z / 2.0 + margin;
        if (x - box_spec.center_x).abs() > half_x
            || (y - box_spec.center_y).abs() > half_y
            || (z - box_spec.center_z).abs() > half_z
        {
            bail!("docked pose atom in {task_id} falls outside docking box margin");
        }
        atom_count += 1;
    }
    if atom_count == 0 {
        bail!("docked pose PDBQT for {task_id} contains zero ATOM/HETATM records");
    }
    Ok(())
}

struct CpuDockingCheckCtx<'a> {
    bundle_dir: &'a Path,
    manifest: &'a ShardManifest,
    pins: &'a VolunteerShardPinsConfig,
    box_spec: &'a DockingBox,
    max_modes: u32,
    energy_range: f64,
}

fn verify_cpu_docking_task(
    res: &DockingTaskResult,
    task: &ShardTask,
    ctx: &CpuDockingCheckCtx<'_>,
) -> Result<()> {
    let bundle_dir = ctx.bundle_dir;
    let manifest = ctx.manifest;
    let pins = ctx.pins;
    let box_spec = ctx.box_spec;
    let max_modes = ctx.max_modes;
    let energy_range = ctx.energy_range;
    let rec_sha = res
        .input_hashes
        .get("receptor_pdbqt_sha256")
        .context("missing input_hashes.receptor_pdbqt_sha256")?;
    let lig_sha = res
        .input_hashes
        .get("ligand_pdbqt_sha256")
        .context("missing input_hashes.ligand_pdbqt_sha256")?;
    if !is_hex_sha256(rec_sha) || !is_hex_sha256(lig_sha) {
        bail!("invalid receptor/ligand PDBQT SHA-256 in task {}", res.task_id);
    }
    if let Some(pinned_rec) = pins.pinned_inputs.receptors.get(&task.receptor_pdb_or_af)
        && rec_sha != &pinned_rec.sha256
    {
        bail!(
            "task {} receptor_pdbqt_sha256 mismatch vs pinned {}: {} != {}",
            res.task_id,
            pinned_rec.relpath,
            rec_sha,
            pinned_rec.sha256
        );
    }
    if let Some(pinned_lig) = pins.pinned_inputs.ligands.get(&task.ligand_id)
        && lig_sha != &pinned_lig.sha256
    {
        bail!(
            "task {} ligand_pdbqt_sha256 mismatch vs pinned {}: {} != {}",
            res.task_id,
            pinned_lig.relpath,
            lig_sha,
            pinned_lig.sha256
        );
    }

    let vb = &pins.sanity_bounds.vina;
    if res.modes.is_empty() || res.modes.len() > max_modes as usize {
        bail!(
            "task {} mode count {} outside [1, {max_modes}]",
            res.task_id,
            res.modes.len()
        );
    }
    for (i, m) in res.modes.iter().enumerate() {
        if m.mode as usize != i + 1 {
            bail!("non-sequential mode index in task {}", res.task_id);
        }
        if !m.affinity_kcal_mol.is_finite() || !m.rmsd_lb.is_finite() || !m.rmsd_ub.is_finite() {
            bail!("non-finite docking mode metric in task {}", res.task_id);
        }
        if i == 0 {
            if !is_close(m.rmsd_lb, 0.0, 1e-12, 1e-12)
                || !is_close(m.rmsd_ub, 0.0, 1e-12, 1e-12)
            {
                bail!("mode 1 in task {} must have zero RMSD vs itself", res.task_id);
            }
        } else {
            if m.rmsd_lb < 0.0 || m.rmsd_lb > m.rmsd_ub + 1e-9 || m.rmsd_ub > vb.max_rmsd_ub_angstrom {
                bail!("invalid RMSD bounds in task {} mode {}", res.task_id, m.mode);
            }
            if m.affinity_kcal_mol + 1e-6 < res.modes[i - 1].affinity_kcal_mol {
                bail!(
                    "non-monotonic mode affinity ordering in task {} mode {}",
                    res.task_id,
                    m.mode
                );
            }
        }
    }

    let best = res
        .best_affinity_kcal_mol
        .context("missing best_affinity_kcal_mol")?;
    if !is_close(best, res.modes[0].affinity_kcal_mol, 1e-12, 1e-12) {
        bail!("best_affinity_kcal_mol != mode 1 affinity in {}", res.task_id);
    }
    if best < vb.min_affinity_kcal_mol || best > vb.max_affinity_kcal_mol {
        bail!(
            "best_affinity_kcal_mol {best} outside physical Vina bounds [{}, {}] in {}",
            vb.min_affinity_kcal_mol,
            vb.max_affinity_kcal_mol,
            res.task_id
        );
    }
    let last_aff = res.modes.last().expect("non-empty modes").affinity_kcal_mol;
    if last_aff - best > energy_range + 0.5 {
        bail!(
            "mode spread {:.3} exceeds declared energy_range {:.3} in {}",
            last_aff - best,
            energy_range,
            res.task_id
        );
    }

    let bound_key = format!("{}::{}", manifest.shard_id, task.task_id);
    if let Some(ref_bound) = pins.reference_task_bounds.get(&bound_key)
        && (best - ref_bound.reference_affinity_kcal_mol).abs() > ref_bound.max_abs_delta_kcal_mol
    {
        bail!(
            "task {} best_affinity_kcal_mol {best} deviates from reference {} beyond stochastic tolerance {}",
            res.task_id,
            ref_bound.reference_affinity_kcal_mol,
            ref_bound.max_abs_delta_kcal_mol
        );
    }

    let pose_rel = res
        .pose_pdbqt_path
        .as_deref()
        .context("missing pose_pdbqt_path")?;
    let pose_rel_pb = validate_safe_relpath(pose_rel, &format!("pose_pdbqt_path for {}", res.task_id))?;
    let expected_pose_sha = res
        .pose_pdbqt_sha256
        .as_deref()
        .context("missing pose_pdbqt_sha256")?;
    if !is_hex_sha256(expected_pose_sha) {
        bail!("invalid pose_pdbqt_sha256 for {}", res.task_id);
    }
    let pose_abs = bundle_dir.join(pose_rel_pb);
    if !pose_abs.is_file() {
        bail!("missing pose PDBQT file {}", pose_abs.display());
    }
    let actual_pose_sha = sha256_file_hex(&pose_abs)?;
    if actual_pose_sha != expected_pose_sha {
        bail!(
            "pose PDBQT SHA-256 mismatch for {}: {} != {}",
            res.task_id,
            actual_pose_sha,
            expected_pose_sha
        );
    }
    let pose_text = fs::read_to_string(&pose_abs)?;
    let remark_modes = parse_pdbqt_vina_remarks(&pose_text)?;
    if remark_modes.len() != res.modes.len() {
        bail!(
            "pose PDBQT REMARK count {} != reported mode count {} in {}",
            remark_modes.len(),
            res.modes.len(),
            res.task_id
        );
    }
    for (reported, from_pdbqt) in res.modes.iter().zip(remark_modes.iter()) {
        if !is_close(reported.affinity_kcal_mol, from_pdbqt.affinity_kcal_mol, 1e-12, 1e-12)
            || !is_close(reported.rmsd_lb, from_pdbqt.rmsd_lb, 1e-12, 1e-12)
            || !is_close(reported.rmsd_ub, from_pdbqt.rmsd_ub, 1e-12, 1e-12)
        {
            bail!("pose PDBQT remark values diverge from bundle JSON in {}", res.task_id);
        }
    }
    verify_pdbqt_atoms_in_box(&pose_text, box_spec, vb.pose_box_margin_angstrom, &res.task_id)
}

fn verify_gpu_task_artifact(res: &DockingTaskResult, bundle_dir: &Path) -> Result<()> {
    if let Some(rel) = res.artifact_relpath.as_deref() {
        let rel_pb = validate_safe_relpath(rel, &format!("artifact_relpath for {}", res.task_id))?;
        let exp_sha = res
            .artifact_sha256
            .as_deref()
            .context("artifact_relpath requires artifact_sha256")?;
        if !is_hex_sha256(exp_sha) {
            bail!("invalid artifact_sha256 for {}", res.task_id);
        }
        let abs = bundle_dir.join(rel_pb);
        if !abs.is_file() {
            bail!("missing GPU task artifact {}", abs.display());
        }
        let actual_sha = sha256_file_hex(&abs)?;
        if actual_sha != exp_sha {
            bail!(
                "artifact SHA-256 mismatch for {}: {actual_sha} != {exp_sha}",
                res.task_id
            );
        }
        if abs.extension().and_then(|s| s.to_str()) == Some("pdb") {
            let txt = fs::read_to_string(&abs)?;
            let st = Structure3D::parse_pdb(&txt)?;
            if st.atoms.is_empty() {
                bail!("empty PDB structure artifact for {}", res.task_id);
            }
        }
    }
    Ok(())
}

fn verify_boltz2_task(
    res: &DockingTaskResult,
    task: &ShardTask,
    bundle_dir: &Path,
    p5_pins: &Phase5ToolPinsConfig,
) -> Result<()> {
    let msa_sha = res
        .input_hashes
        .get("msa_csv_sha256")
        .context("Boltz-2 task missing input_hashes.msa_csv_sha256")?;
    let expected_msa = p5_pins
        .boltz2_msa_reference_sha256
        .get(&task.receptor_symbol)
        .with_context(|| {
            format!(
                "missing pinned reference MSA SHA-256 for receptor {}",
                task.receptor_symbol
            )
        })?;
    if msa_sha != expected_msa {
        bail!(
            "Boltz-2 task {} msa_csv_sha256 mismatch: {msa_sha} != {expected_msa}",
            res.task_id
        );
    }
    let iptm = res
        .metrics
        .get("iptm")
        .copied()
        .context("Boltz-2 task missing metrics.iptm")?;
    let plddt = res
        .metrics
        .get("complex_plddt")
        .copied()
        .context("Boltz-2 task missing metrics.complex_plddt")?;
    if !iptm.is_finite() || !(0.0..=1.0).contains(&iptm) {
        bail!("Boltz-2 iptm {iptm} outside [0.0, 1.0] in {}", res.task_id);
    }
    if !plddt.is_finite() || !(0.0..=1.0).contains(&plddt) {
        bail!("Boltz-2 complex_plddt {plddt} outside [0.0, 1.0] in {}", res.task_id);
    }
    if let Some(ptm) = res.metrics.get("ptm").copied()
        && (!ptm.is_finite() || !(0.0..=1.0).contains(&ptm))
    {
        bail!("Boltz-2 ptm {ptm} outside [0.0, 1.0] in {}", res.task_id);
    }
    verify_gpu_task_artifact(res, bundle_dir)
}

fn verify_openmm_task(
    res: &DockingTaskResult,
    task: &ShardTask,
    repo_root: &Path,
    bundle_dir: &Path,
    pins: &VolunteerShardPinsConfig,
) -> Result<()> {
    let rec_sha = res
        .input_hashes
        .get("receptor_pdb_sha256")
        .context("OpenMM task missing input_hashes.receptor_pdb_sha256")?;
    if !is_hex_sha256(rec_sha) {
        bail!("invalid receptor_pdb_sha256 in {}", res.task_id);
    }
    let committed_rec = match task.receptor_pdb_or_af.as_str() {
        "6PT0" => Some("data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb"),
        "5XRA" => Some("data/curated/phase5_structures/5XRA_CNR1_active_agonist_receptor.pdb"),
        "9GE2" => Some("data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb"),
        _ => None,
    };
    if let Some(rel) = committed_rec {
        let expected_sha = sha256_file_hex(repo_root.join(rel))?;
        if rec_sha != &expected_sha {
            bail!(
                "OpenMM task {} receptor_pdb_sha256 mismatch vs {rel}: {rec_sha} != {expected_sha}",
                res.task_id
            );
        }
    }

    let rmsd_mean = res
        .metrics
        .get("ligand_rmsd_mean_angstrom")
        .copied()
        .context("OpenMM task missing metrics.ligand_rmsd_mean_angstrom")?;
    let rmsd_sd = res
        .metrics
        .get("ligand_rmsd_sd_angstrom")
        .copied()
        .context("OpenMM task missing metrics.ligand_rmsd_sd_angstrom")?;
    let persistence = res
        .metrics
        .get("pocket_contact_persistence")
        .copied()
        .context("OpenMM task missing metrics.pocket_contact_persistence")?;
    let pot_e = res
        .metrics
        .get("final_potential_energy_kj_mol")
        .copied()
        .context("OpenMM task missing metrics.final_potential_energy_kj_mol")?;
    let prod_ps = res
        .metrics
        .get("production_ps")
        .copied()
        .context("OpenMM task missing metrics.production_ps")?;
    let temp_k = res
        .metrics
        .get("temperature_k")
        .copied()
        .context("OpenMM task missing metrics.temperature_k")?;

    let ob = &pins.sanity_bounds.openmm;
    if !rmsd_mean.is_finite() || !(0.0..=ob.max_ligand_rmsd_angstrom).contains(&rmsd_mean) {
        bail!("OpenMM ligand_rmsd_mean_angstrom {rmsd_mean} out of bounds in {}", res.task_id);
    }
    if !rmsd_sd.is_finite() || !(0.0..=ob.max_ligand_rmsd_sd_angstrom).contains(&rmsd_sd) {
        bail!("OpenMM ligand_rmsd_sd_angstrom {rmsd_sd} out of bounds in {}", res.task_id);
    }
    if !persistence.is_finite() || !(0.0..=1.0).contains(&persistence) {
        bail!("OpenMM pocket_contact_persistence {persistence} outside [0.0, 1.0] in {}", res.task_id);
    }
    if !pot_e.is_finite() || pot_e >= 0.0 {
        bail!("OpenMM final_potential_energy_kj_mol {pot_e} must be finite and negative in {}", res.task_id);
    }
    if !prod_ps.is_finite() || prod_ps <= 0.0 {
        bail!("OpenMM production_ps {prod_ps} must be positive in {}", res.task_id);
    }
    if !temp_k.is_finite() || !(ob.min_temperature_k..=ob.max_temperature_k).contains(&temp_k) {
        bail!("OpenMM temperature_k {temp_k} out of bounds in {}", res.task_id);
    }
    verify_gpu_task_artifact(res, bundle_dir)
}

pub fn verify_shard_submission(
    repo_root: &Path,
    bundle_path: &Path,
    manifest_override: Option<&Path>,
) -> Result<VerifiedBundleSummary> {
    let pins = load_volunteer_shard_pins(repo_root)?;
    let p5_pins = load_phase5_tool_pins(repo_root)?;
    let raw = fs::read_to_string(bundle_path)
        .with_context(|| format!("reading submission bundle {}", bundle_path.display()))?;
    check_forbidden_submission_phrases(
        &raw,
        &bundle_path.display().to_string(),
        &pins.forbidden_submission_phrases,
    )?;

    let bundle: ShardResultBundle = serde_json::from_str(&raw)
        .with_context(|| format!("parsing submission bundle {}", bundle_path.display()))?;
    if bundle.schema_version != "2.0" {
        bail!(
            "submission bundle schema_version must be '2.0', got '{}'",
            bundle.schema_version
        );
    }
    if bundle.dry_run {
        bail!("dry-run shard bundles cannot be submitted as completed results");
    }
    if bundle.license_lane != LicenseLane::PermissiveCore {
        bail!("submission bundle {} violates PermissiveCore license lane", bundle.shard_id);
    }
    if bundle.evidence_tier != EvidenceTier::InSilico {
        bail!("submission bundle {} must carry evidence_tier = in_silico", bundle.shard_id);
    }
    if bundle.host_arch.trim().is_empty() || bundle.cli_version.trim().is_empty() {
        bail!("submission bundle {} missing host_arch or cli_version", bundle.shard_id);
    }
    DateTime::parse_from_rfc3339(&bundle.generated_utc)
        .with_context(|| format!("invalid RFC 3339 generated_utc '{}'", bundle.generated_utc))?;

    let (manifest, expected_manifest_sha, _) =
        resolve_manifest_for_bundle(repo_root, &bundle, manifest_override)?;
    if bundle.shard_id != manifest.shard_id {
        bail!(
            "bundle shard_id '{}' != manifest shard_id '{}'",
            bundle.shard_id,
            manifest.shard_id
        );
    }
    if bundle.engine != manifest.engine {
        bail!("bundle engine {:?} != manifest engine {:?}", bundle.engine, manifest.engine);
    }
    if bundle.manifest_sha256 != expected_manifest_sha {
        bail!(
            "bundle manifest_sha256 mismatch: expected {}, got {}",
            expected_manifest_sha,
            bundle.manifest_sha256
        );
    }

    let recomputed_blake3 = blake3::hash(&serde_json::to_vec(&bundle.results)?)
        .to_hex()
        .to_string();
    if recomputed_blake3 != bundle.bundle_blake3 {
        bail!(
            "bundle_blake3 tamper check failed: expected {recomputed_blake3}, got {}",
            bundle.bundle_blake3
        );
    }

    let raw_val: Value = serde_json::from_str(&raw)?;
    let raw_obj = raw_val
        .as_object()
        .context("submission bundle JSON must be an object")?;
    let recomputed_prov = canonical_row_sha256(raw_obj);
    if recomputed_prov != bundle.provenance_sha256 {
        bail!(
            "bundle provenance_sha256 mismatch: expected {recomputed_prov}, got {}",
            bundle.provenance_sha256
        );
    }

    let (box_opt, max_modes) =
        validate_tool_provenance(repo_root, &bundle, &manifest, &pins, &p5_pins)?;

    let mut expected_tasks: BTreeMap<&str, &ShardTask> = BTreeMap::new();
    for t in &manifest.tasks {
        if expected_tasks.insert(t.task_id.as_str(), t).is_some() {
            bail!("duplicate task_id {} in manifest", t.task_id);
        }
    }
    if bundle.results.len() != expected_tasks.len() {
        bail!(
            "submission task count {} != manifest task count {}",
            bundle.results.len(),
            expected_tasks.len()
        );
    }

    let bundle_dir = bundle_path
        .parent()
        .context("submission bundle must reside in a directory")?;
    let energy_range = bundle
        .tool_provenance
        .as_ref()
        .and_then(|tp| tp.parameters.get("energy_range"))
        .and_then(|v| v.as_f64())
        .unwrap_or(3.0);

    for res in &bundle.results {
        let task = expected_tasks
            .remove(res.task_id.as_str())
            .with_context(|| format!("unexpected or duplicate task_id '{}' in submission", res.task_id))?;
        if res.status != "completed" {
            bail!("task {} status must be 'completed', got '{}'", res.task_id, res.status);
        }
        if res.random_seed != task.random_seed
            || res.receptor_symbol != task.receptor_symbol
            || res.receptor_pdb_or_af != task.receptor_pdb_or_af
            || res.ligand_id != task.ligand_id
            || res.engine != manifest.engine
        {
            bail!("task metadata or seed mismatch for {}", res.task_id);
        }

        let expected_smiles_sha = sha256_bytes(task.ligand_isomeric_smiles.as_bytes());
        let got_smiles_sha = res
            .input_hashes
            .get("ligand_smiles_sha256")
            .with_context(|| format!("task {} missing input_hashes.ligand_smiles_sha256", res.task_id))?;
        if got_smiles_sha != &expected_smiles_sha {
            bail!(
                "task {} ligand_smiles_sha256 mismatch: {got_smiles_sha} != {expected_smiles_sha}",
                res.task_id
            );
        }

        match manifest.engine {
            ComputeEngine::AutoDockVina | ComputeEngine::Smina => {
                let box_spec = box_opt.as_ref().context("missing docking box")?;
                let ctx = CpuDockingCheckCtx {
                    bundle_dir,
                    manifest: &manifest,
                    pins: &pins,
                    box_spec,
                    max_modes,
                    energy_range,
                };
                verify_cpu_docking_task(res, task, &ctx)?;
            }
            ComputeEngine::Boltz2Mit => {
                verify_boltz2_task(res, task, bundle_dir, &p5_pins)?;
            }
            ComputeEngine::OpenMmSage => {
                verify_openmm_task(res, task, repo_root, bundle_dir, &pins)?;
            }
        }
    }

    if !expected_tasks.is_empty() {
        bail!("submission missing manifest tasks");
    }

    let rel_display = fs::canonicalize(repo_root)
        .ok()
        .and_then(|r| {
            fs::canonicalize(bundle_path)
                .ok()
                .and_then(|b| b.strip_prefix(&r).ok().map(|p| p.to_string_lossy().replace('\\', "/")))
        })
        .unwrap_or_else(|| bundle_path.to_string_lossy().replace('\\', "/"));

    Ok(VerifiedBundleSummary {
        shard_id: bundle.shard_id,
        engine: bundle.engine,
        bundle_relpath: rel_display,
        manifest_sha256: bundle.manifest_sha256,
        bundle_blake3: bundle.bundle_blake3,
        provenance_sha256: bundle.provenance_sha256,
        task_count: bundle.results.len(),
        host_arch: bundle.host_arch,
    })
}

pub fn verify_all_shard_submissions(
    repo_root: &Path,
    submissions_dir: Option<&Path>,
) -> Result<SubmissionVerificationReport> {
    verify_volunteer_pins_and_inputs(repo_root)?;
    let root = submissions_dir
        .map(PathBuf::from)
        .unwrap_or_else(|| repo_root.join("data").join("submissions").join("shards"));
    if !root.is_dir() {
        bail!("missing volunteer submissions directory {}", root.display());
    }

    let mut shard_dirs: Vec<PathBuf> = Vec::new();
    for entry in fs::read_dir(&root)? {
        let p = entry?.path();
        if p.is_dir() {
            shard_dirs.push(p);
        } else if p.file_name().and_then(|s| s.to_str()) != Some("README.md") {
            bail!(
                "unexpected file {} directly under submissions/shards/ (place results under <shard_id>/<submission_id>/result_bundle.json)",
                p.display()
            );
        }
    }
    shard_dirs.sort();

    let mut summaries = Vec::new();
    let mut total_tasks = 0usize;
    for shard_dir in shard_dirs {
        let shard_dir_name = shard_dir
            .file_name()
            .and_then(|s| s.to_str())
            .context("invalid shard dir name")?;
        let mut sub_dirs: Vec<PathBuf> = Vec::new();
        for entry in fs::read_dir(&shard_dir)? {
            let p = entry?.path();
            if p.is_dir() {
                sub_dirs.push(p);
            } else {
                bail!(
                    "unexpected file {} in shard folder {} (expected <submission_id>/result_bundle.json)",
                    p.display(),
                    shard_dir.display()
                );
            }
        }
        sub_dirs.sort();
        for sub_dir in sub_dirs {
            let bundle_path = sub_dir.join("result_bundle.json");
            if !bundle_path.is_file() {
                bail!(
                    "submission directory {} is missing result_bundle.json",
                    sub_dir.display()
                );
            }
            for entry in fs::read_dir(&sub_dir)? {
                let ep = entry?.path();
                if ep.is_file()
                    && ep.extension().and_then(|s| s.to_str()) == Some("json")
                    && ep.file_name().and_then(|s| s.to_str()) != Some("result_bundle.json")
                {
                    bail!(
                        "unexpected extra JSON file {} in submission directory {} (only result_bundle.json is allowed)",
                        ep.display(),
                        sub_dir.display()
                    );
                }
            }
            let summary = verify_shard_submission(repo_root, &bundle_path, None)?;
            if summary.shard_id != shard_dir_name {
                bail!(
                    "submission {} resides under '{}' but declares shard_id '{}'",
                    bundle_path.display(),
                    shard_dir_name,
                    summary.shard_id
                );
            }
            total_tasks += summary.task_count;
            summaries.push(summary);
        }
    }

    if summaries.is_empty() {
        bail!("no verified shard submissions found under {}", root.display());
    }

    Ok(SubmissionVerificationReport {
        status: "SHARD_RESULTS_VERIFIED".to_string(),
        verified_bundles: summaries.len(),
        verified_tasks: total_tasks,
        bundles: summaries,
    })
}

pub fn seal_shard_bundle(bundle_path: &Path) -> Result<ShardResultBundle> {
    let raw = fs::read_to_string(bundle_path)
        .with_context(|| format!("reading bundle {}", bundle_path.display()))?;
    let mut bundle: ShardResultBundle = serde_json::from_str(&raw)
        .with_context(|| format!("parsing bundle {}", bundle_path.display()))?;
    bundle.results.sort_by(|a, b| a.task_id.cmp(&b.task_id));
    bundle.bundle_blake3 = blake3::hash(&serde_json::to_vec(&bundle.results)?)
        .to_hex()
        .to_string();
    bundle.provenance_sha256.clear();
    let val = serde_json::to_value(&bundle)?;
    let obj = val
        .as_object()
        .context("ShardResultBundle must serialize as JSON object")?;
    bundle.provenance_sha256 = canonical_row_sha256(obj);
    fs::write(
        bundle_path,
        format!("{}\n", serde_json::to_string_pretty(&bundle)?),
    )?;
    Ok(bundle)
}

pub fn build_tool_provenance_summary(
    tool_name: &str,
    tool_version: &str,
    tool_version_raw: &str,
    accelerator: &str,
) -> ToolProvenance {
    ToolProvenance {
        tool_name: tool_name.to_string(),
        tool_version: tool_version.to_string(),
        tool_version_raw: tool_version_raw.to_string(),
        binary_sha256: None,
        weight_sha256s: BTreeMap::new(),
        force_fields: BTreeMap::new(),
        accelerator: accelerator.to_string(),
        parameters: BTreeMap::new(),
    }
}

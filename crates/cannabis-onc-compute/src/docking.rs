use crate::{ComputeEngine, ShardManifest, ShardTask, VirtualScreenReport, load_and_verify_manifest, manifest_sha256};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{canonical_row_sha256, is_close, sha256_file, utc_now_iso};
use cannabis_onc_core::{EvidenceTier, LicenseLane};
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

fn default_in_silico() -> EvidenceTier {
    EvidenceTier::InSilico
}

fn sha256_hex_bytes(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    hex::encode(hasher.finalize())
}

pub fn host_platform_key() -> String {
    format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH)
}

pub fn default_vina_cache_dir() -> Option<PathBuf> {
    #[cfg(windows)]
    {
        if let Some(local) = std::env::var_os("LOCALAPPDATA") {
            return Some(PathBuf::from(local).join("cannabis-onc").join("tools"));
        }
        if let Some(profile) = std::env::var_os("USERPROFILE") {
            return Some(
                PathBuf::from(profile)
                    .join(".cache")
                    .join("cannabis-onc")
                    .join("tools"),
            );
        }
        None
    }
    #[cfg(not(windows))]
    {
        if let Some(xdg) = std::env::var_os("XDG_CACHE_HOME") {
            return Some(PathBuf::from(xdg).join("cannabis-onc").join("tools"));
        }
        if let Some(home) = std::env::var_os("HOME") {
            return Some(
                PathBuf::from(home)
                    .join(".cache")
                    .join("cannabis-onc")
                    .join("tools"),
            );
        }
        None
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DockingBox {
    pub center_x: f64,
    pub center_y: f64,
    pub center_z: f64,
    pub size_x: f64,
    pub size_y: f64,
    pub size_z: f64,
}

impl DockingBox {
    pub fn validate(&self) -> Result<()> {
        let coords = [
            self.center_x,
            self.center_y,
            self.center_z,
            self.size_x,
            self.size_y,
            self.size_z,
        ];
        if coords.iter().any(|v| !v.is_finite()) {
            bail!("docking box coordinates must all be finite");
        }
        if self.size_x <= 0.0 || self.size_y <= 0.0 || self.size_z <= 0.0 {
            bail!("docking box dimensions must be strictly positive");
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct DockingRunConfig {
    pub binary_path: Option<PathBuf>,
    pub box_spec: DockingBox,
    pub exhaustiveness: u32,
    pub num_modes: u32,
    pub energy_range: f64,
    pub cpu_per_task: u32,
    pub max_parallel_tasks: usize,
    pub dry_run: bool,
    pub portable_output: bool,
    pub manifest_relpath: Option<String>,
    pub cli_version: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct ToolProvenance {
    pub tool_name: String,
    pub tool_version: String,
    pub tool_version_raw: String,
    #[serde(default)]
    pub binary_sha256: Option<String>,
    #[serde(default)]
    pub weight_sha256s: BTreeMap<String, String>,
    #[serde(default)]
    pub force_fields: BTreeMap<String, String>,
    pub accelerator: String,
    #[serde(default)]
    pub parameters: BTreeMap<String, Value>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DockingMode {
    pub mode: u32,
    pub affinity_kcal_mol: f64,
    pub rmsd_lb: f64,
    pub rmsd_ub: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DockingTaskResult {
    pub task_id: String,
    pub receptor_symbol: String,
    pub receptor_pdb_or_af: String,
    pub ligand_id: String,
    pub engine: ComputeEngine,
    pub random_seed: u64,
    pub best_affinity_kcal_mol: Option<f64>,
    pub modes: Vec<DockingMode>,
    pub pose_pdbqt_path: Option<String>,
    pub pose_pdbqt_sha256: Option<String>,
    pub command_preview: Vec<String>,
    pub elapsed_ms: u128,
    pub status: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub input_hashes: BTreeMap<String, String>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub metrics: BTreeMap<String, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub artifact_relpath: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub artifact_sha256: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShardResultBundle {
    pub schema_version: String,
    pub shard_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub manifest_relpath: Option<String>,
    pub manifest_sha256: String,
    pub engine: ComputeEngine,
    pub license_lane: LicenseLane,
    #[serde(default = "default_in_silico")]
    pub evidence_tier: EvidenceTier,
    #[serde(default)]
    pub cli_version: String,
    pub generated_utc: String,
    pub host_arch: String,
    pub dry_run: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tool_provenance: Option<ToolProvenance>,
    pub results: Vec<DockingTaskResult>,
    pub bundle_blake3: String,
    pub provenance_sha256: String,
}

pub fn parse_vina_stdout(stdout: &str) -> Result<Vec<DockingMode>> {
    let mut modes = Vec::new();
    let mut in_table = false;
    for raw_line in stdout.lines() {
        let line = raw_line.trim();
        if line.starts_with("-----+") {
            in_table = true;
            continue;
        }
        if !in_table {
            continue;
        }
        if line.is_empty() {
            if !modes.is_empty() {
                break;
            }
            continue;
        }
        let cols: Vec<&str> = line.split_whitespace().collect();
        if cols.len() == 4
            && let (Ok(mode), Ok(affinity), Ok(rmsd_lb), Ok(rmsd_ub)) = (
                cols[0].parse::<u32>(),
                cols[1].parse::<f64>(),
                cols[2].parse::<f64>(),
                cols[3].parse::<f64>(),
            )
            && affinity.is_finite()
            && rmsd_lb.is_finite()
            && rmsd_ub.is_finite()
        {
            modes.push(DockingMode {
                mode,
                affinity_kcal_mol: affinity,
                rmsd_lb,
                rmsd_ub,
            });
            continue;
        }
        if !modes.is_empty() {
            break;
        }
    }
    if modes.is_empty() {
        bail!("no docking modes found in solver stdout");
    }
    Ok(modes)
}

pub fn parse_pdbqt_vina_remarks(pdbqt: &str) -> Result<Vec<DockingMode>> {
    let mut modes = Vec::new();
    for line in pdbqt.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("REMARK VINA RESULT:") {
            let cols: Vec<&str> = rest.split_whitespace().collect();
            if cols.len() >= 3
                && let (Ok(affinity), Ok(rmsd_lb), Ok(rmsd_ub)) = (
                    cols[0].parse::<f64>(),
                    cols[1].parse::<f64>(),
                    cols[2].parse::<f64>(),
                )
            {
                modes.push(DockingMode {
                    mode: (modes.len() + 1) as u32,
                    affinity_kcal_mol: affinity,
                    rmsd_lb,
                    rmsd_ub,
                });
            }
        }
    }
    if modes.is_empty() {
        bail!("no REMARK VINA RESULT entries found in PDBQT output");
    }
    Ok(modes)
}

pub fn default_cpu_binary_name(engine: ComputeEngine) -> Result<&'static str> {
    match engine {
        ComputeEngine::AutoDockVina => Ok("vina"),
        ComputeEngine::Smina => Ok("smina"),
        ComputeEngine::Boltz2Mit | ComputeEngine::OpenMmSage => {
            bail!(
                "engine {:?} is a GPU kernel and cannot execute via native CPU docking driver; run it on a GPU via notebooks/colab/run_gpu_shard.ipynb (see docs/VOLUNTEER_QUICKSTART.md)",
                engine
            )
        }
    }
}

pub fn build_vina_args(
    task: &ShardTask,
    receptor_pdbqt: &Path,
    ligand_pdbqt: &Path,
    out_pdbqt: &Path,
    cfg: &DockingRunConfig,
) -> Vec<String> {
    vec![
        "--receptor".to_string(),
        receptor_pdbqt.to_string_lossy().to_string(),
        "--ligand".to_string(),
        ligand_pdbqt.to_string_lossy().to_string(),
        "--out".to_string(),
        out_pdbqt.to_string_lossy().to_string(),
        "--center_x".to_string(),
        format!("{:.3}", cfg.box_spec.center_x),
        "--center_y".to_string(),
        format!("{:.3}", cfg.box_spec.center_y),
        "--center_z".to_string(),
        format!("{:.3}", cfg.box_spec.center_z),
        "--size_x".to_string(),
        format!("{:.3}", cfg.box_spec.size_x),
        "--size_y".to_string(),
        format!("{:.3}", cfg.box_spec.size_y),
        "--size_z".to_string(),
        format!("{:.3}", cfg.box_spec.size_z),
        "--exhaustiveness".to_string(),
        cfg.exhaustiveness.to_string(),
        "--num_modes".to_string(),
        cfg.num_modes.to_string(),
        "--energy_range".to_string(),
        format!("{:.2}", cfg.energy_range),
        "--cpu".to_string(),
        cfg.cpu_per_task.max(1).to_string(),
        "--seed".to_string(),
        task.random_seed.to_string(),
    ]
}

fn engine_slug(engine: ComputeEngine) -> &'static str {
    match engine {
        ComputeEngine::AutoDockVina => "vina",
        ComputeEngine::Smina => "smina",
        ComputeEngine::Boltz2Mit => "boltz2",
        ComputeEngine::OpenMmSage => "openmm",
    }
}

pub fn plan_docking_shards_from_shortlist(
    shortlist_path: &Path,
    engine: ComputeEngine,
    receptor_symbol: &str,
    receptor_pdb_or_af: &str,
    tasks_per_shard: usize,
    base_seed: u64,
) -> Result<Vec<ShardManifest>> {
    if receptor_symbol.trim().is_empty() || receptor_pdb_or_af.trim().is_empty() {
        bail!("receptor_symbol and receptor_pdb_or_af must be non-empty");
    }
    let raw = fs::read_to_string(shortlist_path)
        .with_context(|| format!("reading shortlist {}", shortlist_path.display()))?;
    let report: VirtualScreenReport = serde_json::from_str(&raw)
        .with_context(|| format!("parsing shortlist {}", shortlist_path.display()))?;
    if report.license_lane != LicenseLane::PermissiveCore {
        bail!("shortlist {} must use permissive_core license_lane", shortlist_path.display());
    }
    if report.shortlist.is_empty() {
        bail!("shortlist {} is empty", shortlist_path.display());
    }

    let mut sorted = report.shortlist;
    sorted.sort_by(|a, b| a.candidate_id.cmp(&b.candidate_id));
    sorted.dedup_by(|a, b| a.candidate_id == b.candidate_id);

    let chunk_size = tasks_per_shard.max(1);
    let slug = engine_slug(engine);
    let mut manifests = Vec::new();
    let mut global_idx = 0u64;

    for (shard_idx, chunk) in sorted.chunks(chunk_size).enumerate() {
        let mut tasks = Vec::with_capacity(chunk.len());
        for cand in chunk {
            let seed = base_seed.wrapping_add(global_idx);
            global_idx += 1;
            tasks.push(ShardTask {
                task_id: format!("{}_{}", receptor_symbol.to_ascii_lowercase(), cand.candidate_id),
                receptor_symbol: receptor_symbol.to_string(),
                receptor_pdb_or_af: receptor_pdb_or_af.to_string(),
                ligand_id: cand.candidate_id.clone(),
                ligand_isomeric_smiles: cand.isomeric_smiles.clone(),
                random_seed: seed,
            });
        }
        manifests.push(ShardManifest {
            shard_id: format!(
                "phase5_{slug}_{}_{:04}",
                receptor_symbol.to_ascii_lowercase(),
                shard_idx + 1
            ),
            engine,
            license_lane: LicenseLane::PermissiveCore,
            tasks,
        });
    }

    Ok(manifests)
}

fn candidate_binary_names(engine: ComputeEngine) -> Result<Vec<String>> {
    let base = default_cpu_binary_name(engine)?;
    let mut names = Vec::new();
    #[cfg(windows)]
    {
        names.push(format!("{base}.exe"));
        if engine == ComputeEngine::AutoDockVina {
            names.push("vina_1.2.7_win.exe".to_string());
        }
    }
    names.push(base.to_string());
    if engine == ComputeEngine::AutoDockVina {
        let plat = host_platform_key();
        match plat.as_str() {
            "macos-aarch64" => names.push("vina_1.2.7_mac_aarch64".to_string()),
            "macos-x86_64" => names.push("vina_1.2.7_mac_x86_64".to_string()),
            "linux-x86_64" => names.push("vina_1.2.7_linux_x86_64".to_string()),
            "linux-aarch64" => names.push("vina_1.2.7_linux_aarch64".to_string()),
            _ => {}
        }
    }
    Ok(names)
}

fn find_in_dir(dir: &Path, names: &[String]) -> Option<PathBuf> {
    for name in names {
        let cand = dir.join(name);
        if cand.is_file() {
            return Some(cand);
        }
    }
    None
}

pub fn discover_cpu_binary(explicit: Option<&Path>, engine: ComputeEngine) -> Result<PathBuf> {
    let default_name = default_cpu_binary_name(engine)?;
    if let Some(spec) = explicit {
        if spec.components().count() > 1 {
            if spec.is_file() {
                return Ok(spec.to_path_buf());
            }
            bail!("docking executable {} does not exist", spec.display());
        }
        let names = {
            #[cfg(windows)]
            {
                let mut v = vec![spec.to_string_lossy().to_string()];
                if spec.extension().is_none() {
                    v.push(format!("{}.exe", spec.to_string_lossy()));
                }
                v
            }
            #[cfg(not(windows))]
            {
                vec![spec.to_string_lossy().to_string()]
            }
        };
        let path_var = std::env::var_os("PATH").unwrap_or_default();
        for dir in std::env::split_paths(&path_var) {
            if let Some(found) = find_in_dir(&dir, &names) {
                return Ok(found);
            }
        }
        bail!(
            "requested docking executable '{}' was not found on PATH; run `cannabis-onc shard fetch-vina` or pass --binary <path>",
            spec.display()
        );
    }

    let names = candidate_binary_names(engine)?;
    if let Ok(exe_path) = std::env::current_exe()
        && let Some(exe_dir) = exe_path.parent()
        && let Some(found) = find_in_dir(exe_dir, &names)
    {
        return Ok(found);
    }

    let path_var = std::env::var_os("PATH").unwrap_or_default();
    for dir in std::env::split_paths(&path_var) {
        if let Some(found) = find_in_dir(&dir, &names) {
            return Ok(found);
        }
    }

    if let Some(cache_dir) = default_vina_cache_dir()
        && let Some(found) = find_in_dir(&cache_dir, &names)
    {
        return Ok(found);
    }

    bail!(
        "native docking executable '{}' not found (checked next to cannabis-onc, PATH, and cache dir). Run `cannabis-onc shard fetch-vina` to download the SHA-256-verified AutoDock Vina 1.2.7 (Apache-2.0) binary, use a bundled GitHub Release archive, pass --binary <path>, or pass --dry-run",
        default_name
    )
}

pub fn query_binary_version(exe: &Path) -> Result<(String, String)> {
    let out = Command::new(exe)
        .arg("--version")
        .output()
        .with_context(|| format!("querying version from {}", exe.display()))?;
    let combined = format!(
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let raw_line = combined
        .lines()
        .map(str::trim)
        .find(|l| !l.is_empty())
        .unwrap_or("unknown")
        .to_string();
    let normalized = raw_line
        .split_whitespace()
        .rev()
        .find(|tok| tok.chars().any(|c| c.is_ascii_digit()))
        .map(|tok| tok.trim_start_matches('v').to_string())
        .unwrap_or_else(|| raw_line.clone());
    Ok((normalized, raw_line))
}

pub fn resolve_docking_box_for_manifest(
    repo_root: &Path,
    manifest: &ShardManifest,
) -> Result<(String, DockingBox)> {
    let pocket_path = repo_root
        .join("data")
        .join("curated")
        .join("5a_pocket_selectivity_map.json");
    let pocket_raw = fs::read_to_string(&pocket_path)
        .with_context(|| format!("reading {}", pocket_path.display()))?;
    let pocket_doc: Value = serde_json::from_str(&pocket_raw)
        .with_context(|| format!("parsing {}", pocket_path.display()))?;
    let boxes = pocket_doc["docking_boxes"]
        .as_object()
        .context("5a_pocket_selectivity_map.json missing docking_boxes")?;

    if let Some(b) = boxes.get(&manifest.shard_id) {
        let spec: DockingBox = serde_json::from_value(b.clone())?;
        spec.validate()?;
        return Ok((manifest.shard_id.clone(), spec));
    }

    let first_task = manifest
        .tasks
        .first()
        .context("shard manifest has zero tasks")?;
    let pdb = first_task.receptor_pdb_or_af.as_str();
    let pins_path = repo_root
        .join("data")
        .join("config")
        .join("volunteer_shard_pins.json");
    let box_key = if pins_path.is_file() {
        let pins_raw = fs::read_to_string(&pins_path)?;
        let pins_doc: Value = serde_json::from_str(&pins_raw)?;
        pins_doc["receptor_pdb_to_box_key"]
            .get(pdb)
            .and_then(|v| v.as_str())
            .map(str::to_string)
    } else {
        None
    }
    .unwrap_or_else(|| match pdb {
        "6PT0" => "CNR2_active_agonist".to_string(),
        "5ZTY" => "CNR2_inactive_antagonist".to_string(),
        "5XRA" => "CNR1_active_agonist".to_string(),
        "5TGZ" => "CNR1_inactive_antagonist".to_string(),
        "9GE2" => "GPR55_active_agonist".to_string(),
        _ => String::new(),
    });

    if box_key.is_empty() {
        bail!(
            "could not resolve canonical docking box for shard '{}' (receptor '{}'); pass --center-x/--center-y/--center-z explicitly",
            manifest.shard_id,
            pdb
        );
    }
    let b = boxes
        .get(&box_key)
        .with_context(|| format!("missing docking_boxes.{box_key} in {}", pocket_path.display()))?;
    let spec: DockingBox = serde_json::from_value(b.clone())?;
    spec.validate()?;
    Ok((box_key, spec))
}

struct BundleMeta {
    schema_version: String,
    shard_id: String,
    manifest_relpath: Option<String>,
    manifest_sha256: String,
    engine: ComputeEngine,
    cli_version: String,
    dry_run: bool,
    tool_provenance: Option<ToolProvenance>,
}

fn finalize_bundle(meta: BundleMeta, mut results: Vec<DockingTaskResult>) -> Result<ShardResultBundle> {
    results.sort_by(|a, b| a.task_id.cmp(&b.task_id));
    let bundle_blake3 = blake3::hash(&serde_json::to_vec(&results)?)
        .to_hex()
        .to_string();
    let mut bundle = ShardResultBundle {
        schema_version: meta.schema_version,
        shard_id: meta.shard_id,
        manifest_relpath: meta.manifest_relpath,
        manifest_sha256: meta.manifest_sha256,
        engine: meta.engine,
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        cli_version: meta.cli_version,
        generated_utc: utc_now_iso(),
        host_arch: host_platform_key(),
        dry_run: meta.dry_run,
        tool_provenance: meta.tool_provenance,
        results,
        bundle_blake3,
        provenance_sha256: String::new(),
    };
    let val = serde_json::to_value(&bundle)?;
    let obj = val
        .as_object()
        .context("ShardResultBundle must serialize as JSON object")?;
    bundle.provenance_sha256 = canonical_row_sha256(obj);
    Ok(bundle)
}

fn build_tool_provenance_for_cpu(
    engine: ComputeEngine,
    exe: &Path,
    cfg: &DockingRunConfig,
) -> Result<ToolProvenance> {
    let (tool_version, tool_version_raw) = query_binary_version(exe)?;
    let bin_sha = sha256_file(exe)?;
    let tool_name = match engine {
        ComputeEngine::AutoDockVina => "autodock_vina",
        ComputeEngine::Smina => "smina",
        ComputeEngine::Boltz2Mit | ComputeEngine::OpenMmSage => {
            bail!("not a CPU docking engine")
        }
    };
    let mut parameters = BTreeMap::new();
    parameters.insert(
        "docking_box".to_string(),
        serde_json::to_value(cfg.box_spec)?,
    );
    parameters.insert(
        "exhaustiveness".to_string(),
        Value::from(cfg.exhaustiveness),
    );
    parameters.insert("num_modes".to_string(), Value::from(cfg.num_modes));
    parameters.insert("energy_range".to_string(), Value::from(cfg.energy_range));
    parameters.insert("cpu_per_task".to_string(), Value::from(cfg.cpu_per_task.max(1)));
    Ok(ToolProvenance {
        tool_name: tool_name.to_string(),
        tool_version,
        tool_version_raw,
        binary_sha256: Some(bin_sha),
        weight_sha256s: BTreeMap::new(),
        force_fields: BTreeMap::new(),
        accelerator: "cpu".to_string(),
        parameters,
    })
}

pub fn run_cpu_docking_shard(
    manifest_path: &Path,
    receptors_dir: &Path,
    ligands_dir: &Path,
    output_dir: &Path,
    cfg: &DockingRunConfig,
) -> Result<ShardResultBundle> {
    cfg.box_spec.validate()?;
    let (manifest, manifest_sha) = load_and_verify_manifest(manifest_path)?;
    let default_bin = default_cpu_binary_name(manifest.engine)?;
    let bin_spec = cfg
        .binary_path
        .clone()
        .unwrap_or_else(|| PathBuf::from(default_bin));

    fs::create_dir_all(output_dir)?;
    let poses_dir = if cfg.portable_output {
        let p = output_dir.join("poses");
        fs::create_dir_all(&p)?;
        p
    } else {
        output_dir.to_path_buf()
    };

    let (results, tool_provenance) = if cfg.dry_run {
        let rows = manifest
            .tasks
            .iter()
            .map(|task| {
                let rec = receptors_dir.join(format!("{}.pdbqt", task.receptor_pdb_or_af));
                let lig = ligands_dir.join(format!("{}.pdbqt", task.ligand_id));
                let out = poses_dir.join(format!("{}_out.pdbqt", task.task_id));
                let args = build_vina_args(task, &rec, &lig, &out, cfg);
                let mut cmd_preview = Vec::with_capacity(args.len() + 1);
                cmd_preview.push(bin_spec.to_string_lossy().to_string());
                cmd_preview.extend(args);
                let mut input_hashes = BTreeMap::new();
                input_hashes.insert(
                    "ligand_smiles_sha256".to_string(),
                    sha256_hex_bytes(task.ligand_isomeric_smiles.as_bytes()),
                );
                DockingTaskResult {
                    task_id: task.task_id.clone(),
                    receptor_symbol: task.receptor_symbol.clone(),
                    receptor_pdb_or_af: task.receptor_pdb_or_af.clone(),
                    ligand_id: task.ligand_id.clone(),
                    engine: manifest.engine,
                    random_seed: task.random_seed,
                    best_affinity_kcal_mol: None,
                    modes: Vec::new(),
                    pose_pdbqt_path: None,
                    pose_pdbqt_sha256: None,
                    command_preview: cmd_preview,
                    elapsed_ms: 0,
                    status: "dry_run_planned".to_string(),
                    input_hashes,
                    metrics: BTreeMap::new(),
                    artifact_relpath: None,
                    artifact_sha256: None,
                }
            })
            .collect();
        (rows, None)
    } else {
        let exe = discover_cpu_binary(cfg.binary_path.as_deref(), manifest.engine)?;
        let prov = build_tool_provenance_for_cpu(manifest.engine, &exe, cfg)?;
        let exe_display_name = exe
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or(default_bin)
            .to_string();
        let pool = ThreadPoolBuilder::new()
            .num_threads(cfg.max_parallel_tasks.max(1))
            .build()
            .context("building Rayon docking pool")?;

        let rows = pool.install(|| {
            manifest
                .tasks
                .par_iter()
                .map(|task| -> Result<DockingTaskResult> {
                    let rec = receptors_dir.join(format!("{}.pdbqt", task.receptor_pdb_or_af));
                    let lig = ligands_dir.join(format!("{}.pdbqt", task.ligand_id));
                    if !rec.exists() {
                        bail!("missing prepared receptor PDBQT: {}", rec.display());
                    }
                    if !lig.exists() {
                        bail!("missing prepared ligand PDBQT: {}", lig.display());
                    }
                    let out = poses_dir.join(format!("{}_out.pdbqt", task.task_id));
                    let args = build_vina_args(task, &rec, &lig, &out, cfg);
                    let cmd_preview = if cfg.portable_output {
                        let rel_rec = PathBuf::from(format!("receptors/{}.pdbqt", task.receptor_pdb_or_af));
                        let rel_lig = PathBuf::from(format!("ligands/{}.pdbqt", task.ligand_id));
                        let rel_out = PathBuf::from(format!("poses/{}_out.pdbqt", task.task_id));
                        let mut preview = vec![exe_display_name.clone()];
                        preview.extend(build_vina_args(task, &rel_rec, &rel_lig, &rel_out, cfg));
                        preview
                    } else {
                        let mut preview = Vec::with_capacity(args.len() + 1);
                        preview.push(exe.to_string_lossy().to_string());
                        preview.extend(args.iter().cloned());
                        preview
                    };

                    let t0 = Instant::now();
                    let output = Command::new(&exe)
                        .args(&args)
                        .output()
                        .with_context(|| format!("spawning {} for {}", exe.display(), task.task_id))?;
                    let elapsed_ms = t0.elapsed().as_millis();

                    if !output.status.success() {
                        bail!(
                            "docking task {} failed ({}): {}",
                            task.task_id,
                            output.status,
                            String::from_utf8_lossy(&output.stderr)
                        );
                    }
                    if !out.exists() {
                        bail!("docking output PDBQT not written: {}", out.display());
                    }

                    let pdbqt_text = fs::read_to_string(&out)?;
                    let modes = match parse_pdbqt_vina_remarks(&pdbqt_text) {
                        Ok(m) => m,
                        Err(_) => {
                            let stdout_text = String::from_utf8_lossy(&output.stdout);
                            parse_vina_stdout(&stdout_text)?
                        }
                    };
                    let best_affinity = modes.first().map(|m| m.affinity_kcal_mol);
                    let pose_sha = sha256_file(&out)?;
                    let rec_sha = sha256_file(&rec)?;
                    let lig_sha = sha256_file(&lig)?;

                    let mut input_hashes = BTreeMap::new();
                    input_hashes.insert("receptor_pdbqt_sha256".to_string(), rec_sha);
                    input_hashes.insert("ligand_pdbqt_sha256".to_string(), lig_sha);
                    input_hashes.insert(
                        "ligand_smiles_sha256".to_string(),
                        sha256_hex_bytes(task.ligand_isomeric_smiles.as_bytes()),
                    );

                    let pose_path_str = if cfg.portable_output {
                        format!("poses/{}_out.pdbqt", task.task_id)
                    } else {
                        out.to_string_lossy().to_string()
                    };

                    Ok(DockingTaskResult {
                        task_id: task.task_id.clone(),
                        receptor_symbol: task.receptor_symbol.clone(),
                        receptor_pdb_or_af: task.receptor_pdb_or_af.clone(),
                        ligand_id: task.ligand_id.clone(),
                        engine: manifest.engine,
                        random_seed: task.random_seed,
                        best_affinity_kcal_mol: best_affinity,
                        modes,
                        pose_pdbqt_path: Some(pose_path_str),
                        pose_pdbqt_sha256: Some(pose_sha),
                        command_preview: cmd_preview,
                        elapsed_ms,
                        status: "completed".to_string(),
                        input_hashes,
                        metrics: BTreeMap::new(),
                        artifact_relpath: None,
                        artifact_sha256: None,
                    })
                })
                .collect::<Result<Vec<_>>>()
        })?;
        (rows, Some(prov))
    };

    finalize_bundle(
        BundleMeta {
            schema_version: if cfg.portable_output {
                "2.0".to_string()
            } else {
                "1.0".to_string()
            },
            shard_id: manifest.shard_id,
            manifest_relpath: cfg.manifest_relpath.clone(),
            manifest_sha256: manifest_sha,
            engine: manifest.engine,
            cli_version: if cfg.cli_version.is_empty() {
                env!("CARGO_PKG_VERSION").to_string()
            } else {
                cfg.cli_version.clone()
            },
            dry_run: cfg.dry_run,
            tool_provenance,
        },
        results,
    )
}

pub fn verify_shard_bundle(manifest_path: &Path, bundle_path: &Path) -> Result<()> {
    let (manifest, expected_manifest_sha) = load_and_verify_manifest(manifest_path)?;
    let raw = fs::read_to_string(bundle_path)
        .with_context(|| format!("reading shard bundle {}", bundle_path.display()))?;
    let bundle: ShardResultBundle = serde_json::from_str(&raw)
        .with_context(|| format!("parsing shard bundle {}", bundle_path.display()))?;

    if bundle.license_lane != LicenseLane::PermissiveCore {
        bail!("shard bundle {} violates PermissiveCore license lane", bundle.shard_id);
    }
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
            "bundle_blake3 tamper check failed: expected {}, got {}",
            recomputed_blake3,
            bundle.bundle_blake3
        );
    }

    let bundle_val = serde_json::to_value(&bundle)?;
    let bundle_obj = bundle_val
        .as_object()
        .context("bundle JSON must be an object")?;
    let recomputed_prov = canonical_row_sha256(bundle_obj);
    if recomputed_prov != bundle.provenance_sha256 {
        bail!(
            "bundle provenance_sha256 mismatch: expected {}, got {}",
            recomputed_prov,
            bundle.provenance_sha256
        );
    }

    let mut expected_tasks: BTreeMap<&str, &ShardTask> = BTreeMap::new();
    for t in &manifest.tasks {
        if expected_tasks.insert(t.task_id.as_str(), t).is_some() {
            bail!("duplicate task_id {} in manifest", t.task_id);
        }
    }
    if bundle.results.len() != expected_tasks.len() {
        bail!(
            "bundle result count {} != manifest task count {}",
            bundle.results.len(),
            expected_tasks.len()
        );
    }

    for res in &bundle.results {
        let task = expected_tasks
            .remove(res.task_id.as_str())
            .with_context(|| format!("unexpected task_id '{}' in bundle", res.task_id))?;
        if res.random_seed != task.random_seed
            || res.receptor_symbol != task.receptor_symbol
            || res.receptor_pdb_or_af != task.receptor_pdb_or_af
            || res.ligand_id != task.ligand_id
            || res.engine != manifest.engine
        {
            bail!("task metadata mismatch for {}", res.task_id);
        }
        if bundle.dry_run {
            if res.status != "dry_run_planned" || res.command_preview.is_empty() {
                bail!("dry-run task {} missing planned preview", res.task_id);
            }
        } else {
            if res.status != "completed" || res.modes.is_empty() {
                bail!("completed shard task {} missing docking modes", res.task_id);
            }
            for (i, m) in res.modes.iter().enumerate() {
                if m.mode as usize != i + 1 {
                    bail!("non-sequential mode index in task {}", res.task_id);
                }
            }
            let Some(best) = res.best_affinity_kcal_mol else {
                bail!("missing best_affinity_kcal_mol for {}", res.task_id);
            };
            if !is_close(best, res.modes[0].affinity_kcal_mol, 1e-12, 1e-12) {
                bail!("best_affinity_kcal_mol != mode 1 affinity in {}", res.task_id);
            }
            if res.pose_pdbqt_sha256.is_none() {
                bail!("missing pose_pdbqt_sha256 for {}", res.task_id);
            }
        }
    }

    if !expected_tasks.is_empty() {
        bail!("missing manifest tasks in bundle");
    }

    Ok(())
}

pub fn save_shard_bundle(bundle: &ShardResultBundle, output_path: &Path) -> Result<()> {
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent)?;
    }
    fs::write(output_path, format!("{}\n", serde_json::to_string_pretty(bundle)?))?;
    Ok(())
}

pub fn save_shard_manifest(manifest: &ShardManifest, output_path: &Path) -> Result<String> {
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent)?;
    }
    let sha = manifest_sha256(manifest)?;
    fs::write(
        output_path,
        format!("{}\n", serde_json::to_string_pretty(manifest)?),
    )?;
    Ok(sha)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(unix)]
    use std::os::unix::fs::PermissionsExt;

    fn sample_box() -> DockingBox {
        DockingBox {
            center_x: 112.4,
            center_y: 94.1,
            center_z: 103.8,
            size_x: 22.0,
            size_y: 22.0,
            size_z: 22.0,
        }
    }

    fn workspace_root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
    }

    #[test]
    fn parses_vina_stdout_and_pdbqt_remarks() {
        let vina_out = "\
AutoDock Vina v1.2.5\n\
Scoring function : vina\n\
\n\
mode |   affinity | dist from best mode\n\
     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n\
-----+------------+----------+----------\n\
   1       -9.142      0.000      0.000\n\
   2       -8.501      1.720      2.894\n\
   3       -8.110      2.104      3.412\n\
Writing output ... done.\n";
        let modes = parse_vina_stdout(vina_out).unwrap();
        assert_eq!(modes.len(), 3);
        assert_eq!(modes[0].mode, 1);
        assert!((modes[0].affinity_kcal_mol + 9.142).abs() < 1e-12);
        assert!((modes[2].rmsd_ub - 3.412).abs() < 1e-12);

        let pdbqt = "\
MODEL 1\n\
REMARK VINA RESULT:   -9.142      0.000      0.000\n\
ENDMDL\n\
MODEL 2\n\
REMARK VINA RESULT:   -8.501      1.720      2.894\n\
ENDMDL\n";
        let remark_modes = parse_pdbqt_vina_remarks(pdbqt).unwrap();
        assert_eq!(remark_modes.len(), 2);
        assert_eq!(remark_modes[1].mode, 2);
        assert!((remark_modes[1].affinity_kcal_mol + 8.501).abs() < 1e-12);
    }

    #[test]
    fn rejects_gpu_engine_and_invalid_docking_box() {
        let err_eng = default_cpu_binary_name(ComputeEngine::Boltz2Mit).unwrap_err();
        assert!(err_eng.to_string().contains("GPU kernel"));

        let bad_box = DockingBox {
            center_x: 0.0,
            center_y: 0.0,
            center_z: 0.0,
            size_x: 0.0,
            size_y: 20.0,
            size_z: 20.0,
        };
        assert!(bad_box.validate().is_err());
    }

    #[test]
    fn plans_curated_shortlist_into_shards_and_verifies_dry_run_bundle() {
        let shortlist = workspace_root()
            .join("data")
            .join("curated")
            .join("4e_rust_screened_shortlist.json");
        let shards = plan_docking_shards_from_shortlist(
            &shortlist,
            ComputeEngine::AutoDockVina,
            "CNR2",
            "6PT0",
            16,
            20261207,
        )
        .unwrap();
        assert_eq!(shards.len(), 3);
        let total_tasks: usize = shards.iter().map(|s| s.tasks.len()).sum();
        assert_eq!(total_tasks, 46);

        let tmp = tempfile::tempdir().unwrap();
        let manifest_path = tmp.path().join("shard_1.json");
        save_shard_manifest(&shards[0], &manifest_path).unwrap();

        let cfg = DockingRunConfig {
            binary_path: None,
            box_spec: sample_box(),
            exhaustiveness: 8,
            num_modes: 9,
            energy_range: 3.0,
            cpu_per_task: 1,
            max_parallel_tasks: 2,
            dry_run: true,
            portable_output: true,
            manifest_relpath: Some("data/manifests/shards/shard_1.json".to_string()),
            cli_version: "0.1.0".to_string(),
        };
        let bundle = run_cpu_docking_shard(
            &manifest_path,
            &tmp.path().join("receptors"),
            &tmp.path().join("ligands"),
            &tmp.path().join("out"),
            &cfg,
        )
        .unwrap();
        let bundle_path = tmp.path().join("bundle_1.json");
        save_shard_bundle(&bundle, &bundle_path).unwrap();
        verify_shard_bundle(&manifest_path, &bundle_path).unwrap();

        let mut tampered = bundle;
        tampered.results[0].random_seed += 1;
        let tampered_path = tmp.path().join("tampered.json");
        save_shard_bundle(&tampered, &tampered_path).unwrap();
        assert!(verify_shard_bundle(&manifest_path, &tampered_path).is_err());
    }

    #[cfg(unix)]
    #[test]
    fn executes_native_driver_against_mock_vina_executable_and_verifies_bundle() {
        let tmp = tempfile::tempdir().unwrap();
        let rec_dir = tmp.path().join("receptors");
        let lig_dir = tmp.path().join("ligands");
        let out_dir = tmp.path().join("out");
        fs::create_dir_all(&rec_dir).unwrap();
        fs::create_dir_all(&lig_dir).unwrap();
        fs::write(rec_dir.join("6PT0.pdbqt"), "ATOM 1 N ALA A 1\n").unwrap();
        fs::write(lig_dir.join("BCP.pdbqt"), "ATOM 1 C LIG A 1\n").unwrap();

        let fake_vina = tmp.path().join("fake_vina.sh");
        let script = "\
#!/bin/sh
if [ \"$1\" = \"--version\" ]; then
  echo \"AutoDock Vina v1.2.7\"
  exit 0
fi
out_file=\"\"
while [ $# -gt 0 ]; do
  if [ \"$1\" = \"--out\" ]; then
    out_file=\"$2\"
    shift 2
  else
    shift
  fi
done
cat <<'EOF' > \"$out_file\"
MODEL 1
REMARK VINA RESULT:   -8.750      0.000      0.000
ENDMDL
MODEL 2
REMARK VINA RESULT:   -8.120      1.500      2.100
ENDMDL
EOF
cat <<'EOF'
mode |   affinity | dist from best mode
     | (kcal/mol) | rmsd l.b.| rmsd u.b.
-----+------------+----------+----------
   1       -8.750      0.000      0.000
   2       -8.120      1.500      2.100
EOF
";
        fs::write(&fake_vina, script).unwrap();
        let mut perms = fs::metadata(&fake_vina).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&fake_vina, perms).unwrap();

        let manifest = ShardManifest {
            shard_id: "mock_vina_shard_001".to_string(),
            engine: ComputeEngine::AutoDockVina,
            license_lane: LicenseLane::PermissiveCore,
            tasks: vec![ShardTask {
                task_id: "cnr2_bcp".to_string(),
                receptor_symbol: "CNR2".to_string(),
                receptor_pdb_or_af: "6PT0".to_string(),
                ligand_id: "BCP".to_string(),
                ligand_isomeric_smiles: "C/C/1=C\\CC[C@]2(C)[C@@H](CC1)[C@@H]2C(C)=C".to_string(),
                random_seed: 42,
            }],
        };
        let manifest_path = tmp.path().join("manifest.json");
        save_shard_manifest(&manifest, &manifest_path).unwrap();

        let cfg = DockingRunConfig {
            binary_path: Some(fake_vina),
            box_spec: sample_box(),
            exhaustiveness: 8,
            num_modes: 5,
            energy_range: 3.0,
            cpu_per_task: 1,
            max_parallel_tasks: 1,
            dry_run: false,
            portable_output: true,
            manifest_relpath: Some("data/manifests/shards/example_shard.json".to_string()),
            cli_version: "0.1.0".to_string(),
        };
        let bundle =
            run_cpu_docking_shard(&manifest_path, &rec_dir, &lig_dir, &out_dir, &cfg).unwrap();
        assert_eq!(bundle.schema_version, "2.0");
        assert_eq!(bundle.results.len(), 1);
        assert_eq!(bundle.results[0].status, "completed");
        assert_eq!(
            bundle.results[0].pose_pdbqt_path.as_deref(),
            Some("poses/cnr2_bcp_out.pdbqt")
        );
        assert!(bundle.tool_provenance.is_some());
        assert_eq!(bundle.tool_provenance.as_ref().unwrap().tool_version, "1.2.7");
        assert!((bundle.results[0].best_affinity_kcal_mol.unwrap() + 8.75).abs() < 1e-12);

        let bundle_path = tmp.path().join("bundle.json");
        save_shard_bundle(&bundle, &bundle_path).unwrap();
        verify_shard_bundle(&manifest_path, &bundle_path).unwrap();
    }

    #[test]
    fn resolves_canonical_docking_box_for_example_shard() {
        let root = workspace_root();
        let manifest_path = root.join("data/manifests/shards/example_shard.json");
        let (manifest, _) = load_and_verify_manifest(&manifest_path).unwrap();
        let (key, box_spec) = resolve_docking_box_for_manifest(&root, &manifest).unwrap();
        assert_eq!(key, "CNR2_active_agonist");
        assert!((box_spec.center_x - 98.379).abs() < 1e-6);
        assert!((box_spec.size_x - 22.0).abs() < 1e-6);
    }
}

use crate::{ComputeEngine, ShardManifest, ShardTask, VirtualScreenReport, load_and_verify_manifest, manifest_sha256};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::LicenseLane;
use cannabis_onc_core::provenance::{canonical_row_sha256, is_close, sha256_file, utc_now_iso};
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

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
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShardResultBundle {
    pub schema_version: String,
    pub shard_id: String,
    pub manifest_sha256: String,
    pub engine: ComputeEngine,
    pub license_lane: LicenseLane,
    pub generated_utc: String,
    pub host_arch: String,
    pub dry_run: bool,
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
                "engine {:?} is a GPU kernel and cannot execute via native CPU docking driver",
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

fn resolve_executable(bin_name_or_path: &Path) -> Result<PathBuf> {
    if bin_name_or_path.components().count() > 1 {
        if bin_name_or_path.is_file() {
            return Ok(bin_name_or_path.to_path_buf());
        }
        bail!(
            "docking executable {} does not exist",
            bin_name_or_path.display()
        );
    }
    let path_var = std::env::var_os("PATH").unwrap_or_default();
    for dir in std::env::split_paths(&path_var) {
        let candidate = dir.join(bin_name_or_path);
        if candidate.is_file() {
            return Ok(candidate);
        }
    }
    bail!(
        "native docking executable '{}' not found on PATH (pass --dry-run to generate shard plan & command previews, or provide --binary)",
        bin_name_or_path.display()
    )
}

fn finalize_bundle(
    shard_id: String,
    manifest_sha256: String,
    engine: ComputeEngine,
    dry_run: bool,
    mut results: Vec<DockingTaskResult>,
) -> Result<ShardResultBundle> {
    results.sort_by(|a, b| a.task_id.cmp(&b.task_id));
    let bundle_blake3 = blake3::hash(&serde_json::to_vec(&results)?)
        .to_hex()
        .to_string();
    let mut bundle = ShardResultBundle {
        schema_version: "1.0".to_string(),
        shard_id,
        manifest_sha256,
        engine,
        license_lane: LicenseLane::PermissiveCore,
        generated_utc: utc_now_iso(),
        host_arch: format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH),
        dry_run,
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

    let results = if cfg.dry_run {
        manifest
            .tasks
            .iter()
            .map(|task| {
                let rec = receptors_dir.join(format!("{}.pdbqt", task.receptor_pdb_or_af));
                let lig = ligands_dir.join(format!("{}.pdbqt", task.ligand_id));
                let out = output_dir.join(format!("{}_out.pdbqt", task.task_id));
                let args = build_vina_args(task, &rec, &lig, &out, cfg);
                let mut cmd_preview = Vec::with_capacity(args.len() + 1);
                cmd_preview.push(bin_spec.to_string_lossy().to_string());
                cmd_preview.extend(args);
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
                }
            })
            .collect()
    } else {
        let exe = resolve_executable(&bin_spec)?;
        let pool = ThreadPoolBuilder::new()
            .num_threads(cfg.max_parallel_tasks.max(1))
            .build()
            .context("building Rayon docking pool")?;

        pool.install(|| {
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
                    let out = output_dir.join(format!("{}_out.pdbqt", task.task_id));
                    let args = build_vina_args(task, &rec, &lig, &out, cfg);
                    let mut cmd_preview = Vec::with_capacity(args.len() + 1);
                    cmd_preview.push(exe.to_string_lossy().to_string());
                    cmd_preview.extend(args.iter().cloned());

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

                    let stdout_text = String::from_utf8_lossy(&output.stdout);
                    let modes = match parse_vina_stdout(&stdout_text) {
                        Ok(m) => m,
                        Err(_) => {
                            let pdbqt_text = fs::read_to_string(&out)?;
                            parse_pdbqt_vina_remarks(&pdbqt_text)?
                        }
                    };
                    let best_affinity = modes.first().map(|m| m.affinity_kcal_mol);
                    let pose_sha = sha256_file(&out)?;

                    Ok(DockingTaskResult {
                        task_id: task.task_id.clone(),
                        receptor_symbol: task.receptor_symbol.clone(),
                        receptor_pdb_or_af: task.receptor_pdb_or_af.clone(),
                        ligand_id: task.ligand_id.clone(),
                        engine: manifest.engine,
                        random_seed: task.random_seed,
                        best_affinity_kcal_mol: best_affinity,
                        modes,
                        pose_pdbqt_path: Some(out.to_string_lossy().to_string()),
                        pose_pdbqt_sha256: Some(pose_sha),
                        command_preview: cmd_preview,
                        elapsed_ms,
                        status: "completed".to_string(),
                    })
                })
                .collect::<Result<Vec<_>>>()
        })?
    };

    finalize_bundle(
        manifest.shard_id,
        manifest_sha,
        manifest.engine,
        cfg.dry_run,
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
        };
        let bundle =
            run_cpu_docking_shard(&manifest_path, &rec_dir, &lig_dir, &out_dir, &cfg).unwrap();
        assert_eq!(bundle.results.len(), 1);
        assert_eq!(bundle.results[0].status, "completed");
        assert!((bundle.results[0].best_affinity_kcal_mol.unwrap() + 8.75).abs() < 1e-12);

        let bundle_path = tmp.path().join("bundle.json");
        save_shard_bundle(&bundle, &bundle_path).unwrap();
        verify_shard_bundle(&manifest_path, &bundle_path).unwrap();
    }
}

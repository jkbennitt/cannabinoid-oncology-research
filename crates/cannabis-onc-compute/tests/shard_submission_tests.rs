use cannabis_onc_compute::{
    ComputeEngine, DockingMode, DockingTaskResult, ShardManifest, ShardResultBundle,
    ToolProvenance, load_and_verify_manifest, load_phase5_tool_pins, seal_shard_bundle,
    sha256_file_hex, verify_all_shard_submissions, verify_shard_submission,
};
use cannabis_onc_core::provenance::{canonical_row_sha256, sha256_bytes};
use cannabis_onc_core::{EvidenceTier, LicenseLane};
use serde_json::json;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
}

fn load_sample_bundle() -> (PathBuf, PathBuf, ShardResultBundle) {
    let root = workspace_root();
    let src_dir = root
        .join("data")
        .join("submissions")
        .join("shards")
        .join("example_shard_0001")
        .join("sample_smoke_vina_1_2_7");
    let raw = fs::read_to_string(src_dir.join("result_bundle.json")).unwrap();
    let bundle: ShardResultBundle = serde_json::from_str(&raw).unwrap();
    (root, src_dir, bundle)
}

fn copy_sample_to_temp(tmp_dir: &Path) -> (PathBuf, PathBuf, ShardResultBundle) {
    let (root, src_dir, bundle) = load_sample_bundle();
    let dst_dir = tmp_dir.join("sub");
    fs::create_dir_all(dst_dir.join("poses")).unwrap();
    fs::copy(
        src_dir.join("result_bundle.json"),
        dst_dir.join("result_bundle.json"),
    )
    .unwrap();
    fs::copy(
        src_dir.join("poses").join("cb2_bcp_001_out.pdbqt"),
        dst_dir.join("poses").join("cb2_bcp_001_out.pdbqt"),
    )
    .unwrap();
    (root, dst_dir, bundle)
}

fn write_sealed_bundle(bundle_path: &Path, bundle: &ShardResultBundle) {
    fs::write(
        bundle_path,
        format!("{}\n", serde_json::to_string_pretty(bundle).unwrap()),
    )
    .unwrap();
    seal_shard_bundle(bundle_path).unwrap();
}

#[test]
fn committed_sample_submission_passes_verify_all_submissions() {
    let root = workspace_root();
    let report = verify_all_shard_submissions(&root, None).unwrap();
    assert_eq!(report.status, "SHARD_RESULTS_VERIFIED");
    assert!(report.verified_bundles >= 1);
    assert!(report.verified_tasks >= 1);
    assert!(
        report
            .bundles
            .iter()
            .any(|b| b.shard_id == "example_shard_0001")
    );
}

#[test]
fn rejects_tampered_hashes_metadata_and_forbidden_lanes() {
    let tmp = tempfile::tempdir().unwrap();
    let (root, dst_dir, base) = copy_sample_to_temp(tmp.path());
    let bpath = dst_dir.join("result_bundle.json");
    verify_shard_submission(&root, &bpath, None).unwrap();

    let mut bad_dry = base.clone();
    bad_dry.dry_run = true;
    write_sealed_bundle(&bpath, &bad_dry);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_lane = base.clone();
    bad_lane.license_lane = LicenseLane::NonCommercialExploratory;
    write_sealed_bundle(&bpath, &bad_lane);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_tier = base.clone();
    bad_tier.evidence_tier = EvidenceTier::Clinical;
    write_sealed_bundle(&bpath, &bad_tier);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_man = base.clone();
    bad_man.manifest_sha256 = "0".repeat(64);
    write_sealed_bundle(&bpath, &bad_man);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_blake = base.clone();
    bad_blake.bundle_blake3 = "f".repeat(64);
    let val = serde_json::to_value(&bad_blake).unwrap();
    bad_blake.provenance_sha256 = canonical_row_sha256(val.as_object().unwrap());
    fs::write(&bpath, serde_json::to_string_pretty(&bad_blake).unwrap()).unwrap();
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_prov_hash = base.clone();
    bad_prov_hash.provenance_sha256 = "a".repeat(64);
    fs::write(&bpath, serde_json::to_string_pretty(&bad_prov_hash).unwrap()).unwrap();
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_seed = base.clone();
    bad_seed.results[0].random_seed = 999999;
    write_sealed_bundle(&bpath, &bad_seed);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_missing = base.clone();
    bad_missing.results.clear();
    write_sealed_bundle(&bpath, &bad_missing);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_extra = base.clone();
    let mut extra_task = base.results[0].clone();
    extra_task.task_id = "bogus_task".to_string();
    bad_extra.results.push(extra_task);
    write_sealed_bundle(&bpath, &bad_extra);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_phrase = base.clone();
    bad_phrase.host_arch = "clinical cure machine".to_string();
    write_sealed_bundle(&bpath, &bad_phrase);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_user_path = base.clone();
    bad_user_path.results[0].command_preview = vec!["/Users/alice/vina".to_string()];
    write_sealed_bundle(&bpath, &bad_user_path);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());
}

#[test]
fn rejects_unpinned_tools_bad_inputs_and_tampered_pdbqt_poses() {
    let tmp = tempfile::tempdir().unwrap();
    let (root, dst_dir, base) = copy_sample_to_temp(tmp.path());
    let bpath = dst_dir.join("result_bundle.json");

    let mut bad_ver = base.clone();
    bad_ver.tool_provenance.as_mut().unwrap().tool_version = "1.2.5".to_string();
    write_sealed_bundle(&bpath, &bad_ver);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_bin_sha = base.clone();
    bad_bin_sha.tool_provenance.as_mut().unwrap().binary_sha256 = Some("1".repeat(64));
    write_sealed_bundle(&bpath, &bad_bin_sha);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_box = base.clone();
    bad_box
        .tool_provenance
        .as_mut()
        .unwrap()
        .parameters
        .insert(
            "docking_box".to_string(),
            json!({"center_x": 0.0, "center_y": 0.0, "center_z": 0.0, "size_x": 22.0, "size_y": 22.0, "size_z": 22.0}),
        );
    write_sealed_bundle(&bpath, &bad_box);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_rec_sha = base.clone();
    bad_rec_sha.results[0]
        .input_hashes
        .insert("receptor_pdbqt_sha256".to_string(), "2".repeat(64));
    write_sealed_bundle(&bpath, &bad_rec_sha);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_lig_sha = base.clone();
    bad_lig_sha.results[0]
        .input_hashes
        .insert("ligand_pdbqt_sha256".to_string(), "3".repeat(64));
    write_sealed_bundle(&bpath, &bad_lig_sha);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_smi_sha = base.clone();
    bad_smi_sha.results[0]
        .input_hashes
        .insert("ligand_smiles_sha256".to_string(), "4".repeat(64));
    write_sealed_bundle(&bpath, &bad_smi_sha);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_traversal = base.clone();
    bad_traversal.results[0].pose_pdbqt_path = Some("../escape.pdbqt".to_string());
    write_sealed_bundle(&bpath, &bad_traversal);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_drift = base.clone();
    bad_drift.results[0].best_affinity_kcal_mol = Some(-12.5);
    bad_drift.results[0].modes[0].affinity_kcal_mol = -12.5;
    write_sealed_bundle(&bpath, &bad_drift);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let mut bad_unphys = base.clone();
    bad_unphys.results[0].best_affinity_kcal_mol = Some(-99.0);
    bad_unphys.results[0].modes[0].affinity_kcal_mol = -99.0;
    write_sealed_bundle(&bpath, &bad_unphys);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    write_sealed_bundle(&bpath, &base);
    let pose_path = dst_dir.join("poses").join("cb2_bcp_001_out.pdbqt");
    let orig_pose = fs::read_to_string(&pose_path).unwrap();
    fs::write(&pose_path, format!("{orig_pose}REMARK EXTRA\n")).unwrap();
    assert!(verify_shard_submission(&root, &bpath, None).is_err());

    let out_of_box_pose = "\
MODEL 1
REMARK VINA RESULT:   -7.841      0.000      0.000
ATOM      1  C   UNL     1     999.000 999.000 999.000  1.00  0.00    +0.000 C
ENDMDL
";
    fs::write(&pose_path, out_of_box_pose).unwrap();
    let mut updated_pose_sha = base.clone();
    updated_pose_sha.results[0].modes = vec![DockingMode {
        mode: 1,
        affinity_kcal_mol: -7.841,
        rmsd_lb: 0.0,
        rmsd_ub: 0.0,
    }];
    updated_pose_sha.results[0].pose_pdbqt_sha256 = Some(sha256_file_hex(&pose_path).unwrap());
    write_sealed_bundle(&bpath, &updated_pose_sha);
    assert!(verify_shard_submission(&root, &bpath, None).is_err());
}

#[test]
fn validates_synthetic_boltz2_and_openmm_submissions_and_rejects_corruption() {
    let root = workspace_root();
    let p5_pins = load_phase5_tool_pins(&root).unwrap();
    let tmp = tempfile::tempdir().unwrap();

    let boltz_man_path = tmp.path().join("boltz_manifest.json");
    let boltz_man = ShardManifest {
        shard_id: "test_boltz2_cnr2".to_string(),
        engine: ComputeEngine::Boltz2Mit,
        license_lane: LicenseLane::PermissiveCore,
        tasks: vec![cannabis_onc_compute::ShardTask {
            task_id: "boltz2_CNR2__vcan_05934".to_string(),
            receptor_symbol: "CNR2".to_string(),
            receptor_pdb_or_af: "P34972".to_string(),
            ligand_id: "vcan_05934".to_string(),
            ligand_isomeric_smiles: "C[C@H]1CC[C@@H](NC(=O)c2cc3cc(O)cnc3n(Cc3ccc(F)cc3)c2=O)CC1".to_string(),
            random_seed: 20261207,
        }],
    };
    let b_man_sha = cannabis_onc_compute::save_shard_manifest(&boltz_man, &boltz_man_path).unwrap();

    let mut boltz_in_hashes = BTreeMap::new();
    boltz_in_hashes.insert(
        "ligand_smiles_sha256".to_string(),
        sha256_bytes(boltz_man.tasks[0].ligand_isomeric_smiles.as_bytes()),
    );
    boltz_in_hashes.insert(
        "msa_csv_sha256".to_string(),
        p5_pins.boltz2_msa_reference_sha256["CNR2"].clone(),
    );
    let mut boltz_metrics = BTreeMap::new();
    boltz_metrics.insert("iptm".to_string(), 0.91);
    boltz_metrics.insert("complex_plddt".to_string(), 0.85);

    let mut boltz_params = BTreeMap::new();
    boltz_params.insert("recycling_steps".to_string(), json!(1));
    boltz_params.insert("sampling_steps".to_string(), json!(20));

    let boltz_bundle = ShardResultBundle {
        schema_version: "2.0".to_string(),
        shard_id: "test_boltz2_cnr2".to_string(),
        manifest_relpath: None,
        manifest_sha256: b_man_sha,
        engine: ComputeEngine::Boltz2Mit,
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        cli_version: "0.1.0".to_string(),
        generated_utc: "2026-12-12T04:00:00Z".to_string(),
        host_arch: "linux-x86_64".to_string(),
        dry_run: false,
        tool_provenance: Some(ToolProvenance {
            tool_name: "boltz2".to_string(),
            tool_version: "2.2.1".to_string(),
            tool_version_raw: "boltz 2.2.1".to_string(),
            binary_sha256: None,
            weight_sha256s: p5_pins.boltz2_weight_sha256.clone(),
            force_fields: BTreeMap::new(),
            accelerator: "cuda:Tesla-T4".to_string(),
            parameters: boltz_params,
        }),
        results: vec![DockingTaskResult {
            task_id: "boltz2_CNR2__vcan_05934".to_string(),
            receptor_symbol: "CNR2".to_string(),
            receptor_pdb_or_af: "P34972".to_string(),
            ligand_id: "vcan_05934".to_string(),
            engine: ComputeEngine::Boltz2Mit,
            random_seed: 20261207,
            best_affinity_kcal_mol: None,
            modes: Vec::new(),
            pose_pdbqt_path: None,
            pose_pdbqt_sha256: None,
            command_preview: Vec::new(),
            elapsed_ms: 42000,
            status: "completed".to_string(),
            input_hashes: boltz_in_hashes,
            metrics: boltz_metrics,
            artifact_relpath: None,
            artifact_sha256: None,
        }],
        bundle_blake3: String::new(),
        provenance_sha256: String::new(),
    };
    let boltz_bundle_path = tmp.path().join("boltz_bundle.json");
    write_sealed_bundle(&boltz_bundle_path, &boltz_bundle);
    verify_shard_submission(&root, &boltz_bundle_path, Some(&boltz_man_path)).unwrap();

    let mut bad_iptm = boltz_bundle.clone();
    bad_iptm.results[0].metrics.insert("iptm".to_string(), 1.25);
    write_sealed_bundle(&boltz_bundle_path, &bad_iptm);
    assert!(verify_shard_submission(&root, &boltz_bundle_path, Some(&boltz_man_path)).is_err());

    let mut bad_msa = boltz_bundle;
    bad_msa.results[0]
        .input_hashes
        .insert("msa_csv_sha256".to_string(), "f".repeat(64));
    write_sealed_bundle(&boltz_bundle_path, &bad_msa);
    assert!(verify_shard_submission(&root, &boltz_bundle_path, Some(&boltz_man_path)).is_err());

    let md_man_path = root.join("data/manifests/shards/phase5_openmm_popc.json");
    let (md_man, md_man_sha) = load_and_verify_manifest(&md_man_path).unwrap();
    let mut ff_map = BTreeMap::new();
    ff_map.insert("protein".to_string(), "amber14-all.xml".to_string());
    ff_map.insert("ligand".to_string(), "openff-2.2.0.offxml".to_string());

    let rec_shas: BTreeMap<&str, String> = [
        (
            "6PT0",
            sha256_file_hex(root.join("data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb"))
                .unwrap(),
        ),
        (
            "5XRA",
            sha256_file_hex(root.join("data/curated/phase5_structures/5XRA_CNR1_active_agonist_receptor.pdb"))
                .unwrap(),
        ),
        (
            "9GE2",
            sha256_file_hex(root.join("data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb"))
                .unwrap(),
        ),
    ]
    .into_iter()
    .collect();

    let md_results: Vec<DockingTaskResult> = md_man
        .tasks
        .iter()
        .map(|t| {
            let mut in_h = BTreeMap::new();
            in_h.insert(
                "ligand_smiles_sha256".to_string(),
                sha256_bytes(t.ligand_isomeric_smiles.as_bytes()),
            );
            in_h.insert(
                "receptor_pdb_sha256".to_string(),
                rec_shas[t.receptor_pdb_or_af.as_str()].clone(),
            );
            let mut met = BTreeMap::new();
            met.insert("ligand_rmsd_mean_angstrom".to_string(), 1.35);
            met.insert("ligand_rmsd_sd_angstrom".to_string(), 0.28);
            met.insert("pocket_contact_persistence".to_string(), 0.91);
            met.insert("final_potential_energy_kj_mol".to_string(), -425000.0);
            met.insert("production_ps".to_string(), 500.0);
            met.insert("temperature_k".to_string(), 300.0);
            DockingTaskResult {
                task_id: t.task_id.clone(),
                receptor_symbol: t.receptor_symbol.clone(),
                receptor_pdb_or_af: t.receptor_pdb_or_af.clone(),
                ligand_id: t.ligand_id.clone(),
                engine: ComputeEngine::OpenMmSage,
                random_seed: t.random_seed,
                best_affinity_kcal_mol: None,
                modes: Vec::new(),
                pose_pdbqt_path: None,
                pose_pdbqt_sha256: None,
                command_preview: Vec::new(),
                elapsed_ms: 95000,
                status: "completed".to_string(),
                input_hashes: in_h,
                metrics: met,
                artifact_relpath: None,
                artifact_sha256: None,
            }
        })
        .collect();

    let md_bundle = ShardResultBundle {
        schema_version: "2.0".to_string(),
        shard_id: md_man.shard_id,
        manifest_relpath: Some("data/manifests/shards/phase5_openmm_popc.json".to_string()),
        manifest_sha256: md_man_sha,
        engine: ComputeEngine::OpenMmSage,
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        cli_version: "0.1.0".to_string(),
        generated_utc: "2026-12-12T04:00:00Z".to_string(),
        host_arch: "linux-x86_64".to_string(),
        dry_run: false,
        tool_provenance: Some(ToolProvenance {
            tool_name: "openmm".to_string(),
            tool_version: "8.6.1".to_string(),
            tool_version_raw: "OpenMM 8.6.1".to_string(),
            binary_sha256: None,
            weight_sha256s: BTreeMap::new(),
            force_fields: ff_map,
            accelerator: "CUDA".to_string(),
            parameters: BTreeMap::new(),
        }),
        results: md_results,
        bundle_blake3: String::new(),
        provenance_sha256: String::new(),
    };
    let md_bundle_path = tmp.path().join("md_bundle.json");
    write_sealed_bundle(&md_bundle_path, &md_bundle);
    verify_shard_submission(&root, &md_bundle_path, None).unwrap();

    let mut bad_energy = md_bundle;
    bad_energy.results[0]
        .metrics
        .insert("final_potential_energy_kj_mol".to_string(), 150.0);
    write_sealed_bundle(&md_bundle_path, &bad_energy);
    assert!(verify_shard_submission(&root, &md_bundle_path, None).is_err());
}

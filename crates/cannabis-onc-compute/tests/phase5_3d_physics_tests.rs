use cannabis_onc_compute::phase5_cofolding::{CofoldRawRecord, assemble_cofolding_report};
use cannabis_onc_compute::phase5_md::{MdRawRecord, assemble_md_stability_report};
use cannabis_onc_compute::phase5_verify::{
    load_phase5_tool_pins, validate_phase5_offline, verify_immutable_record_vs_baseline,
};
use cannabis_onc_core::provenance::{canonical_row_sha256, sha256_file};
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
}

#[test]
fn phase5_tool_pins_and_licenses_are_present() {
    let root = repo_root();
    let pins = load_phase5_tool_pins(&root).unwrap();
    assert_eq!(pins.phase5_steps.len(), 6);
    for rel in &pins.required_license_files {
        assert!(root.join(rel).is_file(), "missing license {rel}");
    }
    verify_immutable_record_vs_baseline(&root).unwrap();
}

#[test]
fn phase5_verifier_rejects_unauthorized_gate3_or_tampered_cofold_plif() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    fs::create_dir_all(root.join("docs/gate_decisions")).unwrap();
    fs::write(root.join("docs/gate_decisions/gate3.md"), "unauthorized").unwrap();
    assert!(verify_immutable_record_vs_baseline(root).is_err());

    let pdb_rel = "cofold_sample.pdb";
    fs::write(
        root.join(pdb_rel),
        "\
ATOM      1  CA  ILE A 110      10.000  20.000  30.000  1.00 85.00           C
ATOM      2  OG  SER A  90      12.000  20.000  30.000  1.00 88.00           O
HETATM    3  N1  LIG L   1      14.900  20.000  30.000  1.00 80.00           N
HETATM    4  C1  LIG L   1      13.600  20.000  30.000  1.00 80.00           C
",
    )
    .unwrap();
    let drivers: BTreeSet<String> = ["ILE110".to_string()].into_iter().collect();
    let cf = assemble_cofolding_report(
        root,
        &[CofoldRawRecord {
            complex_id: "CTRL_GPR55_ML184".to_string(),
            receptor_symbol: "GPR55".to_string(),
            uniprot_accession: "Q9Y2T6".to_string(),
            ligand_id: "CTRL_9GE2_A1IKH".to_string(),
            ligand_name: "ML184".to_string(),
            role: "structural_positive_control".to_string(),
            engine: "boltz2".to_string(),
            engine_version: "2.2.1".to_string(),
            engine_license: "MIT".to_string(),
            accelerator: "cpu".to_string(),
            msa_mode: "msa_server".to_string(),
            confidence_score: 0.85,
            ptm: 0.86,
            iptm: 0.80,
            ligand_iptm: Some(0.80),
            complex_plddt: 0.85,
            receptor_ca_rmsd_vs_crystal_angstrom: Some(1.7),
            ligand_rmsd_vs_vina_angstrom: Some(1.3),
            ligand_rmsd_vs_crystal_angstrom: Some(1.5),
            cofolded_pdb_relpath: pdb_rel.to_string(),
        }],
        &drivers,
        "2026-12-07T00:00:00Z",
    )
    .unwrap();
    assert_eq!(cf.complexes[0].plif.hbond_count, 1);

    let md = assemble_md_stability_report(
        root,
        &[MdRawRecord {
            complex_id: "MD_1".to_string(),
            receptor_symbol: "CNR2".to_string(),
            receptor_source: "6PT0".to_string(),
            ligand_id: "CTRL_6PT0_WI5".to_string(),
            ligand_name: "WIN".to_string(),
            role: "positive_control".to_string(),
            engine: "OpenMM 8.6.1".to_string(),
            force_field_protein: "amber14-all.xml".to_string(),
            force_field_ligand: "openff-2.2.0.offxml".to_string(),
            charge_method: "MMFF94".to_string(),
            solvent_model: "GBn2".to_string(),
            platform: "CPU".to_string(),
            temperature_k: 300.0,
            timestep_fs: 2.0,
            equilibration_ps: 50.0,
            production_ps: 500.0,
            n_frames: 100,
            initial_potential_energy_kj_mol: -1000.0,
            final_potential_energy_kj_mol: -1200.0,
            ligand_rmsd_mean_angstrom: 1.5,
            ligand_rmsd_sd_angstrom: 0.2,
            ligand_rmsd_max_angstrom: 2.1,
            ligand_rmsd_final_angstrom: 1.4,
            pocket_ca_rmsd_mean_angstrom: 1.1,
            pocket_contact_persistence: 0.88,
            persistent_contacts: vec!["SER90".to_string()],
            medoid_pdb_relpath: pdb_rel.to_string(),
        }],
        &drivers,
        "2026-12-07T00:00:00Z",
    )
    .unwrap();
    assert!(md.positive_control_stable);

    let real_root = repo_root();
    if real_root
        .join("data/curated/5e_gate3_evidence_package.json")
        .is_file()
    {
        let summary = validate_phase5_offline(&real_root).unwrap();
        assert_eq!(summary["gate3_status"], json!("pending_maintainer_review"));
    }

    let mut sample_obj = json!({
        "a": 1,
        "provenance_sha256": ""
    });
    let sha = canonical_row_sha256(sample_obj.as_object().unwrap());
    sample_obj["provenance_sha256"] = Value::String(sha);
    let p_file = root.join("check.json");
    fs::write(&p_file, sample_obj.to_string()).unwrap();
    assert_eq!(sha256_file(&p_file).unwrap().len(), 64);
}

fn copy_dir_recursive(src: &std::path::Path, dst: &std::path::Path) {
    fs::create_dir_all(dst).unwrap();
    for entry in fs::read_dir(src).unwrap() {
        let entry = entry.unwrap();
        let path = entry.path();
        let target = dst.join(entry.file_name());
        if path.is_dir() {
            copy_dir_recursive(&path, &target);
        } else {
            fs::copy(&path, &target).unwrap();
        }
    }
}

fn clone_phase5_validation_fixture(real_root: &std::path::Path) -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let dst = tmp.path();
    copy_dir_recursive(&real_root.join(".licenses"), &dst.join(".licenses"));
    copy_dir_recursive(&real_root.join("data/config"), &dst.join("data/config"));
    copy_dir_recursive(&real_root.join("data/curated"), &dst.join("data/curated"));
    copy_dir_recursive(&real_root.join("dossiers"), &dst.join("dossiers"));
    tmp
}

#[test]
fn phase5_negative_tamper_checks_reject_faked_flags_plifs_weights_and_clinical_claims() {
    let real_root = repo_root();
    if !real_root
        .join("data/curated/5e_gate3_evidence_package.json")
        .is_file()
    {
        return;
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        validate_phase5_offline(root).unwrap();

        let p5b = root.join("data/curated/5b_docking_rankings.json");
        let mut s5b: Value = serde_json::from_str(&fs::read_to_string(&p5b).unwrap()).unwrap();
        s5b["gpr55_scoring_weight"] = json!(0.15);
        fs::write(&p5b, serde_json::to_string_pretty(&s5b).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5b = root.join("data/curated/5b_docking_rankings.json");
        let mut s5b: Value = serde_json::from_str(&fs::read_to_string(&p5b).unwrap()).unwrap();
        s5b["candidates"][0]["structural_score"] = json!(0.9999);
        fs::write(&p5b, serde_json::to_string_pretty(&s5b).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5c = root.join("data/curated/5c_cofolding_plif.json");
        let mut s5c: Value = serde_json::from_str(&fs::read_to_string(&p5c).unwrap()).unwrap();
        s5c["complexes"][0]["complex_plddt"] = json!(0.40);
        s5c["positive_controls_passed"] = json!(true);
        fs::write(&p5c, serde_json::to_string_pretty(&s5c).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5c: Value = serde_json::from_str(
            &fs::read_to_string(root.join("data/curated/5c_cofolding_plif.json")).unwrap(),
        )
        .unwrap();
        let rel_pdb = p5c["complexes"][0]["cofolded_pdb_relpath"]
            .as_str()
            .unwrap();
        fs::write(root.join(rel_pdb), "ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n")
            .unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5d = root.join("data/curated/5d_md_stability.json");
        let mut s5d: Value = serde_json::from_str(&fs::read_to_string(&p5d).unwrap()).unwrap();
        s5d["trajectories"][0]["ligand_rmsd_mean_angstrom"] = json!(6.5);
        fs::write(&p5d, serde_json::to_string_pretty(&s5d).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let dossier = root.join("dossiers/phase5_3d_physics_gate3_evidence.md");
        let mut txt = fs::read_to_string(&dossier).unwrap();
        txt.push_str("\nThis compound will cure cancer at recommended clinical dosing.\n");
        fs::write(&dossier, txt).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5e = root.join("data/curated/5e_gate3_evidence_package.json");
        let mut v: Value = serde_json::from_str(&fs::read_to_string(&p5e).unwrap()).unwrap();
        v["recommended_pick"] = json!("vcan_05934");
        fs::write(&p5e, serde_json::to_string_pretty(&v).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }
}

use cannabis_onc_compute::phase5_cofolding::{CofoldRawRecord, assemble_cofolding_report};
use cannabis_onc_compute::phase5_docking::{compute_structural_score, recompute_docking_digest};
use cannabis_onc_compute::phase5_md::{MdRawRecord, assemble_md_stability_report, recompute_md_digest};
use cannabis_onc_compute::phase5_verify::{
    load_phase5_tool_pins, render_phase5_dossier, validate_phase5_offline,
    verify_immutable_record_vs_baseline,
};
use cannabis_onc_core::provenance::{canonical_row_sha256, py_round, sha256_file};
use cannabis_onc_core::tabular;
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
    fs::create_dir_all(dst.join("kernels/phase5_env")).unwrap();
    fs::copy(
        real_root.join("kernels/phase5_env/pixi.toml"),
        dst.join("kernels/phase5_env/pixi.toml"),
    )
    .unwrap();
    fs::copy(
        real_root.join("kernels/phase5_env/pixi.lock"),
        dst.join("kernels/phase5_env/pixi.lock"),
    )
    .unwrap();
    for entry in fs::read_dir(real_root.join("kernels")).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        if name_str.starts_with("phase5") && name_str.ends_with(".py") {
            fs::copy(entry.path(), dst.join("kernels").join(name)).unwrap();
        }
    }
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

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let fake_rows: Vec<Value> = (0..2517)
            .map(|i| {
                json!({
                    "receptor_key": "CNR2_active_agonist",
                    "ligand_id": format!("FAKE_{i}"),
                    "mode": 1i64,
                    "vina_affinity_kcal_mol": -1.0,
                    "e_free_min_kcal_mol": 10.0,
                    "e_bound_relaxed_kcal_mol": 10.0,
                    "delta_e_strain_kcal_mol": 0.0,
                    "heavy_atom_rmsd_vs_crystal": 0.5
                })
            })
            .collect();
        let pq_out = root.join("data/curated/5b_docking_poses.parquet");
        tabular::write_json_records_to_parquet(&fake_rows, &pq_out, false).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let redocked = root.join(
            "data/curated/phase5_structures/redocked_CNR2_active_agonist__CTRL_6PT0_WI5.pdb",
        );
        let shifted: String = fs::read_to_string(&redocked)
            .unwrap()
            .lines()
            .map(|l| {
                if l.starts_with("HETATM") && l.len() >= 54 {
                    let x: f64 = l[30..38].trim().parse().unwrap_or(0.0);
                    format!("{}{:8.3}{}", &l[..30], x + 15.0, &l[38..])
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        fs::write(&redocked, shifted).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let cf_pdb = root.join("data/curated/phase5_structures/cofold_CTRL_GPR55_ML184.pdb");
        let shifted: String = fs::read_to_string(&cf_pdb)
            .unwrap()
            .lines()
            .map(|l| {
                if l.starts_with("HETATM") && l.len() >= 54 {
                    let x: f64 = l[30..38].trim().parse().unwrap_or(0.0);
                    format!("{}{:8.3}{}", &l[..30], x + 12.0, &l[38..])
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        let new_sha = {
            fs::write(&cf_pdb, &shifted).unwrap();
            sha256_file(&cf_pdb).unwrap()
        };
        let p5c = root.join("data/curated/5c_cofolding_plif.json");
        let mut s5c: Value = serde_json::from_str(&fs::read_to_string(&p5c).unwrap()).unwrap();
        s5c["complexes"][0]["cofolded_pdb_sha256"] = json!(new_sha);
        fs::write(&p5c, serde_json::to_string_pretty(&s5c).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        fs::remove_file(root.join(".licenses/meeko_LICENSE.txt")).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let kpath = root.join("kernels/phase5b_pose_strain.py");
        let mut txt = fs::read_to_string(&kpath).unwrap();
        txt = format!("import meeko\n{txt}");
        fs::write(&kpath, txt).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5c = root.join("data/curated/5c_cofolding_plif.json");
        let mut s5c: Value = serde_json::from_str(&fs::read_to_string(&p5c).unwrap()).unwrap();
        s5c["complexes"] = json!([]);
        fs::write(&p5c, serde_json::to_string_pretty(&s5c).unwrap()).unwrap();
        assert!(render_phase5_dossier(root).is_err());
    }
}

#[test]
fn phase5_second_pass_fail_closed_tamper_tests() {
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
        let p5b = root.join("data/curated/5b_docking_rankings.json");
        let mut s5b_val: Value =
            serde_json::from_str(&fs::read_to_string(&p5b).unwrap()).unwrap();
        let top_idx = s5b_val["candidates"]
            .as_array()
            .unwrap()
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                a["structural_score"]
                    .as_f64()
                    .unwrap()
                    .total_cmp(&b["structural_score"].as_f64().unwrap())
            })
            .unwrap()
            .0;
        {
            let cand = s5b_val["candidates"][top_idx].as_object_mut().unwrap();
            let new_cb2_dg = cand["cb2_active_dg"].as_f64().unwrap() - 0.5;
            let cb1_dg = cand["cb1_active_dg"].as_f64().unwrap();
            let cb2_inact_dg = cand["cb2_inactive_dg"].as_f64().unwrap();
            let strain = cand["cb2_active_strain_kcal"].as_f64().unwrap();
            let drv = cand["cb2_driver_contact_count"].as_u64().unwrap() as usize;
            let strain_pass = cand["cb2_active_strain_pass"].as_bool().unwrap();
            let ddg = py_round(new_cb2_dg - cb1_dg, 3);
            let ag_ant = py_round(new_cb2_dg - cb2_inact_dg, 3);
            let score = compute_structural_score(new_cb2_dg, ddg, strain, drv, strain_pass);
            cand.insert("cb2_active_dg".to_string(), json!(new_cb2_dg));
            cand.insert("ddg_cb2_over_cb1_active".to_string(), json!(ddg));
            cand.insert("ddg_cb2_agonist_over_antagonist".to_string(), json!(ag_ant));
            cand.insert("structural_score".to_string(), json!(score));
            let row_hash = canonical_row_sha256(cand);
            cand.insert("provenance_sha256".to_string(), json!(row_hash));
        }
        let report: cannabis_onc_compute::phase5_docking::DockingRankingsReport =
            serde_json::from_value(s5b_val.clone()).unwrap();
        let new_digest = recompute_docking_digest(&report).unwrap();
        s5b_val["deterministic_digest_sha256"] = json!(new_digest);
        fs::write(&p5b, serde_json::to_string_pretty(&s5b_val).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        fs::remove_file(
            root.join("data/curated/phase5_structures/docked_lig_CNR2_active_agonist__vcan_04045.pdb"),
        )
        .unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        fs::remove_file(
            root.join("data/curated/phase5_structures/docked_CNR2_active_agonist__vcan_05934.pdb"),
        )
        .unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5d = root.join("data/curated/5d_md_stability.json");
        let mut s5d_val: Value =
            serde_json::from_str(&fs::read_to_string(&p5d).unwrap()).unwrap();
        {
            let tr = s5d_val["trajectories"][1].as_object_mut().unwrap();
            tr.insert("receptor_source".to_string(), json!("unknown_source"));
            let row_hash = canonical_row_sha256(tr);
            tr.insert("provenance_sha256".to_string(), json!(row_hash));
        }
        let report: cannabis_onc_compute::phase5_md::MdStabilityReport =
            serde_json::from_value(s5d_val.clone()).unwrap();
        let new_digest = recompute_md_digest(&report).unwrap();
        s5d_val["deterministic_digest_sha256"] = json!(new_digest);
        fs::write(&p5d, serde_json::to_string_pretty(&s5d_val).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let p5a = root.join("data/curated/5a_pocket_selectivity_map.json");
        let mut s5a_val: Value =
            serde_json::from_str(&fs::read_to_string(&p5a).unwrap()).unwrap();
        let filtered: Vec<Value> = s5a_val["experimental_templates"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|t| t["pdb_id"].as_str() != Some("5ZTY"))
            .cloned()
            .collect();
        s5a_val["experimental_templates"] = json!(filtered);
        let obj = s5a_val.as_object_mut().unwrap();
        obj.remove("deterministic_digest_sha256");
        let dig = canonical_row_sha256(obj);
        obj.insert("deterministic_digest_sha256".to_string(), json!(dig));
        fs::write(&p5a, serde_json::to_string_pretty(&s5a_val).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let kpath = root.join("kernels/phase5b_pose_strain.py");
        let orig = fs::read_to_string(&kpath).unwrap();
        fs::write(&kpath, format!("import os, openbabel\n{orig}")).unwrap();
        assert!(validate_phase5_offline(root).is_err());

        fs::write(
            &kpath,
            format!("import importlib\nm = importlib.import_module(\"meeko\")\n{orig}"),
        )
        .unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        let ppath = root.join("data/config/phase5_tool_pins.json");
        let mut pins_val: Value =
            serde_json::from_str(&fs::read_to_string(&ppath).unwrap()).unwrap();
        pins_val["pinned_tools"]["openff_toolkit"]["license_files"] =
            json!([".licenses/openff_sage_LICENSE.txt"]);
        fs::write(&ppath, serde_json::to_string_pretty(&pins_val).unwrap()).unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }

    {
        let tmp = clone_phase5_validation_fixture(&real_root);
        let root = tmp.path();
        fs::write(root.join("data/curated/phase5_msa/CNR2.csv"), "key,sequence\n-1,AAAA\n")
            .unwrap();
        assert!(validate_phase5_offline(root).is_err());
    }
}

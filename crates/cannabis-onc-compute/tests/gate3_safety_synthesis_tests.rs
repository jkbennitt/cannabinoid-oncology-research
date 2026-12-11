use cannabis_onc_compute::{validate_gate3_offline, verify_gate3_integrity};
use cannabis_onc_core::checkpoint::verify_gate3_checkpoint;
use cannabis_onc_core::provenance::{canonical_row_sha256, sha256_bytes};
use cannabis_onc_core::tabular;
use serde_json::{Value, json};
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crates dir")
        .parent()
        .expect("repo root")
        .to_path_buf()
}

fn copy_dir_recursive(src: &Path, dst: &Path) {
    fs::create_dir_all(dst).expect("mkdir dst");
    for entry in fs::read_dir(src).expect("readdir src") {
        let entry = entry.expect("dir entry");
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        if name_str == ".venv" || name_str == "__pycache__" {
            continue;
        }
        let src_path = entry.path();
        let meta = fs::symlink_metadata(&src_path).expect("metadata");
        if meta.file_type().is_symlink() {
            continue;
        }
        let dst_path = dst.join(&name);
        if meta.is_dir() {
            copy_dir_recursive(&src_path, &dst_path);
        } else if meta.is_file() {
            fs::copy(&src_path, &dst_path).expect("copy file");
        }
    }
}

fn clone_gate3_fixture(root: &Path) -> TempDir {
    let tmp = TempDir::new().expect("create tempdir");
    let dst = tmp.path();
    for rel in [".licenses", "kernels", "dossiers", "docs"] {
        copy_dir_recursive(&root.join(rel), &dst.join(rel));
    }
    copy_dir_recursive(
        &root.join("data").join("config"),
        &dst.join("data").join("config"),
    );
    let curated_src = root.join("data").join("curated");
    let curated_dst = dst.join("data").join("curated");
    fs::create_dir_all(&curated_dst).expect("mkdir curated");
    for entry in fs::read_dir(&curated_src).expect("readdir curated") {
        let entry = entry.expect("curated entry");
        let p = entry.path();
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        if p.is_file() {
            fs::copy(&p, curated_dst.join(&name)).expect("copy curated file");
        } else if name_str == "phase5_structures" {
            copy_dir_recursive(&p, &curated_dst.join(&name));
        }
    }
    tmp
}

fn read_json_doc(path: &Path) -> Value {
    serde_json::from_str(&fs::read_to_string(path).expect("read json")).expect("parse json")
}

fn write_json_doc(path: &Path, val: &Value) {
    fs::write(
        path,
        format!("{}\n", serde_json::to_string_pretty(val).expect("pretty")),
    )
    .expect("write json");
}

fn restamp_row(row: &mut Value) {
    let obj = row.as_object_mut().expect("row object");
    let hash = canonical_row_sha256(obj);
    obj.insert("provenance_sha256".to_string(), Value::String(hash));
}

#[test]
fn gate3_integrity_and_offline_validation_pass_on_repo() {
    let root = repo_root();
    let val = validate_gate3_offline(&root).expect("validate_gate3_offline passes");
    assert_eq!(val["status"], "validated");
    assert_eq!(val["candidates"], 15);
    assert_eq!(val["gate3_eligible"], 15);
    assert_eq!(
        val["recommended_pick"],
        json!({
            "cns_gbm": "vcan_05934",
            "peripheral_paad_brca": "vcan_00845"
        })
    );
    assert_eq!(val["gate3_decision_status"], "passed_maintainer_approved");
    assert_eq!(
        val["peripheral_cohort_disposition"],
        "within_band_no_lock_carried_jointly"
    );

    let ver = verify_gate3_integrity(&root).expect("verify_gate3_integrity passes");
    assert_eq!(ver["checkpoint_and_manifest_verified"], true);
    assert_eq!(ver["prior_phases_immutability_verified"], true);
}

#[test]
fn rejects_blocked_tier4_lead_marked_gate3_eligible() {
    let tmp = clone_gate3_fixture(&repo_root());
    let curated = tmp.path().join("data").join("curated");
    let g3c_path = curated.join("g3c_synthesis_availability_attestations.json");
    let mut g3c = read_json_doc(&g3c_path);
    {
        let atts = g3c["lead_attestations"].as_array_mut().expect("atts");
        let row = &mut atts[0];
        let obj = row.as_object_mut().expect("row obj");
        obj.insert("rdkit_route_valid".to_string(), Value::Bool(false));
        obj.insert(
            "attestation_tier".to_string(),
            Value::String("tier_4_unattested_blocked".to_string()),
        );
        obj.insert("gate3_synthesis_pass".to_string(), Value::Bool(false));
        restamp_row(row);
    }
    let atts_snapshot = g3c["lead_attestations"].as_array().expect("atts").clone();
    let pass_cnt = atts_snapshot
        .iter()
        .filter(|a| a["gate3_synthesis_pass"].as_bool() == Some(true))
        .count();
    let mut tier_counts = serde_json::Map::new();
    for a in &atts_snapshot {
        let t = a["attestation_tier"].as_str().expect("tier").to_string();
        let next = tier_counts
            .get(&t)
            .and_then(|v| v.as_u64())
            .unwrap_or(0)
            + 1;
        tier_counts.insert(t, json!(next));
    }
    let summary_obj = g3c["summary"].as_object_mut().expect("summary obj");
    summary_obj.insert("all_routes_rdkit_valid".to_string(), Value::Bool(false));
    summary_obj.insert(
        "passing_synthesis_attestation".to_string(),
        json!(pass_cnt),
    );
    summary_obj.insert("tier_counts".to_string(), Value::Object(tier_counts));
    let digest = sha256_bytes(
        serde_json::to_string(&atts_snapshot)
            .expect("serialize")
            .as_bytes(),
    );
    g3c["deterministic_digest_sha256"] = Value::String(digest);
    write_json_doc(&g3c_path, &g3c);

    let err = validate_gate3_offline(tmp.path())
        .expect_err("must reject tier_4 lead marked gate3_eligible")
        .to_string();
    assert!(
        err.contains("gate3_eligible") || err.contains("digest") || err.contains("mismatch"),
        "unexpected error: {err}"
    );
}

#[test]
fn rejects_review_or_guideline_with_clinical_evidence_tier() {
    let tmp = clone_gate3_fixture(&repo_root());
    let g3b_path = tmp
        .path()
        .join("data")
        .join("curated")
        .join("g3b_ici_interaction_evidence.json");
    let mut g3b = read_json_doc(&g3b_path);
    {
        let recs = g3b["citation_records"].as_array_mut().expect("recs");
        let review = recs
            .iter_mut()
            .find(|r| {
                r["pubmed_pubtype"]
                    .as_array()
                    .is_some_and(|a| a.iter().any(|x| x == "Review" || x == "Practice Guideline"))
            })
            .expect("review citation");
        let obj = review.as_object_mut().expect("obj");
        obj.insert(
            "evidence_tier".to_string(),
            Value::String("clinical".to_string()),
        );
        obj.insert(
            "included_in_primary_ici_counts".to_string(),
            Value::Bool(true),
        );
        restamp_row(review);
    }
    write_json_doc(&g3b_path, &g3b);

    let err = validate_gate3_offline(tmp.path())
        .expect_err("must reject review/guideline promoted to clinical tier")
        .to_string();
    assert!(err.contains("Rule 6"), "unexpected error: {err}");
}

#[test]
fn rejects_tampered_g3a_predictions_parquet_float_with_same_row_count() {
    let tmp = clone_gate3_fixture(&repo_root());
    let pq_path = tmp
        .path()
        .join("data")
        .join("curated")
        .join("g3a_cyp_efflux_predictions.parquet");
    let batches = tabular::read_parquet_batches(&pq_path).expect("read parquet");
    let cid = tabular::extract_string_column(&batches, "candidate_id").expect("cid");
    let ep = tabular::extract_string_column(&batches, "endpoint_id").expect("ep");
    let sym = tabular::extract_string_column(&batches, "target_symbol").expect("sym");
    let prob =
        tabular::extract_f64_column(&batches, "predicted_inhibition_probability").expect("prob");
    let pic50 = tabular::extract_f64_column(&batches, "predicted_pic50").expect("pic50");
    let ic50 = tabular::extract_f64_column(&batches, "predicted_ic50_um").expect("ic50");
    let ci_lo = tabular::extract_f64_column(&batches, "ic50_ci90_low_um").expect("ci_lo");
    let ci_hi = tabular::extract_f64_column(&batches, "ic50_ci90_high_um").expect("ci_hi");
    let tier = tabular::extract_string_column(&batches, "liability_tier").expect("tier");
    let sim = tabular::extract_f64_column(&batches, "max_tanimoto_train").expect("sim");
    let indom = tabular::extract_bool_column(&batches, "in_domain").expect("indom");
    let cls = tabular::extract_string_column(&batches, "classifier_model").expect("cls");
    let reg = tabular::extract_string_column(&batches, "regressor_model").expect("reg");
    let seed = tabular::extract_i64_column(&batches, "seed").expect("seed");
    let ev = tabular::extract_string_column(&batches, "evidence_tier").expect("ev");

    assert_eq!(cid.len(), 75);
    let mut rows = Vec::with_capacity(cid.len());
    for i in 0..cid.len() {
        let p = prob[i].expect("p") + if i == 0 { 0.05 } else { 0.0 };
        rows.push(json!({
            "candidate_id": cid[i],
            "endpoint_id": ep[i],
            "target_symbol": sym[i],
            "predicted_inhibition_probability": p,
            "predicted_pic50": pic50[i].expect("pic50"),
            "predicted_ic50_um": ic50[i].expect("ic50"),
            "ic50_ci90_low_um": ci_lo[i].expect("ci_lo"),
            "ic50_ci90_high_um": ci_hi[i].expect("ci_hi"),
            "liability_tier": tier[i],
            "max_tanimoto_train": sim[i].expect("sim"),
            "in_domain": indom[i].expect("indom"),
            "classifier_model": cls[i],
            "regressor_model": reg[i],
            "seed": seed[i].expect("seed"),
            "evidence_tier": ev[i],
        }));
    }
    tabular::write_json_records_to_parquet(&rows, &pq_path, false).expect("rewrite parquet");

    let err = validate_gate3_offline(tmp.path())
        .expect_err("must detect tampered parquet float with identical 75 row count")
        .to_string();
    assert!(err.contains("parquet float drift"), "unexpected error: {err}");
}

#[test]
fn rejects_tampered_gate3_decision_record_or_unapproved_pick() {
    let tmp = clone_gate3_fixture(&repo_root());
    let prog_path = tmp.path().join("data").join("curated").join("PROGRESS.json");

    let mut prog = read_json_doc(&prog_path);
    prog["gates"]["gate3"]["recommended_pick"]["peripheral_paad_brca"] = json!("vcan_01482");
    write_json_doc(&prog_path, &prog);
    assert!(validate_gate3_offline(tmp.path()).is_err());
    assert!(verify_gate3_checkpoint(tmp.path(), &tmp.path().join("data").join("curated")).is_err());

    let mut prog2 = read_json_doc(&prog_path);
    prog2["gates"]["gate3"]["recommended_pick"]["peripheral_paad_brca"] = json!("vcan_00845");
    prog2["gates"]["gate3"]["status"] = json!("pending_maintainer_review");
    write_json_doc(&prog_path, &prog2);
    assert!(validate_gate3_offline(tmp.path()).is_err());
    assert!(verify_gate3_checkpoint(tmp.path(), &tmp.path().join("data").join("curated")).is_err());

    let mut prog3 = read_json_doc(&prog_path);
    prog3["gates"]["gate3"]["status"] = json!("passed_maintainer_approved");
    prog3["gates"]["gate3"]["peripheral_track"]["disposition"] = json!("locked_single_cohort");
    write_json_doc(&prog_path, &prog3);
    assert!(validate_gate3_offline(tmp.path()).is_err());
    assert!(verify_gate3_checkpoint(tmp.path(), &tmp.path().join("data").join("curated")).is_err());
}

#[test]
fn rejects_nonzero_gpr55_weight_and_forbidden_clinical_or_path_phrases() {
    let tmp_w = clone_gate3_fixture(&repo_root());
    let g3d_path = tmp_w
        .path()
        .join("data")
        .join("curated")
        .join("g3d_gate3_decision_package.json");
    let mut g3d = read_json_doc(&g3d_path);
    g3d["gpr55_scoring_weight"] = json!(0.1);
    write_json_doc(&g3d_path, &g3d);
    let err_w = validate_gate3_offline(tmp_w.path())
        .expect_err("must reject nonzero gpr55_scoring_weight")
        .to_string();
    assert!(
        err_w.contains("gpr55_scoring_weight"),
        "unexpected error: {err_w}"
    );

    let tmp_c = clone_gate3_fixture(&repo_root());
    let dossier_path = tmp_c
        .path()
        .join("dossiers")
        .join("gate3_oncology_safety_synthesizability.md");
    let mut txt = fs::read_to_string(&dossier_path).expect("read dossier");
    txt.push_str(&["\n", "cure ", "cancer", "\n"].concat());
    fs::write(&dossier_path, txt).expect("write tampered dossier");
    let err_c = validate_gate3_offline(tmp_c.path())
        .expect_err("must reject clinical claim phrase")
        .to_string();
    assert!(err_c.contains("forbidden"), "unexpected error: {err_c}");

    let tmp_p = clone_gate3_fixture(&repo_root());
    let regen_path = tmp_p.path().join("docs").join("GATE3_REGENERATION.md");
    let mut rtxt = fs::read_to_string(&regen_path).expect("read regen");
    rtxt.push_str(&["\n", "/", "Users", "/test\n"].concat());
    fs::write(&regen_path, rtxt).expect("write tampered regen");
    let err_p = validate_gate3_offline(tmp_p.path())
        .expect_err("must reject machine-local path")
        .to_string();
    assert!(err_p.contains("machine-local"), "unexpected error: {err_p}");
}

#[test]
fn rejects_faked_drug_control_passed_boolean() {
    let tmp = clone_gate3_fixture(&repo_root());
    let g3a_path = tmp
        .path()
        .join("data")
        .join("curated")
        .join("g3a_cyp_efflux_predictions.json");
    let mut g3a = read_json_doc(&g3a_path);
    {
        let ctrls = g3a["drug_control_results"].as_array_mut().expect("ctrls");
        let pos = ctrls
            .iter_mut()
            .find(|c| c["control_role"] == "positive_inhibitor")
            .expect("positive ctrl");
        let first_ep = pos["endpoint_checks"]
            .as_object_mut()
            .expect("checks")
            .values_mut()
            .next()
            .expect("first check");
        let obj = first_ep.as_object_mut().expect("chk obj");
        obj.insert("expected_class".to_string(), json!(1));
        obj.insert("predicted_probability".to_string(), json!(0.10));
        obj.insert("passed".to_string(), json!(true));
        restamp_row(pos);
    }
    write_json_doc(&g3a_path, &g3a);

    let err = validate_gate3_offline(tmp.path())
        .expect_err("must recompute control passed boolean from prob and expected_class")
        .to_string();
    assert!(err.contains("falsified passed"), "unexpected error: {err}");
}

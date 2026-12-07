use cannabis_onc_core::phase4::{
    build_selectivity_uncertainty, expected_selectivity_tier, load_phase4_config, verify_dossier,
    verify_mmpa, verify_model_cards, verify_phase4_baseline_unmodified,
    verify_phase4_manifest_and_progress, verify_shortlist, verify_vendored_phase4_dependencies,
};
use cannabis_onc_core::provenance::{canonical_row_sha256, py_round};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

fn load_phase4() -> (PathBuf, PathBuf, Value, BTreeMap<String, Value>, f64, String) {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let (progress, loaded) = verify_phase4_manifest_and_progress(&root, &curated).unwrap();
    let paired_rmse = loaded["4b_qsar_models_and_metrics.json"]["cb2_over_cb1_paired_holdout"]
        ["regression_metrics"]["rmse"]
        .as_f64()
        .unwrap();
    let dossier_text =
        fs::read_to_string(root.join("dossiers").join("phase4_qsar_screening.md")).unwrap();
    (root, curated, progress, loaded, paired_rmse, dossier_text)
}

fn restamp_row(row: &mut Value) {
    let obj = row.as_object_mut().unwrap();
    let hash = canonical_row_sha256(obj);
    obj.insert("provenance_sha256".to_string(), json!(hash));
}

#[test]
fn phase4_integrity_passes_end_to_end() {
    let (root, curated, progress, loaded, paired_rmse, dossier_text) = load_phase4();
    verify_phase4_baseline_unmodified(&root, &progress).unwrap();
    verify_model_cards(
        &root,
        &loaded["4a_qsar_dataset_summary.json"],
        &loaded["4b_qsar_models_and_metrics.json"],
    )
    .unwrap();
    verify_mmpa(&loaded["4c_selectivity_mmpa.json"]).unwrap();
    verify_shortlist(
        &root,
        &loaded["4e_rust_screened_shortlist.json"],
        paired_rmse,
        &curated,
    )
    .unwrap();
    verify_dossier(
        &root,
        &loaded["4b_qsar_models_and_metrics.json"],
        &loaded["4c_selectivity_mmpa.json"],
        &loaded["4e_rust_screened_shortlist.json"],
        &dossier_text,
    )
    .unwrap();
}

#[test]
fn rejects_temporal_split_leakage() {
    let (root, _, _, loaded, _, _) = load_phase4();
    let d4a = &loaded["4a_qsar_dataset_summary.json"];
    let mut d4b = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b["models"]["CNR2"]["split_protocol"]["train_year_max"] = json!(2017);
    restamp_row(&mut d4b["models"]["CNR2"]);
    assert!(verify_model_cards(&root, d4a, &d4b).is_err());
}

#[test]
fn recomputes_and_rejects_falsified_baseline_verdicts() {
    let (root, _, _, loaded, _, _) = load_phase4();
    let d4a = &loaded["4a_qsar_dataset_summary.json"];

    let mut d4b_flip_mean = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b_flip_mean["models"]["GPR55"]["beats_mean_baseline"] = json!(true);
    restamp_row(&mut d4b_flip_mean["models"]["GPR55"]);
    assert!(verify_model_cards(&root, d4a, &d4b_flip_mean).is_err());

    let mut d4b_flip_2d = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b_flip_2d["models"]["CNR2"]["beats_physchem_baseline"] = json!(false);
    restamp_row(&mut d4b_flip_2d["models"]["CNR2"]);
    assert!(verify_model_cards(&root, d4a, &d4b_flip_2d).is_err());
}

#[test]
fn rejects_missing_or_falsified_paired_selectivity_baselines() {
    let (root, _, _, loaded, _, _) = load_phase4();
    let d4a = &loaded["4a_qsar_dataset_summary.json"];

    let mut d4b_missing = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b_missing["cb2_over_cb1_paired_holdout"]["baselines"]
        .as_object_mut()
        .unwrap()
        .remove("physchem_2d");
    assert!(verify_model_cards(&root, d4a, &d4b_missing).is_err());

    let mut d4b_bad_flag = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b_bad_flag["cb2_over_cb1_paired_holdout"]["beats_mean_baseline"] = json!(false);
    assert!(verify_model_cards(&root, d4a, &d4b_bad_flag).is_err());
}

#[test]
fn rejects_failed_y_scrambling_or_falsified_gate_status() {
    let (root, _, _, loaded, _, _) = load_phase4();
    let d4a = &loaded["4a_qsar_dataset_summary.json"];

    let mut d4b_gpr = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b_gpr["models"]["GPR55"]["y_scrambling_negative_control"]["negative_control_passed"] =
        json!(true);
    restamp_row(&mut d4b_gpr["models"]["GPR55"]);
    assert!(verify_model_cards(&root, d4a, &d4b_gpr).is_err());

    let mut d4b_ys = loaded["4b_qsar_models_and_metrics.json"].clone();
    d4b_ys["models"]["CNR2"]["y_scrambling_negative_control"]["mean_scrambled_test_r2"] =
        json!(0.75);
    restamp_row(&mut d4b_ys["models"]["CNR2"]);
    assert!(verify_model_cards(&root, d4a, &d4b_ys).is_err());
}

#[test]
fn rejects_fold_point_estimate_high_sigfig_ki_or_nonzero_gpr55_weight() {
    let (root, curated, _, loaded, paired_rmse, _) = load_phase4();

    let mut d4e_fold = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_fold["shortlist"][0]
        .as_object_mut()
        .unwrap()
        .insert("pred_cb2_over_cb1_fold".to_string(), json!(1_000_000.0));
    assert!(verify_shortlist(&root, &d4e_fold, paired_rmse, &curated).is_err());

    let mut d4e_sigfig = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_sigfig["shortlist"][0]["pred_cnr2_ki_nm"] = json!(0.2143);
    restamp_row(&mut d4e_sigfig["shortlist"][0]);
    assert!(verify_shortlist(&root, &d4e_sigfig, paired_rmse, &curated).is_err());

    let mut d4e_gpr = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_gpr["gpr55_scoring_weight"] = json!(0.10);
    assert!(verify_shortlist(&root, &d4e_gpr, paired_rmse, &curated).is_err());
}

#[test]
fn rejects_missing_peripheral_context_or_in_vitro_tier_on_predictions() {
    let (root, curated, _, loaded, paired_rmse, _) = load_phase4();

    let mut d4e_ctx = loaded["4e_rust_screened_shortlist.json"].clone();
    let kept: Vec<Value> = d4e_ctx["context_summaries"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["context"].as_str() != Some("TCGA-PAAD"))
        .cloned()
        .collect();
    d4e_ctx["context_summaries"] = Value::Array(kept);
    assert!(verify_shortlist(&root, &d4e_ctx, paired_rmse, &curated).is_err());

    let mut d4e_tier = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_tier["shortlist"][0]["evidence_tier"] = json!("in_vitro");
    restamp_row(&mut d4e_tier["shortlist"][0]);
    assert!(verify_shortlist(&root, &d4e_tier, paired_rmse, &curated).is_err());
}

#[test]
fn rejects_noncommercial_license_lane() {
    let (root, curated, _, loaded, paired_rmse, _) = load_phase4();
    let mut d4e_lane = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_lane["shortlist"][0]["license_lane"] = json!("non_commercial_exploratory");
    restamp_row(&mut d4e_lane["shortlist"][0]);
    assert!(verify_shortlist(&root, &d4e_lane, paired_rmse, &curated).is_err());
}

#[test]
fn delta_cap_and_error_scaled_tiers_recompute() {
    let (_, _, _, loaded, paired_rmse, _) = load_phase4();
    let d4e = &loaded["4e_rust_screened_shortlist.json"];
    let uncertainty = build_selectivity_uncertainty(paired_rmse);
    assert_eq!(uncertainty, d4e["selectivity_uncertainty"]);
    let cap = uncertainty["delta_pki_cap"].as_f64().unwrap();
    assert!((cap - 2.8).abs() < 1e-12);

    let mut tiers: HashSet<&str> = HashSet::new();
    for row in d4e["shortlist"].as_array().unwrap() {
        let raw_delta = row["pred_cb2_over_cb1_delta_pki_unrounded"].as_f64().unwrap();
        let delta = row["pred_cb2_over_cb1_delta_pki"].as_f64().unwrap();
        assert!(raw_delta.abs() <= cap);
        assert!(delta.abs() <= cap);
        assert_eq!(delta, py_round(delta, 1));
        let expected = expected_selectivity_tier(raw_delta, &uncertainty);
        assert_eq!(
            row["pred_cb2_over_cb1_selectivity_tier"].as_str(),
            Some(expected)
        );
        tiers.insert(expected);
        assert!(row["pred_gpr55_pactivity"].is_null());
    }
    assert_eq!(
        tiers,
        [
            "predicted_selectivity_ge_3x_heldout_rmse",
            "predicted_selectivity_ge_2x_heldout_rmse",
        ]
        .into_iter()
        .collect()
    );
}

#[test]
fn rejects_uncapped_delta_or_published_gpr55() {
    let (root, curated, _, loaded, paired_rmse, _) = load_phase4();

    let mut d4e_delta = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_delta["shortlist"][0]["pred_cb2_over_cb1_delta_pki"] = json!(6.7);
    assert!(verify_shortlist(&root, &d4e_delta, paired_rmse, &curated).is_err());

    let mut d4e_gpr = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_gpr["shortlist"][0]["pred_gpr55_pactivity"] = json!(6.2);
    restamp_row(&mut d4e_gpr["shortlist"][0]);
    assert!(verify_shortlist(&root, &d4e_gpr, paired_rmse, &curated).is_err());
}

#[test]
fn vendored_phase4_dependency_graph_is_hermetic() {
    let root = repo_root();
    verify_vendored_phase4_dependencies(&root).unwrap();
    let cfg = load_phase4_config(&root).unwrap();
    let mut vendor_py = Vec::new();
    fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
        for entry in fs::read_dir(dir).unwrap() {
            let p = entry.unwrap().path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().and_then(|s| s.to_str()) == Some("py") {
                out.push(p);
            }
        }
    }
    walk(
        &root
            .join("kernels")
            .join("vendor")
            .join("chemistry")
            .join("skills"),
        &mut vendor_py,
    );
    assert_eq!(vendor_py.len(), 12);
    for p in vendor_py {
        let rel = p
            .strip_prefix(&root)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        assert!(cfg.vendored_engine_sha256.contains_key(&rel));
        let text = fs::read_to_string(&p).unwrap();
        assert!(text.contains("Modified from upstream Chemistry plugin 1.0.2"));
    }
    for rel in [
        "kernels/phase4a_dataset_assembly.py",
        "kernels/phase4b_qsar_train.py",
        "kernels/phase4c_selectivity_mmpa.py",
        "kernels/phase4d_analogue_enumeration.py",
    ] {
        let text = fs::read_to_string(root.join(rel)).unwrap();
        assert!(!text.contains(".gemini"));
    }
}

#[test]
fn rejects_band_edge_tier_mismatch_and_4d_digest_or_score_drift() {
    let (root, curated, _, loaded, paired_rmse, _) = load_phase4();

    let mut d4e_tier = loaded["4e_rust_screened_shortlist.json"].clone();
    for row in d4e_tier["shortlist"].as_array_mut().unwrap() {
        let raw_delta = row["pred_cb2_over_cb1_delta_pki_unrounded"].as_f64().unwrap();
        if (raw_delta - 2.7841).abs() < 0.01 {
            row["pred_cb2_over_cb1_selectivity_tier"] =
                json!("predicted_selectivity_ge_3x_heldout_rmse");
            restamp_row(row);
            break;
        }
    }
    assert!(verify_shortlist(&root, &d4e_tier, paired_rmse, &curated).is_err());

    let mut d4e_4d_sha = loaded["4e_rust_screened_shortlist.json"].clone();
    d4e_4d_sha["input_4d_parquet_sha256"] = json!("0".repeat(64));
    assert!(verify_shortlist(&root, &d4e_4d_sha, paired_rmse, &curated).is_err());

    let mut d4e_drift = loaded["4e_rust_screened_shortlist.json"].clone();
    let old_score = d4e_drift["shortlist"][0]["gbm_context"]["composite_score"]
        .as_f64()
        .unwrap();
    d4e_drift["shortlist"][0]["gbm_context"]["composite_score"] =
        json!(py_round(old_score + 0.0001, 4));
    restamp_row(&mut d4e_drift["shortlist"][0]);
    assert!(verify_shortlist(&root, &d4e_drift, paired_rmse, &curated).is_err());
}

#[test]
fn rejects_overclaimed_temporal_or_membership_dossier_claims() {
    let (root, _, _, loaded, _, dossier_text) = load_phase4();
    let d4b = &loaded["4b_qsar_models_and_metrics.json"];
    let d4c = &loaded["4c_selectivity_mmpa.json"];
    let d4e = &loaded["4e_rust_screened_shortlist.json"];

    let bad1 = dossier_text.replace("no test-compound leakage", "zero temporal overlap");
    assert!(verify_dossier(&root, d4b, d4c, d4e, &bad1).is_err());

    let bad2 = dossier_text.replace("cannot change eligibility", "cannot change shortlist membership");
    assert!(verify_dossier(&root, d4b, d4c, d4e, &bad2).is_err());
}

#[test]
fn mmpa_positive_control_sources_are_patents() {
    let (_, _, _, loaded, _, _) = load_phase4();
    let pc = &loaded["4c_selectivity_mmpa.json"]["positive_control"];
    let docs = pc["source_documents"].as_array().unwrap();
    let doc_types: Vec<&str> = docs
        .iter()
        .map(|d| d["doc_type"].as_str().unwrap())
        .collect();
    let patent_ids: Vec<&str> = docs
        .iter()
        .map(|d| d["patent_id"].as_str().unwrap())
        .collect();
    assert_eq!(doc_types, vec!["PATENT", "PATENT"]);
    assert_eq!(patent_ids, vec!["US-11214548-B2", "US-9944606-B2"]);
    assert!(
        pc["assay_format_caveat"]
            .as_str()
            .unwrap()
            .contains("mirrored_patent_representative_values")
    );
}

#[test]
fn cheminformatics_ml_license_has_no_process_note() {
    let text = fs::read_to_string(
        repo_root()
            .join(".licenses")
            .join("cheminformatics_ml_LICENSE.txt"),
    )
    .unwrap();
    assert!(!text.starts_with("Notified user"));
    assert!(text.contains("BSD 3-Clause License"));
}

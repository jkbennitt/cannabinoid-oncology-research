use cannabis_onc_core::gate2::{
    DIRECT_TARGET_ASSAYS, GATE2_PASSED_WITHIN_BAND, PERIPHERAL_CARRIED_CANDIDATES,
    PERIPHERAL_CARRIED_TO, PERIPHERAL_NO_LOCK_CARRIED_JOINTLY, PERIPHERAL_UNLOCKED_BY_MAINTAINER,
    RULE_WITHIN_BAND_DISPOSITION, derive_peripheral_decision, evaluate_gate2_row,
    independently_derive_peripheral_decision, verify_gate2_decision_record,
    verify_phase3_provenance_and_manifest, verify_recommendation_rationale,
    verify_scientific_controls_and_rules,
};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap};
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

fn synthetic_metrics(overrides: &[(&str, Value)]) -> Value {
    let mut base = json!({
        "gate1_4comp_no_safety": 60.0,
        "gate1_5comp_with_safety": 60.0,
        "regimen_ddi_compatibility": 0.60,
        "bulk_tcga_rna_subscore": 0.70,
        "tcga_cnr2_p90_rsem": 10.0,
        "tcga_gpr55_med_rsem": 10.0,
        "tcga_trpv2_med_rsem": 200.0,
        "tcga_pparg_med_rsem": 100.0,
        "in_vivo_antagonist_rescue_library_count": 0,
        "in_vivo_antagonist_rescue_library_refs": [],
        "in_vivo_pathway_studies_count": 0,
        "in_vitro_rescue_studies_count": 0,
        "target_axes_evidenced": [],
        "count_interpretation": "curated_rows_only_not_systematic_review",
    });
    let obj = base.as_object_mut().unwrap();
    for (k, v) in overrides {
        obj.insert((*k).to_string(), v.clone());
    }
    base
}

#[test]
fn gate2_integrity_verifier_passes_end_to_end() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let (progress, loaded) = verify_phase3_provenance_and_manifest(&root, &curated).unwrap();
    verify_scientific_controls_and_rules(&loaded).unwrap();
    let gate2_md =
        fs::read_to_string(root.join("docs").join("gate_decisions").join("gate2.md")).unwrap();
    let dossier_md =
        fs::read_to_string(root.join("dossiers").join("gate2_specificity_filter.md")).unwrap();
    verify_gate2_decision_record(
        &progress,
        &loaded["3b_bioactivity_curated.json"],
        &loaded["3f_gate2_filter_results.json"],
        &loaded["3g_citation_audit_summary.json"],
        &gate2_md,
        &dossier_md,
    )
    .unwrap();
}

#[test]
fn gate2_verdicts_recompute_from_rules_without_pinned_counts() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let (_, loaded) = verify_phase3_provenance_and_manifest(&root, &curated).unwrap();
    let d3b = &loaded["3b_bioactivity_curated.json"];
    let d3c = &loaded["3c_admet_physchem.json"];
    let d3f = &loaded["3f_gate2_filter_results.json"];
    let admet_by_id: HashMap<&str, &Value> = d3c["named_compounds_admet"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| (a["id"].as_str().unwrap(), a))
        .collect();
    assert!(!DIRECT_TARGET_ASSAYS.contains(&"IC50_receptor"));

    let mut recomputed: BTreeMap<String, Value> = BTreeMap::new();
    for row in d3b["named_target_measurements"].as_array().unwrap() {
        if row["target_category"].as_str() != Some("pharmacodynamic")
            || !row["exact_measurement"].as_bool().unwrap_or(false)
        {
            continue;
        }
        let pains = admet_by_id[row["compound_id"].as_str().unwrap()]["pains_alerts"]
            .as_u64()
            .unwrap();
        let (verdict, _) = evaluate_gate2_row(
            row["assay_type"].as_str().unwrap(),
            row["value_nm"].as_f64().unwrap(),
            false,
            None,
            pains,
        );
        recomputed.insert(row["record_id"].as_str().unwrap().to_string(), json!(verdict));
    }
    for row in d3b["cellular_oncology_measurements"].as_array().unwrap() {
        assert_eq!(row["assay_type"].as_str(), Some("IC50_cell"));
        let pains = admet_by_id[row["compound_id"].as_str().unwrap()]["pains_alerts"]
            .as_u64()
            .unwrap();
        let (verdict, _) = evaluate_gate2_row(
            row["assay_type"].as_str().unwrap(),
            row["value_nm"].as_f64().unwrap(),
            row["antagonist_or_ko_verified"].as_bool().unwrap_or(false),
            row["normal_cell_selectivity_index"].as_f64(),
            pains,
        );
        recomputed.insert(row["record_id"].as_str().unwrap().to_string(), json!(verdict));
    }
    assert_eq!(d3f["row_verdicts"], Value::Object(recomputed.into_iter().collect()));
}

#[test]
fn gate2_cellular_si_branch_and_strict_assay_types() {
    let (v1, _) = evaluate_gate2_row("IC50_cell", 4500.0, true, Some(3.0), 0);
    assert_eq!(v1, "reject");
    let (v2, _) = evaluate_gate2_row("IC50_cell", 4500.0, true, Some(3.01), 0);
    assert_eq!(v2, "pass");
    let (v3, _) = evaluate_gate2_row("IC50_cell", 4500.0, true, None, 0);
    assert_eq!(v3, "reject");
    let (v4, _) = evaluate_gate2_row("IC50_cell", 4500.0, false, Some(5.0), 0);
    assert_eq!(v4, "reject");
    let (v5, _) = evaluate_gate2_row("IC50_receptor", 445.0, false, None, 0);
    assert_eq!(v5, "reject");
    let (v6, _) = evaluate_gate2_row("EC50_receptor", 1000.0, false, None, 0);
    assert_eq!(v6, "pass");
}

#[test]
fn peripheral_decision_recorded_within_band_no_lock() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let (progress, _) = verify_phase3_provenance_and_manifest(&root, &curated).unwrap();
    let g2 = &progress["gates"]["gate2"];
    let periph = &g2["peripheral"];
    let qcomp = &g2["frozen_scores"]["peripheral_comparison"];
    let recomputed = derive_peripheral_decision(&qcomp["TCGA-PAAD"], &qcomp["TCGA-BRCA"]).unwrap();
    let independent =
        independently_derive_peripheral_decision(&qcomp["TCGA-PAAD"], &qcomp["TCGA-BRCA"]).unwrap();

    assert_eq!(g2["status"].as_str(), Some(GATE2_PASSED_WITHIN_BAND));
    assert!(!g2["decided_by"].as_str().unwrap_or("").trim().is_empty());
    assert!(!g2["decision_utc"].as_str().unwrap_or("").trim().is_empty());
    assert_eq!(
        periph["disposition"].as_str(),
        Some(PERIPHERAL_NO_LOCK_CARRIED_JOINTLY)
    );
    assert_eq!(
        periph["lock"].as_str(),
        Some(PERIPHERAL_UNLOCKED_BY_MAINTAINER)
    );
    assert!(periph["recommended_pick"].is_null());
    assert_eq!(periph["carried_to"].as_str(), Some(PERIPHERAL_CARRIED_TO));
    assert_eq!(periph["carried_candidates"], json!(PERIPHERAL_CARRIED_CANDIDATES));
    assert_eq!(periph["carried_candidates"], periph["candidates"]);
    assert_eq!(
        recomputed["disposition"].as_str(),
        Some(RULE_WITHIN_BAND_DISPOSITION)
    );
    assert!(recomputed["recommended_pick"].is_null());
    assert_eq!(independent["disposition"], recomputed["disposition"]);
    assert!(independent["recommended_pick"].is_null());
    assert_eq!(periph["recommended_pick"], recomputed["recommended_pick"]);

    for key in [
        "recommended_pick",
        "alternate",
        "ddi_ici_differentiator_leader",
        "gate1_4comp_and_invivo_rescue_leader",
        "gate1_4comp_leader",
        "gate1_5comp_leader",
        "bulk_rna_leader",
        "in_vivo_rescue_leader",
        "sensitivity_band_5comp_points",
    ] {
        assert_eq!(periph[key], independent[key]);
    }

    verify_recommendation_rationale(
        &qcomp["TCGA-PAAD"],
        &qcomp["TCGA-BRCA"],
        g2["frozen_scores"]["recommendation_rationale"]
            .as_str()
            .unwrap(),
    )
    .unwrap();
    assert_eq!(g2["cns_lock"]["gdc_project"].as_str(), Some("TCGA-GBM"));
    assert_eq!(g2["cns_lock"]["status"].as_str(), Some("locked"));
}

#[test]
fn peripheral_decision_independent_on_synthetic_boundaries() {
    let cases = vec![
        (
            synthetic_metrics(&[
                ("gate1_4comp_no_safety", json!(70.0)),
                ("gate1_5comp_with_safety", json!(70.0)),
                ("regimen_ddi_compatibility", json!(0.65)),
                ("bulk_tcga_rna_subscore", json!(0.75)),
                ("in_vivo_antagonist_rescue_library_count", json!(1)),
                ("in_vivo_antagonist_rescue_library_refs", json!(["PMID:1"])),
            ]),
            synthetic_metrics(&[
                ("gate1_4comp_no_safety", json!(60.0)),
                ("gate1_5comp_with_safety", json!(60.0)),
                ("regimen_ddi_compatibility", json!(0.60)),
                ("bulk_tcga_rna_subscore", json!(0.70)),
            ]),
            "recommended_pending_maintainer_approval",
            Some("TCGA-PAAD"),
        ),
        (
            synthetic_metrics(&[
                ("gate1_4comp_no_safety", json!(60.0)),
                ("gate1_5comp_with_safety", json!(60.0)),
                ("regimen_ddi_compatibility", json!(0.60)),
                ("bulk_tcga_rna_subscore", json!(0.70)),
            ]),
            synthetic_metrics(&[
                ("gate1_4comp_no_safety", json!(70.0)),
                ("gate1_5comp_with_safety", json!(70.0)),
                ("regimen_ddi_compatibility", json!(0.65)),
                ("bulk_tcga_rna_subscore", json!(0.75)),
                ("in_vivo_antagonist_rescue_library_count", json!(1)),
                ("in_vivo_antagonist_rescue_library_refs", json!(["PMID:2"])),
            ]),
            "recommended_pending_maintainer_approval",
            Some("TCGA-BRCA"),
        ),
        (
            synthetic_metrics(&[
                ("gate1_4comp_no_safety", json!(60.0)),
                ("gate1_5comp_with_safety", json!(67.0)),
            ]),
            synthetic_metrics(&[
                ("gate1_4comp_no_safety", json!(65.0)),
                ("gate1_5comp_with_safety", json!(65.0)),
            ]),
            "within_band_pending_maintainer_approval",
            None,
        ),
        (
            synthetic_metrics(&[]),
            synthetic_metrics(&[]),
            "within_band_pending_maintainer_approval",
            None,
        ),
    ];

    for (paad, brca, expected_disposition, expected_pick) in cases {
        let generated = derive_peripheral_decision(&paad, &brca).unwrap();
        let independent = independently_derive_peripheral_decision(&paad, &brca).unwrap();
        for key in [
            "disposition",
            "recommended_pick",
            "alternate",
            "ddi_ici_differentiator_leader",
            "gate1_4comp_and_invivo_rescue_leader",
            "gate1_4comp_leader",
            "gate1_5comp_leader",
            "bulk_rna_leader",
            "in_vivo_rescue_leader",
            "sensitivity_band_5comp_points",
        ] {
            assert_eq!(generated[key], independent[key]);
        }
        assert_eq!(generated["disposition"].as_str(), Some(expected_disposition));
        assert_eq!(generated["recommended_pick"].as_str(), expected_pick);
        verify_recommendation_rationale(
            &paad,
            &brca,
            generated["recommendation_rationale"].as_str().unwrap(),
        )
        .unwrap();
    }
}

#[test]
fn recommendation_rationale_direction_flips_with_numbers() {
    let paad = synthetic_metrics(&[
        ("gate1_4comp_no_safety", json!(70.0)),
        ("gate1_5comp_with_safety", json!(70.0)),
        ("regimen_ddi_compatibility", json!(0.55)),
        ("bulk_tcga_rna_subscore", json!(0.65)),
    ]);
    let brca = synthetic_metrics(&[
        ("gate1_4comp_no_safety", json!(60.0)),
        ("gate1_5comp_with_safety", json!(60.0)),
        ("regimen_ddi_compatibility", json!(0.65)),
        ("bulk_tcga_rna_subscore", json!(0.75)),
        ("in_vivo_antagonist_rescue_library_count", json!(1)),
        ("in_vivo_antagonist_rescue_library_refs", json!(["PMID:2"])),
    ]);
    let derived = derive_peripheral_decision(&paad, &brca).unwrap();
    let rationale = derived["recommendation_rationale"].as_str().unwrap();
    assert!(rationale.contains("TCGA-PAAD leads Gate 1 4-component score"));
    assert!(rationale.contains("TCGA-PAAD leads Gate 1 5-component safety-adjusted score"));
    assert!(rationale.contains("TCGA-BRCA leads regimen DDI/ICI compatibility"));
    assert!(rationale.contains("TCGA-BRCA leads bulk TCGA target RNA subscore"));
    assert!(rationale.contains("TCGA-BRCA leads in-vivo antagonist-rescued library studies"));
    assert!(!rationale.contains("TCGA-PAAD leads on the real regimen DDI/ICI differentiator"));
    verify_recommendation_rationale(&paad, &brca, rationale).unwrap();
}

#[test]
fn pathway_source_definitions_match_review_corrections() {
    let root = repo_root();
    let curated_dir = root.join("data").join("curated");
    let (_, loaded) = verify_phase3_provenance_and_manifest(&root, &curated_dir).unwrap();
    let d3b = &loaded["3b_bioactivity_curated.json"];
    let curated: HashMap<&str, &Value> = d3b["preclinical_pathway_evidence"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| (row["record_id"].as_str().unwrap(), row))
        .collect();
    let cfg_text = fs::read_to_string(
        root.join("data")
            .join("config")
            .join("phase3_bioactivity_curation.json"),
    )
    .unwrap();
    let cfg: Value = serde_json::from_str(&cfg_text).unwrap();
    let source: HashMap<&str, &Value> = cfg["preclinical_pathway_evidence"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| (row["record_id"].as_str().unwrap(), row))
        .collect();
    for record_id in [
        "paad_carracedo_2006_invitro_rescue",
        "brca_qamri_2009_invivo_cb2_rescue",
        "brca_perez_gomez_2015_her2_caveat",
    ] {
        assert_eq!(source[record_id]["model_summary"], curated[record_id]["model_summary"]);
        assert_eq!(source[record_id]["notes"], curated[record_id]["provenance"]["notes"]);
        let expected_endpoint = source[record_id]
            .get("endpoint_class")
            .and_then(|v| v.as_str())
            .unwrap_or("antitumor");
        assert_eq!(
            curated[record_id]["endpoint_class"].as_str(),
            Some(expected_endpoint)
        );
    }
    assert_eq!(
        source["paad_carracedo_2006_invitro_rescue"]["fulltext_verified"].as_bool(),
        Some(true)
    );
    assert_eq!(
        source["brca_qamri_2009_invivo_cb2_rescue"]["fulltext_verified"].as_bool(),
        Some(true)
    );
    assert_eq!(
        curated["brca_perez_gomez_2015_her2_caveat"]["include_in_antitumor_pathway_counts"]
            .as_bool(),
        Some(false)
    );
}

#[test]
fn cellular_branch_b_is_unexercised_in_curated_data() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let (_, loaded) = verify_phase3_provenance_and_manifest(&root, &curated).unwrap();
    let d3f = &loaded["3f_gate2_filter_results.json"];
    let evidence = &d3f["cellular_rescue_si_evidence"];
    assert_eq!(evidence["curated_cell_line_ic50_records"].as_u64(), Some(6));
    assert_eq!(
        evidence["records_with_antagonist_or_ko_rescue"].as_u64(),
        Some(0)
    );
    assert_eq!(
        evidence["records_with_rescue_and_si_gt_3"].as_u64(),
        Some(0)
    );
    assert_eq!(evidence["records_passing_cellular_branch"].as_u64(), Some(0));
    assert_eq!(evidence["branch_b_exercised"].as_bool(), Some(false));
    assert_eq!(
        evidence["advanceable_shortlist_basis"].as_str(),
        Some("receptor_potency_only")
    );
    let gate2_md =
        fs::read_to_string(root.join("docs").join("gate_decisions").join("gate2.md")).unwrap();
    let dossier_md =
        fs::read_to_string(root.join("dossiers").join("gate2_specificity_filter.md")).unwrap();
    for text in [gate2_md, dossier_md] {
        assert!(text.contains("branch (b) is unexercised"));
        assert!(text.contains("receptor-potency only"));
    }
}

#[test]
fn gate1_decision_record_remains_present_and_locked() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let (progress, _) = verify_phase3_provenance_and_manifest(&root, &curated).unwrap();
    let g1 = &progress["gates"]["gate1"];
    assert_eq!(g1["gate_id"].as_str(), Some("gate1"));
    assert_eq!(g1["status"].as_str(), Some("passed_provisional"));
    assert_eq!(g1["cns_lock"]["gdc_project"].as_str(), Some("TCGA-GBM"));
    assert_eq!(
        g1["peripheral"]["disposition"].as_str(),
        Some("provisional_no_hard_lock")
    );
    let raw: Value =
        serde_json::from_str(&fs::read_to_string(curated.join("PROGRESS.json")).unwrap()).unwrap();
    assert_eq!(&raw["gates"]["gate1"], g1);
}

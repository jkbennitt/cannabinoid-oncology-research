use cannabis_onc_core::gate1::{
    PERIPHERAL_PAIR, PERIPHERAL_STATUS_PROVISIONAL, REQUIRED_SENSITIVITY_CASES,
    SEPARATION_WITHIN_SENSITIVITY_BAND, SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    assert_values_close, build_ranking_document, peripheral_leaders_in_record,
    separation_from_leaders, verify_gate1_decision_record,
};
use serde_json::Value;
use std::collections::{HashMap, HashSet};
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

fn load_json(name: &str) -> Value {
    let path = repo_root().join("data").join("curated").join(name);
    let text = fs::read_to_string(path).unwrap();
    serde_json::from_str(&text).unwrap()
}

fn by_pmid_map(lit: &[Value]) -> HashMap<String, &Value> {
    let mut out = HashMap::new();
    for row in lit {
        if let Some(p) = row.get("pmid").and_then(|v| v.as_str()) {
            out.insert(p.to_string(), row);
        }
    }
    out
}

#[test]
fn false_positive_and_indirect_records_are_excluded() {
    let lit = load_json("1c_literature_mechanisms_ici.json");
    let by_pmid = by_pmid_map(lit.as_array().unwrap());
    for pmid in ["37062216", "38683724"] {
        let row = by_pmid[pmid];
        assert_eq!(row["scope_status"].as_str(), Some("out_of_scope"));
        assert_eq!(row["include_in_primary_score"].as_bool(), Some(false));
    }
    let berberine = by_pmid["42613898"];
    assert_eq!(
        berberine["scope_status"].as_str(),
        Some("indirect_endocannabinoid")
    );
    assert_eq!(berberine["include_in_primary_score"].as_bool(), Some(false));
}

#[test]
fn tier_entity_and_multi_tumor_corrections() {
    let lit = load_json("1c_literature_mechanisms_ici.json");
    let by_pmid = by_pmid_map(lit.as_array().unwrap());
    assert_eq!(
        by_pmid["41233461"]["evidence_tier"].as_str(),
        Some("in_vitro")
    );
    assert_eq!(
        by_pmid["33477420"]["primary_tumor"].as_str(),
        Some("cns_other")
    );
    let a1: HashSet<&str> = by_pmid["36254639"]["tumor_attributions"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    assert_eq!(
        a1,
        ["pancreatic_cancer", "breast_cancer"].into_iter().collect()
    );
    let a2: HashSet<&str> = by_pmid["36880938"]["tumor_attributions"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    assert_eq!(
        a2,
        ["pancreatic_cancer", "prostate_cancer"]
            .into_iter()
            .collect()
    );
}

#[test]
fn preprint_policy() {
    let lit = load_json("1c_literature_mechanisms_ici.json");
    let arr = lit.as_array().unwrap();
    let by_pmid = by_pmid_map(arr);
    let preprint = by_pmid["40766353"];
    assert_eq!(preprint["peer_review_status"].as_str(), Some("preprint"));
    assert_eq!(preprint["include_in_primary_score"].as_bool(), Some(false));
    assert_eq!(
        preprint["include_in_preprint_sensitivity"].as_bool(),
        Some(true)
    );
    for row in arr {
        if row["include_in_primary_score"].as_bool().unwrap_or(false) {
            assert_eq!(row["peer_review_status"].as_str(), Some("peer_reviewed"));
            assert_eq!(row["scope_status"].as_str(), Some("direct_cannabinoid"));
        }
    }
}

#[test]
fn ici_interaction_is_not_antitumor_efficacy() {
    let lit = load_json("1c_literature_mechanisms_ici.json");
    let by_pmid = by_pmid_map(lit.as_array().unwrap());
    for pmid in ["30670598", "32872248"] {
        let row = by_pmid[pmid];
        assert_eq!(row["endpoint_class"].as_str(), Some("ici_interaction"));
        assert_eq!(
            row["evidence_direction"].as_str(),
            Some("interaction_only")
        );
        assert_eq!(row["include_in_primary_score"].as_bool(), Some(false));
    }
    let audit = load_json("1e_citation_audit_summary.json");
    let interaction_dois: HashSet<&str> = [
        "10.1634/theoncologist.2018-0383",
        "10.3390/cancers12092447",
    ]
    .into_iter()
    .collect();
    for r in audit["references"].as_array().unwrap() {
        let doi = r.get("doi").and_then(|v| v.as_str()).unwrap_or("").to_lowercase();
        if interaction_dois.contains(doi.as_str()) {
            assert_eq!(r["endpoint_class"].as_str(), Some("ici_interaction"));
        }
    }
}

#[test]
fn direct_opentargets_sensitivity_is_present() {
    let ot = load_json("2a_opentargets_pancancer.json");
    for row in ot["pan_cancer_tumor_matrix"].as_array().unwrap() {
        let obj = row.as_object().unwrap();
        assert!(obj.contains_key("direct_official_scores_by_gene"));
        assert!(obj.contains_key("direct_datatype_scores_by_gene"));
        let d_sum = row["direct_sum_official_therapeutic_ot_score"]
            .as_f64()
            .unwrap();
        let sum = row["sum_official_therapeutic_ot_score"].as_f64().unwrap();
        assert!(d_sum <= sum + 1e-9);
    }
}

#[test]
fn ferro_2018_is_concordant_target_validation() {
    let lit = load_json("1c_literature_mechanisms_ici.json");
    let arr = lit.as_array().unwrap();
    let by_pmid = by_pmid_map(arr);
    let ferro = by_pmid["30061636"];
    let rescue = by_pmid["36880938"];
    assert_eq!(
        ferro["mechanistic_perturbation_class"].as_str(),
        Some("concordant_target_validation")
    );
    assert_eq!(ferro["concordant_target_validation"].as_bool(), Some(true));
    assert_eq!(ferro["receptor_rescue_or_ko_verified"].as_bool(), Some(false));
    assert_eq!(
        rescue["mechanistic_perturbation_class"].as_str(),
        Some("receptor_rescue_or_ko")
    );
    assert_eq!(rescue["receptor_rescue_or_ko_verified"].as_bool(), Some(true));
    assert_eq!(rescue["concordant_target_validation"].as_bool(), Some(false));

    let rescue_pmids: HashSet<&str> = arr
        .iter()
        .filter(|r| r["mechanistic_perturbation_class"].as_str() == Some("receptor_rescue_or_ko"))
        .filter_map(|r| r["pmid"].as_str())
        .collect();
    let concordant_pmids: HashSet<&str> = arr
        .iter()
        .filter(|r| {
            r["mechanistic_perturbation_class"].as_str() == Some("concordant_target_validation")
        })
        .filter_map(|r| r["pmid"].as_str())
        .collect();
    assert_eq!(rescue_pmids, ["36880938"].into_iter().collect());
    assert_eq!(concordant_pmids, ["30061636"].into_iter().collect());

    for row in arr {
        let klass = row["mechanistic_perturbation_class"].as_str();
        assert_eq!(
            row["receptor_rescue_or_ko_verified"].as_bool(),
            Some(klass == Some("receptor_rescue_or_ko"))
        );
        assert_eq!(
            row["concordant_target_validation"].as_bool(),
            Some(klass == Some("concordant_target_validation"))
        );
    }
}

#[test]
fn recomputed_ranking_matches_record_and_keeps_gbm_first() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let gate = load_json("2e_gate1_ranking_table.json");
    let recomputed =
        build_ranking_document(&root, &curated, gate["generated_utc"].as_str().unwrap()).unwrap();
    assert_values_close(&recomputed, &gate, "2e").unwrap();

    let rankings_arr = gate["rankings"].as_array().unwrap();
    let rankings: HashMap<&str, &Value> = rankings_arr
        .iter()
        .map(|r| (r["gdc_project"].as_str().unwrap(), r))
        .collect();
    assert_eq!(rankings["TCGA-GBM"]["rank_4comp_no_safety"].as_u64(), Some(1));
    assert_eq!(
        rankings["TCGA-GBM"]["rank_5comp_with_safety"].as_u64(),
        Some(1)
    );
    let decision = &gate["gate1_decision"];
    assert_eq!(
        decision["cns_lock"],
        serde_json::json!({"gdc_project": "TCGA-GBM", "status": "locked"})
    );
    let peripheral = &decision["peripheral"];
    assert_eq!(
        peripheral["status"].as_str(),
        Some(PERIPHERAL_STATUS_PROVISIONAL)
    );
    assert_eq!(
        peripheral["separation"].as_str(),
        Some(SEPARATION_WITHIN_SENSITIVITY_BAND)
    );
    assert_eq!(
        separation_from_leaders(&peripheral_leaders_in_record(&gate).unwrap()),
        SEPARATION_WITHIN_SENSITIVITY_BAND
    );
    assert!(PERIPHERAL_PAIR.contains(&peripheral["leader_4comp"].as_str().unwrap()));
    assert!(PERIPHERAL_PAIR.contains(&peripheral["leader_5comp"].as_str().unwrap()));

    let mut ordered = rankings_arr.clone();
    ordered.sort_by_key(|r| r["rank_4comp_no_safety"].as_u64().unwrap());
    let peripheral_rows: Vec<&Value> = ordered
        .iter()
        .filter(|r| r["compartment"].as_str() == Some("peripheral"))
        .collect();
    assert_eq!(
        peripheral["working_pick"].as_str(),
        peripheral_rows[0]["gdc_project"].as_str()
    );
    assert_eq!(
        peripheral["alternate"].as_str(),
        peripheral_rows[1]["gdc_project"].as_str()
    );
    assert!(
        gate["sensitivity_cases"]
            .get("breast_with_tnbc_mondo_0005494_addon")
            .is_none()
    );
}

#[test]
fn sensitivity_cases_are_present_without_a_hardcoded_winner() {
    let gate = load_json("2e_gate1_ranking_table.json");
    let cases = gate["sensitivity_cases"].as_object().unwrap();
    for key in REQUIRED_SENSITIVITY_CASES {
        assert!(cases.contains_key(*key));
    }
    let ferro = &cases[SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD];
    assert_eq!(ferro["pmid"].as_str(), Some("30061636"));
    assert_eq!(
        ferro["classification"].as_str(),
        Some("concordant_target_validation")
    );
    assert_eq!(ferro["rescue_bonus_applied"].as_bool(), Some(false));
    assert_eq!(ferro["applied_in_primary_score"].as_bool(), Some(true));
    assert!(PERIPHERAL_PAIR.contains(&ferro["peripheral_leader_4comp"].as_str().unwrap()));
    assert!(PERIPHERAL_PAIR.contains(&ferro["peripheral_leader_5comp"].as_str().unwrap()));

    let rankings: HashMap<&str, &Value> = gate["rankings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| (r["gdc_project"].as_str().unwrap(), r))
        .collect();
    for proj in ["TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"] {
        let tracked = &ferro["tracked_scores"][proj];
        assert_eq!(
            tracked["score_4comp_no_safety"],
            rankings[proj]["gate1_score_4comp_no_safety"]
        );
        assert_eq!(
            tracked["score_5comp_with_safety"],
            rankings[proj]["gate1_score_5comp_with_safety"]
        );
    }
    for key in [
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    ] {
        let gbm = &cases[key]["tracked_scores"]["TCGA-GBM"];
        assert_eq!(gbm["rank_4comp_no_safety"].as_u64(), Some(1));
        assert_eq!(gbm["rank_5comp_with_safety"].as_u64(), Some(1));
        assert!(PERIPHERAL_PAIR.contains(&cases[key]["peripheral_leader_4comp"].as_str().unwrap()));
        assert!(PERIPHERAL_PAIR.contains(&cases[key]["peripheral_leader_5comp"].as_str().unwrap()));
    }
    let break_even = &cases["opentargets_weight_break_even"];
    assert_eq!(
        break_even["peripheral_pair"],
        serde_json::json!(["TCGA-BRCA", "TCGA-PAAD"])
    );
    for scheme in ["four_component", "five_component"] {
        assert!(break_even[scheme]["break_even_ot_weight"].is_f64());
        assert!(
            PERIPHERAL_PAIR.contains(&break_even[scheme]["leader_below_break_even"].as_str().unwrap())
        );
        assert!(
            PERIPHERAL_PAIR.contains(&break_even[scheme]["leader_above_break_even"].as_str().unwrap())
        );
    }
}

#[test]
fn gate1_decision_record_matches_ranking() {
    let root = repo_root();
    let gate = load_json("2e_gate1_ranking_table.json");
    let progress = load_json("PROGRESS.json");
    let mirror = fs::read_to_string(root.join("docs").join("gate_decisions").join("gate1.md")).unwrap();
    verify_gate1_decision_record(&progress, &gate, &mirror).unwrap();
    let g1 = &progress["gates"]["gate1"];
    let rankings: HashMap<&str, &Value> = gate["rankings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| (r["gdc_project"].as_str().unwrap(), r))
        .collect();
    let band: HashSet<&str> = gate["sensitivity_cases"]["opentargets_weight_break_even"]
        ["peripheral_pair"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    let cand_set: HashSet<&str> = g1["peripheral"]["candidates"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    assert_eq!(cand_set, band);
    assert_eq!(
        g1["peripheral"]["disposition"].as_str(),
        Some(PERIPHERAL_STATUS_PROVISIONAL)
    );
    let cns_proj = g1["cns_lock"]["gdc_project"].as_str().unwrap();
    assert_eq!(rankings[cns_proj]["rank_4comp_no_safety"].as_u64(), Some(1));
    assert_eq!(rankings[cns_proj]["rank_5comp_with_safety"].as_u64(), Some(1));
    for (project, scores) in g1["frozen_scores"]["cohorts"].as_object().unwrap() {
        let row = rankings[project.as_str()];
        assert_eq!(
            scores["gate1_score_4comp_no_safety"],
            row["gate1_score_4comp_no_safety"]
        );
        assert_eq!(
            scores["gate1_score_5comp_with_safety"],
            row["gate1_score_5comp_with_safety"]
        );
    }
}

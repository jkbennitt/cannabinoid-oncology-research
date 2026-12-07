use crate::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, is_close, sha256_file, stamp_row_provenance,
};
use anyhow::{Context, Result, bail};
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

pub const GATE2_MAX_TARGET_BINDING_NM: f64 = 1_000.0;
pub const GATE2_MAX_CELLULAR_IC50_NM: f64 = 5_000.0;
pub const GATE2_MIN_NORMAL_CELL_SELECTIVITY_INDEX: f64 = 3.0;
pub const LIPOPHILIC_ARTIFACT_THRESHOLD_NM: f64 = 10_000.0;
pub const SENSITIVITY_BAND_5COMP_POINTS: f64 = 2.0;

pub const DIRECT_TARGET_ASSAYS: &[&str] = &["Ki", "Kd", "EC50_receptor", "IC50_enzyme"];
pub const REFERENCE_PROBE_IDS: &[&str] = &["sr141716a", "sr144528", "am630"];

pub const EXPECTED_PHASE3_STEPS: &[&str] = &[
    "3a_library_build",
    "3b_bioactivity_curation",
    "3c_admet_physchem",
    "3d_synthesis_precedents",
    "3e_msms_chemotyping",
    "3f_gate2_filter",
    "3g_gate2_dossier",
];

pub const FORBIDDEN_PHRASES: &[&str] = &[
    "phenocopies",
    "Gpr55 KO + gemcitabine",
    "dual orthogonal",
    "discarded_cellular_artifacts_count",
];

pub const GATE2_PASSED_WITHIN_BAND: &str = "passed_within_band";
pub const PERIPHERAL_NO_LOCK_CARRIED_JOINTLY: &str = "within_band_no_lock_carried_jointly";
pub const PERIPHERAL_UNLOCKED_BY_MAINTAINER: &str = "unlocked_by_maintainer_decision";
pub const PERIPHERAL_CARRIED_TO: &str = "phase5";
pub const PERIPHERAL_CARRIED_CANDIDATES: &[&str] = &["TCGA-BRCA", "TCGA-PAAD"];
pub const RULE_WITHIN_BAND_DISPOSITION: &str = "within_band_pending_maintainer_approval";

pub fn is_direct_target_assay(assay_type: &str) -> bool {
    DIRECT_TARGET_ASSAYS.contains(&assay_type)
}

pub fn evaluate_gate2_row(
    assay_type: &str,
    value_nm: f64,
    antagonist_or_ko_verified: bool,
    normal_cell_selectivity_index: Option<f64>,
    pains_alerts: u64,
) -> (&'static str, String) {
    if pains_alerts > 0 {
        return (
            "reject",
            format!("PAINS structural alerts present ({pains_alerts})"),
        );
    }
    if is_direct_target_assay(assay_type) {
        if value_nm <= GATE2_MAX_TARGET_BINDING_NM {
            return (
                "pass",
                format!(
                    "Direct human target potency {value_nm:.2} nM <= {:.0} nM and PAINS-clean",
                    GATE2_MAX_TARGET_BINDING_NM
                ),
            );
        }
        return (
            "reject",
            format!(
                "Target potency {value_nm:.1} nM exceeds {GATE2_MAX_TARGET_BINDING_NM:.1} nM Gate 2 cutoff"
            ),
        );
    }
    if value_nm > GATE2_MAX_CELLULAR_IC50_NM {
        return (
            "reject",
            format!(
                "Cellular IC50 {value_nm:.1} nM exceeds {GATE2_MAX_CELLULAR_IC50_NM:.1} nM lipophilic artifact cutoff"
            ),
        );
    }
    if !antagonist_or_ko_verified {
        return (
            "reject",
            "Cellular hit lacks receptor-antagonist or CRISPR-KO specificity rescue".to_string(),
        );
    }
    match normal_cell_selectivity_index {
        None => (
            "reject",
            "Missing matched non-malignant control selectivity index".to_string(),
        ),
        Some(si) if si <= GATE2_MIN_NORMAL_CELL_SELECTIVITY_INDEX => (
            "reject",
            format!(
                "Normal-cell selectivity index {si:.2} does not exceed {GATE2_MIN_NORMAL_CELL_SELECTIVITY_INDEX:.1}"
            ),
        ),
        Some(si) => (
            "pass",
            format!(
                "Cellular IC50 {value_nm:.1} nM <= 5000 nM with rescue and SI {si:.2} > 3.0"
            ),
        ),
    }
}

pub fn classify_track(
    comp_id: &str,
    best_target: Option<&str>,
    sel: Option<f64>,
    cns_mpo: f64,
) -> &'static str {
    if REFERENCE_PROBE_IDS.contains(&comp_id) {
        return "reference_antagonist_probe";
    }
    if let Some(s) = sel
        && s >= 10.0
        && best_target == Some("CNR2")
    {
        return "peripheral_cb2_selective_and_cns_microenv";
    }
    if best_target == Some("CNR2") && sel.is_none() {
        return "peripheral_cb2_selective";
    }
    if matches!(
        best_target,
        Some("GPR55" | "TRPM8" | "TRPA1" | "TRPV1" | "CNR1")
    ) && cns_mpo >= 3.3
    {
        return "dual_cns_and_peripheral_target";
    }
    "peripheral_or_tool_probe"
}

pub fn summarize_cohort_pathway_evidence(cohort: &str, pathway_rows: &[Value]) -> Result<Value> {
    let rows: Vec<&Value> = pathway_rows
        .iter()
        .filter(|r| r["tumor_cohort"].as_str() == Some(cohort))
        .collect();
    let is_countable = |r: &&Value| -> bool {
        r.get("include_in_antitumor_pathway_counts")
            .and_then(|v| v.as_bool())
            .unwrap_or(false)
            && r.get("endpoint_class").and_then(|v| v.as_str()) == Some("antitumor")
            && r.get("antitumor_efficacy_evidence")
                .and_then(|v| v.as_bool())
                .unwrap_or(false)
    };
    let countable_rows: Vec<&Value> = rows.iter().copied().filter(is_countable).collect();
    let in_vivo_rows: Vec<&Value> = countable_rows
        .iter()
        .copied()
        .filter(|r| r["evidence_tier"].as_str() == Some("in_vivo"))
        .collect();
    let in_vivo_rescue_lib: Vec<&Value> = in_vivo_rows
        .iter()
        .copied()
        .filter(|r| {
            r["in_vivo_rescue_verified"].as_bool().unwrap_or(false)
                && r["library_compound_matched"].as_bool().unwrap_or(false)
        })
        .collect();
    let in_vitro_rescue: Vec<&Value> = countable_rows
        .iter()
        .copied()
        .filter(|r| {
            r["evidence_tier"].as_str() == Some("in_vitro")
                && r["in_vitro_rescue_verified"].as_bool().unwrap_or(false)
        })
        .collect();
    let axes: BTreeSet<String> = countable_rows
        .iter()
        .filter(|r| r["mechanism_direction"].as_str() != Some("receptor_crosstalk_caveat"))
        .filter_map(|r| r["target_axis"].as_str().map(str::to_string))
        .collect();
    let excluded: Vec<String> = rows
        .iter()
        .filter(|r| !is_countable(r))
        .filter_map(|r| r["provenance"]["source_id"].as_str().map(str::to_string))
        .collect();
    let rescue_refs: Vec<String> = in_vivo_rescue_lib
        .iter()
        .filter_map(|r| r["provenance"]["source_id"].as_str().map(str::to_string))
        .collect();
    let entries: Vec<Value> = rows
        .iter()
        .map(|r| {
            json!({
                "record_id": r["record_id"],
                "source_id": r["provenance"]["source_id"],
                "year": r["year"],
                "target_axis": r["target_axis"],
                "mechanism_direction": r["mechanism_direction"],
                "evidence_tier": r["evidence_tier"],
                "endpoint_class": r["endpoint_class"],
                "library_compound_matched": r["library_compound_matched"],
                "in_vitro_rescue_verified": r["in_vitro_rescue_verified"],
                "in_vivo_rescue_verified": r["in_vivo_rescue_verified"],
                "include_in_antitumor_pathway_counts": r["include_in_antitumor_pathway_counts"],
                "model_summary": r["model_summary"],
            })
        })
        .collect();
    Ok(json!({
        "count_interpretation": "curated_rows_only_not_systematic_review",
        "curated_pathway_rows_count": rows.len(),
        "antitumor_pathway_studies_count": countable_rows.len(),
        "excluded_from_antitumor_pathway_counts": excluded,
        "in_vivo_antagonist_rescue_library_count": in_vivo_rescue_lib.len(),
        "in_vivo_antagonist_rescue_library_refs": rescue_refs,
        "in_vivo_pathway_studies_count": in_vivo_rows.len(),
        "in_vitro_rescue_studies_count": in_vitro_rescue.len(),
        "target_axes_evidenced": axes.into_iter().collect::<Vec<String>>(),
        "pathway_evidence_entries": entries,
    }))
}

fn metric_leader(paad_value: f64, brca_value: f64) -> Option<&'static str> {
    if paad_value > brca_value {
        Some("TCGA-PAAD")
    } else if brca_value > paad_value {
        Some("TCGA-BRCA")
    } else {
        None
    }
}

fn format_metric_comparison(label: &str, paad_value: f64, brca_value: f64, places: usize) -> String {
    if paad_value > brca_value {
        format!("TCGA-PAAD leads {label} ({paad_value:.places$} vs {brca_value:.places$})")
    } else if brca_value > paad_value {
        format!("TCGA-BRCA leads {label} ({brca_value:.places$} vs {paad_value:.places$})")
    } else {
        format!("{label} is tied ({paad_value:.places$} vs {brca_value:.places$})")
    }
}

fn format_rescue_comparison(
    paad_count: u64,
    brca_count: u64,
    paad_refs: &[String],
    brca_refs: &[String],
) -> String {
    let paad_ref_text = if paad_refs.is_empty() {
        "none".to_string()
    } else {
        paad_refs.join(", ")
    };
    let brca_ref_text = if brca_refs.is_empty() {
        "none".to_string()
    } else {
        brca_refs.join(", ")
    };
    let refs = format!("; TCGA-PAAD refs: {paad_ref_text}; TCGA-BRCA refs: {brca_ref_text}");
    if paad_count > brca_count {
        format!(
            "TCGA-PAAD leads in-vivo antagonist-rescued library studies ({paad_count} vs {brca_count}{refs})"
        )
    } else if brca_count > paad_count {
        format!(
            "TCGA-BRCA leads in-vivo antagonist-rescued library studies ({brca_count} vs {paad_count}{refs})"
        )
    } else {
        format!("in-vivo antagonist-rescued library studies are tied ({paad_count} vs {brca_count}{refs})")
    }
}

pub fn derive_peripheral_decision(paad_metrics: &Value, brca_metrics: &Value) -> Result<Value> {
    let paad_4c = paad_metrics["gate1_4comp_no_safety"].as_f64().unwrap();
    let brca_4c = brca_metrics["gate1_4comp_no_safety"].as_f64().unwrap();
    let paad_5c = paad_metrics["gate1_5comp_with_safety"].as_f64().unwrap();
    let brca_5c = brca_metrics["gate1_5comp_with_safety"].as_f64().unwrap();
    let paad_ddi = paad_metrics["regimen_ddi_compatibility"].as_f64().unwrap();
    let brca_ddi = brca_metrics["regimen_ddi_compatibility"].as_f64().unwrap();
    let paad_rna = paad_metrics["bulk_tcga_rna_subscore"].as_f64().unwrap();
    let brca_rna = brca_metrics["bulk_tcga_rna_subscore"].as_f64().unwrap();
    let paad_rescue = paad_metrics["in_vivo_antagonist_rescue_library_count"]
        .as_u64()
        .unwrap();
    let brca_rescue = brca_metrics["in_vivo_antagonist_rescue_library_count"]
        .as_u64()
        .unwrap();
    let paad_refs: Vec<String> = paad_metrics["in_vivo_antagonist_rescue_library_refs"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|v| v.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    let brca_refs: Vec<String> = brca_metrics["in_vivo_antagonist_rescue_library_refs"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|v| v.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();

    let diff_5c = paad_5c - brca_5c;
    let paad_strictly_dominant = ((paad_4c > brca_4c && paad_5c > brca_5c)
        || diff_5c > SENSITIVITY_BAND_5COMP_POINTS)
        && paad_ddi >= brca_ddi
        && paad_rescue >= brca_rescue;
    let brca_strictly_dominant = ((brca_4c > paad_4c && brca_5c > paad_5c)
        || (-diff_5c) > SENSITIVITY_BAND_5COMP_POINTS)
        && brca_ddi >= paad_ddi
        && brca_rescue >= paad_rescue;

    let ddi_leader = metric_leader(paad_ddi, brca_ddi);
    let g1_4c_leader = metric_leader(paad_4c, brca_4c);
    let g1_5c_leader = metric_leader(paad_5c, brca_5c);
    let rna_leader = metric_leader(paad_rna, brca_rna);
    let rescue_leader = metric_leader(paad_rescue as f64, brca_rescue as f64);

    let (disposition, recommended_pick, alternate) = if paad_strictly_dominant {
        (
            "recommended_pending_maintainer_approval",
            Some("TCGA-PAAD"),
            Some("TCGA-BRCA"),
        )
    } else if brca_strictly_dominant {
        (
            "recommended_pending_maintainer_approval",
            Some("TCGA-BRCA"),
            Some("TCGA-PAAD"),
        )
    } else {
        (RULE_WITHIN_BAND_DISPOSITION, None, None)
    };

    let opening = match recommended_pick {
        None => format!(
            "TCGA-PAAD and TCGA-BRCA remain within the Gate 1/Gate 2 sensitivity band (PAAD-minus-BRCA 5-component gap {diff_5c:+.2} pts; no hard pick forced)"
        ),
        Some(pick) => format!("{pick} is the rule-derived recommendation pending maintainer approval"),
    };

    let comparisons = [
        format_metric_comparison("Gate 1 5-component safety-adjusted score", paad_5c, brca_5c, 2),
        format_metric_comparison("Gate 1 4-component score", paad_4c, brca_4c, 2),
        format_metric_comparison("regimen DDI/ICI compatibility", paad_ddi, brca_ddi, 2),
        format_metric_comparison("bulk TCGA target RNA subscore", paad_rna, brca_rna, 4),
        format_rescue_comparison(paad_rescue, brca_rescue, &paad_refs, &brca_refs),
    ]
    .join("; ");

    let paad_cnr2_p90 = paad_metrics["tcga_cnr2_p90_rsem"].as_f64().unwrap();
    let brca_cnr2_p90 = brca_metrics["tcga_cnr2_p90_rsem"].as_f64().unwrap();
    let paad_gpr55 = paad_metrics["tcga_gpr55_med_rsem"].as_f64().unwrap();
    let brca_gpr55 = brca_metrics["tcga_gpr55_med_rsem"].as_f64().unwrap();
    let paad_trpv2 = paad_metrics["tcga_trpv2_med_rsem"].as_f64().unwrap();
    let brca_trpv2 = brca_metrics["tcga_trpv2_med_rsem"].as_f64().unwrap();

    let rationale = format!(
        "{opening}. {comparisons}. Regimen context: PDAC gemcitabine monotherapy uses non-CYP CDA clearance and 1L ICI is restricted to the MSI-H/dMMR subset; BRCA includes paclitaxel/tamoxifen/everolimus CYP/P-gp overlap and PD-L1+ TNBC pembrolizumab exposure. Bulk-RNA detail: CNR2 p90 {paad_cnr2_p90:.2} vs {brca_cnr2_p90:.2}, GPR55 {paad_gpr55:.2} vs {brca_gpr55:.2}, TRPV2 {paad_trpv2:.2} vs {brca_trpv2:.2} (PAAD vs BRCA). Ferro 2018 PMID:30061636 GPR55 loss-of-function runs opposite to CB2 agonism, and Carracedo 2006 / Karelia 2024 rescues are in vitro. Pathway/axis and total in-vivo study counts are curation-coverage metadata, not a balanced systematic review, and are not used as comparative evidence. Within BRCA, PMID:25855725 HER2-CB2 crosstalk is scoped strictly to the HER2+ subtype, where Caffarel 2010 (PMID:20649976) also reports THC/JWH-133 agonist inhibition in MMTV-neu."
    );

    Ok(json!({
        "disposition": disposition,
        "recommended_pick": recommended_pick,
        "alternate": alternate,
        "ddi_ici_differentiator_leader": ddi_leader,
        "gate1_4comp_and_invivo_rescue_leader": g1_4c_leader,
        "gate1_4comp_leader": g1_4c_leader,
        "gate1_5comp_leader": g1_5c_leader,
        "bulk_rna_leader": rna_leader,
        "in_vivo_rescue_leader": rescue_leader,
        "sensitivity_band_5comp_points": SENSITIVITY_BAND_5COMP_POINTS,
        "recommendation_rationale": rationale,
    }))
}

pub fn build_peripheral_comparison(
    ranking_doc: &Value,
    bio_doc: &Value,
    named_decisions: &[Value],
) -> Result<Value> {
    let rankings = ranking_doc["rankings"]
        .as_array()
        .context("missing ranking_doc.rankings")?;
    let brca = rankings
        .iter()
        .find(|r| r["gdc_project"].as_str() == Some("TCGA-BRCA"))
        .context("missing TCGA-BRCA")?;
    let paad = rankings
        .iter()
        .find(|r| r["gdc_project"].as_str() == Some("TCGA-PAAD"))
        .context("missing TCGA-PAAD")?;
    let pathway_rows = bio_doc["preclinical_pathway_evidence"]
        .as_array()
        .context("missing preclinical_pathway_evidence")?;

    let advancing_named: Vec<&Value> = named_decisions
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("advance"))
        .collect();
    let adv_cb2 = advancing_named
        .iter()
        .filter(|r| {
            r["cb2_median_nm"]
                .as_f64()
                .is_some_and(|v| v <= GATE2_MAX_TARGET_BINDING_NM)
        })
        .count();
    let adv_gpr55 = advancing_named
        .iter()
        .filter(|r| {
            r["pharmacodynamic_targets"]["GPR55"]["median_nm"]
                .as_f64()
                .is_some_and(|v| v <= GATE2_MAX_TARGET_BINDING_NM)
        })
        .count();

    let paad_pathway = summarize_cohort_pathway_evidence("TCGA-PAAD", pathway_rows)?;
    let brca_pathway = summarize_cohort_pathway_evidence("TCGA-BRCA", pathway_rows)?;

    let mut paad_metrics = paad_pathway.as_object().unwrap().clone();
    paad_metrics.insert("gate1_4comp_no_safety".to_string(), b_val(paad, "gate1_score_4comp_no_safety"));
    paad_metrics.insert("gate1_5comp_with_safety".to_string(), b_val(paad, "gate1_score_5comp_with_safety"));
    paad_metrics.insert("regimen_ddi_compatibility".to_string(), paad["subscores"]["regimen_ddi_compatibility"].clone());
    paad_metrics.insert("bulk_tcga_rna_subscore".to_string(), paad["subscores"]["bulk_tcga_rna_expression"].clone());
    paad_metrics.insert("tcga_cnr2_p90_rsem".to_string(), paad["tcga_cnr2_p90_rsem"].clone());
    paad_metrics.insert("tcga_gpr55_med_rsem".to_string(), paad["tcga_gpr55_med_rsem"].clone());
    paad_metrics.insert("tcga_trpv2_med_rsem".to_string(), paad["tcga_trpv2_med_rsem"].clone());
    paad_metrics.insert("tcga_pparg_med_rsem".to_string(), paad["tcga_pparg_med_rsem"].clone());
    paad_metrics.insert("gate2_advancing_cb2_ligands".to_string(), json!(adv_cb2));
    paad_metrics.insert("gate2_advancing_gpr55_ligands".to_string(), json!(adv_gpr55));
    paad_metrics.insert(
        "oncology_regimen_notes".to_string(),
        json!("Gemcitabine monotherapy undergoes non-CYP CDA clearance; PD-1 ICI restricted to MSI-H/dMMR subset (primary DDI/ICI differentiator over TNBC); CYP3A4/ABCG2 caveat applies if combined with FOLFIRINOX irinotecan."),
    );

    let mut brca_metrics = brca_pathway.as_object().unwrap().clone();
    brca_metrics.insert("gate1_4comp_no_safety".to_string(), b_val(brca, "gate1_score_4comp_no_safety"));
    brca_metrics.insert("gate1_5comp_with_safety".to_string(), b_val(brca, "gate1_score_5comp_with_safety"));
    brca_metrics.insert("regimen_ddi_compatibility".to_string(), brca["subscores"]["regimen_ddi_compatibility"].clone());
    brca_metrics.insert("bulk_tcga_rna_subscore".to_string(), brca["subscores"]["bulk_tcga_rna_expression"].clone());
    brca_metrics.insert("tcga_cnr2_p90_rsem".to_string(), brca["tcga_cnr2_p90_rsem"].clone());
    brca_metrics.insert("tcga_gpr55_med_rsem".to_string(), brca["tcga_gpr55_med_rsem"].clone());
    brca_metrics.insert("tcga_trpv2_med_rsem".to_string(), brca["tcga_trpv2_med_rsem"].clone());
    brca_metrics.insert("tcga_pparg_med_rsem".to_string(), brca["tcga_pparg_med_rsem"].clone());
    brca_metrics.insert("gate2_advancing_cb2_ligands".to_string(), json!(adv_cb2));
    brca_metrics.insert("gate2_advancing_gpr55_ligands".to_string(), json!(adv_gpr55));
    brca_metrics.insert(
        "oncology_regimen_and_target_caveats".to_string(),
        json!("HER2+ subtype caveat only: PMID:25855725 reports endogenous HER2-CB2 pro-oncogenic crosstalk and heteromers in HER2+ BRCA (contrast with Caffarel 2010 PMID:20649976 showing THC/JWH-133 agonist inhibition in the same MMTV-neu model; does not apply cohort-wide to TNBC/ER+). Regimen caveat: higher 1L PD-L1+ TNBC pembrolizumab ICI blunting overlap (PMID:35383142, PMID:30670598, PMID:32872248) and paclitaxel/tamoxifen/everolimus CYP/P-gp DDI."),
    );

    let paad_val = Value::Object(paad_metrics);
    let brca_val = Value::Object(brca_metrics);
    let derived = derive_peripheral_decision(&paad_val, &brca_val)?;

    Ok(json!({
        "disposition": derived["disposition"],
        "candidates": ["TCGA-BRCA", "TCGA-PAAD"],
        "recommended_pick": derived["recommended_pick"],
        "alternate": derived["alternate"],
        "ddi_ici_differentiator_leader": derived["ddi_ici_differentiator_leader"],
        "gate1_4comp_and_invivo_rescue_leader": derived["gate1_4comp_and_invivo_rescue_leader"],
        "gate1_4comp_leader": derived["gate1_4comp_leader"],
        "gate1_5comp_leader": derived["gate1_5comp_leader"],
        "bulk_rna_leader": derived["bulk_rna_leader"],
        "in_vivo_rescue_leader": derived["in_vivo_rescue_leader"],
        "sensitivity_band_5comp_points": derived["sensitivity_band_5comp_points"],
        "cns_locked_indication": "TCGA-GBM",
        "quantitative_comparison": {
            "TCGA-PAAD": paad_val,
            "TCGA-BRCA": brca_val,
        },
        "recommendation_rationale": derived["recommendation_rationale"],
    }))
}

fn b_val(obj: &Value, key: &str) -> Value {
    obj.get(key).cloned().unwrap_or(Value::Null)
}

pub fn build_gate2_results(curated_dir: &Path, generated_utc: &str) -> Result<Value> {
    let lib_doc = read_json(&curated_dir.join("3a_compound_library.json"))?;
    let bio_doc = read_json(&curated_dir.join("3b_bioactivity_curated.json"))?;
    let series_doc = read_json(&curated_dir.join("3b_chembl_congeneric_series.json"))?;
    let admet_doc = read_json(&curated_dir.join("3c_admet_physchem.json"))?;
    let ranking_doc = read_json(&curated_dir.join("2e_gate1_ranking_table.json"))?;

    let mut admet_by_id: HashMap<&str, &Value> = HashMap::new();
    for a in admet_doc["named_compounds_admet"].as_array().unwrap() {
        admet_by_id.insert(a["id"].as_str().unwrap(), a);
    }
    let mut summary_by_id: HashMap<&str, &Value> = HashMap::new();
    for s in bio_doc["compound_target_summaries"].as_array().unwrap() {
        summary_by_id.insert(s["compound_id"].as_str().unwrap(), s);
    }

    let mut row_verdicts: BTreeMap<String, String> = BTreeMap::new();
    let mut passing_pd_compounds: HashMap<String, Vec<&Value>> = HashMap::new();
    for row in bio_doc["named_target_measurements"].as_array().unwrap() {
        if row["target_category"].as_str() != Some("pharmacodynamic")
            || !row["exact_measurement"].as_bool().unwrap_or(false)
        {
            continue;
        }
        let cid = row["compound_id"].as_str().unwrap();
        let pains = admet_by_id[cid]["pains_alerts"].as_u64().unwrap();
        let (verdict, _) = evaluate_gate2_row(
            row["assay_type"].as_str().unwrap(),
            row["value_nm"].as_f64().unwrap(),
            false,
            None,
            pains,
        );
        row_verdicts.insert(
            row["record_id"].as_str().unwrap().to_string(),
            verdict.to_string(),
        );
        if verdict == "pass" {
            passing_pd_compounds
                .entry(cid.to_string())
                .or_default()
                .push(row);
        }
    }

    let mut cellular_verdicts: Vec<Value> = Vec::new();
    let mut passing_cellular_compounds: HashMap<String, Vec<&Value>> = HashMap::new();
    for row in bio_doc["cellular_oncology_measurements"].as_array().unwrap() {
        let cid = row["compound_id"].as_str().unwrap();
        let pains = admet_by_id[cid]["pains_alerts"].as_u64().unwrap();
        let assay = row["assay_type"].as_str().unwrap();
        let val_nm = row["value_nm"].as_f64().unwrap();
        let rescue = row["antagonist_or_ko_verified"].as_bool().unwrap_or(false);
        let si = row["normal_cell_selectivity_index"].as_f64();
        let (verdict, reason) = evaluate_gate2_row(assay, val_nm, rescue, si, pains);
        row_verdicts.insert(
            row["record_id"].as_str().unwrap().to_string(),
            verdict.to_string(),
        );
        if verdict == "pass" {
            passing_cellular_compounds
                .entry(cid.to_string())
                .or_default()
                .push(row);
        }
        let mut c_out = Map::new();
        c_out.insert("record_id".to_string(), row["record_id"].clone());
        c_out.insert("compound_id".to_string(), row["compound_id"].clone());
        c_out.insert("compound_name".to_string(), row["compound_name"].clone());
        c_out.insert("tumor_cohort".to_string(), row["tumor_cohort"].clone());
        c_out.insert("cell_line".to_string(), row["cell_line"].clone());
        c_out.insert("assay_type".to_string(), row["assay_type"].clone());
        c_out.insert("value_nm".to_string(), row["value_nm"].clone());
        c_out.insert(
            "antagonist_or_ko_verified".to_string(),
            row["antagonist_or_ko_verified"].clone(),
        );
        c_out.insert(
            "normal_cell_selectivity_index".to_string(),
            row["normal_cell_selectivity_index"].clone(),
        );
        c_out.insert("verdict".to_string(), json!(verdict));
        c_out.insert(
            "is_lipophilic_artifact_band".to_string(),
            json!(assay == "IC50_cell" && val_nm > LIPOPHILIC_ARTIFACT_THRESHOLD_NM),
        );
        c_out.insert("reason".to_string(), json!(reason));
        let src_id = row["provenance"]["source_id"].as_str().unwrap();
        stamp_row_provenance(
            &mut c_out,
            src_id,
            row["evidence_tier"].as_str(),
            row["endpoint_class"].as_str(),
            LICENSE_LANE_PERMISSIVE,
        );
        cellular_verdicts.push(Value::Object(c_out));
    }

    let mut named_decisions: Vec<Value> = Vec::new();
    for comp in lib_doc["compounds"].as_array().unwrap() {
        let cid = comp["id"].as_str().unwrap();
        let admet = admet_by_id[cid];
        let summ = summary_by_id[cid];
        let best_target = summ["best_human_pd_target"].as_str();
        let best_nm = summ["best_human_pd_nm"].as_f64();
        let pains = admet["pains_alerts"].as_u64().unwrap();
        let has_pd_pass = passing_pd_compounds.contains_key(cid);
        let has_cell_pass = passing_cellular_compounds.contains_key(cid);

        let (verdict, rationale, track) = if pains > 0 {
            (
                "discard",
                format!("PAINS structural alerts present ({pains})"),
                "discarded",
            )
        } else if (has_pd_pass
            && best_target.is_some()
            && best_nm.is_some_and(|v| v <= GATE2_MAX_TARGET_BINDING_NM))
            || has_cell_pass
        {
            let (v, rat) = if REFERENCE_PROBE_IDS.contains(&cid) {
                (
                    "advance_reference_probe",
                    format!(
                        "Reference antagonist/inverse agonist {} strict direct potency {:.2} nM <= 1000 nM, PAINS-clean",
                        best_target.unwrap(),
                        best_nm.unwrap()
                    ),
                )
            } else if has_pd_pass {
                (
                    "advance",
                    format!(
                        "Human {} strict direct potency median {:.2} nM <= 1000 nM, PAINS-clean",
                        best_target.unwrap(),
                        best_nm.unwrap()
                    ),
                )
            } else {
                (
                    "advance",
                    "Cellular IC50 <= 5000 nM with antagonist/KO rescue and normal-cell SI > 3, PAINS-clean".to_string(),
                )
            };
            let trk = classify_track(
                cid,
                best_target,
                summ["cb2_over_cb1_selectivity"].as_f64(),
                admet["cns_mpo"].as_f64().unwrap(),
            );
            (v, rat, trk)
        } else {
            let non_panel = summ["pharmacodynamic_targets"].as_object().unwrap();
            let rat = if cid == "thca_a" {
                "No strict direct-affinity (Ki/Kd/EC50_receptor/IC50_enzyme) 17-panel target <= 1000 nM (functional IC50_receptor entries excluded from direct-target pass; CHEMBL4422692 CB1/CB2 flagged per PMID:28861508)".to_string()
            } else if let Some((first_k, first_v)) = non_panel.iter().next() {
                format!(
                    "No human 17-panel strict direct target <= 1000 nM (best curated target: {first_k} {:.1} nM > 1000 nM)",
                    first_v["median_nm"].as_f64().unwrap()
                )
            } else {
                "No curated human 17-panel strict direct target <= 1000 nM and no rescued cellular IC50 <= 5000 nM (SI > 3)".to_string()
            };
            ("discard", rat, "discarded")
        };

        let adme_map: BTreeMap<&str, &Value> = summ["adme_ddi_targets"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(k, v)| (k.as_str(), v))
            .collect();
        let adme_flags: Vec<String> = adme_map
            .iter()
            .map(|(sym, info)| format!("{sym} ({:.1} nM)", info["median_nm"].as_f64().unwrap()))
            .collect();

        let mut dec_row = Map::new();
        dec_row.insert("compound_id".to_string(), json!(cid));
        dec_row.insert("name".to_string(), comp["name"].clone());
        dec_row.insert("tier".to_string(), comp["tier"].clone());
        dec_row.insert("inchikey".to_string(), comp["inchikey"].clone());
        dec_row.insert("pubchem_cid".to_string(), comp["pubchem_cid"].clone());
        dec_row.insert("chembl_id".to_string(), comp["chembl_id"].clone());
        dec_row.insert("verdict".to_string(), json!(verdict));
        dec_row.insert("track".to_string(), json!(track));
        dec_row.insert("rationale".to_string(), json!(rationale));
        dec_row.insert(
            "best_human_pd_target".to_string(),
            summ["best_human_pd_target"].clone(),
        );
        dec_row.insert("best_human_pd_nm".to_string(), summ["best_human_pd_nm"].clone());
        dec_row.insert("cb2_median_nm".to_string(), summ["cb2_median_nm"].clone());
        dec_row.insert("cb1_median_nm".to_string(), summ["cb1_median_nm"].clone());
        dec_row.insert(
            "cb2_over_cb1_selectivity".to_string(),
            summ["cb2_over_cb1_selectivity"].clone(),
        );
        dec_row.insert("cns_mpo".to_string(), admet["cns_mpo"].clone());
        dec_row.insert("gbm_cns_mpo_pass".to_string(), admet["gbm_cns_mpo_pass"].clone());
        dec_row.insert("clogp".to_string(), admet["clogp"].clone());
        dec_row.insert(
            "ph74_formal_charge".to_string(),
            admet["ph74_formal_charge"].clone(),
        );
        dec_row.insert(
            "ph74_ionization_class".to_string(),
            admet["ph74_ionization_class"].clone(),
        );
        dec_row.insert("pains_alerts".to_string(), admet["pains_alerts"].clone());
        dec_row.insert("brenk_alerts".to_string(), admet["brenk_alerts"].clone());
        dec_row.insert("sa_score".to_string(), admet["sa_score"].clone());
        dec_row.insert("primary_cas".to_string(), admet["primary_cas"].clone());
        dec_row.insert(
            "has_pubchem_chemical_vendors".to_string(),
            admet["has_pubchem_chemical_vendors"].clone(),
        );
        dec_row.insert("adme_ddi_flags".to_string(), json!(adme_flags));
        dec_row.insert(
            "pharmacodynamic_targets".to_string(),
            summ["pharmacodynamic_targets"].clone(),
        );
        stamp_row_provenance(
            &mut dec_row,
            comp["provenance"]["source_id"].as_str().unwrap(),
            Some("in_vitro"),
            if verdict != "discard" {
                Some("antitumor")
            } else {
                None
            },
            LICENSE_LANE_PERMISSIVE,
        );
        named_decisions.push(Value::Object(dec_row));
    }

    let mut series_decisions: Vec<Value> = Vec::new();
    for s in admet_doc["top_cb2_series_admet"].as_array().unwrap() {
        let (verdict_raw, reason) = evaluate_gate2_row(
            "Ki",
            s["cnr2_ki_nm"].as_f64().unwrap(),
            false,
            None,
            s["pains_alerts"].as_u64().unwrap(),
        );
        let verdict = if verdict_raw == "pass" {
            "advance"
        } else {
            "discard"
        };
        let mut s_row = Map::new();
        s_row.insert(
            "molecule_chembl_id".to_string(),
            s["molecule_chembl_id"].clone(),
        );
        s_row.insert("inchikey".to_string(), s["inchikey"].clone());
        s_row.insert(
            "murcko_scaffold_smiles".to_string(),
            s["murcko_scaffold_smiles"].clone(),
        );
        s_row.insert("cnr2_ki_nm".to_string(), s["cnr2_ki_nm"].clone());
        s_row.insert("cnr1_ki_nm".to_string(), s["cnr1_ki_nm"].clone());
        s_row.insert(
            "cb2_over_cb1_selectivity".to_string(),
            s["cb2_over_cb1_selectivity"].clone(),
        );
        s_row.insert("cns_mpo".to_string(), s["cns_mpo"].clone());
        s_row.insert("gbm_cns_mpo_pass".to_string(), s["gbm_cns_mpo_pass"].clone());
        s_row.insert("clogp".to_string(), s["clogp"].clone());
        s_row.insert("pains_alerts".to_string(), s["pains_alerts"].clone());
        s_row.insert("pains_alert_names".to_string(), s["pains_alert_names"].clone());
        s_row.insert("sa_score".to_string(), s["sa_score"].clone());
        s_row.insert("verdict".to_string(), json!(verdict));
        s_row.insert("rationale".to_string(), json!(reason));
        let src = format!("{}|CNR2_KI", s["molecule_chembl_id"].as_str().unwrap());
        stamp_row_provenance(
            &mut s_row,
            &src,
            Some("in_vitro"),
            None,
            LICENSE_LANE_PERMISSIVE,
        );
        series_decisions.push(Value::Object(s_row));
    }

    let peripheral_comparison =
        build_peripheral_comparison(&ranking_doc, &bio_doc, &named_decisions)?;

    let raw_cellular = bio_doc["cellular_oncology_measurements"].as_array().unwrap();
    let rescue_count = raw_cellular
        .iter()
        .filter(|r| r["antagonist_or_ko_verified"].as_bool().unwrap_or(false))
        .count();
    let rescue_si_count = raw_cellular
        .iter()
        .filter(|r| {
            r["antagonist_or_ko_verified"].as_bool().unwrap_or(false)
                && r["normal_cell_selectivity_index"]
                    .as_f64()
                    .is_some_and(|v| v > GATE2_MIN_NORMAL_CELL_SELECTIVITY_INDEX)
        })
        .count();
    let cell_pass_count = cellular_verdicts
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("pass"))
        .count();

    let adv_leads = named_decisions
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("advance"))
        .count();
    let adv_probes = named_decisions
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("advance_reference_probe"))
        .count();
    let disc_named = named_decisions
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("discard"))
        .count();
    let adv_series: Vec<&Value> = series_decisions
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("advance"))
        .collect();
    let disc_series = series_decisions
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("discard"))
        .count();

    Ok(json!({
        "schema_version": "1.3",
        "generated_utc": generated_utc,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "thresholds": {
            "max_target_binding_nm": GATE2_MAX_TARGET_BINDING_NM,
            "max_cellular_ic50_nm": GATE2_MAX_CELLULAR_IC50_NM,
            "min_normal_cell_selectivity_index": GATE2_MIN_NORMAL_CELL_SELECTIVITY_INDEX,
            "max_pains_alerts": 0,
            "lipophilic_artifact_band_nm": LIPOPHILIC_ARTIFACT_THRESHOLD_NM,
        },
        "summary": {
            "named_total": named_decisions.len(),
            "named_advance_leads": adv_leads,
            "named_advance_reference_probes": adv_probes,
            "named_discard": disc_named,
            "cellular_records_total": cellular_verdicts.len(),
            "cellular_records_pass": cell_pass_count,
            "cellular_records_reject": cellular_verdicts.len() - cell_pass_count,
            "top50_cb2_series_advance": adv_series.len(),
            "top50_cb2_series_discard_pains": disc_series,
            "top50_cb2_series_advance_cns_mpo_ge_4": adv_series.iter().filter(|s| s["gbm_cns_mpo_pass"].as_bool().unwrap_or(false)).count(),
            "congeneric_series_total_paired_cb2_cb1": series_doc["paired_cb2_cb1_compound_count"],
            "congeneric_series_cb2_selective_scaffolds": series_doc["top_cb2_selective_scaffolds"].as_array().map(|a| a.len()).unwrap_or(0),
        },
        "cellular_rescue_si_evidence": {
            "curated_cell_line_ic50_records": cellular_verdicts.len(),
            "records_with_antagonist_or_ko_rescue": rescue_count,
            "records_with_rescue_and_si_gt_3": rescue_si_count,
            "records_passing_cellular_branch": cell_pass_count,
            "branch_b_exercised": rescue_si_count > 0,
            "advanceable_shortlist_basis": if cell_pass_count > 0 { "receptor_potency_and_cellular" } else { "receptor_potency_only" },
        },
        "peripheral_indication_comparison": peripheral_comparison,
        "named_compound_decisions": named_decisions,
        "cellular_artifact_and_rescue_decisions": cellular_verdicts,
        "top_cb2_series_decisions": series_decisions,
        "row_verdicts": row_verdicts,
    }))
}

fn read_json(path: &Path) -> Result<Value> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("failed to parse {}", path.display()))
}

pub fn verify_row_list_permissive(rows: &[Value], label: &str) -> Result<()> {
    if rows.is_empty() {
        bail!("Expected non-empty curated rows for {label}");
    }
    for (idx, row) in rows.iter().enumerate() {
        let obj = row
            .as_object()
            .with_context(|| format!("{label}[{idx}] must be JSON object"))?;
        let lane = obj.get("license_lane").and_then(|v| v.as_str());
        if lane != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("{label}[{idx}] license_lane={lane:?} != {LICENSE_LANE_PERMISSIVE:?}");
        }
        let expected = canonical_row_sha256(obj);
        let actual = obj.get("provenance_sha256").and_then(|v| v.as_str());
        if actual != Some(expected.as_str()) {
            bail!("{label}[{idx}] provenance_sha256 mismatch: {actual:?} != {expected}");
        }
    }
    Ok(())
}

pub fn verify_phase3_provenance_and_manifest(
    repo_root: &Path,
    curated_dir: &Path,
) -> Result<(Value, BTreeMap<String, Value>)> {
    let progress = read_json(&curated_dir.join("PROGRESS.json"))?;
    if progress["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("PROGRESS.json license_lane must be permissive_core");
    }

    let manifest_lines = fs::read_to_string(curated_dir.join("MANIFEST.sha256"))?;
    let mut manifest_map: BTreeMap<String, String> = BTreeMap::new();
    for line in manifest_lines.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let digest = parts.next().context("malformed MANIFEST.sha256 line")?;
        let name = parts.next().context("missing filename in MANIFEST.sha256")?;
        let target = curated_dir.join(name);
        if !target.exists() {
            bail!("MANIFEST.sha256 points to missing file: {name}");
        }
        let actual = sha256_file(&target)?;
        if actual != digest {
            bail!("MANIFEST.sha256 mismatch for {name}: {actual} != {digest}");
        }
        manifest_map.insert(name.to_string(), digest.to_string());
    }

    let mut expected_names = BTreeSet::new();
    for entry in fs::read_dir(curated_dir)? {
        let p = entry?.path();
        if p.is_file()
            && let Some(name) = p.file_name().and_then(|s| s.to_str())
            && name != "MANIFEST.sha256"
        {
            expected_names.insert(name.to_string());
        }
    }
    let manifest_keys: BTreeSet<String> = manifest_map.keys().cloned().collect();
    if manifest_keys != expected_names {
        bail!("MANIFEST.sha256 does not cover all data/curated files");
    }

    for step_name in EXPECTED_PHASE3_STEPS {
        let step = progress["steps"]
            .get(*step_name)
            .with_context(|| format!("Phase 3 step {step_name} missing"))?;
        if step["status"].as_str() != Some("done") {
            bail!("Phase 3 step {step_name} is not done");
        }
        let outputs = step["outputs"]
            .as_array()
            .filter(|a| !a.is_empty())
            .with_context(|| format!("Phase 3 step {step_name} has empty outputs"))?;
        for out in outputs {
            let rel = out["path"].as_str().context("missing output path")?;
            let full = repo_root.join(rel);
            if !full.exists() {
                bail!("Missing step output {rel}");
            }
            let expected_sha = out["sha256"].as_str().context("missing output sha256")?;
            if sha256_file(&full)? != expected_sha {
                bail!("PROGRESS.json hash mismatch for {rel}");
            }
        }
    }

    let files = [
        "3a_compound_library.json",
        "3a_target_pocket_context.json",
        "3b_bioactivity_curated.json",
        "3b_chembl_congeneric_series.json",
        "3c_admet_physchem.json",
        "3d_synthesis_precedents.json",
        "3e_msms_chemotyping.json",
        "3f_gate2_filter_results.json",
        "3g_citation_audit_summary.json",
    ];
    let mut loaded = BTreeMap::new();
    for fn_name in files {
        let obj = read_json(&curated_dir.join(fn_name))?;
        if obj["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
            bail!("{fn_name} license_lane must be {LICENSE_LANE_PERMISSIVE}");
        }
        loaded.insert(fn_name.to_string(), obj);
    }

    verify_row_list_permissive(
        loaded["3a_compound_library.json"]["compounds"].as_array().unwrap(),
        "3a.compounds",
    )?;
    verify_row_list_permissive(
        loaded["3a_target_pocket_context.json"]["targets"].as_array().unwrap(),
        "3a.targets",
    )?;
    verify_row_list_permissive(
        loaded["3b_bioactivity_curated.json"]["compound_target_summaries"].as_array().unwrap(),
        "3b.summaries",
    )?;
    verify_row_list_permissive(
        loaded["3b_bioactivity_curated.json"]["named_target_measurements"].as_array().unwrap(),
        "3b.named_measurements",
    )?;
    verify_row_list_permissive(
        loaded["3b_bioactivity_curated.json"]["cellular_oncology_measurements"].as_array().unwrap(),
        "3b.cellular",
    )?;
    verify_row_list_permissive(
        loaded["3b_bioactivity_curated.json"]["preclinical_pathway_evidence"].as_array().unwrap(),
        "3b.pathway",
    )?;
    verify_row_list_permissive(
        loaded["3c_admet_physchem.json"]["named_compounds_admet"].as_array().unwrap(),
        "3c.named",
    )?;
    verify_row_list_permissive(
        loaded["3c_admet_physchem.json"]["top_cb2_series_admet"].as_array().unwrap(),
        "3c.series",
    )?;
    verify_row_list_permissive(
        loaded["3d_synthesis_precedents.json"]["decarboxylation_routes"].as_array().unwrap(),
        "3d.decarb",
    )?;
    verify_row_list_permissive(
        loaded["3d_synthesis_precedents.json"]["synthesis_precedents"].as_array().unwrap(),
        "3d.precedents",
    )?;
    verify_row_list_permissive(
        loaded["3f_gate2_filter_results.json"]["named_compound_decisions"].as_array().unwrap(),
        "3f.named",
    )?;
    verify_row_list_permissive(
        loaded["3f_gate2_filter_results.json"]["cellular_artifact_and_rescue_decisions"].as_array().unwrap(),
        "3f.cellular",
    )?;
    verify_row_list_permissive(
        loaded["3f_gate2_filter_results.json"]["top_cb2_series_decisions"].as_array().unwrap(),
        "3f.series",
    )?;
    verify_row_list_permissive(
        loaded["3g_citation_audit_summary.json"]["references"].as_array().unwrap(),
        "3g.refs",
    )?;
    verify_row_list_permissive(
        loaded["3g_citation_audit_summary.json"]["fact_check_summary_rows"].as_array().unwrap(),
        "3g.claims",
    )?;

    let pq_rel = loaded["3b_chembl_congeneric_series.json"]["parquet_file"]
        .as_str()
        .context("missing parquet_file")?;
    let parquet_path = repo_root.join(pq_rel);
    let parquet_bytes = fs::read(&parquet_path)?;
    if parquet_bytes.len() < 16
        || &parquet_bytes[..4] != b"PAR1"
        || &parquet_bytes[parquet_bytes.len() - 4..] != b"PAR1"
    {
        bail!("Invalid Parquet header/footer on {}", parquet_path.display());
    }

    Ok((progress, loaded))
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut sorted = vals.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
    }
}

pub fn verify_scientific_controls_and_rules(loaded: &BTreeMap<String, Value>) -> Result<()> {
    let d3a = &loaded["3a_compound_library.json"];
    let compounds = d3a["compounds"].as_array().unwrap();
    if d3a["compound_count"].as_u64() != Some(compounds.len() as u64) || compounds.is_empty() {
        bail!("Compound count mismatch in 3a_compound_library.json");
    }
    let by_id: HashMap<&str, &Value> = compounds
        .iter()
        .map(|c| (c["id"].as_str().unwrap(), c))
        .collect();
    if by_id["d9_thc"]["inchikey"] == by_id["d8_thc"]["inchikey"] {
        bail!("Δ9-THC and Δ8-THC must have distinct InChIKeys");
    }
    if by_id["d9_thc"]["molecular_formula"].as_str() != Some("C21H30O2")
        || by_id["d8_thc"]["molecular_formula"].as_str() != Some("C21H30O2")
    {
        bail!("Δ9-THC and Δ8-THC must both have formula C21H30O2");
    }
    let sc = &d3a["stereochemical_controls"];
    if !sc["delta9_vs_delta8_distinct_inchikey"]["passed"]
        .as_bool()
        .unwrap_or(false)
    {
        bail!("Δ9 vs Δ8 stereochemical control failed");
    }
    if !sc["enantiomer_stereo_block_distinct"]["passed"]
        .as_bool()
        .unwrap_or(false)
    {
        bail!("Enantiomer stereo block control failed");
    }
    if sc["enantiomer_stereo_block_distinct"]["natural_minus_d9_thc"]
        == sc["enantiomer_stereo_block_distinct"]["synthetic_plus_d9_thc"]
    {
        bail!("Enantiomers must have distinct InChIKeys");
    }
    if !sc["acid_neutral_decarboxylation_deltas_da"]["passed"]
        .as_bool()
        .unwrap_or(false)
    {
        bail!("Acid/neutral CO2 mass delta control failed");
    }

    let d3b = &loaded["3b_bioactivity_curated.json"];
    let thca_contaminated: Vec<&Value> = d3b["named_target_measurements"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|m| {
            m["compound_id"].as_str() == Some("thca_a")
                && matches!(m["target_symbol"].as_str(), Some("CNR1" | "CNR2"))
                && m.get("document_chembl_id").and_then(|v| v.as_str()) == Some("CHEMBL4422692")
        })
        .collect();
    if thca_contaminated.is_empty() {
        bail!("Expected flagged CHEMBL4422692 THCA-A CB1/CB2 rows for audit transparency");
    }
    for row in thca_contaminated {
        if row.get("exact_measurement").and_then(|v| v.as_bool()) != Some(false) {
            bail!("THCA-A CHEMBL4422692 row must set exact_measurement=False");
        }
        let flag = row
            .get("artifact_or_caveat_flag")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_lowercase();
        if !flag.contains("contamination") {
            bail!("THCA-A CHEMBL4422692 row must carry contamination artifact flag");
        }
    }

    for row in d3b["cellular_oncology_measurements"].as_array().unwrap() {
        if row["assay_type"].as_str() != Some("IC50_cell") {
            bail!(
                "Cellular table must contain only IC50_cell assays, found {:?} in {:?}",
                row["assay_type"],
                row["record_id"]
            );
        }
    }

    let pathway_by_id: HashMap<&str, &Value> = d3b["preclinical_pathway_evidence"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| (r["record_id"].as_str().unwrap(), r))
        .collect();
    for invitro_id in [
        "paad_carracedo_2006_invitro_rescue",
        "paad_karelia_2024_invitro_screen",
        "brca_tomko_2019_gpr55_gpr18",
    ] {
        if pathway_by_id[invitro_id]["evidence_tier"].as_str() != Some("in_vitro") {
            bail!("{invitro_id} must carry evidence_tier='in_vitro'");
        }
    }
    let carracedo = pathway_by_id["paad_carracedo_2006_invitro_rescue"];
    if carracedo.get("fulltext_verified").and_then(|v| v.as_bool()) != Some(true) {
        bail!("Carracedo 2006 in-vivo rescue negative claim requires full-text verification");
    }
    let notes = carracedo["provenance"]["notes"].as_str().unwrap_or("");
    if !notes.contains("neither animal arm included SR144528 or CB2-KO rescue") {
        bail!("Carracedo 2006 full-text provenance note is missing");
    }
    if pathway_by_id["paad_karelia_2024_invitro_screen"]["library_compound_matched"]
        .as_bool()
        != Some(false)
    {
        bail!("Karelia 2024 (±)5-epi-CP55,940 must not be marked as a library compound");
    }
    if pathway_by_id["paad_ferro_2018_gpr55_lof"]["mechanism_direction"].as_str()
        != Some("loss_of_function_inhibition")
    {
        bail!("Ferro 2018 GPR55 must be tagged as loss_of_function_inhibition");
    }
    let perez = pathway_by_id["brca_perez_gomez_2015_her2_caveat"];
    if perez["endpoint_class"].as_str() != Some("pro_oncogenic_caveat") {
        bail!("Perez-Gomez 2015 is a pro-oncogenic caveat, not antitumor efficacy");
    }
    if perez["include_in_antitumor_pathway_counts"].as_bool() != Some(false) {
        bail!("Perez-Gomez 2015 must be excluded from antitumor pathway counts");
    }
    if perez["antitumor_efficacy_evidence"].as_bool() != Some(false) {
        bail!("Perez-Gomez 2015 must not be marked as antitumor efficacy evidence");
    }

    let d3c = &loaded["3c_admet_physchem.json"];
    let c3 = &d3c["controls"];
    if !c3["ph74_acids_anionic_minus1"]["passed"].as_bool().unwrap_or(false)
        || !c3["ph74_neutral_phytocannabinoids_zero"]["passed"]
            .as_bool()
            .unwrap_or(false)
    {
        bail!("pH 7.4 ionization controls failed");
    }
    let pains_ctrl = &c3["pains_positive_vs_negative_control"];
    if !pains_ctrl["passed"].as_bool().unwrap_or(false)
        || pains_ctrl["positive_control_pains_alerts"].as_u64().unwrap_or(0) < 1
    {
        bail!("Rhodanine PAINS positive control failed");
    }

    let d3d = &loaded["3d_synthesis_precedents.json"];
    if d3d["summary"]["decarboxylation_routes_conserved"].as_u64()
        != Some(d3d["decarboxylation_routes"].as_array().unwrap().len() as u64)
    {
        bail!("All decarboxylation routes must pass atom-conservation");
    }

    let d3e = &loaded["3e_msms_chemotyping.json"];
    if d3e["status"].as_str() != Some("skipped_no_spectra_provided")
        || d3e["spectra_files_detected"].as_u64() != Some(0)
    {
        bail!("3e_msms_chemotyping must cleanly record skipped_no_spectra_provided when 0 spectra");
    }

    let admet_by_id: HashMap<&str, &Value> = d3c["named_compounds_admet"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| (a["id"].as_str().unwrap(), a))
        .collect();
    let target_syms: HashSet<&str> = loaded["3a_target_pocket_context.json"]["targets"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| t["symbol"].as_str().unwrap())
        .collect();
    let d3f = &loaded["3f_gate2_filter_results.json"];

    let mut strict_pd_vals: HashMap<(String, String), Vec<f64>> = HashMap::new();
    let mut passing_pd_cids: HashSet<String> = HashSet::new();
    for row in d3b["named_target_measurements"].as_array().unwrap() {
        if row["target_category"].as_str() != Some("pharmacodynamic")
            || !row["exact_measurement"].as_bool().unwrap_or(false)
        {
            continue;
        }
        let cid = row["compound_id"].as_str().unwrap();
        let pains = admet_by_id[cid]["pains_alerts"].as_u64().unwrap();
        let assay = row["assay_type"].as_str().unwrap();
        let val_nm = row["value_nm"].as_f64().unwrap();
        let (expected_v, _) = evaluate_gate2_row(assay, val_nm, false, None, pains);
        let rec_id = row["record_id"].as_str().unwrap();
        if d3f["row_verdicts"][rec_id].as_str() != Some(expected_v) {
            bail!("Row verdict mismatch for {rec_id}");
        }
        if expected_v == "pass" {
            passing_pd_cids.insert(cid.to_string());
        }
        if is_direct_target_assay(assay) {
            strict_pd_vals
                .entry((cid.to_string(), row["target_symbol"].as_str().unwrap().to_string()))
                .or_default()
                .push(val_nm);
        }
    }

    let mut passing_cell_cids: HashSet<String> = HashSet::new();
    let cell_by_id: HashMap<&str, &Value> = d3f["cellular_artifact_and_rescue_decisions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| (c["record_id"].as_str().unwrap(), c))
        .collect();
    for row in d3b["cellular_oncology_measurements"].as_array().unwrap() {
        let cid = row["compound_id"].as_str().unwrap();
        let pains = admet_by_id[cid]["pains_alerts"].as_u64().unwrap();
        let assay = row["assay_type"].as_str().unwrap();
        let val_nm = row["value_nm"].as_f64().unwrap();
        let rescue = row["antagonist_or_ko_verified"].as_bool().unwrap_or(false);
        let si = row["normal_cell_selectivity_index"].as_f64();
        let (expected_v, _) = evaluate_gate2_row(assay, val_nm, rescue, si, pains);
        let rec_id = row["record_id"].as_str().unwrap();
        if val_nm > LIPOPHILIC_ARTIFACT_THRESHOLD_NM && expected_v != "reject" {
            bail!("High-dose >10 uM assay must be rejected: {rec_id}");
        }
        if d3f["row_verdicts"][rec_id].as_str() != Some(expected_v) {
            bail!("Cellular row verdict mismatch for {rec_id}");
        }
        if cell_by_id[rec_id]["verdict"].as_str() != Some(expected_v) {
            bail!("Cellular decision object mismatch for {rec_id}");
        }
        if expected_v == "pass" {
            passing_cell_cids.insert(cid.to_string());
        }
    }

    let mut recomputed_named: HashMap<String, &'static str> = HashMap::new();
    for comp in compounds {
        let cid = comp["id"].as_str().unwrap();
        let pains = admet_by_id[cid]["pains_alerts"].as_u64().unwrap();
        let best_nm = strict_pd_vals
            .iter()
            .filter(|((ci, t), _)| ci == cid && target_syms.contains(t.as_str()))
            .map(|(_, vals)| median_f64(vals))
            .min_by(|a, b| a.total_cmp(b));
        let v = if pains > 0 {
            "discard"
        } else if (passing_pd_cids.contains(cid)
            && best_nm.is_some_and(|x| x <= GATE2_MAX_TARGET_BINDING_NM))
            || passing_cell_cids.contains(cid)
        {
            if REFERENCE_PROBE_IDS.contains(&cid) {
                "advance_reference_probe"
            } else {
                "advance"
            }
        } else {
            "discard"
        };
        recomputed_named.insert(cid.to_string(), v);
    }

    for dec in d3f["named_compound_decisions"].as_array().unwrap() {
        let cid = dec["compound_id"].as_str().unwrap();
        let verdict = dec["verdict"].as_str().unwrap();
        if verdict != recomputed_named[cid] {
            bail!("Named verdict mismatch for {cid}: {verdict} != {}", recomputed_named[cid]);
        }
        if verdict != "discard" && dec["pains_alerts"].as_u64().unwrap() > 0 {
            bail!("Advancing compound {cid} violates PAINS == 0 rule");
        }
    }

    let series_by_id: HashMap<&str, &Value> = d3f["top_cb2_series_decisions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| (s["molecule_chembl_id"].as_str().unwrap(), s))
        .collect();
    for s in d3c["top_cb2_series_admet"].as_array().unwrap() {
        let (raw_v, _) = evaluate_gate2_row(
            "Ki",
            s["cnr2_ki_nm"].as_f64().unwrap(),
            false,
            None,
            s["pains_alerts"].as_u64().unwrap(),
        );
        let expected_sv = if raw_v == "pass" { "advance" } else { "discard" };
        let mid = s["molecule_chembl_id"].as_str().unwrap();
        if series_by_id[mid]["verdict"].as_str() != Some(expected_sv) {
            bail!("Series verdict mismatch for {mid}");
        }
    }

    let named_decs = d3f["named_compound_decisions"].as_array().unwrap();
    let cell_decs = d3f["cellular_artifact_and_rescue_decisions"].as_array().unwrap();
    let series_decs = d3f["top_cb2_series_decisions"].as_array().unwrap();
    let expected_summary = json!({
        "named_total": named_decs.len(),
        "named_advance_leads": named_decs.iter().filter(|r| r["verdict"].as_str() == Some("advance")).count(),
        "named_advance_reference_probes": named_decs.iter().filter(|r| r["verdict"].as_str() == Some("advance_reference_probe")).count(),
        "named_discard": named_decs.iter().filter(|r| r["verdict"].as_str() == Some("discard")).count(),
        "cellular_records_total": cell_decs.len(),
        "cellular_records_pass": cell_decs.iter().filter(|c| c["verdict"].as_str() == Some("pass")).count(),
        "cellular_records_reject": cell_decs.iter().filter(|c| c["verdict"].as_str() == Some("reject")).count(),
        "top50_cb2_series_advance": series_decs.iter().filter(|s| s["verdict"].as_str() == Some("advance")).count(),
        "top50_cb2_series_discard_pains": series_decs.iter().filter(|s| s["verdict"].as_str() == Some("discard")).count(),
        "top50_cb2_series_advance_cns_mpo_ge_4": series_decs.iter().filter(|s| s["verdict"].as_str() == Some("advance") && s["gbm_cns_mpo_pass"].as_bool().unwrap_or(false)).count(),
        "congeneric_series_total_paired_cb2_cb1": loaded["3b_chembl_congeneric_series.json"]["paired_cb2_cb1_compound_count"],
        "congeneric_series_cb2_selective_scaffolds": loaded["3b_chembl_congeneric_series.json"]["top_cb2_selective_scaffolds"].as_array().unwrap().len(),
    });
    if d3f["summary"] != expected_summary {
        bail!("Summary mismatch: {} != {expected_summary}", d3f["summary"]);
    }

    let cellular_evidence = d3f
        .get("cellular_rescue_si_evidence")
        .filter(|v| v.is_object())
        .context("3f missing cellular_rescue_si_evidence")?;
    let raw_cellular = d3b["cellular_oncology_measurements"].as_array().unwrap();
    let expected_rescue = raw_cellular
        .iter()
        .filter(|row| row["antagonist_or_ko_verified"].as_bool().unwrap_or(false))
        .count();
    let expected_rescue_si = raw_cellular
        .iter()
        .filter(|row| {
            row["antagonist_or_ko_verified"].as_bool().unwrap_or(false)
                && row["normal_cell_selectivity_index"]
                    .as_f64()
                    .is_some_and(|v| v > GATE2_MIN_NORMAL_CELL_SELECTIVITY_INDEX)
        })
        .count();
    if cellular_evidence["records_with_antagonist_or_ko_rescue"].as_u64()
        != Some(expected_rescue as u64)
    {
        bail!("Cellular rescue-count evidence does not match 3b");
    }
    if cellular_evidence["records_with_rescue_and_si_gt_3"].as_u64()
        != Some(expected_rescue_si as u64)
    {
        bail!("Cellular rescue+SI evidence does not match 3b");
    }
    if expected_rescue_si == 0 {
        if cellular_evidence["branch_b_exercised"].as_bool() != Some(false) {
            bail!("Gate 2 branch (b) must be marked unexercised when no rescue+SI row exists");
        }
        if cellular_evidence["advanceable_shortlist_basis"].as_str() != Some("receptor_potency_only")
        {
            bail!("Advanceable shortlist must be receptor-potency only when branch (b) is empty");
        }
    }

    Ok(())
}

pub fn independently_derive_peripheral_decision(
    paad_metrics: &Value,
    brca_metrics: &Value,
) -> Result<Value> {
    let paad_4c = paad_metrics["gate1_4comp_no_safety"].as_f64().unwrap();
    let brca_4c = brca_metrics["gate1_4comp_no_safety"].as_f64().unwrap();
    let paad_5c = paad_metrics["gate1_5comp_with_safety"].as_f64().unwrap();
    let brca_5c = brca_metrics["gate1_5comp_with_safety"].as_f64().unwrap();
    let paad_ddi = paad_metrics["regimen_ddi_compatibility"].as_f64().unwrap();
    let brca_ddi = brca_metrics["regimen_ddi_compatibility"].as_f64().unwrap();
    let paad_rna = paad_metrics["bulk_tcga_rna_subscore"].as_f64().unwrap();
    let brca_rna = brca_metrics["bulk_tcga_rna_subscore"].as_f64().unwrap();
    let paad_rescue = paad_metrics["in_vivo_antagonist_rescue_library_count"]
        .as_u64()
        .unwrap();
    let brca_rescue = brca_metrics["in_vivo_antagonist_rescue_library_count"]
        .as_u64()
        .unwrap();
    let diff_5c = paad_5c - brca_5c;

    let paad_dominant = ((paad_4c > brca_4c && paad_5c > brca_5c)
        || diff_5c > SENSITIVITY_BAND_5COMP_POINTS)
        && paad_ddi >= brca_ddi
        && paad_rescue >= brca_rescue;
    let brca_dominant = ((brca_4c > paad_4c && brca_5c > paad_5c)
        || (-diff_5c) > SENSITIVITY_BAND_5COMP_POINTS)
        && brca_ddi >= paad_ddi
        && brca_rescue >= paad_rescue;

    let (disposition, recommended_pick, alternate) = if paad_dominant {
        (
            "recommended_pending_maintainer_approval",
            Some("TCGA-PAAD"),
            Some("TCGA-BRCA"),
        )
    } else if brca_dominant {
        (
            "recommended_pending_maintainer_approval",
            Some("TCGA-BRCA"),
            Some("TCGA-PAAD"),
        )
    } else {
        (RULE_WITHIN_BAND_DISPOSITION, None, None)
    };

    Ok(json!({
        "disposition": disposition,
        "recommended_pick": recommended_pick,
        "alternate": alternate,
        "ddi_ici_differentiator_leader": metric_leader(paad_ddi, brca_ddi),
        "gate1_4comp_and_invivo_rescue_leader": metric_leader(paad_4c, brca_4c),
        "gate1_4comp_leader": metric_leader(paad_4c, brca_4c),
        "gate1_5comp_leader": metric_leader(paad_5c, brca_5c),
        "bulk_rna_leader": metric_leader(paad_rna, brca_rna),
        "in_vivo_rescue_leader": metric_leader(paad_rescue as f64, brca_rescue as f64),
        "sensitivity_band_5comp_points": SENSITIVITY_BAND_5COMP_POINTS,
    }))
}

fn expected_leader_phrase(label: &str, leader: Option<&str>, tied_text: Option<&str>) -> String {
    match leader {
        Some(l) => format!("{l} leads {label}"),
        None => tied_text
            .map(str::to_string)
            .unwrap_or_else(|| format!("{label} is tied")),
    }
}

pub fn verify_recommendation_rationale(
    paad_metrics: &Value,
    brca_metrics: &Value,
    rationale: &str,
) -> Result<()> {
    let derived = independently_derive_peripheral_decision(paad_metrics, brca_metrics)?;
    let checks = [
        (
            "Gate 1 5-component safety-adjusted score",
            derived["gate1_5comp_leader"].as_str(),
            None,
        ),
        (
            "Gate 1 4-component score",
            derived["gate1_4comp_leader"].as_str(),
            None,
        ),
        (
            "regimen DDI/ICI compatibility",
            derived["ddi_ici_differentiator_leader"].as_str(),
            None,
        ),
        (
            "bulk TCGA target RNA subscore",
            derived["bulk_rna_leader"].as_str(),
            None,
        ),
        (
            "in-vivo antagonist-rescued library studies",
            derived["in_vivo_rescue_leader"].as_str(),
            Some("in-vivo antagonist-rescued library studies are tied"),
        ),
    ];
    for (label, leader, tied_text) in checks {
        let expected = expected_leader_phrase(label, leader, tied_text);
        if !rationale.contains(&expected) {
            bail!("Recommendation rationale has wrong direction: missing {expected:?}");
        }
        let other = match leader {
            Some("TCGA-PAAD") => Some("TCGA-BRCA"),
            Some("TCGA-BRCA") => Some("TCGA-PAAD"),
            _ => None,
        };
        if let Some(o) = other
            && rationale.contains(&format!("{o} leads {label}"))
        {
            bail!("Recommendation rationale has contradictory direction for {label}");
        }
    }
    if rationale.contains("TCGA-PAAD leads on the real regimen DDI/ICI differentiator") {
        bail!("Recommendation rationale retains fixed PAAD-leading prose");
    }
    for value in [
        paad_metrics["gate1_4comp_no_safety"].as_f64().unwrap(),
        brca_metrics["gate1_4comp_no_safety"].as_f64().unwrap(),
        paad_metrics["gate1_5comp_with_safety"].as_f64().unwrap(),
        brca_metrics["gate1_5comp_with_safety"].as_f64().unwrap(),
    ] {
        let token = format!("{value:.2}");
        if !rationale.contains(&token) {
            bail!("Recommendation rationale missing numeric value {token}");
        }
    }
    Ok(())
}

pub fn verify_gate2_decision_record(
    progress: &Value,
    d3b: &Value,
    d3f: &Value,
    d3g: &Value,
    gate2_md: &str,
    dossier_md: &str,
) -> Result<()> {
    let g2 = progress["gates"]
        .get("gate2")
        .filter(|v| v.is_object())
        .context("Missing gates.gate2 in data/curated/PROGRESS.json")?;
    if g2["gate_id"].as_str() != Some("gate2")
        || g2["status"].as_str() != Some(GATE2_PASSED_WITHIN_BAND)
    {
        bail!("Unexpected gate2 status: {}", g2["status"]);
    }
    let decision_utc = g2["decision_utc"]
        .as_str()
        .filter(|s| !s.trim().is_empty())
        .context("Gate 2 decision_utc must be set")?;
    let decided_by = g2["decided_by"]
        .as_str()
        .filter(|s| !s.trim().is_empty())
        .context("Gate 2 decided_by must be a non-empty maintainer identity")?;
    let expected_cns = json!({
        "gdc_project": "TCGA-GBM",
        "lock": "hard",
        "status": "locked",
        "carried_from": "gate1",
    });
    if g2["cns_lock"] != expected_cns {
        bail!("Unexpected CNS lock in gates.gate2: {}", g2["cns_lock"]);
    }

    let periph = &g2["peripheral"];
    if periph["lock"].as_str() != Some(PERIPHERAL_UNLOCKED_BY_MAINTAINER) {
        bail!("Unexpected peripheral lock: {}", periph["lock"]);
    }
    if periph["disposition"].as_str() != Some(PERIPHERAL_NO_LOCK_CARRIED_JOINTLY) {
        bail!("Unexpected peripheral disposition: {}", periph["disposition"]);
    }
    if !periph["recommended_pick"].is_null() {
        bail!("recommended_pick must remain null; no peripheral cohort is locked");
    }
    if periph["carried_to"].as_str() != Some(PERIPHERAL_CARRIED_TO) {
        bail!("Unexpected peripheral carried_to: {}", periph["carried_to"]);
    }
    if periph["carried_candidates"] != json!(PERIPHERAL_CARRIED_CANDIDATES) {
        bail!("Unexpected carried_candidates: {}", periph["carried_candidates"]);
    }
    if periph["carried_candidates"] != periph["candidates"] {
        bail!("carried_candidates must equal both peripheral candidates");
    }

    let q_3f = &d3f["peripheral_indication_comparison"]["quantitative_comparison"];
    let pathway_rows = d3b["preclinical_pathway_evidence"].as_array().unwrap();
    let recomputed_paad_pw = summarize_cohort_pathway_evidence("TCGA-PAAD", pathway_rows)?;
    let recomputed_brca_pw = summarize_cohort_pathway_evidence("TCGA-BRCA", pathway_rows)?;
    if q_3f["TCGA-PAAD"]["in_vivo_antagonist_rescue_library_count"]
        != recomputed_paad_pw["in_vivo_antagonist_rescue_library_count"]
    {
        bail!("PAAD pathway rescue summary disagrees with 3b preclinical_pathway_evidence");
    }
    if q_3f["TCGA-BRCA"]["in_vivo_antagonist_rescue_library_count"]
        != recomputed_brca_pw["in_vivo_antagonist_rescue_library_count"]
    {
        bail!("BRCA pathway rescue summary disagrees with 3b preclinical_pathway_evidence");
    }

    for cohort in ["TCGA-PAAD", "TCGA-BRCA"] {
        let indep_ids: HashSet<&str> = pathway_rows
            .iter()
            .filter(|row| {
                row["tumor_cohort"].as_str() == Some(cohort)
                    && row["evidence_tier"].as_str() == Some("in_vivo")
                    && row["endpoint_class"].as_str() == Some("antitumor")
                    && row.get("antitumor_efficacy_evidence").and_then(|v| v.as_bool()) == Some(true)
                    && row
                        .get("include_in_antitumor_pathway_counts")
                        .and_then(|v| v.as_bool())
                        == Some(true)
            })
            .filter_map(|row| row["provenance"]["source_id"].as_str())
            .collect();
        if q_3f[cohort]["in_vivo_pathway_studies_count"].as_u64() != Some(indep_ids.len() as u64) {
            bail!("{cohort} in-vivo pathway count is not independently reproducible");
        }
        if indep_ids.contains("PMID:25855725") {
            bail!("Perez-Gomez 2015 must not be counted as an antitumor in-vivo study");
        }
    }

    let recomputed_periph =
        independently_derive_peripheral_decision(&q_3f["TCGA-PAAD"], &q_3f["TCGA-BRCA"])?;
    if recomputed_periph["disposition"].as_str() != Some(RULE_WITHIN_BAND_DISPOSITION)
        || !recomputed_periph["recommended_pick"].is_null()
    {
        bail!("Rule-derived peripheral comparison must stay within band with recommended_pick null");
    }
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
        if periph.get(key) != recomputed_periph.get(key) {
            bail!(
                "Peripheral {key} mismatch: {:?} != {:?}",
                periph.get(key),
                recomputed_periph.get(key)
            );
        }
    }

    let rationale = g2["frozen_scores"]["recommendation_rationale"]
        .as_str()
        .context("missing recommendation_rationale")?;
    verify_recommendation_rationale(&q_3f["TCGA-PAAD"], &q_3f["TCGA-BRCA"], rationale)?;
    if Some(rationale) != d3f["peripheral_indication_comparison"]["recommendation_rationale"].as_str()
    {
        bail!("gates.gate2 recommendation_rationale diverges from 3f output");
    }
    if rationale.contains("spans [") || rationale.contains("target_axes_evidenced") {
        bail!("Curation-coverage axis counts must not be used as comparative evidence");
    }
    for (label, text) in [
        ("docs/gate_decisions/gate2.md", gate2_md),
        ("dossiers/gate2_specificity_filter.md", dossier_md),
    ] {
        if !text.contains("curation-coverage metadata") {
            bail!("{label} must qualify pathway-count interpretation");
        }
    }

    if g2["thresholds"] != d3f["thresholds"] {
        bail!("gates.gate2 thresholds diverge from 3f_gate2_filter_results.json");
    }
    if g2["frozen_scores"]["summary"] != d3f["summary"] {
        bail!("gates.gate2 summary diverges from 3f_gate2_filter_results.json");
    }
    if g2["frozen_scores"]["cellular_rescue_si_evidence"] != d3f["cellular_rescue_si_evidence"] {
        bail!("gates.gate2 cellular rescue/SI evidence diverges from 3f");
    }
    if d3f["cellular_rescue_si_evidence"]["records_with_rescue_and_si_gt_3"].as_u64() == Some(0) {
        for (label, text) in [
            ("docs/gate_decisions/gate2.md", gate2_md),
            ("dossiers/gate2_specificity_filter.md", dossier_md),
        ] {
            if !text.contains("branch (b) is unexercised") || !text.contains("receptor-potency only")
            {
                bail!("{label} must state that Gate 2 branch (b) is unexercised");
            }
        }
    }

    let q_g2 = &g2["frozen_scores"]["peripheral_comparison"];
    for cohort in ["TCGA-PAAD", "TCGA-BRCA"] {
        let obj3f = q_3f[cohort].as_object().unwrap();
        let objg2 = q_g2[cohort].as_object().unwrap();
        for (k, v3f) in obj3f {
            let vg2 = objg2.get(k).with_context(|| format!("missing {cohort}.{k} in gates.gate2"))?;
            if let (Some(f3f), Some(fg2)) = (v3f.as_f64(), vg2.as_f64()) {
                if !is_close(fg2, f3f, 1e-12, 1e-12) {
                    bail!("Float mismatch on {cohort}.{k}: {fg2} != {f3f}");
                }
            } else if vg2 != v3f {
                bail!("Value mismatch on {cohort}.{k}: {vg2} != {v3f}");
            }
        }
    }

    if d3g["fact_check_verdict_counts"]
        .get("CONTRADICTED")
        .and_then(|v| v.as_u64())
        .unwrap_or(0)
        != 0
    {
        bail!("Found contradicted claims in 3g_citation_audit_summary.json");
    }
    if d3g["fact_check_verdict_counts"]
        .get("INCONCLUSIVE")
        .and_then(|v| v.as_u64())
        .unwrap_or(0)
        != 0
    {
        bail!("Found inconclusive fulltext claims in 3g_citation_audit_summary.json");
    }

    let supported = d3g["fact_check_verdict_counts"]
        .get("SUPPORTED")
        .and_then(|v| v.as_u64())
        .unwrap_or(0);
    let total_claims = d3g["fact_check_claim_count"].as_u64().unwrap_or(0);
    let no_fulltext = d3g["fact_check_verdict_counts"]
        .get("NO_FULLTEXT")
        .and_then(|v| v.as_u64())
        .unwrap_or(0);
    let expected_audit_phrase = format!(
        "{supported} of {total_claims} claims verified against full text, {no_fulltext} without full text"
    );
    if !gate2_md.contains(&expected_audit_phrase) {
        bail!("docs/gate_decisions/gate2.md missing exact citation summary: {expected_audit_phrase:?}");
    }

    let d3b_str = serde_json::to_string(d3b)?;
    let d3f_str = serde_json::to_string(d3f)?;
    let g2_str = serde_json::to_string(g2)?;
    for (blob_label, text) in [
        ("3b_bioactivity_curated.json", d3b_str.as_str()),
        ("3f_gate2_filter_results.json", d3f_str.as_str()),
        ("docs/gate_decisions/gate2.md", gate2_md),
        ("dossiers/gate2_specificity_filter.md", dossier_md),
        ("PROGRESS.json:gates.gate2", g2_str.as_str()),
    ] {
        for phrase in FORBIDDEN_PHRASES {
            if text.contains(phrase) {
                bail!("Forbidden phrase {phrase:?} found in {blob_label}");
            }
        }
    }

    let source_commit = g2["source_commit"].as_str().unwrap_or("");
    for required in [
        GATE2_PASSED_WITHIN_BAND,
        periph["disposition"].as_str().unwrap_or(""),
        periph["lock"].as_str().unwrap_or(""),
        periph["carried_to"].as_str().unwrap_or(""),
        decision_utc,
        decided_by,
        "TCGA-PAAD",
        "TCGA-BRCA",
        "TCGA-GBM",
        "dossiers/gate2_specificity_filter.md",
        source_commit,
    ] {
        if !gate2_md.contains(required) {
            bail!("docs/gate_decisions/gate2.md missing {required:?}");
        }
    }

    let recomputed_disp = recomputed_periph["disposition"].as_str().unwrap_or("");
    for required in [
        "Research-Use-Only Guardrail",
        "TCGA-GBM",
        "TCGA-PAAD",
        "TCGA-BRCA",
        recomputed_disp,
        "THCA-A",
        "28861508",
        "20649976",
        "27340777",
        "30323891",
        "31611800",
    ] {
        if !dossier_md.contains(required) {
            bail!("dossiers/gate2_specificity_filter.md missing {required:?}");
        }
    }

    Ok(())
}

pub fn verify_gate2_integrity(repo_root: &Path) -> Result<()> {
    let curated_dir = repo_root.join("data").join("curated");
    let (progress, loaded) = verify_phase3_provenance_and_manifest(repo_root, &curated_dir)?;
    verify_scientific_controls_and_rules(&loaded)?;
    let gate2_md = fs::read_to_string(repo_root.join("docs").join("gate_decisions").join("gate2.md"))?;
    let dossier_md =
        fs::read_to_string(repo_root.join("dossiers").join("gate2_specificity_filter.md"))?;
    verify_gate2_decision_record(
        &progress,
        &loaded["3b_bioactivity_curated.json"],
        &loaded["3f_gate2_filter_results.json"],
        &loaded["3g_citation_audit_summary.json"],
        &gate2_md,
        &dossier_md,
    )?;
    Ok(())
}

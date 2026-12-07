use crate::checkpoint::{GATE1_BASELINE_COMMIT, current_git_head};
use crate::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, format_python_float, is_close, py_round,
    sha256_file, stamp_row_provenance, utc_now_iso,
};
use anyhow::{Context, Result, bail};
use rayon::prelude::*;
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
    rows.par_iter().enumerate().try_for_each(|(idx, row)| {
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
        Ok(())
    })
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
    let mut manifest_pairs: Vec<(String, String)> = Vec::new();
    let mut manifest_map: BTreeMap<String, String> = BTreeMap::new();
    for line in manifest_lines.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let digest = parts.next().context("malformed MANIFEST.sha256 line")?;
        let name = parts.next().context("missing filename in MANIFEST.sha256")?;
        manifest_pairs.push((name.to_string(), digest.to_string()));
        manifest_map.insert(name.to_string(), digest.to_string());
    }
    manifest_pairs.par_iter().try_for_each(|(name, digest)| {
        let target = curated_dir.join(name);
        if !target.exists() {
            bail!("MANIFEST.sha256 points to missing file: {name}");
        }
        let actual = sha256_file(&target)?;
        if actual != *digest {
            bail!("MANIFEST.sha256 mismatch for {name}: {actual} != {digest}");
        }
        Ok(())
    })?;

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

    let mut step_checks: Vec<(String, String)> = Vec::new();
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
            let expected_sha = out["sha256"].as_str().context("missing output sha256")?;
            step_checks.push((rel.to_string(), expected_sha.to_string()));
        }
    }
    step_checks.par_iter().try_for_each(|(rel, expected_sha)| {
        let full = repo_root.join(rel);
        if !full.exists() {
            bail!("Missing step output {rel}");
        }
        if sha256_file(&full)? != *expected_sha {
            bail!("PROGRESS.json hash mismatch for {rel}");
        }
        Ok(())
    })?;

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

pub fn build_gate2_record(
    repo_root: &Path,
    d3f: &Value,
    source_commit_override: Option<&str>,
    generated_utc_override: Option<&str>,
) -> Value {
    let named = d3f["named_compound_decisions"].as_array().unwrap();
    let advancing_leads: Vec<&str> = named
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("advance"))
        .filter_map(|r| r["compound_id"].as_str())
        .collect();
    let advancing_probes: Vec<&str> = named
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("advance_reference_probe"))
        .filter_map(|r| r["compound_id"].as_str())
        .collect();
    let discarded: Vec<&str> = named
        .iter()
        .filter(|r| r["verdict"].as_str() == Some("discard"))
        .filter_map(|r| r["compound_id"].as_str())
        .collect();
    let periph = &d3f["peripheral_indication_comparison"];
    let gen_utc = generated_utc_override
        .map(str::to_string)
        .unwrap_or_else(utc_now_iso);
    let source_commit = source_commit_override
        .map(str::to_string)
        .unwrap_or_else(|| current_git_head(repo_root));

    json!({
        "gate_id": "gate2",
        "status": "pending_maintainer_approval",
        "generated_utc": gen_utc,
        "decision_utc": Value::Null,
        "decided_by": Value::Null,
        "scope": "Preclinical compound specificity and artifact filtering + peripheral indication comparison. Not a clinical efficacy, treatment, or dosing decision.",
        "cns_lock": {
            "gdc_project": "TCGA-GBM",
            "lock": "hard",
            "status": "locked",
            "carried_from": "gate1",
        },
        "peripheral": {
            "disposition": periph["disposition"],
            "candidates": periph["candidates"],
            "recommended_pick": periph["recommended_pick"],
            "alternate": periph["alternate"],
            "ddi_ici_differentiator_leader": periph["ddi_ici_differentiator_leader"],
            "gate1_4comp_and_invivo_rescue_leader": periph["gate1_4comp_and_invivo_rescue_leader"],
            "gate1_4comp_leader": periph["gate1_4comp_leader"],
            "gate1_5comp_leader": periph["gate1_5comp_leader"],
            "bulk_rna_leader": periph["bulk_rna_leader"],
            "in_vivo_rescue_leader": periph["in_vivo_rescue_leader"],
            "sensitivity_band_5comp_points": periph["sensitivity_band_5comp_points"],
            "lock": "unlocked_pending_maintainer_approval",
        },
        "source_commit": source_commit,
        "thresholds": d3f["thresholds"],
        "frozen_scores": {
            "source": "data/curated/3f_gate2_filter_results.json",
            "summary": d3f["summary"],
            "cellular_rescue_si_evidence": d3f["cellular_rescue_si_evidence"],
            "peripheral_comparison": periph["quantitative_comparison"],
            "recommendation_rationale": periph["recommendation_rationale"],
            "advancing_lead_ids": advancing_leads,
            "advancing_reference_probe_ids": advancing_probes,
            "discarded_compound_ids": discarded,
        },
        "dossier": "dossiers/gate2_specificity_filter.md",
        "decision_mirror": "docs/gate_decisions/gate2.md",
        "citation_audit": "data/curated/3g_citation_audit_summary.json",
        "provenance": {
            "branch": "feat/phase3-gate2",
            "base_commit": GATE1_BASELINE_COMMIT,
            "gate1_tag": "gate1-2026-12-06",
            "license_lane": LICENSE_LANE_PERMISSIVE,
        },
    })
}

pub fn render_gate2_markdown(gate2: &Value, d3g: &Value) -> String {
    let summ = &gate2["frozen_scores"]["summary"];
    let qcomp = &gate2["frozen_scores"]["peripheral_comparison"];
    let paad = &qcomp["TCGA-PAAD"];
    let brca = &qcomp["TCGA-BRCA"];
    let thresh = &gate2["thresholds"];
    let cellular_evidence = &gate2["frozen_scores"]["cellular_rescue_si_evidence"];
    let fc_counts = &d3g["fact_check_verdict_counts"];
    let supported_claims = fc_counts.get("SUPPORTED").and_then(|v| v.as_u64()).unwrap_or(0);
    let total_claims = d3g["fact_check_claim_count"].as_u64().unwrap_or(0);
    let no_fulltext_claims = fc_counts.get("NO_FULLTEXT").and_then(|v| v.as_u64()).unwrap_or(0);
    let ver_counts = &d3g["verification_status_counts"];
    let correct_refs = ver_counts.get("CORRECT").and_then(|v| v.as_u64()).unwrap_or(0);
    let minor_refs = ver_counts
        .get("MINOR_INCONSISTENCY")
        .and_then(|v| v.as_u64())
        .unwrap_or(0);

    let periph = &gate2["peripheral"];
    let within_band_role = format!(
        "Within-band candidate; per-metric leaders: 4c `{}`, 5c `{}`, DDI `{}`, in-vivo rescue `{}`",
        periph["gate1_4comp_leader"].as_str().unwrap_or(""),
        periph["gate1_5comp_leader"].as_str().unwrap_or(""),
        periph["ddi_ici_differentiator_leader"].as_str().unwrap_or(""),
        periph["in_vivo_rescue_leader"].as_str().unwrap_or(""),
    );
    let rec_pick = periph["recommended_pick"].as_str();
    let paad_role = match rec_pick {
        None => within_band_role.as_str(),
        Some("TCGA-PAAD") => "Recommended (`recommended_pending_maintainer_approval`)",
        _ => "Alternate",
    };
    let brca_role = match rec_pick {
        None => within_band_role.as_str(),
        Some("TCGA-BRCA") => "Recommended (`recommended_pending_maintainer_approval`)",
        _ => "Alternate",
    };

    let cellular_branch_summary = if cellular_evidence["records_with_rescue_and_si_gt_3"]
        .as_u64()
        .unwrap_or(0)
        == 0
    {
        "No curated cell-line IC50 has both antagonist/KO rescue and matched normal-cell SI > 3; branch (b) is unexercised in the data and the advanceable shortlist is receptor-potency only.".to_string()
    } else {
        format!(
            "{} curated cell-line IC50 records have rescue and SI > 3; {} pass the cellular branch.",
            cellular_evidence["records_with_rescue_and_si_gt_3"]
                .as_u64()
                .unwrap_or(0),
            cellular_evidence["records_passing_cellular_branch"]
                .as_u64()
                .unwrap_or(0),
        )
    };

    let is_finalized = gate2["decision_utc"].as_str().is_some();
    let title = if is_finalized {
        "# Gate 2 decision record (passed within band, no peripheral lock)"
    } else {
        "# Gate 2 decision record (pending maintainer approval)"
    };
    let cands: Vec<&str> = periph["candidates"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    let cands_joined = cands.join("`, `");
    let rec_pick_str = rec_pick.unwrap_or("None");

    let mut lines: Vec<String> = vec![
        title.to_string(),
        String::new(),
        "Preclinical compound specificity and artifact filtering plus peripheral indication comparison. Not a clinical efficacy, treatment, or dosing decision. Primary record: `gates.gate2` in `data/curated/PROGRESS.json`.".to_string(),
        String::new(),
        "| Field | Value |".to_string(),
        "| :--- | :--- |".to_string(),
        format!("| Gate | `{}` |", gate2["gate_id"].as_str().unwrap_or("")),
        format!("| Status | `{}` |", gate2["status"].as_str().unwrap_or("")),
        format!("| Generated UTC | `{}` |", gate2["generated_utc"].as_str().unwrap_or("")),
    ];
    if let Some(dutc) = gate2["decision_utc"].as_str() {
        lines.push(format!("| Decision UTC | `{dutc}` |"));
        lines.push(format!(
            "| Decided by | `{}` |",
            gate2["decided_by"].as_str().unwrap_or("")
        ));
    } else {
        lines.push("| Decided by | `null` (awaiting Jason Bennitt maintainer review & merge approval) |".to_string());
    }
    lines.extend([
        format!("| Source commit | `{}` |", gate2["source_commit"].as_str().unwrap_or("")),
        format!("| Gate 1 baseline | `{GATE1_BASELINE_COMMIT}` (`gate1-2026-12-06`) |"),
        "| Dossier | `dossiers/gate2_specificity_filter.md` |".to_string(),
        "| Filter results | `data/curated/3f_gate2_filter_results.json` |".to_string(),
        "| Citation audit | `data/curated/3g_citation_audit_summary.json` |".to_string(),
        "| Mirror | `docs/gate_decisions/gate2.md` |".to_string(),
        String::new(),
        "## Gate 2 Thresholds & Summary Counts".to_string(),
        String::new(),
        format!(
            "- Max direct-affinity target `Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme`: `{}` nM (functional `IC50_receptor` does not bypass the cellular gate)",
            format_python_float(thresh["max_target_binding_nm"].as_f64().unwrap())
        ),
        format!(
            "- Max rescued tumor cellular `IC50_cell`: `{}` nM (with antagonist/KO rescue and matched normal-cell SI > `{}`)",
            format_python_float(thresh["max_cellular_ic50_nm"].as_f64().unwrap()),
            format_python_float(thresh["min_normal_cell_selectivity_index"].as_f64().unwrap()),
        ),
        format!("- Max PAINS alerts: `{}`", thresh["max_pains_alerts"].as_u64().unwrap()),
        format!(
            "- Named library ({} compounds): **{}** `advance` leads, **{}** `advance_reference_probe` (`SR141716A`, `SR144528`, `AM630`), **{}** `discard`",
            summ["named_total"].as_u64().unwrap(),
            summ["named_advance_leads"].as_u64().unwrap(),
            summ["named_advance_reference_probes"].as_u64().unwrap(),
            summ["named_discard"].as_u64().unwrap(),
        ),
        format!(
            "- Curated tumor cellular `IC50_cell` assays ({} assays): **{}** `pass`, **{}** `reject` (14.6–26.7 uM artifacts)",
            summ["cellular_records_total"].as_u64().unwrap(),
            summ["cellular_records_pass"].as_u64().unwrap(),
            summ["cellular_records_reject"].as_u64().unwrap(),
        ),
        format!("- Cellular branch (b): {cellular_branch_summary}"),
        format!(
            "- ChEMBL CB2-selective top 50 series: **{}** `advance` (**{}** with CNS MPO >= 4.0), **{}** `discard` (PAINS); **{}** paired CB2/CB1 compounds across **{}** selective scaffolds (n >= 15)",
            summ["top50_cb2_series_advance"].as_u64().unwrap(),
            summ["top50_cb2_series_advance_cns_mpo_ge_4"].as_u64().unwrap(),
            summ["top50_cb2_series_discard_pains"].as_u64().unwrap(),
            summ["congeneric_series_total_paired_cb2_cb1"].as_u64().unwrap(),
            summ["congeneric_series_cb2_selective_scaffolds"].as_u64().unwrap(),
        ),
        format!(
            "- Citation audit (`dossiers/gate2_specificity_filter.md`): {} references checked ({correct_refs} exact metadata matches, {minor_refs} minor venue-label mismatch; {} open-access PDFs downloaded); {supported_claims} of {total_claims} claims verified against full text, {no_fulltext_claims} without full text.",
            d3g["reference_count"].as_u64().unwrap(),
            d3g["open_access_fulltext_pdfs_downloaded"].as_u64().unwrap(),
        ),
        String::new(),
        "## Peripheral Candidate Comparison (Full-Precision Frozen Values, Within Band)".to_string(),
        String::new(),
        "| Cohort | Role in Sensitivity Band | Gate 1 4c | Gate 1 5c | Regimen DDI | Bulk TCGA Subscore | `CNR2` p90 RSEM | `GPR55` Med RSEM | `TRPV2` Med RSEM | `PPARG` Med RSEM | In Vivo Rescue Lib Studies |".to_string(),
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |".to_string(),
        format!(
            "| `TCGA-PAAD` | {paad_role} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            format_python_float(paad["gate1_4comp_no_safety"].as_f64().unwrap()),
            format_python_float(paad["gate1_5comp_with_safety"].as_f64().unwrap()),
            format_python_float(paad["regimen_ddi_compatibility"].as_f64().unwrap()),
            format_python_float(paad["bulk_tcga_rna_subscore"].as_f64().unwrap()),
            format_python_float(paad["tcga_cnr2_p90_rsem"].as_f64().unwrap()),
            format_python_float(paad["tcga_gpr55_med_rsem"].as_f64().unwrap()),
            format_python_float(paad["tcga_trpv2_med_rsem"].as_f64().unwrap()),
            format_python_float(paad["tcga_pparg_med_rsem"].as_f64().unwrap()),
            paad["in_vivo_antagonist_rescue_library_count"].as_u64().unwrap(),
        ),
        format!(
            "| `TCGA-BRCA` | {brca_role} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            format_python_float(brca["gate1_4comp_no_safety"].as_f64().unwrap()),
            format_python_float(brca["gate1_5comp_with_safety"].as_f64().unwrap()),
            format_python_float(brca["regimen_ddi_compatibility"].as_f64().unwrap()),
            format_python_float(brca["bulk_tcga_rna_subscore"].as_f64().unwrap()),
            format_python_float(brca["tcga_cnr2_p90_rsem"].as_f64().unwrap()),
            format_python_float(brca["tcga_gpr55_med_rsem"].as_f64().unwrap()),
            format_python_float(brca["tcga_trpv2_med_rsem"].as_f64().unwrap()),
            format_python_float(brca["tcga_pparg_med_rsem"].as_f64().unwrap()),
            brca["in_vivo_antagonist_rescue_library_count"].as_u64().unwrap(),
        ),
        String::new(),
        "Pathway/axis and total in-vivo study counts in `frozen_scores.peripheral_comparison` are curation-coverage metadata, not systematic-review effect estimates. They are not used as comparative evidence in the peripheral decision; the specific antagonist-rescued library-study count remains a separate study-level field.".to_string(),
        String::new(),
        "## Disposition".to_string(),
        String::new(),
        "| Track | Record |".to_string(),
        "| :--- | :--- |".to_string(),
        "| CNS | `TCGA-GBM` `hard` `locked` (carried from `gate1`) |".to_string(),
        format!(
            "| Peripheral | `{}` (`{}`) |",
            periph["disposition"].as_str().unwrap_or(""),
            periph["lock"].as_str().unwrap_or(""),
        ),
        format!("| Recommended Pick | `{rec_pick_str}` |"),
    ]);
    if is_finalized {
        lines.push(format!(
            "| Carried to | `{}` |",
            periph["carried_to"].as_str().unwrap_or("")
        ));
        let carried: Vec<&str> = periph["carried_candidates"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|v| v.as_str())
            .collect();
        lines.push(format!("| Carried candidates | `{}` |", carried.join("`, `")));
    }
    lines.extend([
        format!(
            "| DDI/ICI Differentiator Leader | `{}` |",
            periph["ddi_ici_differentiator_leader"].as_str().unwrap_or("")
        ),
        format!(
            "| Gate 1 4c Leader | `{}` |",
            periph["gate1_4comp_leader"].as_str().unwrap_or("")
        ),
        format!(
            "| Gate 1 5c Leader | `{}` |",
            periph["gate1_5comp_leader"].as_str().unwrap_or("")
        ),
        format!(
            "| Bulk RNA Leader | `{}` |",
            periph["bulk_rna_leader"].as_str().unwrap_or("")
        ),
        format!(
            "| In Vivo Antagonist-Rescued Library Study Leader | `{}` |",
            periph["in_vivo_rescue_leader"].as_str().unwrap_or("")
        ),
        format!("| Candidates | `{cands_joined}` |"),
        String::new(),
        gate2["frozen_scores"]["recommendation_rationale"]
            .as_str()
            .unwrap_or("")
            .to_string(),
        String::new(),
    ]);
    if is_finalized {
        lines.push(
            "Maintainer decision: Gate 2 passed within band. No peripheral cohort is locked. `TCGA-BRCA` and `TCGA-PAAD` are carried jointly to `phase5`. `recommended_pick` remains null.".to_string(),
        );
        lines.push(String::new());
    } else {
        lines.push("Peripheral lock decision is intentionally deferred to maintainer Jason Bennitt.".to_string());
        lines.push(String::new());
    }
    lines.join("\n")
}

fn fmt_fixed_py(val: f64, places: usize) -> String {
    let rounded = py_round(val, places as i32);
    format!("{rounded:.places$}")
}

fn fmt_num_opt(val: Option<f64>, places: usize) -> String {
    match val {
        None => "—".to_string(),
        Some(v) => fmt_fixed_py(v, places),
    }
}

fn fmt_target_summary(row: &Value) -> String {
    let t = row["best_human_pd_target"].as_str();
    let v = row["best_human_pd_nm"].as_f64();
    if let (Some(tsym), Some(vnm)) = (t, v) {
        return format!("{tsym} ({} nM)", fmt_fixed_py(vnm, 2));
    }
    if let Some(non_panel) = row["pharmacodynamic_targets"].as_object()
        && let Some((k, info)) = non_panel.iter().next()
    {
        return format!("{k} ({} nM)", fmt_fixed_py(info["median_nm"].as_f64().unwrap(), 1));
    }
    "—".to_string()
}

pub fn build_gate2_dossier(curated_dir: &Path) -> Result<String> {
    let d3a_t = read_json(&curated_dir.join("3a_target_pocket_context.json"))?;
    let d3b = read_json(&curated_dir.join("3b_bioactivity_curated.json"))?;
    let d3b_ser = read_json(&curated_dir.join("3b_chembl_congeneric_series.json"))?;
    let d3d = read_json(&curated_dir.join("3d_synthesis_precedents.json"))?;
    let d3e = read_json(&curated_dir.join("3e_msms_chemotyping.json"))?;
    let d3f = read_json(&curated_dir.join("3f_gate2_filter_results.json"))?;

    let summ = &d3f["summary"];
    let periph = &d3f["peripheral_indication_comparison"];
    let qcomp = &periph["quantitative_comparison"];
    let paad = &qcomp["TCGA-PAAD"];
    let brca = &qcomp["TCGA-BRCA"];
    let cellular_evidence = &d3f["cellular_rescue_si_evidence"];

    let cellular_branch_note = if cellular_evidence["records_with_rescue_and_si_gt_3"]
        .as_u64()
        .unwrap_or(0)
        == 0
    {
        "No curated cell-line IC50 has both antagonist/KO rescue and matched normal-cell SI > 3; Gate 2 branch (b) is unexercised in the data and the advanceable shortlist is receptor-potency only.".to_string()
    } else {
        format!(
            "{} curated cell-line IC50 records have rescue and SI > 3; {} pass the cellular branch.",
            cellular_evidence["records_with_rescue_and_si_gt_3"].as_u64().unwrap(),
            cellular_evidence["records_passing_cellular_branch"].as_u64().unwrap(),
        )
    };
    let pick_label = periph["recommended_pick"]
        .as_str()
        .unwrap_or("None (within sensitivity band — maintainer decides)");

    let mut lines: Vec<String> = vec![
        "# Gate 2 Specificity & Artifact Filter Dossier (Phase 3)".to_string(),
        String::new(),
        "> **Research-Use-Only Guardrail:** This dossier is a computational pharmacology, cheminformatics, and medicinal-chemistry evidence synthesis for preclinical hypothesis generation and wet-lab collaborator planning. It does not establish clinical efficacy or provide clinical care guidance. All tables strictly separate **(1) direct antitumor mechanisms vs. supportive/palliative care** and **(2) in vitro / animal preclinical findings vs. human clinical or pharmacovigilance data**. All `PermissiveCore` artifacts reside under Apache-2.0 (code) / CC-BY 4.0 (curated data); zero `exploratory_noncommercial/` outputs or copyrighted PDFs are committed.".to_string(),
        String::new(),
        "## 1. Executive Gate 2 Summary & Peripheral Indication Comparison".to_string(),
        String::new(),
        "- **CNS Track (Hard-Locked at Gate 1):** `TCGA-GBM` (`MONDO:0018177`), carried forward unchanged (`status: locked`).".to_string(),
        format!(
            "- **Peripheral Track (Unlocked — Within Band):** `disposition: {}`, `recommended_pick: {pick_label}`. `TCGA-PAAD` and `TCGA-BRCA` remain within +/-{} points on Gate 1 safety-adjusted score (`{}` vs. `{}`). Per-metric leaders are `{}` for Gate 1 4-component (`{}` vs. `{}`), `{}` for Gate 1 5-component (`{}` vs. `{}`), `{}` for Regimen DDI / 1L ICI compatibility (`{}` vs. `{}`), `{}` for bulk TCGA target RNA (`{}` vs. `{}`), and `{}` for in vivo antagonist-rescued library studies (`{}` vs. `{}`).- **Gate 2 Compound Filtering ({} Named Compounds, Strict Direct-Affinity + Cellular Rules):** **{}** advancing agonist/modulator leads + **{}** advancing wet-lab reference antagonist probes + **{}** discarded (`Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme` <= 1,000 nM at a human 17-panel target and `0` PAINS alerts; functional `IC50_receptor` does not bypass the cellular gate).",
            periph["disposition"].as_str().unwrap(),
            fmt_fixed_py(periph["sensitivity_band_5comp_points"].as_f64().unwrap(), 1),
            fmt_fixed_py(paad["gate1_5comp_with_safety"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["gate1_5comp_with_safety"].as_f64().unwrap(), 2),
            periph["gate1_4comp_leader"].as_str().unwrap(),
            fmt_fixed_py(brca["gate1_4comp_no_safety"].as_f64().unwrap(), 2),
            fmt_fixed_py(paad["gate1_4comp_no_safety"].as_f64().unwrap(), 2),
            periph["gate1_5comp_leader"].as_str().unwrap(),
            fmt_fixed_py(paad["gate1_5comp_with_safety"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["gate1_5comp_with_safety"].as_f64().unwrap(), 2),
            periph["ddi_ici_differentiator_leader"].as_str().unwrap(),
            fmt_fixed_py(paad["regimen_ddi_compatibility"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["regimen_ddi_compatibility"].as_f64().unwrap(), 2),
            periph["bulk_rna_leader"].as_str().unwrap(),
            fmt_fixed_py(paad["bulk_tcga_rna_subscore"].as_f64().unwrap(), 4),
            fmt_fixed_py(brca["bulk_tcga_rna_subscore"].as_f64().unwrap(), 4),
            periph["in_vivo_rescue_leader"].as_str().unwrap(),
            brca["in_vivo_antagonist_rescue_library_count"].as_u64().unwrap(),
            paad["in_vivo_antagonist_rescue_library_count"].as_u64().unwrap(),
            summ["named_total"].as_u64().unwrap(),
            summ["named_advance_leads"].as_u64().unwrap(),
            summ["named_advance_reference_probes"].as_u64().unwrap(),
            summ["named_discard"].as_u64().unwrap(),
        ),
        format!(
            "- **Cellular Assay Gate ({} Curated Tumor `IC50_cell` Assays):** **{}** pass and **{}** discard (all {} curated `IC50_cell` cytotoxicity measurements sit in the 14.6–26.7 µM lipophilic artifact band lacking antagonist/KO rescue and matched normal-cell selectivity index > 3).",
            summ["cellular_records_total"].as_u64().unwrap(),
            summ["cellular_records_pass"].as_u64().unwrap(),
            summ["cellular_records_reject"].as_u64().unwrap(),
            summ["cellular_records_reject"].as_u64().unwrap(),
        ),
        format!("- **Cellular Branch (b) Evidence:** {cellular_branch_note}"),
        format!(
            "- **ChEMBL Congeneric Series (`CNR2` / `CNR1` / `GPR55` / `TRPV1`):** **{}** WT human exact measurements across **{}** unique compounds (`{}` paired CB2/CB1 compounds; **{}** with CB2 Ki <= 1,000 nM and >= 10x CB2/CB1 selectivity across **{}** scaffolds with n >= 15). Of the top 50 CB2-selective series representatives, **{}** pass Gate 2 (**{}** achieve `CNS MPO >= 4.0`) and **{}** are discarded for PAINS alerts.",
            d3b_ser["total_curated_measurements"].as_u64().unwrap(),
            d3b_ser["unique_compounds"].as_u64().unwrap(),
            d3b_ser["paired_cb2_cb1_compound_count"].as_u64().unwrap(),
            d3b_ser["cb2_selective_le_1000nm_ge_10x_count"].as_u64().unwrap(),
            summ["congeneric_series_cb2_selective_scaffolds"].as_u64().unwrap(),
            summ["top50_cb2_series_advance"].as_u64().unwrap(),
            summ["top50_cb2_series_advance_cns_mpo_ge_4"].as_u64().unwrap(),
            summ["top50_cb2_series_discard_pains"].as_u64().unwrap(),
        ),
        String::new(),
        "### A. Quantitative Peripheral Cohort Comparison (`TCGA-PAAD` vs. `TCGA-BRCA`, Within Sensitivity Band)".to_string(),
        String::new(),
        "| Criterion | `TCGA-PAAD` | `TCGA-BRCA` | Provenance |".to_string(),
        "| :--- | :--- | :--- | :--- |".to_string(),
        format!(
            "| Gate 1 Score (4-comp / 5-comp w/ Safety) | {} / **{}** | **{}** / {} | `2e_gate1_ranking_table.json` |",
            fmt_fixed_py(paad["gate1_4comp_no_safety"].as_f64().unwrap(), 2),
            fmt_fixed_py(paad["gate1_5comp_with_safety"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["gate1_4comp_no_safety"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["gate1_5comp_with_safety"].as_f64().unwrap(), 2),
        ),
        format!(
            "| Regimen DDI & 1L ICI Compatibility (Primary Differentiator) | **{}** (non-CYP gemcitabine clearance; 1L ICI MSI-H/dMMR subset only) | {} (paclitaxel/tamoxifen/everolimus CYP/P-gp DDI; higher 1L PD-L1+ TNBC ICI overlap) | `1d_openfda_*`, `1c_literature_*` |",
            fmt_fixed_py(paad["regimen_ddi_compatibility"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["regimen_ddi_compatibility"].as_f64().unwrap(), 2),
        ),
        format!(
            "| Bulk TCGA Target RNA Subscore (`CNR2` p90 / `GPR55` / `TRPV2` / `PPARG` RSEM) | **{}** (**{}** / **{}** / **{}** / **{}**) | {} ({} / {} / {} / {}) | `2d_somatic_tcga_cbioportal.json` |",
            fmt_fixed_py(paad["bulk_tcga_rna_subscore"].as_f64().unwrap(), 4),
            fmt_fixed_py(paad["tcga_cnr2_p90_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(paad["tcga_gpr55_med_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(paad["tcga_trpv2_med_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(paad["tcga_pparg_med_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["bulk_tcga_rna_subscore"].as_f64().unwrap(), 4),
            fmt_fixed_py(brca["tcga_cnr2_p90_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["tcga_gpr55_med_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["tcga_trpv2_med_rsem"].as_f64().unwrap(), 2),
            fmt_fixed_py(brca["tcga_pparg_med_rsem"].as_f64().unwrap(), 2),
        ),
        "| Pathway/Axis Count Use | Curated coverage only; no cohort axis-count comparison | Curated coverage only; no cohort axis-count comparison | Not a systematic review; see per-study audit below |".to_string(),
        format!(
            "| In Vivo Antagonist-Rescued Library Compound Studies | {} | **{}** (`PMID:19887554`: JWH-133 + SR144528) | `3b_bioactivity_curated.json` |",
            paad["in_vivo_antagonist_rescue_library_count"].as_u64().unwrap(),
            brca["in_vivo_antagonist_rescue_library_count"].as_u64().unwrap(),
        ),
        "| Subtype & Mechanistic Caveats | `PMID:30061636` GPR55 is pro-tumorigenic LOF (opposite direction to CB2 agonism); FOLFIRINOX irinotecan CYP3A4/ABCG2 DDI note | Scoped to **HER2+ breast cancer** only: `PMID:25855725` HER2–CB2 pro-oncogenic crosstalk & heteromers, whereas `PMID:20649976` shows THC/JWH-133 agonist inhibition in `MMTV-neu` | `PMID:30061636`, `PMID:25855725`, `PMID:20649976` |".to_string(),
        String::new(),
        "### B. Preclinical Pathway & Evidence-Tier Audit (`TCGA-PAAD` vs. `TCGA-BRCA`; Curated Studies, Not a Systematic Review)".to_string(),
        String::new(),
        "| Cohort | Study (`PMID`) | Evidence Tier | Axis & Direction | In Vitro / In Vivo Rescue | Library Compound | Key Experimental Finding |".to_string(),
        "| :--- | :--- | :---: | :--- | :---: | :---: | :--- |".to_string(),
    ];

    for entry in d3b["preclinical_pathway_evidence"].as_array().unwrap() {
        let cids_arr: Vec<&str> = entry["compound_ids"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|v| v.as_str())
            .collect();
        let cids = if cids_arr.is_empty() {
            "None (non-library)".to_string()
        } else {
            cids_arr.join(", ")
        };
        let iv_v = if entry["in_vitro_rescue_verified"].as_bool().unwrap() {
            "True"
        } else {
            "False"
        };
        let inv_v = if entry["in_vivo_rescue_verified"].as_bool().unwrap() {
            "True"
        } else {
            "False"
        };
        lines.push(format!(
            "| `{}` | `{}` ({}) | `{}` | `{}` (`{}`) | {} / {} | {} | {} |",
            entry["tumor_cohort"].as_str().unwrap(),
            entry["provenance"]["source_id"].as_str().unwrap(),
            entry["year"].as_u64().unwrap(),
            entry["evidence_tier"].as_str().unwrap(),
            entry["target_axis"].as_str().unwrap(),
            entry["mechanism_direction"].as_str().unwrap(),
            iv_v,
            inv_v,
            cids,
            entry["model_summary"].as_str().unwrap(),
        ));
    }

    lines.extend([
        String::new(),
        "**Count interpretation:** `target_axes_evidenced`, `in_vivo_pathway_studies_count`, and `in_vitro_rescue_studies_count` are curation-coverage metadata, not systematic-review effect estimates, and are not used as comparative evidence in the peripheral decision. The specific antagonist-rescued library-study count remains a separate, study-level field.".to_string(),
        String::new(),
        "---".to_string(),
        String::new(),
        "## 2. 4-Tier Stereochemical Compound Library & Gate 2 Verdicts (All 31 Compounds)".to_string(),
        String::new(),
        "| Compound | Tier | Chiral InChIKey | CID / ChEMBL | pH 7.4 q | cLogP | CNS MPO | PAINS/Brenk | Best Strict Target (Median) | CB2/CB1 | Gate 2 Verdict |".to_string(),
        "| :--- | :--- | :--- | :--- | ---: | ---: | ---: | :---: | :--- | ---: | :--- |".to_string(),
    ]);

    for r in d3f["named_compound_decisions"].as_array().unwrap() {
        let sel = match r["cb2_over_cb1_selectivity"].as_f64() {
            Some(v) => format!("{}x", fmt_fixed_py(v, 2)),
            None => "—".to_string(),
        };
        let ids = format!(
            "{} / `{}`",
            r["pubchem_cid"].as_u64().unwrap(),
            r["chembl_id"].as_str().unwrap()
        );
        lines.push(format!(
            "| {} | `{}` | `{}` | {} | {} | {} | {} | {}/{} | {} | {} | **{}** |",
            r["name"].as_str().unwrap(),
            r["tier"].as_str().unwrap(),
            r["inchikey"].as_str().unwrap(),
            ids,
            r["ph74_formal_charge"].as_i64().unwrap(),
            fmt_fixed_py(r["clogp"].as_f64().unwrap(), 2),
            fmt_fixed_py(r["cns_mpo"].as_f64().unwrap(), 2),
            r["pains_alerts"].as_u64().unwrap(),
            r["brenk_alerts"].as_u64().unwrap(),
            fmt_target_summary(r),
            sel,
            r["verdict"].as_str().unwrap(),
        ));
    }

    lines.extend([
        String::new(),
        "**Stereochemical, Assay-Rule & ADMET Positive/Negative Controls:**".to_string(),
        "- `(-)-trans-Δ9-THC` (`CYQFCXCEBYINGO-IAGOWNOFSA-N`) vs. `(-)-trans-Δ8-THC` (`HCAWPGARWVBULJ-IAGOWNOFSA-N`): identical formula `C21H30O2`, distinct canonical chiral SMILES and InChIKeys.".to_string(),
        "- `(-)-trans-Δ9-THC` vs. synthetic `(+)-trans-Δ9-THC` (`CYQFCXCEBYINGO-IRXDYDNUSA-N`): identical connectivity block (`CYQFCXCEBYINGO`), distinct stereo block.".to_string(),
        "- `THCA-A`, `CBDA`, `CBGA` vs. decarboxylated neutrals: distinct InChIKeys, exact `+43.9898 Da` CO2 delta, and pH 7.4 anionic charge `-1` vs. `0` for neutral phytocannabinoids.".to_string(),
        "- Rhodanine PAINS positive control (`O=C1NC(=S)SC1=Cc2ccccc2`) triggered 1 PAINS alert (`ene_rhod_A(235)`), whereas all 31 named library compounds had `0` PAINS alerts.".to_string(),
        "- **THCA-A Caveat & Strict Direct-Target Discard (`PMID:28861508`):** ChEMBL entries (`CHEMBL4422692`) reporting `hCB1 Ki = 24 nM` / `hCB2 Ki = 56 nM` were flagged and excluded because McPartland et al. (2017) demonstrated ~2% Δ9-THC decarboxylation contamination in a certified THCA-A reference standard (yielding apparent `hCB1 Ki ≈ 3.1 µM`, `hCB2 Ki ≈ 12.5 µM`, with the authors concluding true THCA-A affinity is even weaker). With functional `IC50_receptor` (`TRPM8` `150 nM`, `PPARG` `470 nM`) reverted out of the direct-affinity pass rule (`Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme`), `THCA-A` is **`discard`** at Gate 2.".to_string(),
        String::new(),
        "---".to_string(),
        String::new(),
        "## 3. Advancing Shortlist by Track & ChEMBL Congeneric Series".to_string(),
        String::new(),
        "### A. Peripheral CB2-Selective Agonist Track (`TCGA-PAAD` / `TCGA-BRCA`) & CNS Optimization Targets".to_string(),
        String::new(),
        "| Lead / Benchmark | Human `CNR2` (nM) | Human `CNR1` (nM) | CB2/CB1 Selectivity | CNS MPO | SA Score | PubChem Vendors | Track & Next-Phase Role |".to_string(),
        "| :--- | ---: | ---: | ---: | ---: | ---: | :---: | :--- |".to_string(),
    ]);

    for r in d3f["named_compound_decisions"].as_array().unwrap() {
        if r["verdict"].as_str() == Some("advance")
            && r["best_human_pd_target"].as_str() == Some("CNR2")
        {
            let sel = match r["cb2_over_cb1_selectivity"].as_f64() {
                Some(v) => format!("{}x", fmt_fixed_py(v, 2)),
                None => "—".to_string(),
            };
            let vend = if r["has_pubchem_chemical_vendors"].as_bool().unwrap_or(false) {
                "Yes"
            } else {
                "No (custom)"
            };
            lines.push(format!(
                "| {} | {} | {} | {} | {} | {} | {} | `{}` |",
                r["name"].as_str().unwrap(),
                fmt_num_opt(r["cb2_median_nm"].as_f64(), 2),
                fmt_num_opt(r["cb1_median_nm"].as_f64(), 2),
                sel,
                fmt_fixed_py(r["cns_mpo"].as_f64().unwrap(), 2),
                fmt_fixed_py(r["sa_score"].as_f64().unwrap(), 2),
                vend,
                r["track"].as_str().unwrap(),
            ));
        }
    }

    lines.extend([
        String::new(),
        "### B. Dual CNS / Peripheral Non-CB1/CB2 & Phytocannabinoid Shortlist + Wet-Lab Antagonist Probes".to_string(),
        String::new(),
        "- **Dual-Track Phytocannabinoids (Strict Direct Targets <= 1,000 nM):** `(-)-CBD` (`CNR2` 372.0 nM, `GPR55` EC50 445.0 nM; ADME flags `CYP2C19` 790 nM, `CYP3A4` 1,000 nM, `CYP2C9` 5,600 nM), `(-)-CBDV` (`GPR55` 400.0 nM, `TRPA1` 420.0 nM, `CNR2` 574.0 nM, `25.63x` CB2/CB1; `CYP2C19` 1,400 nM), `(-)-trans-Δ9-THCV` (`CNR2` 62.9 nM, `CNR1` 75.4 nM, `TRPA1` 785.0 nM, `TRPV1` 850.0 nM, `GPR55` 880.0 nM), `CBG` (`TRPA1` 700.0 nM, `CNR1` 828.5 nM, `CNR2` 880.0 nM), `CBC` (`TRPA1` 90.0 nM, `CNR2` 257.0 nM, `CNR1` 710.0 nM), `CBN` (`CNR1` 87.5 nM, `CNR2` 96.0 nM, `TRPA1` 180.0 nM).".to_string(),
        format!(
            "- **GBM CNS MPO Optimization Gap:** None of the {} advancing named leads achieve `CNS MPO >= 4.0` (range `2.93–3.50`, limited by `cLogP > 5.0`), whereas **{} of the {}** passing ChEMBL CB2-selective series compounds achieve `CNS MPO >= 4.0` (up to `5.08`), making `cLogP` reduction and `CNS MPO` elevation primary Phase 4 MMPA objectives for `TCGA-GBM`.",
            summ["named_advance_leads"].as_u64().unwrap(),
            summ["top50_cb2_series_advance_cns_mpo_ge_4"].as_u64().unwrap(),
            summ["top50_cb2_series_advance"].as_u64().unwrap(),
        ),
        "- **Wet-Lab Reference Antagonist / Rescue Probes (`advance_reference_probe`):** `SR141716A` (`CNR1` 6.18 nM, `CYP2C9` 5.3 nM flag), `SR144528` (`CNR2` 5.40 nM, `80.93x` CB2-selective), and `AM630` (`CNR2` 31.20 nM, `165.13x` CB2-selective).".to_string(),
        String::new(),
        "### C. Top ChEMBL CB2-Selective Scaffolds for Phase 4 QSAR / MMPA".to_string(),
        String::new(),
        "| Exemplar ChEMBL ID | Murcko Scaffold SMILES | Paired N | Potent Selective N | Median CB2 Ki (nM) | Median CB2/CB1 | Year Span |".to_string(),
        "| :--- | :--- | ---: | ---: | ---: | ---: | :--- |".to_string(),
    ]);

    for sc in d3b_ser["top_cb2_selective_scaffolds"]
        .as_array()
        .unwrap()
        .iter()
        .take(10)
    {
        lines.push(format!(
            "| `{}` | `{}` | {} | {} | {} | {}x | {}–{} |",
            sc["exemplar_chembl_id"].as_str().unwrap(),
            sc["murcko_scaffold_smiles"].as_str().unwrap(),
            sc["paired_compound_count"].as_u64().unwrap(),
            sc["potent_selective_count"].as_u64().unwrap(),
            fmt_fixed_py(sc["median_cnr2_ki_nm"].as_f64().unwrap(), 2),
            fmt_fixed_py(sc["median_cb2_over_cb1_selectivity"].as_f64().unwrap(), 1),
            sc["min_year"].as_u64().unwrap(),
            sc["max_year"].as_u64().unwrap(),
        ));
    }

    lines.extend([
        String::new(),
        "---".to_string(),
        String::new(),
        format!(
            "## 4. Curated Tumor Cellular `IC50_cell` Assays (All {}/{} Rejected) & Unqualified Named Compounds",
            summ["cellular_records_reject"].as_u64().unwrap(),
            summ["cellular_records_total"].as_u64().unwrap(),
        ),
        String::new(),
        "| Record / Compound | Cohort / Assay | Measured Value (nM) | Antagonist/KO Rescue | Normal-Cell SI | Gate 2 Verdict | Reason & Provenance |".to_string(),
        "| :--- | :--- | ---: | :---: | :---: | :--- | :--- |".to_string(),
    ]);

    for c in d3f["cellular_artifact_and_rescue_decisions"]
        .as_array()
        .unwrap()
    {
        let rescue_str = if c["antagonist_or_ko_verified"].as_bool().unwrap() {
            "True"
        } else {
            "False"
        };
        lines.push(format!(
            "| {} (`{}`) | `{}` / `{}` | {} | {} | {} | **{}** | {} (`{}`) |",
            c["compound_name"].as_str().unwrap(),
            c["cell_line"].as_str().unwrap(),
            c["tumor_cohort"].as_str().unwrap(),
            c["assay_type"].as_str().unwrap(),
            fmt_fixed_py(c["value_nm"].as_f64().unwrap(), 1),
            rescue_str,
            fmt_num_opt(c["normal_cell_selectivity_index"].as_f64(), 1),
            c["verdict"].as_str().unwrap(),
            c["reason"].as_str().unwrap(),
            c["source_id"].as_str().unwrap(),
        ));
    }

    lines.extend([
        String::new(),
        format!(
            "- **Named Library Discards ({}/{}):** `THCA-A`, `CBDA`, `CBGA`, `11-OH-Δ9-THC`, `11-COOH-Δ9-THC`, `7-OH-CBD`, `7-COOH-CBD`, `α-humulene`, `D-limonene`, `(R)-(-)-linalool`, `(+)-α-pinene`, `Cannflavin A`, `Cannflavin B`, `Cannflavin C`. Note that `Cannflavin A` (`mPGES-1 IC50 = 1,800 nM`, `KMO IC50 = 29,400 nM`) and `Cannflavin B` (`mPGES-1 IC50 = 3,700 nM`) exceed the `1,000 nM` Gate 2 target threshold (`PMID:32858172`, `PMID:36290320`), and `11-OH-Δ9-THC` lacks an absolute WT human nM Ki in ChEMBL despite ~1.5-fold relative CB1 affinity vs. THC (`PMID:32810571`).",
            summ["named_discard"].as_u64().unwrap(),
            summ["named_total"].as_u64().unwrap(),
        ),
        String::new(),
        "---".to_string(),
        String::new(),
        "## 5. Human Pocket Structural Context (`CNR2`, `CNR1`, `GPR55`, `TRPV1`)".to_string(),
        String::new(),
        "| Symbol | UniProt | ChEMBL Target | Experimental PDB Entries | Representative InterPro Signatures |".to_string(),
        "| :--- | :--- | :--- | ---: | :--- |".to_string(),
    ]);

    for t in d3a_t["targets"].as_array().unwrap() {
        if t["pocket_context_queried"].as_bool().unwrap_or(false) {
            let iprs: Vec<String> = t["interpro_domains"]
                .as_array()
                .unwrap()
                .iter()
                .take(3)
                .map(|d| {
                    format!(
                        "{} ({})",
                        d["accession"].as_str().unwrap(),
                        d["name"].as_str().unwrap()
                    )
                })
                .collect();
            lines.push(format!(
                "| `{}` | `{}` | `{}` | {} | {} |",
                t["symbol"].as_str().unwrap(),
                t["uniprot_accession"].as_str().unwrap(),
                t["chembl_target_id"].as_str().unwrap(),
                t["pdb_total_entries"].as_u64().unwrap(),
                iprs.join(", "),
            ));
        }
    }

    lines.extend([
        String::new(),
        "---".to_string(),
        String::new(),
        "## 6. Synthesis Precedents, Decarboxylation Stoichiometry & Optional LC-MS/MS Status".to_string(),
        String::new(),
        format!(
            "- **Thermal Decarboxylation Routes (Atom-Conserved + Chiral Retention Verified):** All {}/3 (`THCA-A -> (-)-trans-Δ9-THC + CO2`, `CBDA -> (-)-CBD + CO2`, `CBGA -> CBG + CO2`) passed strict heavy-atom and hydrogen stoichiometry (`ΔC=0, ΔH=0, ΔO=0`) with stereocenter retention.",
            d3d["summary"]["decarboxylation_routes_conserved"].as_u64().unwrap(),
        ),
        format!(
            "- **ORD v2 & Patent Precedents:** Evaluated {} synthesis targets; **{}** returned ORD/USPTO reaction precedents (`SR141716A` 8 hits, `GW405833` 2 hits, `(-)-trans-Δ9-THC` 10 hits, `(-)-CBD` 5 hits, `CBG` 2 hits) and **{}** carried verified patent cross-references (`PubChem PatentID` / Google Patents).",
            d3d["summary"]["targets_evaluated"].as_u64().unwrap(),
            d3d["summary"]["targets_with_ord_hits"].as_u64().unwrap(),
            d3d["summary"]["targets_with_patent_xrefs_or_hits"].as_u64().unwrap(),
        ),
        format!(
            "- **Optional Extract LC-MS/MS Chemotyping:** `{}` (`spectra_files_detected = {}`). {} RDKit theoretical `[M+H]+` and `[M-H]-` precursor masses for all 31 compounds are stored in `data/curated/3e_msms_chemotyping.json`.",
            d3e["status"].as_str().unwrap(),
            d3e["spectra_files_detected"].as_u64().unwrap(),
            d3e["message"].as_str().unwrap(),
        ),
        String::new(),
        "---".to_string(),
        String::new(),
        "## 7. References".to_string(),
        String::new(),
        "1. Gertsch J, Leonti M, Raduner S, et al. Beta-caryophyllene is a dietary cannabinoid. *Proceedings of the National Academy of Sciences of the United States of America*. 2008. https://pubmed.ncbi.nlm.nih.gov/18574142/ doi:10.1073/pnas.0803601105".to_string(),
        "2. McPartland JM, MacDonald C, Young M, Grant PS, Furkert DP, Glass M. Affinity and Efficacy Studies of Tetrahydrocannabinolic Acid A at Cannabinoid Receptor Types One and Two. *Cannabis and cannabinoid research*. 2017. https://pubmed.ncbi.nlm.nih.gov/28861508/ doi:10.1089/can.2016.0032".to_string(),
        "3. Erridge S, Mangal N, Salazar O, Pacchetti B, Sodergren MH. Cannflavins - From plant to patient: A scoping review. *Fitoterapia*. 2020. https://pubmed.ncbi.nlm.nih.gov/32858172/ doi:10.1016/j.fitote.2020.104712".to_string(),
        "4. Puopolo T, Chang T, Liu C, et al. Gram-Scale Preparation of Cannflavin A from Hemp (*Cannabis sativa* L.) and Its Inhibitory Effect on Tryptophan Catabolism Enzyme Kynurenine-3-Monooxygenase. *Biology*. 2022. https://pubmed.ncbi.nlm.nih.gov/36290320/ doi:10.3390/biology11101416".to_string(),
        "5. Carracedo A, Gironella M, Lorente M, et al. Cannabinoids induce apoptosis of pancreatic tumor cells via endoplasmic reticulum stress-related genes. *Cancer research*. 2006. https://pubmed.ncbi.nlm.nih.gov/16818650/ doi:10.1158/0008-5472.CAN-06-0169".to_string(),
        "6. Ferro R, Adamska A, Lattanzio R, et al. GPR55 signalling promotes proliferation of pancreatic cancer cells and tumour growth in mice, and its inhibition increases effects of gemcitabine. *Oncogene*. 2018. https://pubmed.ncbi.nlm.nih.gov/30061636/ doi:10.1038/s41388-018-0390-1".to_string(),
        "7. Qamri Z, Preet A, Nasser MW, et al. Synthetic cannabinoid receptor agonists inhibit tumor growth and metastasis of breast cancer. *Molecular cancer therapeutics*. 2009. https://pubmed.ncbi.nlm.nih.gov/19887554/ doi:10.1158/1535-7163.MCT-09-0448".to_string(),
        "8. Pérez-Gómez E, Andradas C, Blasco-Benito S, et al. Role of cannabinoid receptor CB2 in HER2 pro-oncogenic signaling in breast cancer. *Journal of the National Cancer Institute*. 2015. https://pubmed.ncbi.nlm.nih.gov/25855725/ doi:10.1093/jnci/djv077".to_string(),
        "9. Xiong X, Chen S, Shen J, et al. Cannabis suppresses antitumor immunity by inhibiting JAK/STAT signaling in T cells through CNR2. *Signal transduction and targeted therapy*. 2022. https://pubmed.ncbi.nlm.nih.gov/35383142/ doi:10.1038/s41392-022-00918-y".to_string(),
        "10. Bar-Sela G, Cohen I, Campisi-Pinto S, et al. Cannabis Consumption Used by Cancer Patients during Immunotherapy Correlates with Poor Clinical Outcome. *Cancers*. 2020. https://pubmed.ncbi.nlm.nih.gov/32872248/ doi:10.3390/cancers12092447".to_string(),
        "11. Massi P, Vaccani A, Ceruti S, et al. Antitumor effects of cannabidiol, a nonpsychoactive cannabinoid, on human glioma cell lines. *The Journal of pharmacology and experimental therapeutics*. 2004. https://pubmed.ncbi.nlm.nih.gov/14617682/".to_string(),
        "12. Guan L, Deng X, et al. Cannabidiol Suppresses Glioma Growth and Limits Invasion Partly Through an LOXL2-Associated EMT-Like Program. *BioMed research international*. 2026. https://pubmed.ncbi.nlm.nih.gov/42661582/ doi:10.1155/bmri/6385332".to_string(),
        "13. Çifçi KU, Çelik AB, et al. The Effect of Cannabidiol on Cancer-Pathway Genes in Doxorubicin-Sensitive and Resistant Breast Cancer Cells. *Pharmaceuticals (Basel, Switzerland)*. 2026. https://pubmed.ncbi.nlm.nih.gov/42075870/ doi:10.3390/ph19040615".to_string(),
        "14. Aare M, Bagde A, et al. Enhanced oral bioavailability and in vitro evaluation of cannabidiol camel milk-derived exosome formulation in resistant MDA-MB-231 and MDA-MB-468 breast cancer cells. *International journal of pharmaceutics*. 2024. https://pubmed.ncbi.nlm.nih.gov/38914353/ doi:10.1016/j.ijpharm.2024.124375".to_string(),
        "15. von Bueren AO, Schlumpf M, et al. Delta(9)-tetrahydrocannabinol inhibits 17beta-estradiol-induced proliferation and fails to activate androgen and estrogen receptors in MCF7 human breast cancer cells. *Anticancer research*. 2008. https://pubmed.ncbi.nlm.nih.gov/18383828/".to_string(),
        "16. Li K, Ge X, et al. Synthesis and antiproliferative activity of CBD aromatic ester derivatives. *Natural product research*. 2025. https://pubmed.ncbi.nlm.nih.gov/39004890/ doi:10.1080/14786419.2024.2369914".to_string(),
        "17. Karelia D, Corey Z, Wang H, et al. Library Screening and Preliminary Characterization of Synthetic Cannabinoids Against Prostate and Pancreatic Cancer Cell Lines. *Cannabis and cannabinoid research*. 2024. https://pubmed.ncbi.nlm.nih.gov/36880938/ doi:10.1089/can.2022.0270".to_string(),
        "18. Wiley JL, Barrus DG, Farquhar CE, et al. Sex, species and age: Effects of rodent demographics on the pharmacology of ∆9-tetrahydrocanabinol. *Progress in Neuro-Psychopharmacology and Biological Psychiatry*. 2021. https://pubmed.ncbi.nlm.nih.gov/32810571/ doi:10.1016/j.pnpbp.2020.110064".to_string(),
        "19. Caffarel MM, Andradas C, Mira E, et al. Cannabinoids reduce ErbB2-driven breast cancer progression through Akt inhibition. *Molecular cancer*. 2010. https://pubmed.ncbi.nlm.nih.gov/20649976/ doi:10.1186/1476-4598-9-196".to_string(),
        "20. Andradas C, Blasco-Benito S, Castillo-Lluva S, et al. Activation of the orphan receptor GPR55 by lysophosphatidylinositol promotes metastasis in triple-negative breast cancer. *Oncotarget*. 2016. https://pubmed.ncbi.nlm.nih.gov/27340777/ doi:10.18632/oncotarget.10206".to_string(),
        "21. Elbaz M, Ahirwar D, Xiaoli Z, et al. TRPV2 is a novel biomarker and therapeutic target in triple negative breast cancer. *Oncotarget*. 2018. https://pubmed.ncbi.nlm.nih.gov/30323891/ doi:10.18632/oncotarget.9663".to_string(),
        "22. Tomko A, O'Leary L, Trask H, et al. Antitumor Activity of Abnormal Cannabidiol and Its Analog O-1602 in Taxol-Resistant Preclinical Models of Breast Cancer. *Frontiers in pharmacology*. 2019. https://pubmed.ncbi.nlm.nih.gov/31611800/ doi:10.3389/fphar.2019.01124".to_string(),
        String::new(),
    ]);

    Ok(lines.join("\n"))
}

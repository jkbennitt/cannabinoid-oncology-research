use crate::provenance::{
    LICENSE_LANE_PERMISSIVE, LICENSE_LANE_SHARE_ALIKE_CC_BY_SA, canonical_row_sha256,
    format_python_float, is_close, py_round, sha256_file, stamp_row_provenance,
};
use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

pub const DISPLAY_TOTAL_PLACES: usize = 1;
pub const DISPLAY_SUBSCORE_PLACES: usize = 3;
pub const DISPLAY_MARGIN_PLACES: usize = 3;
pub const DISPLAY_BREAK_EVEN_PLACES: usize = 4;
pub const PERIPHERAL_PAIR: &[&str] = &["TCGA-BRCA", "TCGA-PAAD"];
pub const PERIPHERAL_STATUS_PROVISIONAL: &str = "provisional_no_hard_lock";
pub const SEPARATION_WITHIN_SENSITIVITY_BAND: &str = "within_sensitivity_band";
pub const SEPARATION_OUTSIDE_SENSITIVITY_BAND: &str = "outside_sensitivity_band";
pub const FERRO_2018_PMID: &str = "30061636";
pub const PERTURBATION_RESCUE: &str = "receptor_rescue_or_ko";
pub const PERTURBATION_CONCORDANT: &str = "concordant_target_validation";
pub const SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD: &str = "ferro_2018_rescue_bonus_withheld";
pub const REQUIRED_SENSITIVITY_CASES: &[&str] = &[
    "including_preprints",
    "direct_opentargets_only",
    "including_preprints_and_direct_opentargets",
    "opentargets_weight_break_even",
    SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
];

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CohortConfig {
    pub gdc_project: String,
    pub tumor_name: String,
    pub compartment: String,
    pub lit_bucket: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegimenRubricEntry {
    pub cyp_transporter_penalty: f64,
    pub ici_1l_overlap_penalty: f64,
    pub hepatic_baseline_penalty: f64,
    pub rationale: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Gate1ScoringConfig {
    pub schema_version: String,
    pub actionable_genes: Vec<String>,
    pub cohorts: Vec<CohortConfig>,
    pub regimen_compatibility_rubric: BTreeMap<String, RegimenRubricEntry>,
}

pub fn load_gate1_config(repo_root: &Path) -> Result<Gate1ScoringConfig> {
    let path = repo_root
        .join("data")
        .join("config")
        .join("gate1_scoring_config.json");
    let text = fs::read_to_string(&path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("failed to parse {}", path.display()))
}

pub fn display_rounded(value: f64, places: usize) -> String {
    format!("{value:.places$}")
}

fn compute_regimen_safety_score(rubric: &RegimenRubricEntry) -> f64 {
    let score = 1.0
        - rubric.cyp_transporter_penalty
        - rubric.ici_1l_overlap_penalty
        - rubric.hepatic_baseline_penalty;
    py_round(score.clamp(0.0, 1.0), 3)
}

struct LiteratureCounts {
    records: usize,
    rescue: usize,
    concordant: usize,
}

fn literature_metrics(
    records: &[Value],
    proj: &str,
    bucket: &str,
    include_field: &str,
) -> Result<LiteratureCounts> {
    let mut selected = Vec::new();
    for r in records {
        let include = r
            .get(include_field)
            .and_then(|v| v.as_bool())
            .unwrap_or(false);
        if !include {
            continue;
        }
        let attrs = r
            .get("tumor_attributions")
            .and_then(|v| v.as_array())
            .map(|arr| {
                arr.iter()
                    .filter_map(|x| x.as_str())
                    .any(|x| x == bucket)
            })
            .unwrap_or(false);
        if !attrs {
            continue;
        }
        if proj == "TCGA-LGG" {
            let title_lower = r
                .get("title")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_lowercase();
            if !title_lower.contains("low-grade") && !title_lower.contains("astrocytoma") {
                continue;
            }
        }
        selected.push(r);
    }
    let rescue = selected
        .iter()
        .filter(|r| {
            r.get("mechanistic_perturbation_class")
                .and_then(|v| v.as_str())
                == Some(PERTURBATION_RESCUE)
        })
        .count();
    let concordant = selected
        .iter()
        .filter(|r| {
            r.get("mechanistic_perturbation_class")
                .and_then(|v| v.as_str())
                == Some(PERTURBATION_CONCORDANT)
        })
        .count();
    Ok(LiteratureCounts {
        records: selected.len(),
        rescue,
        concordant,
    })
}

fn peripheral_leader(brca_score: f64, paad_score: f64) -> &'static str {
    if brca_score > paad_score {
        "TCGA-BRCA"
    } else if paad_score > brca_score {
        "TCGA-PAAD"
    } else {
        "tie"
    }
}

struct ScoreParams<'a> {
    lit_field: &'a str,
    rescue_field: &'a str,
    max_studies: usize,
    max_lit_weighted: f64,
    ot_field: &'a str,
    max_ot: f64,
    rubric: &'a BTreeMap<String, RegimenRubricEntry>,
}

fn score_row(row: &Map<String, Value>, params: &ScoreParams<'_>) -> Result<(Map<String, Value>, f64, f64)> {
    let proj = row
        .get("gdc_project")
        .and_then(|v| v.as_str())
        .context("missing gdc_project")?;
    let studies = row
        .get("antitumor_distinct_studies_count")
        .and_then(|v| v.as_u64())
        .context("missing antitumor_distinct_studies_count")? as f64;
    let s_clin = if params.max_studies > 0 {
        studies.ln_1p() / (params.max_studies as f64).ln_1p()
    } else {
        0.0
    };
    let lit = row
        .get(params.lit_field)
        .and_then(|v| v.as_f64())
        .with_context(|| format!("missing {}", params.lit_field))?;
    let rescue = row
        .get(params.rescue_field)
        .and_then(|v| v.as_f64())
        .with_context(|| format!("missing {}", params.rescue_field))?;
    let s_lit = if params.max_lit_weighted > 0.0 {
        (lit + 2.0 * rescue).ln_1p() / params.max_lit_weighted.ln_1p()
    } else {
        0.0
    };
    let ot_val = row
        .get(params.ot_field)
        .and_then(|v| v.as_f64())
        .with_context(|| format!("missing {}", params.ot_field))?;
    let s_ot = if params.max_ot > 0.0 {
        ot_val / params.max_ot
    } else {
        0.0
    };
    let mean_log2 = row
        .get("tcga_actionable_mean_log2")
        .and_then(|v| v.as_f64())
        .context("missing tcga_actionable_mean_log2")?;
    let targets_ge10 = row
        .get("tcga_targets_med_ge10")
        .and_then(|v| v.as_f64())
        .context("missing tcga_targets_med_ge10")?;
    let immune3_log2 = row
        .get("tcga_immune3_mean_log2")
        .and_then(|v| v.as_f64())
        .context("missing tcga_immune3_mean_log2")?;
    let s_somatic = (0.55 * (mean_log2 / 8.0)
        + 0.25 * (targets_ge10 / 9.0)
        + 0.20 * (immune3_log2 / 8.0))
        .min(1.0);
    let rubric_entry = params
        .rubric
        .get(proj)
        .with_context(|| format!("missing regimen rubric for {proj}"))?;
    let s_safety = compute_regimen_safety_score(rubric_entry);
    let raw4 = 100.0 * (0.25 * s_clin + 0.25 * s_lit + 0.20 * s_ot + 0.30 * s_somatic);
    let raw5 = 100.0
        * (0.20 * s_clin + 0.20 * s_lit + 0.15 * s_ot + 0.25 * s_somatic + 0.20 * s_safety);

    let mut subscores = Map::new();
    subscores.insert(
        "antitumor_intent_trial_activity".to_string(),
        json!(s_clin),
    );
    subscores.insert(
        "peer_reviewed_experimental_literature".to_string(),
        json!(s_lit),
    );
    subscores.insert(
        "opentargets_official_with_indirect".to_string(),
        json!(s_ot),
    );
    subscores.insert("bulk_tcga_rna_expression".to_string(), json!(s_somatic));
    subscores.insert("regimen_ddi_compatibility".to_string(), json!(s_safety));
    Ok((subscores, raw4, raw5))
}

fn scenario_snapshot(rows: &[Map<String, Value>], params: &ScoreParams<'_>) -> Result<Value> {
    let mut scored: Vec<(String, f64, f64)> = Vec::with_capacity(rows.len());
    for row in rows {
        let proj = row["gdc_project"].as_str().unwrap_or("").to_string();
        let (_, raw4, raw5) = score_row(row, params)?;
        scored.push((proj, raw4, raw5));
    }

    let mut by4 = scored.clone();
    by4.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut by5 = scored.clone();
    by5.sort_by(|a, b| b.2.total_cmp(&a.2));

    let mut tracked = Map::new();
    for (proj, raw4, raw5) in &scored {
        if matches!(proj.as_str(), "TCGA-GBM" | "TCGA-BRCA" | "TCGA-PAAD") {
            let r4 = by4.iter().position(|x| &x.0 == proj).unwrap() + 1;
            let r5 = by5.iter().position(|x| &x.0 == proj).unwrap() + 1;
            tracked.insert(
                proj.clone(),
                json!({
                    "score_4comp_no_safety": raw4,
                    "score_5comp_with_safety": raw5,
                    "rank_4comp_no_safety": r4,
                    "rank_5comp_with_safety": r5,
                }),
            );
        }
    }

    let brca = scored.iter().find(|x| x.0 == "TCGA-BRCA").unwrap();
    let paad = scored.iter().find(|x| x.0 == "TCGA-PAAD").unwrap();

    let top5_4comp: Vec<Value> = by4
        .iter()
        .take(5)
        .map(|x| json!({"gdc_project": x.0, "score": x.1}))
        .collect();
    let top5_5comp: Vec<Value> = by5
        .iter()
        .take(5)
        .map(|x| json!({"gdc_project": x.0, "score": x.2}))
        .collect();

    Ok(json!({
        "tracked_scores": Value::Object(tracked),
        "breast_minus_pdac_4comp": brca.1 - paad.1,
        "breast_minus_pdac_5comp": brca.2 - paad.2,
        "peripheral_leader_4comp": peripheral_leader(brca.1, paad.1),
        "peripheral_leader_5comp": peripheral_leader(brca.2, paad.2),
        "top5_4comp": top5_4comp,
        "top5_5comp": top5_5comp,
    }))
}

fn assert_mechanistic_perturbation_classes(records: &[Value]) -> Result<()> {
    let ferro: Vec<&Value> = records
        .iter()
        .filter(|r| r.get("pmid").and_then(|v| v.as_str()) == Some(FERRO_2018_PMID))
        .collect();
    if ferro.len() != 1
        || ferro[0]
            .get("mechanistic_perturbation_class")
            .and_then(|v| v.as_str())
            != Some(PERTURBATION_CONCORDANT)
    {
        bail!("PMID 30061636 must be concordant target validation");
    }
    if ferro[0]
        .get("receptor_rescue_or_ko_verified")
        .and_then(|v| v.as_bool())
        .unwrap_or(false)
    {
        bail!("PMID 30061636 must not receive the rescue/KO bonus");
    }
    let rescue_pmids: BTreeSet<String> = records
        .iter()
        .filter(|r| {
            r.get("mechanistic_perturbation_class")
                .and_then(|v| v.as_str())
                == Some(PERTURBATION_RESCUE)
        })
        .filter_map(|r| r.get("pmid").and_then(|v| v.as_str()).map(str::to_string))
        .collect();
    let expected: BTreeSet<String> = ["36880938".to_string()].into_iter().collect();
    if rescue_pmids != expected {
        bail!(
            "Rescue/KO records must be only PMID 36880938, found {:?}",
            rescue_pmids
        );
    }
    for row in records {
        let klass = row
            .get("mechanistic_perturbation_class")
            .and_then(|v| v.as_str());
        let rescue_flag = row
            .get("receptor_rescue_or_ko_verified")
            .and_then(|v| v.as_bool())
            .unwrap_or(false);
        let concordant_flag = row
            .get("concordant_target_validation")
            .and_then(|v| v.as_bool())
            .unwrap_or(false);
        if rescue_flag != (klass == Some(PERTURBATION_RESCUE)) {
            bail!(
                "{:?} rescue flag does not match perturbation class",
                row.get("record_id")
            );
        }
        if concordant_flag != (klass == Some(PERTURBATION_CONCORDANT)) {
            bail!(
                "{:?} concordant flag does not match perturbation class",
                row.get("record_id")
            );
        }
    }
    Ok(())
}

pub fn separation_from_leaders(leaders: &BTreeSet<String>) -> &'static str {
    let pair: BTreeSet<String> = PERIPHERAL_PAIR.iter().map(|s| (*s).to_string()).collect();
    if leaders.len() > 1 && leaders.is_subset(&pair) {
        SEPARATION_WITHIN_SENSITIVITY_BAND
    } else {
        SEPARATION_OUTSIDE_SENSITIVITY_BAND
    }
}

pub fn peripheral_leaders_in_record(doc: &Value) -> Result<BTreeSet<String>> {
    let rankings = doc["rankings"]
        .as_array()
        .context("missing rankings array")?;
    let brca = rankings
        .iter()
        .find(|r| r["gdc_project"].as_str() == Some("TCGA-BRCA"))
        .context("missing TCGA-BRCA in rankings")?;
    let paad = rankings
        .iter()
        .find(|r| r["gdc_project"].as_str() == Some("TCGA-PAAD"))
        .context("missing TCGA-PAAD in rankings")?;
    let mut leaders = BTreeSet::new();
    leaders.insert(
        peripheral_leader(
            brca["gate1_score_4comp_no_safety"].as_f64().unwrap(),
            paad["gate1_score_4comp_no_safety"].as_f64().unwrap(),
        )
        .to_string(),
    );
    leaders.insert(
        peripheral_leader(
            brca["gate1_score_5comp_with_safety"].as_f64().unwrap(),
            paad["gate1_score_5comp_with_safety"].as_f64().unwrap(),
        )
        .to_string(),
    );
    let cases = &doc["sensitivity_cases"];
    for key in [
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    ] {
        if let Some(s) = cases[key]["peripheral_leader_4comp"].as_str() {
            leaders.insert(s.to_string());
        }
        if let Some(s) = cases[key]["peripheral_leader_5comp"].as_str() {
            leaders.insert(s.to_string());
        }
    }
    leaders.remove("tie");
    Ok(leaders)
}

fn read_json_file(path: &Path) -> Result<Value> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    serde_json::from_str(&text).with_context(|| format!("failed to parse {}", path.display()))
}

pub fn build_ranking_document(
    repo_root: &Path,
    curated_dir: &Path,
    generated_utc: &str,
) -> Result<Value> {
    let config = load_gate1_config(repo_root)?;
    let t1a = read_json_file(&curated_dir.join("1a_tumor_tissue_ontologies.json"))?;
    let t1b = read_json_file(&curated_dir.join("1b_clinical_trials.json"))?;
    let t1c = read_json_file(&curated_dir.join("1c_literature_mechanisms_ici.json"))?;
    let t1c_arr = t1c.as_array().context("1c must be array")?;
    assert_mechanistic_perturbation_classes(t1c_arr)?;
    let t2a = read_json_file(&curated_dir.join("2a_opentargets_pancancer.json"))?;
    let t2d = read_json_file(&curated_dir.join("2d_somatic_tcga_cbioportal.json"))?;

    let mut mondo_by_tumor: HashMap<String, String> = HashMap::new();
    for r in t1a["tumors"].as_array().context("1a.tumors must be array")? {
        if let (Some(q), Some(m)) = (r["query_term"].as_str(), r["mondo_id"].as_str()) {
            mondo_by_tumor.insert(q.to_string(), m.to_string());
        }
    }

    let mut ot_by_tumor: HashMap<String, &Value> = HashMap::new();
    for r in t2a["pan_cancer_tumor_matrix"]
        .as_array()
        .context("2a matrix must be array")?
    {
        if let Some(t) = r["tumor_name"].as_str() {
            ot_by_tumor.insert(t.to_string(), r);
        }
    }

    let mut tcga_by_proj: HashMap<String, HashMap<String, &Value>> = HashMap::new();
    for r in t2d["tcga_cohort_signals"]
        .as_array()
        .context("2d tcga_cohort_signals must be array")?
    {
        if let (Some(proj), Some(sym)) = (r["gdc_project"].as_str(), r["symbol"].as_str()) {
            tcga_by_proj
                .entry(proj.to_string())
                .or_default()
                .insert(sym.to_string(), r);
        }
    }

    let mut antitumor_study_groups: HashMap<String, BTreeSet<String>> = HashMap::new();
    let mut antitumor_ncts: HashMap<String, BTreeSet<String>> = HashMap::new();
    let mut supportive_ncts: HashMap<String, BTreeSet<String>> = HashMap::new();
    for tr in t1b.as_array().context("1b must be array")? {
        let endpoint = tr["endpoint_class"].as_str();
        let Some(cohorts) = tr["attributed_cohorts"].as_array() else {
            continue;
        };
        for c in cohorts {
            let Some(proj) = c.as_str() else { continue };
            if endpoint == Some("antitumor") {
                if let Some(sg) = tr["study_group_id"].as_str() {
                    antitumor_study_groups
                        .entry(proj.to_string())
                        .or_default()
                        .insert(sg.to_string());
                }
                if let Some(nct) = tr["nct_id"].as_str() {
                    antitumor_ncts
                        .entry(proj.to_string())
                        .or_default()
                        .insert(nct.to_string());
                }
            } else if endpoint == Some("supportive_care")
                && let Some(nct) = tr["nct_id"].as_str()
            {
                supportive_ncts
                    .entry(proj.to_string())
                    .or_default()
                    .insert(nct.to_string());
            }
        }
    }

    let mut raw_rows: Vec<Map<String, Value>> = Vec::with_capacity(config.cohorts.len());
    for cohort in &config.cohorts {
        let proj = &cohort.gdc_project;
        let m = tcga_by_proj
            .get(proj)
            .with_context(|| format!("missing TCGA signals for {proj}"))?;
        let n_samples = m["CNR2"]["mrna_sample_count"]
            .as_u64()
            .context("missing mrna_sample_count")?;
        let distinct_studies: Vec<String> = antitumor_study_groups
            .get(proj)
            .map(|s| s.iter().cloned().collect())
            .unwrap_or_default();
        let at_ncts: Vec<String> = antitumor_ncts
            .get(proj)
            .map(|s| s.iter().cloned().collect())
            .unwrap_or_default();
        let supp_ncts: Vec<String> = supportive_ncts
            .get(proj)
            .map(|s| s.iter().cloned().collect())
            .unwrap_or_default();

        let primary_lit = literature_metrics(
            t1c_arr,
            proj,
            &cohort.lit_bucket,
            "include_in_primary_score",
        )?;
        let preprint_lit = literature_metrics(
            t1c_arr,
            proj,
            &cohort.lit_bucket,
            "include_in_preprint_sensitivity",
        )?;

        let ot_row = ot_by_tumor
            .get(&cohort.tumor_name)
            .with_context(|| format!("missing OT row for {}", cohort.tumor_name))?;
        let ot_sum = ot_row["sum_official_therapeutic_ot_score"]
            .as_f64()
            .context("missing ot_sum")?;
        let ot_n = ot_row["therapeutic_targets_associated"]
            .as_u64()
            .context("missing ot_n")?;
        let direct_ot_sum = ot_row["direct_sum_official_therapeutic_ot_score"]
            .as_f64()
            .context("missing direct_ot_sum")?;
        let direct_ot_n = ot_row["direct_therapeutic_targets_associated"]
            .as_u64()
            .context("missing direct_ot_n")?;

        let mean_log2 = config
            .actionable_genes
            .iter()
            .map(|g| m[g]["mean_log2_rsem_plus1"].as_f64().unwrap())
            .sum::<f64>()
            / (config.actionable_genes.len() as f64);
        let n_expr_ge10 = config
            .actionable_genes
            .iter()
            .filter(|g| m[g.as_str()]["median_rsem"].as_f64().unwrap() >= 10.0)
            .count();
        let cb2_gpr55_log2 = (m["CNR2"]["mean_log2_rsem_plus1"].as_f64().unwrap()
            + m["GPR55"]["mean_log2_rsem_plus1"].as_f64().unwrap()
            + m["TRPV2"]["mean_log2_rsem_plus1"].as_f64().unwrap())
            / 3.0;

        let mondo_id = mondo_by_tumor
            .get(&cohort.tumor_name)
            .with_context(|| format!("missing mondo_id for {}", cohort.tumor_name))?;
        let rubric_entry = config
            .regimen_compatibility_rubric
            .get(proj)
            .with_context(|| format!("missing rubric for {proj}"))?;

        let mut row = Map::new();
        row.insert("gdc_project".to_string(), json!(proj));
        row.insert("tumor_name".to_string(), json!(cohort.tumor_name));
        row.insert("mondo_id".to_string(), json!(mondo_id));
        row.insert("compartment".to_string(), json!(cohort.compartment));
        row.insert("tcga_n".to_string(), json!(n_samples));
        row.insert(
            "antitumor_distinct_studies_count".to_string(),
            json!(distinct_studies.len()),
        );
        row.insert("antitumor_study_group_ids".to_string(), json!(distinct_studies));
        row.insert("antitumor_trial_ncts".to_string(), json!(at_ncts));
        row.insert(
            "supportive_care_trials_count_excluded_from_score".to_string(),
            json!(supp_ncts.len()),
        );
        row.insert(
            "experimental_antitumor_lit_count".to_string(),
            json!(primary_lit.records),
        );
        row.insert(
            "verified_receptor_rescue_ko_count".to_string(),
            json!(primary_lit.rescue),
        );
        row.insert(
            "concordant_target_validation_count".to_string(),
            json!(primary_lit.concordant),
        );
        row.insert(
            "experimental_antitumor_lit_count_with_preprints".to_string(),
            json!(preprint_lit.records),
        );
        row.insert(
            "verified_receptor_rescue_ko_count_with_preprints".to_string(),
            json!(preprint_lit.rescue),
        );
        row.insert(
            "concordant_target_validation_count_with_preprints".to_string(),
            json!(preprint_lit.concordant),
        );
        row.insert(
            "opentargets_official_therap_sum".to_string(),
            json!(py_round(ot_sum, 4)),
        );
        row.insert("opentargets_therap_n".to_string(), json!(ot_n));
        row.insert(
            "opentargets_datatype_sums".to_string(),
            ot_row["therapeutic_datatype_sums"].clone(),
        );
        row.insert(
            "opentargets_direct_official_therap_sum".to_string(),
            json!(py_round(direct_ot_sum, 4)),
        );
        row.insert("opentargets_direct_therap_n".to_string(), json!(direct_ot_n));
        row.insert(
            "opentargets_direct_datatype_sums".to_string(),
            ot_row["direct_therapeutic_datatype_sums"].clone(),
        );
        row.insert("tcga_cnr1_med_rsem".to_string(), m["CNR1"]["median_rsem"].clone());
        row.insert("tcga_cnr2_med_rsem".to_string(), m["CNR2"]["median_rsem"].clone());
        row.insert("tcga_cnr2_p90_rsem".to_string(), m["CNR2"]["p90_rsem"].clone());
        row.insert("tcga_gpr55_med_rsem".to_string(), m["GPR55"]["median_rsem"].clone());
        row.insert("tcga_trpv2_med_rsem".to_string(), m["TRPV2"]["median_rsem"].clone());
        row.insert("tcga_pparg_med_rsem".to_string(), m["PPARG"]["median_rsem"].clone());
        row.insert("tcga_faah_med_rsem".to_string(), m["FAAH"]["median_rsem"].clone());
        row.insert("tcga_mgll_med_rsem".to_string(), m["MGLL"]["median_rsem"].clone());
        row.insert("tcga_abcb1_med_rsem".to_string(), m["ABCB1"]["median_rsem"].clone());
        row.insert("tcga_abcg2_med_rsem".to_string(), m["ABCG2"]["median_rsem"].clone());
        row.insert(
            "tcga_actionable_mean_log2".to_string(),
            json!(py_round(mean_log2, 3)),
        );
        row.insert("tcga_targets_med_ge10".to_string(), json!(n_expr_ge10));
        row.insert(
            "tcga_immune3_mean_log2".to_string(),
            json!(py_round(cb2_gpr55_log2, 3)),
        );
        row.insert(
            "regimen_compatibility_rubric".to_string(),
            serde_json::to_value(rubric_entry)?,
        );
        raw_rows.push(row);
    }

    let max_studies = raw_rows
        .iter()
        .map(|r| r["antitumor_distinct_studies_count"].as_u64().unwrap() as usize)
        .max()
        .unwrap_or(0);
    let max_lit_weighted = raw_rows
        .iter()
        .map(|r| {
            r["experimental_antitumor_lit_count"].as_f64().unwrap()
                + 2.0 * r["verified_receptor_rescue_ko_count"].as_f64().unwrap()
        })
        .fold(0.0f64, f64::max);
    let max_lit_weighted_with_preprints = raw_rows
        .iter()
        .map(|r| {
            r["experimental_antitumor_lit_count_with_preprints"]
                .as_f64()
                .unwrap()
                + 2.0
                    * r["verified_receptor_rescue_ko_count_with_preprints"]
                        .as_f64()
                        .unwrap()
        })
        .fold(0.0f64, f64::max);
    let max_ot = raw_rows
        .iter()
        .map(|r| r["opentargets_official_therap_sum"].as_f64().unwrap())
        .fold(0.0f64, f64::max);
    let max_direct_ot = raw_rows
        .iter()
        .map(|r| {
            r["opentargets_direct_official_therap_sum"]
                .as_f64()
                .unwrap()
        })
        .fold(0.0f64, f64::max);

    let primary_params = ScoreParams {
        lit_field: "experimental_antitumor_lit_count",
        rescue_field: "verified_receptor_rescue_ko_count",
        max_studies,
        max_lit_weighted,
        ot_field: "opentargets_official_therap_sum",
        max_ot,
        rubric: &config.regimen_compatibility_rubric,
    };
    let preprint_params = ScoreParams {
        lit_field: "experimental_antitumor_lit_count_with_preprints",
        rescue_field: "verified_receptor_rescue_ko_count_with_preprints",
        max_studies,
        max_lit_weighted: max_lit_weighted_with_preprints,
        ot_field: "opentargets_official_therap_sum",
        max_ot,
        rubric: &config.regimen_compatibility_rubric,
    };
    let direct_params = ScoreParams {
        lit_field: "experimental_antitumor_lit_count",
        rescue_field: "verified_receptor_rescue_ko_count",
        max_studies,
        max_lit_weighted,
        ot_field: "opentargets_direct_official_therap_sum",
        max_ot: max_direct_ot,
        rubric: &config.regimen_compatibility_rubric,
    };
    let combined_params = ScoreParams {
        lit_field: "experimental_antitumor_lit_count_with_preprints",
        rescue_field: "verified_receptor_rescue_ko_count_with_preprints",
        max_studies,
        max_lit_weighted: max_lit_weighted_with_preprints,
        ot_field: "opentargets_direct_official_therap_sum",
        max_ot: max_direct_ot,
        rubric: &config.regimen_compatibility_rubric,
    };

    let mut ranked: Vec<Map<String, Value>> = Vec::with_capacity(raw_rows.len());
    for r in &raw_rows {
        let (subscores, raw4, raw5) = score_row(r, &primary_params)?;
        let mut out_row = r.clone();
        out_row.insert("subscores".to_string(), Value::Object(subscores));
        out_row.insert("gate1_score_4comp_no_safety".to_string(), json!(raw4));
        out_row.insert("gate1_score_5comp_with_safety".to_string(), json!(raw5));
        ranked.push(out_row);
    }

    ranked.sort_by(|a, b| {
        b["gate1_score_4comp_no_safety"]
            .as_f64()
            .unwrap()
            .total_cmp(&a["gate1_score_4comp_no_safety"].as_f64().unwrap())
    });
    for (idx, r) in ranked.iter_mut().enumerate() {
        r.insert("rank_4comp_no_safety".to_string(), json!(idx + 1));
    }

    let mut by5_indices: Vec<usize> = (0..ranked.len()).collect();
    by5_indices.sort_by(|&a, &b| {
        ranked[b]["gate1_score_5comp_with_safety"]
            .as_f64()
            .unwrap()
            .total_cmp(&ranked[a]["gate1_score_5comp_with_safety"].as_f64().unwrap())
    });
    for (rank5, &idx) in by5_indices.iter().enumerate() {
        ranked[idx].insert("rank_5comp_with_safety".to_string(), json!(rank5 + 1));
    }

    let stamped_ranked: Vec<Value> = ranked
        .iter()
        .map(|r| {
            let mut copy = r.clone();
            let src = format!(
                "{}|{}",
                copy["gdc_project"].as_str().unwrap(),
                copy["mondo_id"].as_str().unwrap()
            );
            stamp_row_provenance(
                &mut copy,
                &src,
                Some("in_silico"),
                Some("antitumor"),
                LICENSE_LANE_PERMISSIVE,
            );
            Value::Object(copy)
        })
        .collect();

    let preprint_snapshot = scenario_snapshot(&raw_rows, &preprint_params)?;
    let direct_snapshot = scenario_snapshot(&raw_rows, &direct_params)?;
    let combined_snapshot = scenario_snapshot(&raw_rows, &combined_params)?;
    let primary_snapshot = scenario_snapshot(&raw_rows, &primary_params)?;

    let mut ferro_case = primary_snapshot.as_object().unwrap().clone();
    ferro_case.insert("pmid".to_string(), json!(FERRO_2018_PMID));
    ferro_case.insert("classification".to_string(), json!(PERTURBATION_CONCORDANT));
    ferro_case.insert("rescue_bonus_applied".to_string(), json!(false));
    ferro_case.insert("applied_in_primary_score".to_string(), json!(true));
    ferro_case.insert(
        "definition".to_string(),
        json!(
            "GPR55 knockout or antagonism together with CBD and gemcitabine is concordant target validation, not a knockout that reverses a cannabinoid effect, and it does not receive the rescue/KO bonus. The scores in this case are the primary scores."
        ),
    );

    let brca_raw = raw_rows
        .iter()
        .find(|r| r["gdc_project"].as_str() == Some("TCGA-BRCA"))
        .unwrap();
    let paad_raw = raw_rows
        .iter()
        .find(|r| r["gdc_project"].as_str() == Some("TCGA-PAAD"))
        .unwrap();
    let (brca_comp, _, _) = score_row(brca_raw, &primary_params)?;
    let (paad_comp, _, _) = score_row(paad_raw, &primary_params)?;

    let ot_break_even = |scheme: usize| -> Value {
        let (non_ot, non_ot_weight, current_weight) = if scheme == 4 {
            let v = 0.25
                * (brca_comp["antitumor_intent_trial_activity"].as_f64().unwrap()
                    - paad_comp["antitumor_intent_trial_activity"].as_f64().unwrap())
                + 0.25
                    * (brca_comp["peer_reviewed_experimental_literature"]
                        .as_f64()
                        .unwrap()
                        - paad_comp["peer_reviewed_experimental_literature"]
                            .as_f64()
                            .unwrap())
                + 0.30
                    * (brca_comp["bulk_tcga_rna_expression"].as_f64().unwrap()
                        - paad_comp["bulk_tcga_rna_expression"].as_f64().unwrap());
            (v, 0.80, 0.20)
        } else {
            let v = 0.20
                * (brca_comp["antitumor_intent_trial_activity"].as_f64().unwrap()
                    - paad_comp["antitumor_intent_trial_activity"].as_f64().unwrap())
                + 0.20
                    * (brca_comp["peer_reviewed_experimental_literature"]
                        .as_f64()
                        .unwrap()
                        - paad_comp["peer_reviewed_experimental_literature"]
                            .as_f64()
                            .unwrap())
                + 0.25
                    * (brca_comp["bulk_tcga_rna_expression"].as_f64().unwrap()
                        - paad_comp["bulk_tcga_rna_expression"].as_f64().unwrap())
                + 0.20
                    * (brca_comp["regimen_ddi_compatibility"].as_f64().unwrap()
                        - paad_comp["regimen_ddi_compatibility"].as_f64().unwrap());
            (v, 0.85, 0.15)
        };
        let normalized_non_ot = non_ot / non_ot_weight;
        let ot_delta = brca_comp["opentargets_official_with_indirect"]
            .as_f64()
            .unwrap()
            - paad_comp["opentargets_official_with_indirect"]
                .as_f64()
                .unwrap();
        let threshold = -normalized_non_ot / (ot_delta - normalized_non_ot);
        json!({
            "current_ot_weight": current_weight,
            "break_even_ot_weight": threshold,
            "leader_below_break_even": if normalized_non_ot < 0.0 { "TCGA-PAAD" } else { "TCGA-BRCA" },
            "leader_above_break_even": if ot_delta > normalized_non_ot { "TCGA-BRCA" } else { "TCGA-PAAD" },
        })
    };

    let peripheral_ranked: Vec<&Map<String, Value>> = ranked
        .iter()
        .filter(|r| r["compartment"].as_str() == Some("peripheral"))
        .collect();
    let working_pick = peripheral_ranked[0]["gdc_project"].as_str().unwrap();
    let alternate = peripheral_ranked[1]["gdc_project"].as_str().unwrap();

    let mut scenario_leaders = BTreeSet::new();
    for snap in [
        &primary_snapshot,
        &preprint_snapshot,
        &direct_snapshot,
        &combined_snapshot,
    ] {
        scenario_leaders.insert(snap["peripheral_leader_4comp"].as_str().unwrap().to_string());
        scenario_leaders.insert(snap["peripheral_leader_5comp"].as_str().unwrap().to_string());
    }
    scenario_leaders.insert(
        ferro_case["peripheral_leader_4comp"]
            .as_str()
            .unwrap()
            .to_string(),
    );
    scenario_leaders.insert(
        ferro_case["peripheral_leader_5comp"]
            .as_str()
            .unwrap()
            .to_string(),
    );
    scenario_leaders.remove("tie");

    let separation = separation_from_leaders(&scenario_leaders);
    let peripheral_reason = if separation == SEPARATION_WITHIN_SENSITIVITY_BAND {
        "The Breast/PDAC pair does not keep one leader across the primary 4-component score, the 5-component score, and the prespecified sensitivity cases, so the separation stays inside the sensitivity band."
    } else {
        "Prespecified sensitivities keep a single peripheral leader."
    };

    let score_display_policy = format!(
        "JSON stores full-precision floating-point scores. Human-readable tables round totals with display_rounded(..., {DISPLAY_TOTAL_PLACES}), subscores with display_rounded(..., {DISPLAY_SUBSCORE_PLACES}), Breast-minus-PDAC margins with display_rounded(..., {DISPLAY_MARGIN_PLACES}), and OT-weight break-even values with display_rounded(..., {DISPLAY_BREAK_EVEN_PLACES}). Ranks use full-precision scores."
    );

    Ok(json!({
        "schema_version": "3.1",
        "generated_utc": generated_utc,
        "score_display_policy": score_display_policy,
        "primary_scoring_policy": "Peer-reviewed, direct-cannabinoid, antitumor-endpoint records only. Preprints are retained in a separate sensitivity case. Multi-tumor papers credit every explicitly studied cohort. Out-of-scope, indirect-only, supportive-care, and ICI-interaction records are excluded.",
        "normalization_denominators": {
            "max_distinct_antitumor_studies": max_studies,
            "max_weighted_experimental_lit": max_lit_weighted,
            "max_weighted_experimental_lit_with_preprints": max_lit_weighted_with_preprints,
            "max_official_opentargets_therap_sum": py_round(max_ot, 4),
            "max_direct_opentargets_therap_sum": py_round(max_direct_ot, 4),
        },
        "scoring_weights_primary_4comp_no_safety": {
            "antitumor_intent_trial_activity": 0.25,
            "peer_reviewed_experimental_literature": 0.25,
            "opentargets_official_with_indirect": 0.20,
            "bulk_tcga_rna_expression": 0.30,
        },
        "scoring_weights_sensitivity_5comp_with_safety": {
            "antitumor_intent_trial_activity": 0.20,
            "peer_reviewed_experimental_literature": 0.20,
            "opentargets_official_with_indirect": 0.15,
            "bulk_tcga_rna_expression": 0.25,
            "regimen_ddi_compatibility": 0.20,
        },
        "supportive_care_separation_note": "Antitumor-intent clinical studies and experimental antitumor literature are scored separately from supportive-care evidence. Supportive-care trials (weight 0.00) are tracked in supportive_care_trials_count_excluded_from_score. ICI-interaction records use endpoint_class=ici_interaction and are not counted as antitumor efficacy.",
        "opentargets_usage_note": "The 12-target sum is a repository-defined gene-set statistic, not an Open Targets disease score. Default disease-side associations include ontology-descendant evidence; direct enableIndirect:false scores are reported as a sensitivity case. The former TNBC add-on was removed because the parent breast carcinoma association can already include TNBC descendant evidence.",
        "sensitivity_cases": {
            "including_preprints": preprint_snapshot,
            "direct_opentargets_only": direct_snapshot,
            "including_preprints_and_direct_opentargets": combined_snapshot,
            SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD: Value::Object(ferro_case),
            "opentargets_weight_break_even": {
                "peripheral_pair": ["TCGA-BRCA", "TCGA-PAAD"],
                "four_component": ot_break_even(4),
                "five_component": ot_break_even(5),
            },
        },
        "gate1_decision": {
            "cns_lock": {"gdc_project": "TCGA-GBM", "status": "locked"},
            "peripheral": {
                "status": PERIPHERAL_STATUS_PROVISIONAL,
                "separation": separation,
                "leader_4comp": primary_snapshot["peripheral_leader_4comp"],
                "leader_5comp": primary_snapshot["peripheral_leader_5comp"],
                "working_pick": working_pick,
                "alternate": alternate,
                "basis": "4-component order is the primary sort. It is not a hard peripheral lock.",
                "reason": peripheral_reason,
            },
            "gate2_requirement": "Run both peripheral candidates through the same prespecified Phase 3 / Gate 2 comparison before a hard peripheral lock.",
            "sensitivity_leaders": {
                "including_preprints": {
                    "leader_4comp": preprint_snapshot["peripheral_leader_4comp"],
                    "leader_5comp": preprint_snapshot["peripheral_leader_5comp"],
                },
                "direct_opentargets_only": {
                    "leader_4comp": direct_snapshot["peripheral_leader_4comp"],
                    "leader_5comp": direct_snapshot["peripheral_leader_5comp"],
                },
                "including_preprints_and_direct_opentargets": {
                    "leader_4comp": combined_snapshot["peripheral_leader_4comp"],
                    "leader_5comp": combined_snapshot["peripheral_leader_5comp"],
                },
                SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD: {
                    "leader_4comp": primary_snapshot["peripheral_leader_4comp"],
                    "leader_5comp": primary_snapshot["peripheral_leader_5comp"],
                },
            },
        },
        "rankings": stamped_ranked,
    }))
}

pub fn verify_row_list(name: &str, rows: &[Value], expected_lane: &str) -> Result<()> {
    let required = [
        "source_id",
        "evidence_tier",
        "endpoint_class",
        "license_lane",
        "provenance_sha256",
    ];
    rows.par_iter().enumerate().try_for_each(|(idx, row)| {
        let obj = row
            .as_object()
            .with_context(|| format!("{name}[{idx}] must be JSON object"))?;
        let missing: Vec<&str> = required
            .iter()
            .copied()
            .filter(|k| !obj.contains_key(*k))
            .collect();
        if !missing.is_empty() {
            bail!("{name}[{idx}] missing fields: {missing:?}");
        }
        let src = obj["source_id"].as_str().unwrap_or("");
        if src.is_empty() {
            bail!("{name}[{idx}] empty source_id");
        }
        match &obj["evidence_tier"] {
            Value::Null => {}
            Value::String(s)
                if matches!(s.as_str(), "in_vitro" | "in_vivo" | "in_silico" | "clinical") => {}
            other => bail!("{name}[{idx}] invalid evidence_tier: {other}"),
        }
        match &obj["endpoint_class"] {
            Value::Null => {}
            Value::String(s)
                if matches!(
                    s.as_str(),
                    "antitumor" | "supportive_care" | "ici_interaction"
                ) => {}
            other => bail!("{name}[{idx}] invalid endpoint_class: {other}"),
        }
        let lane = obj["license_lane"].as_str().unwrap_or("");
        if lane != expected_lane {
            bail!("{name}[{idx}] lane {lane} != {expected_lane}");
        }
        let expected_hash = canonical_row_sha256(obj);
        let actual_hash = obj["provenance_sha256"].as_str().unwrap_or("");
        if actual_hash != expected_hash {
            bail!("{name}[{idx}] row content hash mismatch: {actual_hash} != {expected_hash}");
        }
        Ok(())
    })
}

pub fn verify_gate1_decision_record(
    progress: &Value,
    ranking: &Value,
    mirror_text: &str,
) -> Result<()> {
    let gate = &progress["gates"]["gate1"];
    if gate["gate_id"].as_str() != Some("gate1") {
        bail!("gates.gate1.gate_id must be gate1");
    }
    if gate["status"].as_str() != Some("passed_provisional") {
        bail!("Gate 1 status must stay passed_provisional while the peripheral lock is deferred");
    }
    let rankings_arr = ranking["rankings"]
        .as_array()
        .context("ranking.rankings must be array")?;
    let mut rankings_by_proj: HashMap<&str, &Value> = HashMap::new();
    let mut rank1_projects = BTreeSet::new();
    for row in rankings_arr {
        let proj = row["gdc_project"].as_str().context("missing gdc_project")?;
        rankings_by_proj.insert(proj, row);
        if row["rank_4comp_no_safety"].as_u64() == Some(1)
            || row["rank_5comp_with_safety"].as_u64() == Some(1)
        {
            rank1_projects.insert(proj);
        }
    }
    let cns_proj = gate["cns_lock"]["gdc_project"]
        .as_str()
        .context("missing gates.gate1.cns_lock.gdc_project")?;
    let expected_rank1: BTreeSet<&str> = [cns_proj].into_iter().collect();
    if rank1_projects != expected_rank1 {
        bail!("Recorded CNS lock must be the sole rank-1 cohort on both scores");
    }
    let cns_row = rankings_by_proj[cns_proj];
    if cns_row["rank_4comp_no_safety"].as_u64() != Some(1)
        || cns_row["rank_5comp_with_safety"].as_u64() != Some(1)
    {
        bail!("Recorded CNS lock is not rank 1 on both scores");
    }
    if gate["cns_lock"]["status"].as_str() != Some("locked")
        || gate["cns_lock"]["lock"].as_str() != Some("hard")
    {
        bail!("Recorded CNS lock must stay hard and locked");
    }
    if Some(cns_proj) != ranking["gate1_decision"]["cns_lock"]["gdc_project"].as_str() {
        bail!("PROGRESS CNS lock does not match 2e");
    }
    if ranking["gate1_decision"]["cns_lock"]["status"].as_str() != Some("locked") {
        bail!("2e CNS lock status drifted");
    }

    let peripheral = &gate["peripheral"];
    if peripheral["disposition"].as_str() != Some(PERIPHERAL_STATUS_PROVISIONAL) {
        bail!("Gate 1 peripheral disposition must stay provisional_no_hard_lock");
    }
    if peripheral["disposition"].as_str()
        != ranking["gate1_decision"]["peripheral"]["status"].as_str()
    {
        bail!("PROGRESS peripheral disposition does not match 2e");
    }
    if ranking["gate1_decision"]["peripheral"]["separation"].as_str()
        != Some(SEPARATION_WITHIN_SENSITIVITY_BAND)
    {
        bail!("2e peripheral separation is not within the sensitivity band");
    }
    let band: BTreeSet<String> = ranking["sensitivity_cases"]["opentargets_weight_break_even"]
        ["peripheral_pair"]
        .as_array()
        .context("missing peripheral_pair")?
        .iter()
        .filter_map(|v| v.as_str().map(str::to_string))
        .collect();
    let cand_set: BTreeSet<String> = peripheral["candidates"]
        .as_array()
        .context("missing peripheral.candidates")?
        .iter()
        .filter_map(|v| v.as_str().map(str::to_string))
        .collect();
    if band.len() != 2 || cand_set != band {
        bail!("Peripheral candidates must be exactly the two within-sensitivity-band cohorts");
    }
    let decision = &ranking["gate1_decision"]["peripheral"];
    let l4 = decision["leader_4comp"].as_str().unwrap_or("");
    let l5 = decision["leader_5comp"].as_str().unwrap_or("");
    if !band.contains(l4) || !band.contains(l5) {
        bail!("Primary peripheral leaders left the recorded candidate pair");
    }
    if peripheral["deferred_to"].as_str() != Some("phase3_gate2") {
        bail!("Peripheral hard lock must stay deferred to phase3_gate2");
    }

    let frozen = gate["frozen_scores"]["cohorts"]
        .as_object()
        .context("missing frozen_scores.cohorts")?;
    let mut expected_frozen = band.clone();
    expected_frozen.insert(cns_proj.to_string());
    let frozen_keys: BTreeSet<String> = frozen.keys().cloned().collect();
    if frozen_keys != expected_frozen {
        bail!("Frozen scores must cover the CNS lock and the two peripheral candidates");
    }
    for (project, scores) in frozen {
        let row = rankings_by_proj[project.as_str()];
        for field in [
            "gate1_score_4comp_no_safety",
            "gate1_score_5comp_with_safety",
        ] {
            let s_val = scores[field]
                .as_f64()
                .with_context(|| format!("missing frozen {field} for {project}"))?;
            let r_val = row[field]
                .as_f64()
                .with_context(|| format!("missing ranking {field} for {project}"))?;
            if s_val != r_val {
                bail!("Frozen {field} for {project} does not match 2e");
            }
            if display_rounded(s_val, DISPLAY_TOTAL_PLACES)
                != display_rounded(r_val, DISPLAY_TOTAL_PLACES)
            {
                bail!("Display-rounded {field} for {project} does not match 2e");
            }
            let rendered = format_python_float(s_val);
            let disp = display_rounded(s_val, DISPLAY_TOTAL_PLACES);
            if !mirror_text.contains(&rendered) || !mirror_text.contains(&disp) {
                bail!("Decision mirror drifted for {project} {field}");
            }
        }
    }

    let source_commit = gate["source_commit"]
        .as_str()
        .context("missing source_commit")?;
    if source_commit.len() != 40 || !source_commit.chars().all(|c| matches!(c, '0'..='9' | 'a'..='f')) {
        bail!("source_commit must be a 40-character hex SHA");
    }

    let mut required_mirror: Vec<String> = vec![
        gate["gate_id"].as_str().unwrap_or("").to_string(),
        gate["status"].as_str().unwrap_or("").to_string(),
        gate["decision_utc"].as_str().unwrap_or("").to_string(),
        gate["decided_by"].as_str().unwrap_or("").to_string(),
        source_commit.to_string(),
        cns_proj.to_string(),
        gate["cns_lock"]["lock"].as_str().unwrap_or("").to_string(),
        gate["cns_lock"]["status"].as_str().unwrap_or("").to_string(),
        peripheral["disposition"].as_str().unwrap_or("").to_string(),
        peripheral["deferred_to"].as_str().unwrap_or("").to_string(),
        gate["scoring_spec"].as_str().unwrap_or("").to_string(),
        gate["dossier"].as_str().unwrap_or("").to_string(),
        gate["frozen_scores"]["source"]
            .as_str()
            .unwrap_or("")
            .to_string(),
        gate["decision_mirror"].as_str().unwrap_or("").to_string(),
    ];
    for c in cand_set {
        required_mirror.push(c);
    }
    if let Some(prov_map) = gate["provenance"].as_object() {
        for v in prov_map.values() {
            if let Some(s) = v.as_str() {
                required_mirror.push(s.to_string());
            }
        }
    }
    let missing: Vec<String> = required_mirror
        .into_iter()
        .filter(|item| !mirror_text.contains(item.as_str()))
        .collect();
    if !missing.is_empty() {
        bail!("Decision mirror missing {missing:?}");
    }
    Ok(())
}

fn table_lines(lines: &[&str]) -> Vec<String> {
    lines
        .iter()
        .filter(|ln| ln.trim_start().starts_with('|'))
        .map(|ln| (*ln).to_string())
        .collect()
}

fn require_substrings(line: &str, pieces: &[String], label: &str) -> Result<()> {
    let missing: Vec<&str> = pieces
        .iter()
        .map(String::as_str)
        .filter(|p| !line.contains(p))
        .collect();
    if !missing.is_empty() {
        bail!("{label} missing {missing:?} in {line}");
    }
    Ok(())
}

fn find_table_row(lines: &[&str], token_a: &str, token_b: &str) -> Result<String> {
    let matches: Vec<&&str> = lines
        .iter()
        .filter(|ln| ln.contains(token_a) && ln.contains(token_b))
        .collect();
    if matches.is_empty() {
        bail!("Missing table row containing {token_a} and {token_b}");
    }
    Ok((**matches.last().unwrap()).to_string())
}

pub fn assert_values_close(a: &Value, b: &Value, path: &str) -> Result<()> {
    match (a, b) {
        (Value::Null, Value::Null) => Ok(()),
        (Value::Bool(x), Value::Bool(y)) if x == y => Ok(()),
        (Value::String(x), Value::String(y)) if x == y => Ok(()),
        (Value::Number(x), Value::Number(y)) => {
            if let (Some(ix), Some(iy)) = (x.as_i64(), y.as_i64()) {
                if ix == iy {
                    return Ok(());
                }
                bail!("mismatch at {path}: {ix} != {iy}");
            }
            if let (Some(ux), Some(uy)) = (x.as_u64(), y.as_u64()) {
                if ux == uy {
                    return Ok(());
                }
                bail!("mismatch at {path}: {ux} != {uy}");
            }
            if let (Some(fx), Some(fy)) = (x.as_f64(), y.as_f64()) {
                if is_close(fx, fy, 1e-12, 1e-12) {
                    return Ok(());
                }
                bail!("float mismatch at {path}: {fx} != {fy}");
            }
            bail!("number mismatch at {path}: {x} != {y}");
        }
        (Value::Array(xa), Value::Array(ya)) => {
            if xa.len() != ya.len() {
                bail!("array len mismatch at {path}: {} != {}", xa.len(), ya.len());
            }
            for (i, (x, y)) in xa.iter().zip(ya.iter()).enumerate() {
                assert_values_close(x, y, &format!("{path}[{i}]"))?;
            }
            Ok(())
        }
        (Value::Object(xm), Value::Object(ym)) => {
            if xm.len() != ym.len() {
                let k1: BTreeSet<&String> = xm.keys().collect();
                let k2: BTreeSet<&String> = ym.keys().collect();
                bail!("object keys mismatch at {path}: {k1:?} != {k2:?}");
            }
            for (k, xv) in xm {
                if k == "provenance_sha256" {
                    continue;
                }
                let yv = ym
                    .get(k)
                    .with_context(|| format!("missing key {path}.{k}"))?;
                assert_values_close(xv, yv, &format!("{path}.{k}"))?;
            }
            Ok(())
        }
        _ => bail!("value mismatch at {path}: {a} != {b}"),
    }
}

pub fn verify_gate1_integrity(repo_root: &Path) -> Result<()> {
    let out = repo_root.join("data").join("curated");
    let d1a_t = read_json_file(&out.join("1a_target_panel_standardized.json"))?;
    let d1a_o = read_json_file(&out.join("1a_tumor_tissue_ontologies.json"))?;
    let d1b = read_json_file(&out.join("1b_clinical_trials.json"))?;
    let d1c = read_json_file(&out.join("1c_literature_mechanisms_ici.json"))?;
    let d1d_l = read_json_file(&out.join("1d_openfda_labels_ddi.json"))?;
    let d1d_f = read_json_file(&out.join("1d_openfda_faers_signals.json"))?;
    let d1e = read_json_file(&out.join("1e_citation_audit_summary.json"))?;
    let d2a = read_json_file(&out.join("2a_opentargets_pancancer.json"))?;
    let d2b_g = read_json_file(&out.join("2b_gtex_expression.json"))?;
    let d2b_h = read_json_file(&out.join("2b_hpa_cc_by_sa.json"))?;
    let d2c = read_json_file(&out.join("2c_pathways_ppi_go.json"))?;
    let d2d = read_json_file(&out.join("2d_somatic_tcga_cbioportal.json"))?;
    let d2e = read_json_file(&out.join("2e_gate1_ranking_table.json"))?;

    if out.join("2b_gtex_hpa_expression.json").exists() {
        bail!("Legacy mixed 2b_gtex_hpa_expression.json must not exist; HPA is CC-BY-SA 3.0");
    }

    verify_row_list("1a_targets", d1a_t["targets"].as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list("1a_tumors", d1a_o["tumors"].as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list(
        "1a_tissues",
        d1a_o["tissues_and_cells"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list("1b_trials", d1b.as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list("1c_lit", d1c.as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list("1d_labels", d1d_l["labels"].as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list(
        "1d_faers_drugs",
        d1d_f["drug_summaries"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "1d_faers_probes",
        d1d_f["oncology_and_control_co_exposure_probes"]
            .as_array()
            .unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list("1e_refs", d1e["references"].as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list("2a_targets", d2a["targets"].as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;
    verify_row_list(
        "2a_matrix",
        d2a["pan_cancer_tumor_matrix"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "2b_gtex",
        d2b_g["expression_profiles"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "2b_hpa",
        d2b_h["expression_profiles"].as_array().unwrap(),
        LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
    )?;
    verify_row_list(
        "2c_react_all",
        d2c["reactome_all17_fdr05"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "2c_react_ther",
        d2c["reactome_therapeutic12_fdr05"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "2c_quickgo",
        d2c["quickgo_experimental_annotations"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "2d_tcga",
        d2d["tcga_cohort_signals"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list(
        "2d_ccle",
        d2d["ccle_cell_line_signals"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    verify_row_list("2e_rankings", d2e["rankings"].as_array().unwrap(), LICENSE_LANE_PERMISSIVE)?;

    for row in d2a["pan_cancer_tumor_matrix"].as_array().unwrap() {
        let obj = row.as_object().unwrap();
        if !obj.contains_key("direct_sum_official_therapeutic_ot_score")
            || !obj.contains_key("direct_official_scores_by_gene")
        {
            bail!(
                "2a direct-association sensitivity missing for {:?}",
                row["tumor_name"]
            );
        }
    }

    let gen_utc = d2e["generated_utc"]
        .as_str()
        .context("missing generated_utc in 2e")?;
    let recomputed = build_ranking_document(repo_root, &out, gen_utc)?;
    verify_row_list(
        "recomputed_2e_rankings",
        recomputed["rankings"].as_array().unwrap(),
        LICENSE_LANE_PERMISSIVE,
    )?;
    assert_values_close(&recomputed, &d2e, "2e")
        .context("Recomputed Gate 1 ranking does not match 2e_gate1_ranking_table.json")?;

    if d2e["sensitivity_cases"]
        .get("breast_with_tnbc_mondo_0005494_addon")
        .is_some()
    {
        bail!("TNBC add-on must be removed because ontology descendants are already included");
    }

    let rankings_arr = d2e["rankings"].as_array().unwrap();
    let rankings: HashMap<&str, &Value> = rankings_arr
        .iter()
        .map(|r| (r["gdc_project"].as_str().unwrap(), r))
        .collect();
    if rankings["TCGA-GBM"]["rank_4comp_no_safety"].as_u64() != Some(1)
        || rankings["TCGA-GBM"]["rank_5comp_with_safety"].as_u64() != Some(1)
    {
        bail!("GBM must remain rank 1 on both primary scores");
    }

    let peripheral = &d2e["gate1_decision"]["peripheral"];
    if peripheral["status"].as_str() != Some(PERIPHERAL_STATUS_PROVISIONAL) {
        bail!("Peripheral hard lock must remain deferred");
    }
    if peripheral["separation"].as_str() != Some(SEPARATION_WITHIN_SENSITIVITY_BAND) {
        bail!("Peripheral separation must be marked within the sensitivity band");
    }
    if separation_from_leaders(&peripheral_leaders_in_record(&d2e)?)
        != SEPARATION_WITHIN_SENSITIVITY_BAND
    {
        bail!("Peripheral within-band flag is not justified by the stored sensitivity leaders");
    }

    let mut ordered = rankings_arr.clone();
    ordered.sort_by_key(|r| r["rank_4comp_no_safety"].as_u64().unwrap());
    let peripheral_rows: Vec<&Value> = ordered
        .iter()
        .filter(|r| r["compartment"].as_str() == Some("peripheral"))
        .collect();
    if peripheral["working_pick"].as_str() != peripheral_rows[0]["gdc_project"].as_str() {
        bail!("working_pick must match the primary 4-component peripheral order");
    }
    if peripheral["alternate"].as_str() != peripheral_rows[1]["gdc_project"].as_str() {
        bail!("alternate must match the second primary 4-component peripheral cohort");
    }
    let l4 = peripheral["leader_4comp"].as_str().unwrap_or("");
    let l5 = peripheral["leader_5comp"].as_str().unwrap_or("");
    if !PERIPHERAL_PAIR.contains(&l4) || !PERIPHERAL_PAIR.contains(&l5) {
        bail!("Peripheral leaders must stay inside the Breast/PDAC pair");
    }

    let sens_obj = d2e["sensitivity_cases"]
        .as_object()
        .context("missing sensitivity_cases")?;
    let missing_cases: Vec<&str> = REQUIRED_SENSITIVITY_CASES
        .iter()
        .copied()
        .filter(|k| !sens_obj.contains_key(*k))
        .collect();
    if !missing_cases.is_empty() {
        bail!("Missing sensitivity cases: {missing_cases:?}");
    }

    let ferro = &d2e["sensitivity_cases"][SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD];
    if ferro["rescue_bonus_applied"].as_bool().unwrap_or(true)
        || ferro["classification"].as_str() != Some("concordant_target_validation")
        || !ferro["applied_in_primary_score"].as_bool().unwrap_or(false)
    {
        bail!("Ferro 2018 sensitivity case must withhold the rescue bonus inside the primary score");
    }
    for proj in ["TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"] {
        let tracked = &ferro["tracked_scores"][proj];
        if tracked["score_4comp_no_safety"] != rankings[proj]["gate1_score_4comp_no_safety"] {
            bail!("Ferro withheld-bonus 4-component score drifted for {proj}");
        }
        if tracked["score_5comp_with_safety"] != rankings[proj]["gate1_score_5comp_with_safety"] {
            bail!("Ferro withheld-bonus 5-component score drifted for {proj}");
        }
        if proj == "TCGA-GBM"
            && (tracked["rank_4comp_no_safety"].as_u64() != Some(1)
                || tracked["rank_5comp_with_safety"].as_u64() != Some(1))
        {
            bail!("GBM must remain rank 1 when the Ferro rescue bonus is withheld");
        }
    }

    for key in [
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    ] {
        let case = &d2e["sensitivity_cases"][key];
        let gbm_case = &case["tracked_scores"]["TCGA-GBM"];
        if gbm_case["rank_4comp_no_safety"].as_u64() != Some(1)
            || gbm_case["rank_5comp_with_safety"].as_u64() != Some(1)
        {
            bail!("GBM must remain rank 1 in sensitivity case {key}");
        }
        let cl4 = case["peripheral_leader_4comp"].as_str().unwrap_or("");
        let cl5 = case["peripheral_leader_5comp"].as_str().unwrap_or("");
        if !PERIPHERAL_PAIR.contains(&cl4) || !PERIPHERAL_PAIR.contains(&cl5) {
            bail!("Sensitivity leaders left the Breast/PDAC pair in {key}");
        }
    }

    let d1c_arr = d1c.as_array().unwrap();
    let required_review_fields = [
        "peer_review_status",
        "study_design",
        "scope_status",
        "evidence_direction",
        "tumor_attributions",
        "include_in_primary_score",
        "include_in_preprint_sensitivity",
    ];
    let mut by_pmid: HashMap<String, &Value> = HashMap::new();
    for rec in d1c_arr {
        let obj = rec.as_object().unwrap();
        let rec_id = obj["record_id"].as_str().unwrap_or("");
        if obj.contains_key("abstract_excerpt") {
            bail!("Copyrightable abstract_excerpt present on {rec_id}");
        }
        if obj.get("is_review_or_editorial").and_then(|v| v.as_bool()).unwrap_or(false)
            && !obj["evidence_tier"].is_null()
        {
            bail!("Review/editorial {rec_id} has experimental tier {}", obj["evidence_tier"]);
        }
        let missing_rf: Vec<&str> = required_review_fields
            .iter()
            .copied()
            .filter(|k| !obj.contains_key(*k))
            .collect();
        if !missing_rf.is_empty() {
            bail!("1c {rec_id} missing review fields: {missing_rf:?}");
        }
        let in_primary = obj["include_in_primary_score"].as_bool().unwrap_or(false);
        if in_primary && obj["peer_review_status"].as_str() != Some("peer_reviewed") {
            bail!("Non-peer-reviewed record in primary score: {rec_id}");
        }
        if in_primary && obj["scope_status"].as_str() != Some("direct_cannabinoid") {
            bail!("Non-direct record in primary score: {rec_id}");
        }
        if let Some(pmid) = obj.get("pmid").and_then(|v| v.as_str()) {
            by_pmid.insert(pmid.to_string(), rec);
        }
    }

    for pmid in ["37062216", "38683724"] {
        let r = by_pmid.get(pmid).with_context(|| format!("missing PMID {pmid}"))?;
        if r["scope_status"].as_str() != Some("out_of_scope")
            || r["include_in_primary_score"].as_bool().unwrap_or(true)
        {
            bail!("Out-of-scope false positive not excluded: PMID {pmid}");
        }
    }
    if by_pmid["42613898"]["scope_status"].as_str() != Some("indirect_endocannabinoid") {
        bail!("Berberine indirect-scope record not labeled");
    }
    if by_pmid["41233461"]["evidence_tier"].as_str() != Some("in_vitro") {
        bail!("PMID 41233461 must be in_vitro");
    }
    if by_pmid["33477420"]["primary_tumor"].as_str() != Some("cns_other") {
        bail!("PMID 33477420 must not be scored as GBM");
    }
    if by_pmid["40766353"]["peer_review_status"].as_str() != Some("preprint")
        || by_pmid["40766353"]["include_in_primary_score"].as_bool().unwrap_or(true)
    {
        bail!("PMID 40766353 preprint policy not applied");
    }
    if !by_pmid["40766353"]["include_in_preprint_sensitivity"]
        .as_bool()
        .unwrap_or(false)
    {
        bail!("PMID 40766353 must remain in preprint sensitivity");
    }
    let attrs_36254639: HashSet<&str> = by_pmid["36254639"]["tumor_attributions"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|v| v.as_str())
        .collect();
    let expected_attrs: HashSet<&str> = ["pancreatic_cancer", "breast_cancer"].into_iter().collect();
    if attrs_36254639 != expected_attrs {
        bail!("PMID 36254639 multi-tumor attribution missing");
    }
    for pmid in ["30670598", "32872248"] {
        let r = by_pmid[pmid];
        if r["endpoint_class"].as_str() != Some("ici_interaction")
            || r["include_in_primary_score"].as_bool().unwrap_or(true)
        {
            bail!("ICI interaction record misclassified as antitumor: PMID {pmid}");
        }
    }

    let dos_text = fs::read_to_string(repo_root.join("dossiers").join("gate1_pancancer_ranking.md"))?;
    let doc_text = fs::read_to_string(repo_root.join("docs").join("GATE1_SCORING.md"))?;
    let dos_lines: Vec<&str> = dos_text.lines().collect();
    let doc_lines: Vec<&str> = doc_text.lines().collect();

    for r in rankings_arr {
        let proj = r["gdc_project"].as_str().unwrap();
        let mondo = r["mondo_id"].as_str().unwrap();
        let s4 = display_rounded(r["gate1_score_4comp_no_safety"].as_f64().unwrap(), DISPLAY_TOTAL_PLACES);
        let s5 = display_rounded(r["gate1_score_5comp_with_safety"].as_f64().unwrap(), DISPLAY_TOTAL_PLACES);
        let ot4 = format!("{:.4}", r["opentargets_official_therap_sum"].as_f64().unwrap());
        let lit = format!(
            "{} ({})",
            r["experimental_antitumor_lit_count"].as_u64().unwrap(),
            r["verified_receptor_rescue_ko_count"].as_u64().unwrap()
        );
        let subscore_text: Vec<String> = [
            "antitumor_intent_trial_activity",
            "peer_reviewed_experimental_literature",
            "opentargets_official_with_indirect",
            "bulk_tcga_rna_expression",
            "regimen_ddi_compatibility",
        ]
        .iter()
        .map(|name| display_rounded(r["subscores"][name].as_f64().unwrap(), DISPLAY_SUBSCORE_PLACES))
        .collect();

        for (label, lines) in [("dossier", &dos_lines), ("GATE1_SCORING", &doc_lines)] {
            let proj_tag = format!("`{proj}`");
            let matches: Vec<String> = table_lines(lines)
                .into_iter()
                .filter(|ln| ln.contains(&proj_tag) && ln.contains(mondo))
                .collect();
            if matches.is_empty() {
                bail!("Missing ranking row in {label} for {proj}");
            }
            for line in &matches {
                require_substrings(line, &[s4.clone(), s5.clone()], &format!("{label} score row {proj}"))?;
            }
            let detail: Vec<&String> = matches
                .iter()
                .filter(|ln| ln.contains(&lit) && ln.contains(&ot4))
                .collect();
            if detail.is_empty() {
                bail!("Ranking detail drift in {label} for {proj}");
            }
            if label == "GATE1_SCORING" {
                require_substrings(
                    detail.last().unwrap(),
                    &subscore_text,
                    &format!("GATE1_SCORING subscores {proj}"),
                )?;
            }
            if label == "dossier" {
                let support_cell = format!(
                    "| {} | {} | {} |",
                    r["antitumor_distinct_studies_count"].as_u64().unwrap(),
                    r["supportive_care_trials_count_excluded_from_score"]
                        .as_u64()
                        .unwrap(),
                    lit
                );
                if !detail.iter().any(|ln| ln.contains(&support_cell)) {
                    bail!("Dossier supportive/literature drift for {proj}");
                }
            }
        }

        let dos_som = find_table_row(
            &dos_lines,
            &format!("| `{proj}` | {} |", r["tcga_n"].as_u64().unwrap()),
            &format!("({:.2})", r["tcga_cnr2_p90_rsem"].as_f64().unwrap()),
        )?;
        let expected_cells = [
            format!("{:.1}", r["tcga_cnr1_med_rsem"].as_f64().unwrap()),
            format!(
                "{:.1} ({:.2})",
                r["tcga_cnr2_med_rsem"].as_f64().unwrap(),
                r["tcga_cnr2_p90_rsem"].as_f64().unwrap()
            ),
            format!("{:.1}", r["tcga_gpr55_med_rsem"].as_f64().unwrap()),
            format!("{:.1}", r["tcga_trpv2_med_rsem"].as_f64().unwrap()),
            format!("{:.1}", r["tcga_pparg_med_rsem"].as_f64().unwrap()),
            format!("{:.1}", r["tcga_faah_med_rsem"].as_f64().unwrap()),
            format!("{:.1}", r["tcga_mgll_med_rsem"].as_f64().unwrap()),
            format!("{:.1}", r["tcga_abcb1_med_rsem"].as_f64().unwrap()),
            format!("{:.1}", r["tcga_abcg2_med_rsem"].as_f64().unwrap()),
        ];
        for cell in expected_cells {
            if !dos_som.contains(&cell) {
                bail!("Somatic table drift in dossier for {proj}: missing {cell} in {dos_som}");
            }
        }
    }

    let scenario_keys = [
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    ];
    for (label, lines, full_text) in [
        ("dossier", &dos_lines, &dos_text),
        ("GATE1_SCORING", &doc_lines, &doc_text),
    ] {
        if !full_text.contains(PERIPHERAL_STATUS_PROVISIONAL)
            || !full_text.contains(SEPARATION_WITHIN_SENSITIVITY_BAND)
        {
            bail!("{label} does not record the provisional within-band peripheral decision");
        }
        let tbl = table_lines(lines);
        for key in scenario_keys {
            let case = &d2e["sensitivity_cases"][key];
            let mut pieces = vec![key.to_string()];
            for proj in ["TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"] {
                let tracked = &case["tracked_scores"][proj];
                pieces.push(display_rounded(
                    tracked["score_4comp_no_safety"].as_f64().unwrap(),
                    DISPLAY_TOTAL_PLACES,
                ));
                pieces.push(display_rounded(
                    tracked["score_5comp_with_safety"].as_f64().unwrap(),
                    DISPLAY_TOTAL_PLACES,
                ));
            }
            let rows: Vec<&String> = tbl.iter().filter(|ln| ln.contains(key)).collect();
            if rows.is_empty() {
                bail!("{label} missing sensitivity row {key}");
            }
            if !rows
                .iter()
                .any(|ln| pieces.iter().all(|p| ln.contains(p.as_str())))
            {
                bail!("{label} sensitivity scores drifted for {key}");
            }
            let margin_4 = display_rounded(
                case["breast_minus_pdac_4comp"].as_f64().unwrap(),
                DISPLAY_MARGIN_PLACES,
            );
            let margin_5 = display_rounded(
                case["breast_minus_pdac_5comp"].as_f64().unwrap(),
                DISPLAY_MARGIN_PLACES,
            );
            if !full_text.contains(&margin_4) || !full_text.contains(&margin_5) {
                bail!("{label} missing Breast-minus-PDAC margins for {key}: {margin_4}, {margin_5}");
            }
        }
        let break_even = &d2e["sensitivity_cases"]["opentargets_weight_break_even"];
        for scheme in ["four_component", "five_component"] {
            let shown = display_rounded(
                break_even[scheme]["break_even_ot_weight"].as_f64().unwrap(),
                DISPLAY_BREAK_EVEN_PLACES,
            );
            if !full_text.contains(&shown) {
                bail!("{label} missing break-even display {shown}");
            }
        }
    }

    let manifest_text = fs::read_to_string(out.join("MANIFEST.sha256"))?;
    let manifest_pairs: Vec<(&str, &str)> = manifest_text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(|trimmed| {
            let mut parts = trimmed.split_whitespace();
            let digest = parts.next().context("bad manifest line")?;
            let name = parts.next().context("bad manifest filename")?;
            Ok((digest, name))
        })
        .collect::<Result<Vec<_>>>()?;
    manifest_pairs.par_iter().try_for_each(|(digest, name)| {
        let actual = sha256_file(&out.join(name))?;
        if actual != *digest {
            bail!("MANIFEST.sha256 mismatch for {name}");
        }
        Ok(())
    })?;

    let progress = read_json_file(&out.join("PROGRESS.json"))?;
    let mirror_text =
        fs::read_to_string(repo_root.join("docs").join("gate_decisions").join("gate1.md"))?;
    verify_gate1_decision_record(&progress, &d2e, &mirror_text)?;
    let mut progress_checks: Vec<(&str, &str)> = Vec::new();
    for step in progress["steps"]
        .as_object()
        .context("PROGRESS.steps must be object")?
        .values()
    {
        for output in step["outputs"]
            .as_array()
            .context("step outputs must be array")?
        {
            let rel = output["path"].as_str().context("missing output path")?;
            let expected = output["sha256"].as_str().context("missing output sha256")?;
            progress_checks.push((rel, expected));
        }
    }
    progress_checks.par_iter().try_for_each(|(rel, expected)| {
        let actual = sha256_file(&repo_root.join(rel))?;
        if actual != *expected {
            bail!("PROGRESS.json hash mismatch for {rel}");
        }
        Ok(())
    })?;

    Ok(())
}

use crate::http::{IngestHttp, build_url, load_config_json, stamp_value, write_pretty_json};
use anyhow::Result;
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, utc_now_iso};
use regex::{Regex, RegexBuilder};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct ExtraCancerQuery {
    pub condition: String,
    pub intervention: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CohortKeywordRule {
    pub project: String,
    pub keywords: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct TumorGroupRule {
    pub label: String,
    pub keywords: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase1ClinicalTrialsConfig {
    pub schema_version: String,
    pub ct_fields: String,
    pub interventions: Vec<String>,
    pub extra_cancer_queries: Vec<ExtraCancerQuery>,
    pub excluded_non_oncology_or_acronym_ncts: Vec<String>,
    pub study_group_collapse: HashMap<String, String>,
    pub verified_supportive_overrides: HashMap<String, String>,
    pub verified_antitumor_intent_ncts: Vec<String>,
    pub cohort_keyword_rules: Vec<CohortKeywordRule>,
    pub tumor_group_rules: Vec<TumorGroupRule>,
}

pub struct TrialsSummary {
    pub total_trials: usize,
    pub antitumor_count: usize,
    pub distinct_antitumor_groups: usize,
    pub safety_primary_count: usize,
}

pub struct TrialRegexes {
    pub cannabinoid: Regex,
    pub cannabinoid_strict: Regex,
    pub false_pos: Regex,
    pub antitumor_outcome: Regex,
    pub supportive: Regex,
    pub safety_primary: Regex,
    pub efficacy_primary: Regex,
    pub gvhd: Regex,
    pub ici: Regex,
    pub direct_antitumor: Regex,
    pub pain: Regex,
    pub cinv: Regex,
    pub cachexia: Regex,
    pub symptom: Regex,
}

impl TrialRegexes {
    pub fn compile() -> Self {
        let re_ci = |pat: &str| {
            RegexBuilder::new(pat)
                .case_insensitive(true)
                .build()
                .expect("valid clinical trial regex")
        };
        Self {
            cannabinoid: re_ci(
                r"\b(cannab\w*|tetrahydrocannabinol|dronabinol|nabilone|nabiximols|sativex|marinol|syndros|cesamet|epidiolex|dexanabinol|marijuana|marihuana|\bthc\b|\bcbd\b|\bcbg\b|\bcbn\b|endocannabinoid|namisol|tn-tc11g|tn-tc11m|art27\.13|art26\.12|lenabasum|ajulemic|gwp42003|brc-001|ppp001|ppp005)\b",
            ),
            cannabinoid_strict: re_ci(
                r"\b(cannab\w*|tetrahydrocannabinol|dronabinol|nabilone|nabiximols|sativex|marijuana|dexanabinol|tn-tc11g)\b",
            ),
            false_pos: re_ci(
                r"\b(common bile duct|bile duct|biliary|cholangiocarcinoma|choledocholithiasis|total hip|total hemoglobin|tetrahydrocurcumin|tetrahydrocortisol)\b",
            ),
            antitumor_outcome: re_ci(
                r"\b(overall survival|progression[- ]free survival|\bpfs\b|\bos\b|objective response|tumor response|tumour response|complete response|partial response|disease control|recist|rano|anti[- ]?tumor|antitumor|anti[- ]?cancer|anticancer|tumor growth|tumour growth|tumor size|tumor volume|ki-?67|apoptosis|biochemical recurrence|psa response|psa progression|minimal residual disease|disease[- ]free survival|time to progression|event[- ]free survival|tumor regression|cytotoxic|maximum tolerated dose|dose[- ]limiting toxicit|\bmtd\b|\bdlt\b|recommended phase 2 dose|\brp2d\b|pathologic complete response|pcr rate|response rate|regimen-limiting toxicity)\b",
            ),
            supportive: re_ci(
                r"\b(pain|arthralgia|nausea|vomiting|emesis|cinv|appetite|anorexia|cachexia|weight loss|anxiety|distress|depression|insomnia|sleep|fatigue|neuropathy|cipn|symptom|palliative|quality of life|qol|mucositis|hot flash|xerostomia|dyspnea|spasticity|pruritus|graft[- ]versus[- ]host|gvhd|opioid|analges|comfort|well[- ]being|stress|mood|ptsd|fear of recurrence|sexual|behavioral|cannabis use|smoking cessation|vaping|substance use|patient education|survey|prevalence|adherence|caregiver)\b",
            ),
            safety_primary: re_ci(
                r"\b(adverse events?|dose[- ]limiting toxicit|\bdlt\b|maximum tolerated dose|\bmtd\b|regimen-limiting toxicity|safety|tolerability|ctcae)\b",
            ),
            efficacy_primary: re_ci(
                r"\b(overall survival|progression[- ]free survival|objective response|recist|response rate|tumor size|pathological complete response|pcr|cell proliferation|apoptosis)\b",
            ),
            gvhd: re_ci(r"\b(graft[- ]versus[- ]host|gvhd)\b"),
            ici: re_ci(
                r"\b(immunotherapy|checkpoint inhibitor|pd-?1|pd-?l1|pembrolizumab|nivolumab|atezolizumab|ipilimumab|\bici\b)\b",
            ),
            direct_antitumor: re_ci(
                r"\b(tn-tc11g|dexanabinol|sativex.*glioblastoma|nabiximols.*glioblastoma|aristocrat.*temozolomide|cannabidiol.*(prostate|breast cancer primary|solid tumor|multiple myeloma|glioblastoma|liver cancer)|cannabis oil.*liver cancer|bevacizumab and cannabinoids|quadrate combination.*cannabidiol|tolerability of cannabis.*concurrent chemoradiation.*glioblastoma)\b",
            ),
            pain: re_ci(r"\b(pain|arthralgia|opioid|analges|neuropathy|cipn)\b"),
            cinv: re_ci(r"\b(nausea|vomiting|emesis|cinv)\b"),
            cachexia: re_ci(r"\b(appetite|anorexia|cachexia|weight)\b"),
            symptom: re_ci(
                r"\b(anxiety|sleep|insomnia|distress|mood|depression|fatigue|symptom|quality of life|palliative)\b",
            ),
        }
    }
}

pub fn classify_tumor_group(
    rules: &[TumorGroupRule],
    conditions: &[String],
    title: &str,
) -> String {
    let blob = format!("{} | {title}", conditions.join(" | ")).to_lowercase();
    for rule in rules {
        if rule.keywords.iter().any(|kw| blob.contains(kw)) {
            return rule.label.clone();
        }
    }
    "other_oncology".to_string()
}

pub fn map_attributed_cohorts(
    rules: &[CohortKeywordRule],
    conditions: &[String],
    title: &str,
) -> Vec<String> {
    let blob = format!("{} | {title}", conditions.join(" | ")).to_lowercase();
    let mut matched = BTreeSet::new();
    for rule in rules {
        if rule.keywords.iter().any(|kw| blob.contains(kw)) {
            matched.insert(rule.project.clone());
        }
    }
    matched.into_iter().collect()
}

pub fn classify_primary_endpoint(regexes: &TrialRegexes, primary_outcomes: &[String]) -> String {
    let joined = primary_outcomes.join(" | ");
    if regexes.efficacy_primary.is_match(&joined) && !regexes.safety_primary.is_match(&joined) {
        "efficacy_or_biomarker".to_string()
    } else if regexes.safety_primary.is_match(&joined) {
        "safety_dlt_mtd".to_string()
    } else {
        "other_or_supportive".to_string()
    }
}

pub fn curate_trial_study(
    nct: &str,
    study: &Value,
    config: &Phase1ClinicalTrialsConfig,
    regexes: &TrialRegexes,
    now: &str,
) -> Result<Option<Value>> {
    let excluded: HashSet<&str> = config
        .excluded_non_oncology_or_acronym_ncts
        .iter()
        .map(String::as_str)
        .collect();
    if excluded.contains(nct) {
        return Ok(None);
    }
    let verified_antitumor: HashSet<&str> = config
        .verified_antitumor_intent_ncts
        .iter()
        .map(String::as_str)
        .collect();

    let ps = study
        .get("protocolSection")
        .and_then(|v| v.as_object())
        .cloned()
        .unwrap_or_default();
    let ident = ps.get("identificationModule");
    let status_mod = ps.get("statusModule");
    let design = ps.get("designModule");
    let cond_mod = ps.get("conditionsModule");
    let arms_mod = ps.get("armsInterventionsModule");
    let out_mod = ps.get("outcomesModule");
    let desc_mod = ps.get("descriptionModule");
    let spons_mod = ps.get("sponsorCollaboratorsModule");

    let brief_title = ident
        .and_then(|m| m.get("briefTitle"))
        .and_then(|v| v.as_str())
        .unwrap_or("");
    let official_title = ident
        .and_then(|m| m.get("officialTitle"))
        .and_then(|v| v.as_str())
        .unwrap_or("");
    let summary = desc_mod
        .and_then(|m| m.get("briefSummary"))
        .and_then(|v| v.as_str())
        .unwrap_or("");
    let conditions: Vec<String> = cond_mod
        .and_then(|m| m.get("conditions"))
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .filter_map(|s| s.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    let intr_names: Vec<String> = arms_mod
        .and_then(|m| m.get("interventions"))
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .map(|i| {
                    i.get("name")
                        .and_then(|v| v.as_str())
                        .unwrap_or("")
                        .to_string()
                })
                .collect()
        })
        .unwrap_or_default();

    let mut blob_parts = intr_names.clone();
    blob_parts.push(brief_title.to_string());
    blob_parts.push(official_title.to_string());
    blob_parts.push(summary.to_string());
    let intr_blob = blob_parts.join(" ");

    if !regexes.cannabinoid.is_match(&intr_blob) {
        return Ok(None);
    }
    if regexes.false_pos.is_match(&intr_blob) && !regexes.cannabinoid_strict.is_match(&intr_blob) {
        return Ok(None);
    }

    let prim_outcomes: Vec<String> = out_mod
        .and_then(|m| m.get("primaryOutcomes"))
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .map(|o| {
                    o.get("measure")
                        .and_then(|v| v.as_str())
                        .unwrap_or("")
                        .to_string()
                })
                .collect()
        })
        .unwrap_or_default();
    let prim_blob = prim_outcomes.join(" | ");
    let title_and_prim = format!("{brief_title} | {official_title} | {prim_blob}");
    let full_blob = format!("{title_and_prim} | {summary}");

    let is_gvhd = regexes.gvhd.is_match(&full_blob);
    let is_ici = regexes.ici.is_match(&full_blob);
    let has_antitumor = regexes.antitumor_outcome.is_match(&title_and_prim);
    let has_supportive_title = regexes
        .supportive
        .is_match(&format!("{brief_title} | {prim_blob}"));
    let is_direct_antitumor = regexes.direct_antitumor.is_match(&full_blob);
    let study_type = design
        .and_then(|m| m.get("studyType"))
        .and_then(|v| v.as_str())
        .unwrap_or("UNKNOWN");

    let (intent, subcat) = if let Some(over) = config.verified_supportive_overrides.get(nct) {
        ("supportive_care", over.as_str())
    } else if verified_antitumor.contains(nct) {
        ("antitumor_intent", "antitumor_intent_interventional")
    } else if is_gvhd {
        ("supportive_care", "gvhd_prophylaxis_or_treatment")
    } else if (is_direct_antitumor || (has_antitumor && !has_supportive_title))
        && study_type == "INTERVENTIONAL"
        && !has_supportive_title
    {
        ("antitumor_intent", "antitumor_intent_interventional")
    } else {
        let sub = if regexes.pain.is_match(&title_and_prim) {
            "pain_or_neuropathy"
        } else if regexes.cinv.is_match(&title_and_prim) {
            "cinv_nausea_vomiting"
        } else if regexes.cachexia.is_match(&title_and_prim) {
            "cachexia_anorexia"
        } else if is_ici {
            "ici_interaction_observational_or_avoidance"
        } else if regexes.symptom.is_match(&title_and_prim) {
            "symptom_qol_psychosocial"
        } else {
            "other_supportive_or_observational"
        };
        ("supportive_care", sub)
    };

    let endpoint_class = if intent == "antitumor_intent" {
        "antitumor"
    } else {
        "supportive_care"
    };
    let study_group_id = config
        .study_group_collapse
        .get(nct)
        .map(String::as_str)
        .unwrap_or(nct);
    let attributed_cohorts = map_attributed_cohorts(&config.cohort_keyword_rules, &conditions, brief_title);
    let primary_ep_cat = classify_primary_endpoint(regexes, &prim_outcomes);
    let phase = design
        .and_then(|m| m.get("phases"))
        .and_then(|v| v.as_array())
        .map(|arr| {
            let parts: Vec<&str> = arr.iter().filter_map(|x| x.as_str()).collect();
            if parts.is_empty() {
                "NA".to_string()
            } else {
                parts.join("/")
            }
        })
        .unwrap_or_else(|| "NA".to_string());

    let row = json!({
        "nct_id": nct,
        "study_group_id": study_group_id,
        "brief_title": brief_title,
        "trial_intent": intent,
        "intent_subcategory": subcat,
        "primary_endpoint_category": primary_ep_cat,
        "ici_related": is_ici,
        "study_type": study_type,
        "phase": phase,
        "overall_status": status_mod
            .and_then(|m| m.get("overallStatus"))
            .and_then(|v| v.as_str())
            .unwrap_or("UNKNOWN"),
        "tumor_group": classify_tumor_group(&config.tumor_group_rules, &conditions, brief_title),
        "attributed_cohorts": attributed_cohorts,
        "multi_tumor_cohort_count": attributed_cohorts.len(),
        "conditions": conditions,
        "interventions": intr_names,
        "primary_outcomes": prim_outcomes.iter().take(5).cloned().collect::<Vec<_>>(),
        "enrollment": design
            .and_then(|m| m.get("enrollmentInfo"))
            .and_then(|e| e.get("count"))
            .cloned()
            .unwrap_or(Value::Null),
        "start_date": status_mod
            .and_then(|m| m.get("startDateStruct"))
            .and_then(|s| s.get("date"))
            .cloned()
            .unwrap_or(Value::Null),
        "completion_date": status_mod
            .and_then(|m| m.get("completionDateStruct"))
            .and_then(|s| s.get("date"))
            .cloned()
            .unwrap_or(Value::Null),
        "lead_sponsor": spons_mod
            .and_then(|m| m.get("leadSponsor"))
            .and_then(|s| s.get("name"))
            .cloned()
            .unwrap_or(Value::Null),
        "has_results": study.get("hasResults").and_then(|v| v.as_bool()).unwrap_or(false),
        "url": format!("https://clinicaltrials.gov/study/{nct}"),
        "provenance": {
            "source_db": "ClinicalTrials.gov_APIv2",
            "source_id": nct,
            "paper_id": nct,
            "source_type": "registry",
            "retrieved_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "upstream_license": "Public_Domain_US_Gov",
        },
    });
    Ok(Some(stamp_value(
        row,
        nct,
        Some("clinical"),
        Some(endpoint_class),
        LICENSE_LANE_PERMISSIVE,
    )?))
}

async fn fetch_ct_page(
    http: &IngestHttp,
    cache_path: &Path,
    cond: &str,
    intr: &str,
    fields: &str,
    page_token: Option<&str>,
) -> Result<Value> {
    if cache_path.exists() {
        let txt = fs::read_to_string(cache_path)?;
        return Ok(serde_json::from_str(&txt)?);
    }
    let mut params = vec![
        ("query.cond", cond),
        ("query.intr", intr),
        ("fields", fields),
        ("pageSize", "100"),
        ("countTotal", "true"),
    ];
    if let Some(tok) = page_token {
        params.push(("pageToken", tok));
    }
    let url = build_url("https://clinicaltrials.gov/api/v2/studies", &params)?;
    http.get_json_cached(cache_path, &url).await
}

pub async fn run_phase1_clinical_trials(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<TrialsSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Phase1ClinicalTrialsConfig =
        load_config_json(repo_root, "phase1_clinical_trials.json")?;
    let http = IngestHttp::new(250)?;
    let now = utc_now_iso();

    for intr in &config.interventions {
        let mut page_token: Option<String> = None;
        let mut page = 0usize;
        loop {
            page += 1;
            let out_path = cache_dir.join(format!("ct_{intr}_p{page}.json"));
            let data = match fetch_ct_page(
                &http,
                &out_path,
                "neoplasms",
                intr,
                &config.ct_fields,
                page_token.as_deref(),
            )
            .await
            {
                Ok(v) => v,
                Err(_) if !out_path.exists() => break,
                Err(e) => return Err(e),
            };
            page_token = data
                .get("nextPageToken")
                .and_then(|v| v.as_str())
                .map(str::to_string);
            if page_token.is_none() || page >= 10 {
                break;
            }
        }
    }

    for extra in &config.extra_cancer_queries {
        let out_path = if extra.condition == "cancer" {
            cache_dir.join(format!("ct_cancer_{}.json", extra.intervention))
        } else {
            cache_dir.join(format!(
                "ct_extra_{}_{}.json",
                extra.condition, extra.intervention
            ))
        };
        let _ = fetch_ct_page(
            &http,
            &out_path,
            &extra.condition,
            &extra.intervention,
            &config.ct_fields,
            None,
        )
        .await;
    }

    let mut ct_files: Vec<_> = fs::read_dir(cache_dir)?
        .filter_map(|e| e.ok().map(|p| p.path()))
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .map(|n| n.starts_with("ct_") && n.ends_with(".json"))
                .unwrap_or(false)
        })
        .collect();
    ct_files.sort();

    let mut all_studies: BTreeMap<String, Value> = BTreeMap::new();
    for path in ct_files {
        let txt = fs::read_to_string(&path)?;
        let d: Value = serde_json::from_str(&txt)?;
        if let Some(studies) = d.get("studies").and_then(|v| v.as_array()) {
            for study in studies {
                if let Some(nct) = study
                    .get("protocolSection")
                    .and_then(|ps| ps.get("identificationModule"))
                    .and_then(|id| id.get("nctId"))
                    .and_then(|v| v.as_str())
                {
                    all_studies.insert(nct.to_string(), study.clone());
                }
            }
        }
    }

    let regexes = TrialRegexes::compile();
    let mut curated = Vec::new();
    let mut dropped = 0usize;
    for (nct, study) in &all_studies {
        match curate_trial_study(nct, study, &config, &regexes, &now)? {
            Some(row) => curated.push(row),
            None => dropped += 1,
        }
    }

    let mut counts_by_intent: BTreeMap<String, usize> = BTreeMap::new();
    let mut distinct_groups: BTreeSet<String> = BTreeSet::new();
    let mut safety_primary_ncts: Vec<String> = Vec::new();
    let mut antitumor_nct_ids: Vec<String> = Vec::new();
    let mut ici_related_nct_ids: Vec<String> = Vec::new();

    for row in &curated {
        if let Some(intent) = row.get("trial_intent").and_then(|v| v.as_str()) {
            *counts_by_intent.entry(intent.to_string()).or_insert(0) += 1;
        }
        let nct = row
            .get("nct_id")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        if row.get("ici_related").and_then(|v| v.as_bool()) == Some(true) {
            ici_related_nct_ids.push(nct.clone());
        }
        if row.get("endpoint_class").and_then(|v| v.as_str()) == Some("antitumor") {
            antitumor_nct_ids.push(nct.clone());
            if let Some(sg) = row.get("study_group_id").and_then(|v| v.as_str()) {
                distinct_groups.insert(sg.to_string());
            }
            if row
                .get("primary_endpoint_category")
                .and_then(|v| v.as_str())
                == Some("safety_dlt_mtd")
            {
                safety_primary_ncts.push(nct);
            }
        }
    }

    let summary = json!({
        "schema_version": "1.1",
        "generated_utc": now,
        "source": "ClinicalTrials.gov API v2 (cannabis-onc-ingest native Rust)",
        "total_trials": curated.len(),
        "excluded_false_positives_and_non_oncology": dropped,
        "counts_by_intent": counts_by_intent,
        "distinct_antitumor_study_groups_count": distinct_groups.len(),
        "collapsed_study_groups": {"GWCA1208": ["NCT01812603", "NCT01812616"]},
        "multi_tumor_attribution_rule": "Every antitumor-intent trial is credited equally (1 distinct study_group_id) to every surveyed TCGA cohort explicitly matched in its conditionsModule.conditions or briefTitle; NCT01812603 and NCT01812616 collapse to one study (GWCA1208).",
        "antitumor_safety_dlt_mtd_primary_ncts": safety_primary_ncts,
        "antitumor_safety_dlt_mtd_primary_count": safety_primary_ncts.len(),
        "antitumor_nct_ids": antitumor_nct_ids,
        "ici_related_nct_ids": ici_related_nct_ids,
    });

    write_pretty_json(&output_dir.join("1b_clinical_trials.json"), &Value::Array(curated.clone()))?;
    write_pretty_json(&output_dir.join("1b_clinical_trials_summary.json"), &summary)?;

    Ok(TrialsSummary {
        total_trials: curated.len(),
        antitumor_count: antitumor_nct_ids.len(),
        distinct_antitumor_groups: distinct_groups.len(),
        safety_primary_count: safety_primary_ncts.len(),
    })
}

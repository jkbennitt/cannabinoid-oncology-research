use crate::http::{IngestHttp, load_config_json, stamp_value, write_pretty_json};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, sha256_bytes, utc_now_iso};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3IciRecordSpec {
    pub pmid: String,
    pub record_id: String,
    pub study_category: String,
    pub expected_evidence_tier: Option<String>,
    pub endpoint_class: String,
    pub ici_signal: String,
    pub primary_target_axis: String,
    pub tumor_scope: String,
    pub model_or_cohort: String,
    pub cannabinoid_specificity: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3IciConfig {
    pub schema_version: String,
    pub scope_guardrail: String,
    pub records: Vec<Gate3IciRecordSpec>,
}

fn is_non_primary_pubtype(pubtypes: &[String], study_category: &str) -> bool {
    if matches!(
        study_category,
        "clinical_methodological_critique"
            | "clinical_practice_guideline"
            | "systematic_review"
            | "published_comment"
    ) {
        return true;
    }
    pubtypes.iter().any(|pt| {
        matches!(
            pt.as_str(),
            "Review"
                | "Systematic Review"
                | "Scoping Review"
                | "Practice Guideline"
                | "Guideline"
                | "Editorial"
                | "Comment"
                | "Letter"
                | "Published Erratum"
                | "Meta-Analysis"
                | "Retracted Publication"
                | "Retraction of Publication"
        )
    })
}

fn normalize_title_tokens(s: &str) -> BTreeSet<String> {
    s.to_ascii_lowercase()
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|t| t.len() >= 3)
        .map(str::to_string)
        .collect()
}

fn titles_match(a: &str, b: &str) -> bool {
    let ta = normalize_title_tokens(a);
    let tb = normalize_title_tokens(b);
    if ta.is_empty() || tb.is_empty() {
        return false;
    }
    let inter = ta.intersection(&tb).count() as f64;
    let union = ta.union(&tb).count() as f64;
    (inter / union) >= 0.55 || inter >= (ta.len().min(tb.len()) as f64 * 0.70)
}

async fn verify_doi_crossref_or_openalex(
    http: &IngestHttp,
    cache_dir: &Path,
    pmid: &str,
    doi: &str,
    pubmed_title: &str,
) -> Result<(bool, String, String)> {
    let cr_cache = cache_dir.join(format!("crossref_{pmid}.json"));
    let cr_url = format!("https://api.crossref.org/works/{doi}");
    if let Ok(Some(cr_val)) = http.get_json_cached_allow_404(&cr_cache, &cr_url).await {
        let cr_title = cr_val["message"]["title"]
            .as_array()
            .and_then(|a| a.first())
            .and_then(|v| v.as_str())
            .unwrap_or("");
        if !cr_title.is_empty() && titles_match(pubmed_title, cr_title) {
            let publisher = cr_val["message"]["publisher"]
                .as_str()
                .unwrap_or("CrossRef")
                .to_string();
            return Ok((true, "CrossRef".to_string(), publisher));
        }
    }

    let oa_cache = cache_dir.join(format!("openalex_{pmid}.json"));
    let oa_url = format!("https://api.openalex.org/works/https://doi.org/{doi}");
    if let Ok(Some(oa_val)) = http.get_json_cached_allow_404(&oa_cache, &oa_url).await {
        let oa_title = oa_val["title"].as_str().unwrap_or("");
        if !oa_title.is_empty() && titles_match(pubmed_title, oa_title) {
            return Ok((true, "OpenAlex".to_string(), "OpenAlex".to_string()));
        }
    }

    bail!("DOI {doi} for PMID:{pmid} failed CrossRef/OpenAlex title verification against '{pubmed_title}'")
}

async fn lookup_parent_cb2_polarity(
    http: &IngestHttp,
    cache_dir: &Path,
    parent_id: &str,
) -> Result<(String, usize, Vec<String>)> {
    let cache_path = cache_dir.join(format!("chembl_cb2_func_{parent_id}.json"));
    let url = format!(
        "https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={parent_id}&target_chembl_id=CHEMBL253&limit=50"
    );
    let data = http.get_json_cached(&cache_path, &url).await?;
    let acts = data
        .get("activities")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    let mut ag_hits = 0usize;
    let mut ant_hits = 0usize;
    let mut sample_types = BTreeSet::new();
    for act in &acts {
        let st = act
            .get("standard_type")
            .and_then(|v| v.as_str())
            .unwrap_or("");
        if !st.is_empty() {
            sample_types.insert(st.to_string());
        }
        let desc = act
            .get("assay_description")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        let comment = act
            .get("activity_comment")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        let combined = format!("{desc} {comment}");
        if combined.contains("inverse agonist") || combined.contains("antagonist") {
            ant_hits += 1;
        } else if combined.contains("agonist") && !combined.contains("antagonist") {
            ag_hits += 1;
        }
    }
    let polarity = if ag_hits > 0 && ant_hits == 0 {
        "agonist_reported_in_parent_chembl".to_string()
    } else if ant_hits > 0 && ag_hits == 0 {
        "inverse_agonist_or_antagonist_reported_in_parent_chembl".to_string()
    } else if ag_hits > 0 && ant_hits > 0 {
        "mixed_functional_annotations_in_parent_chembl".to_string()
    } else {
        "binding_only_functional_polarity_unknown".to_string()
    };
    Ok((polarity, acts.len(), sample_types.into_iter().collect()))
}

pub fn round4(x: f64) -> f64 {
    (x * 10_000.0).round() / 10_000.0
}

pub async fn ingest_gate3_ici_literature(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<(usize, usize)> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Gate3IciConfig = load_config_json(repo_root, "gate3_ici_literature_config.json")?;
    let http = IngestHttp::new(140)?;
    let now = utc_now_iso();

    let pmids: Vec<&str> = config.records.iter().map(|r| r.pmid.as_str()).collect();
    let esum_cache = cache_dir.join(format!("pubmed_esummary_g3b_{}.json", pmids.len()));
    let esum_url = format!(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={}",
        pmids.join(",")
    );
    let esum = http.get_json_cached(&esum_cache, &esum_url).await?;
    let res_obj = esum
        .get("result")
        .and_then(|v| v.as_object())
        .context("PubMed esummary missing result object")?;

    let mut verified_records: Vec<Value> = Vec::with_capacity(config.records.len());
    let mut counts_by_evidence_tier: BTreeMap<String, usize> = BTreeMap::new();
    let mut counts_by_endpoint_class: BTreeMap<String, usize> = BTreeMap::new();
    let mut counts_by_ici_signal: BTreeMap<String, usize> = BTreeMap::new();
    let mut clinical_primary_count = 0usize;
    let mut preclinical_in_vivo_count = 0usize;
    let mut preclinical_in_vitro_count = 0usize;
    let mut excluded_non_primary_count = 0usize;

    for rec in &config.records {
        let pm = res_obj
            .get(&rec.pmid)
            .with_context(|| format!("PMID:{} missing from PubMed esummary", rec.pmid))?;
        let title = pm["title"]
            .as_str()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .with_context(|| format!("PMID:{} missing title", rec.pmid))?;
        let journal = pm["source"].as_str().unwrap_or("").trim().to_string();
        let pubdate = pm["pubdate"].as_str().unwrap_or("");
        let year = pubdate
            .split_whitespace()
            .next()
            .and_then(|y| y.get(0..4))
            .and_then(|y| y.parse::<i64>().ok())
            .with_context(|| format!("PMID:{} missing publication year in '{pubdate}'", rec.pmid))?;
        let pubtypes: Vec<String> = pm["pubtype"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(|v| v.as_str().map(str::to_string))
                    .collect()
            })
            .unwrap_or_default();
        let doi = pm["articleids"]
            .as_array()
            .and_then(|arr| {
                arr.iter().find_map(|item| {
                    if item["idtype"].as_str() == Some("doi") {
                        item["value"].as_str().map(str::to_string)
                    } else {
                        None
                    }
                })
            })
            .with_context(|| format!("PMID:{} missing DOI in PubMed articleids", rec.pmid))?;
        let first_author = pm["authors"]
            .as_array()
            .and_then(|a| a.first())
            .and_then(|v| v["name"].as_str())
            .unwrap_or("Unknown")
            .to_string();

        let (doi_verified, verifier_source, publisher) =
            verify_doi_crossref_or_openalex(&http, cache_dir, &rec.pmid, &doi, title).await?;

        let non_primary = is_non_primary_pubtype(&pubtypes, &rec.study_category);
        let enforced_tier: Option<String> = if non_primary {
            None
        } else {
            rec.expected_evidence_tier.clone()
        };
        let included_primary = !non_primary && enforced_tier.is_some();

        match enforced_tier.as_deref() {
            Some("clinical") => clinical_primary_count += 1,
            Some("in_vivo") => preclinical_in_vivo_count += 1,
            Some("in_vitro") => preclinical_in_vitro_count += 1,
            _ => excluded_non_primary_count += 1,
        }
        let tier_key = enforced_tier.clone().unwrap_or_else(|| "null".to_string());
        *counts_by_evidence_tier.entry(tier_key).or_insert(0) += 1;
        *counts_by_endpoint_class
            .entry(rec.endpoint_class.clone())
            .or_insert(0) += 1;
        *counts_by_ici_signal
            .entry(rec.ici_signal.clone())
            .or_insert(0) += 1;

        let src_id = format!("PMID:{}", rec.pmid);
        let row = stamp_value(
            json!({
                "record_id": rec.record_id,
                "pmid": rec.pmid,
                "doi": doi,
                "title": title,
                "first_author": first_author,
                "journal": journal,
                "year": year,
                "pubmed_pubtype": pubtypes,
                "study_category": rec.study_category,
                "included_in_primary_ici_counts": included_primary,
                "ici_signal": rec.ici_signal,
                "primary_target_axis": rec.primary_target_axis,
                "tumor_scope": rec.tumor_scope,
                "model_or_cohort": rec.model_or_cohort,
                "cannabinoid_specificity": rec.cannabinoid_specificity,
                "citation_verified": true,
                "crossref_or_openalex_verified": doi_verified,
                "verification_registry": verifier_source,
                "publisher": publisher,
                "provenance": {
                    "source_db": format!("PubMed_esummary+{verifier_source}"),
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "Public_Domain_NCBI+CrossRef_Metadata",
                },
            }),
            &src_id,
            enforced_tier.as_deref(),
            Some(&rec.endpoint_class),
            LICENSE_LANE_PERMISSIVE,
        )?;
        verified_records.push(row);
    }

    let pkg5e: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("5e_gate3_evidence_package.json"),
    )?)?;
    let s5b: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("5b_docking_rankings.json"),
    )?)?;
    let mut docking_by_id: BTreeMap<String, Value> = BTreeMap::new();
    for c in s5b["candidates"]
        .as_array()
        .context("5b candidates missing")?
    {
        if let Some(cid) = c["candidate_id"].as_str() {
            docking_by_id.insert(cid.to_string(), c.clone());
        }
    }

    let leads = pkg5e["lead_gate3_evidence_candidates"]
        .as_array()
        .context("5e lead_gate3_evidence_candidates missing")?;
    let unique_parents: BTreeSet<String> = leads
        .iter()
        .filter_map(|l| l["parent_id"].as_str().map(str::to_string))
        .collect();
    let mut parent_polarity_map: BTreeMap<String, (String, usize, Vec<String>)> = BTreeMap::new();
    for pid in &unique_parents {
        let res = lookup_parent_cb2_polarity(&http, cache_dir, pid).await?;
        parent_polarity_map.insert(pid.clone(), res);
    }

    let mut per_lead_assessments: Vec<Value> = Vec::with_capacity(leads.len());
    for lead in leads {
        let cid = lead["candidate_id"]
            .as_str()
            .context("lead missing candidate_id")?;
        let pid = lead["parent_id"].as_str().context("lead missing parent_id")?;
        let dock = docking_by_id
            .get(cid)
            .with_context(|| format!("lead {cid} missing from 5b_docking_rankings.json"))?;
        let cb2_act = dock["receptor_poses"]["CNR2_active_agonist"]["affinity_kcal_mol"]
            .as_f64()
            .with_context(|| format!("missing CNR2_active_agonist affinity for {cid}"))?;
        let cb2_inact = dock["receptor_poses"]["CNR2_inactive_antagonist"]["affinity_kcal_mol"]
            .as_f64()
            .with_context(|| format!("missing CNR2_inactive_antagonist affinity for {cid}"))?;
        let cb1_act = dock["receptor_poses"]["CNR1_active_agonist"]["affinity_kcal_mol"]
            .as_f64()
            .with_context(|| format!("missing CNR1_active_agonist affinity for {cid}"))?;
        let state_gap = round4(cb2_act - cb2_inact);
        let cb2_cb1_gap = round4(cb2_act - cb1_act);

        let (parent_pol, act_count, st_types) = parent_polarity_map
            .get(pid)
            .cloned()
            .unwrap_or_else(|| ("unknown".to_string(), 0, Vec::new()));

        let gbm_el = lead["gbm_eligible"].as_bool().unwrap_or(false);
        let paad_el = lead["paad_eligible"].as_bool().unwrap_or(false);
        let brca_el = lead["brca_eligible"].as_bool().unwrap_or(false);

        let state_risk = ((-state_gap).clamp(0.0, 2.5)) / 2.5;
        let polarity_risk = if parent_pol == "agonist_reported_in_parent_chembl" {
            0.90
        } else if parent_pol == "inverse_agonist_or_antagonist_reported_in_parent_chembl" {
            0.25
        } else {
            0.55
        };
        let indication_ici_exposure_weight = if brca_el {
            0.85
        } else if gbm_el {
            0.65
        } else if paad_el {
            0.40
        } else {
            0.50
        };
        let risk_score = round4(
            0.40 * state_risk + 0.35 * polarity_risk + 0.25 * indication_ici_exposure_weight,
        );
        let risk_tier = if state_gap <= -1.0 && brca_el {
            "high_ici_blunting_caution"
        } else if risk_score >= 0.60 || state_gap <= -1.0 {
            "elevated_ici_blunting_caution"
        } else {
            "moderate_polarity_dependent_caution"
        };

        let mut required_assays = vec![
            "CB2 functional polarity assay (cAMP inhibition + beta-arrestin2 recruitment vs WIN 55,212-2 and SR144528)".to_string(),
            "Primary human CD8+ T-cell p-JAK1/p-STAT1 & IFN-gamma release assay (per PMID:35383142 and PMID:42748512)".to_string(),
        ];
        if gbm_el {
            required_assays.push(
                "Syngeneic murine GBM (GL261 or SB28) TAM + CD8+ T-cell profiling +/- anti-PD-1 (per PMID:38888628)".to_string(),
            );
        }
        if brca_el {
            required_assays.push(
                "Syngeneic murine TNBC (EMT6 or 4T1, HER2-negative) combination arm +/- anti-PD-L1 (per PMID:39226389 & PMID:35383142)".to_string(),
            );
        }
        if paad_el {
            required_assays.push(
                "Syngeneic murine PDAC (KPC) monotherapy vs gemcitabine; restrict anti-PD-1 interaction testing to dMMR/MSI-H arm".to_string(),
            );
        }

        let paradox_note = if state_gap <= -1.0 {
            format!(
                "Structural docking favors active-state CNR2 (6PT0) over inactive (5ZTY) by {state_gap:.2} kcal/mol (agonist-like profile). Per PMID:35383142 (CNR2-JAK1/STAT1 CD8+ T-cell suppression) and PMID:38888628 (GBM CB2 TAM suppression), CB2 agonism carries mechanistic anti-PD-1/PD-L1 blunting caution, although clinical observational studies remain mixed (detriment in PMID:30670598/32872248/39737331 vs null in PMID:36535195/39704258/40184324)."
            )
        } else {
            format!(
                "Active vs inactive CNR2 docking gap is {state_gap:.2} kcal/mol (equivocal/balanced 6PT0 vs 5ZTY). Experimental cAMP/beta-arrestin assay is mandatory to distinguish CB2 agonism (ICI-blunting caution per PMID:35383142) from neutral antagonism/inverse agonism (potential TME immune derepression per PMID:38888628), alongside mixed clinical cohorts (PMID:36535195/39704258/40184324)."
            )
        };

        let row = stamp_value(
            json!({
                "candidate_id": cid,
                "parent_id": pid,
                "eligible_contexts": {
                    "TCGA-GBM": gbm_el,
                    "TCGA-PAAD": paad_el,
                    "TCGA-BRCA": brca_el,
                },
                "cb2_active_dg_kcal": cb2_act,
                "cb2_inactive_dg_kcal": cb2_inact,
                "cb2_active_minus_inactive_kcal": state_gap,
                "cb2_over_cb1_active_ddg_kcal": cb2_cb1_gap,
                "parent_cb2_chembl_activity_count": act_count,
                "parent_cb2_assay_types": st_types,
                "parent_functional_polarity": parent_pol,
                "risk_model_type": "heuristic_structural_polarity_index_not_calibrated_clinical_risk",
                "mechanistic_ici_risk_score": risk_score,
                "mechanistic_ici_risk_tier": risk_tier,
                "mechanistic_paradox_assessment": paradox_note,
                "supporting_citation_pmids": [
                    "35383142",
                    "42748512",
                    "38888628",
                    "39226389",
                    "30670598",
                    "32872248",
                    "39737331",
                    "36535195",
                    "39704258",
                    "40184324"
                ],
                "required_wetlab_derisking_assays": required_assays,
            }),
            &format!("{cid}|{pid}"),
            Some("in_silico"),
            Some("ici_mechanistic_risk"),
            LICENSE_LANE_PERMISSIVE,
        )?;
        per_lead_assessments.push(row);
    }

    let digest_payload = json!({
        "citation_records": verified_records,
        "per_lead_mechanistic_risk": per_lead_assessments,
    });
    let digest_sha = sha256_bytes(serde_json::to_string(&digest_payload)?.as_bytes());

    let out_doc = json!({
        "schema_version": "1.0",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "scope_guardrail": config.scope_guardrail,
        "abstract_text_policy": "Publisher abstract prose omitted from curated JSON; primary PubMed esummary and CrossRef/OpenAlex metadata + structured classifications only.",
        "summary_counts": {
            "total_records": verified_records.len(),
            "clinical_primary_count": clinical_primary_count,
            "preclinical_in_vivo_count": preclinical_in_vivo_count,
            "preclinical_in_vitro_count": preclinical_in_vitro_count,
            "excluded_non_primary_count": excluded_non_primary_count,
            "counts_by_evidence_tier": counts_by_evidence_tier,
            "counts_by_endpoint_class": counts_by_endpoint_class,
            "counts_by_ici_signal": counts_by_ici_signal,
            "all_citations_verified": true,
        },
        "citation_records": verified_records,
        "per_lead_mechanistic_risk": per_lead_assessments,
        "deterministic_digest_sha256": digest_sha,
    });
    write_pretty_json(&output_dir.join("g3b_ici_interaction_evidence.json"), &out_doc)?;
    Ok((verified_records.len(), per_lead_assessments.len()))
}

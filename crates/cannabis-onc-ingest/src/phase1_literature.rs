use crate::http::{
    IngestHttp, build_url, extract_xml_blocks, load_config_json, stamp_value, strip_xml_tags,
    write_pretty_json,
};
use anyhow::Result;
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, utc_now_iso};
use regex::{Regex, RegexBuilder};
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

pub const PERTURBATION_NONE: &str = "none";
pub const PERTURBATION_RESCUE: &str = "receptor_rescue_or_ko";
pub const PERTURBATION_CONCORDANT: &str = "concordant_target_validation";

#[derive(Debug, Clone, Deserialize)]
pub struct PubmedQuerySpec {
    pub bucket: String,
    pub query: String,
    pub retmax: usize,
}

#[derive(Debug, Clone, Deserialize)]
pub struct SupplementalArticle {
    pub pmid: String,
    pub title: String,
    #[serde(default)]
    pub abstract_text: Option<String>,
    #[serde(rename = "abstract", default)]
    pub raw_abstract: Option<String>,
    #[serde(default)]
    pub doi: Option<String>,
    #[serde(default)]
    pub pubdate: Option<String>,
    #[serde(default)]
    pub authors: Vec<String>,
    #[serde(default)]
    pub journal: Option<String>,
    #[serde(default)]
    pub query_buckets: Vec<String>,
    #[serde(default)]
    pub pubtypes: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase1LiteratureConfig {
    pub schema_version: String,
    pub pubmed_queries: Vec<PubmedQuerySpec>,
    pub non_experimental_pubtypes: Vec<String>,
    pub manual_review_or_commentary_pmids: Vec<String>,
    pub receptor_rescue_or_ko_pmids: Vec<String>,
    pub concordant_target_validation_pmids: Vec<String>,
    pub rescue_ko_definition: String,
    pub out_of_scope_pmids: HashMap<String, String>,
    pub indirect_scope_pmids: HashMap<String, String>,
    pub curated_multi_tumor_attributions: HashMap<String, Vec<String>>,
    pub curated_direction_overrides: HashMap<String, String>,
    pub curated_direction_notes: HashMap<String, String>,
    pub curated_ici_signal_overrides: HashMap<String, String>,
    pub supplemental_pubmed_articles: Vec<SupplementalArticle>,
    pub curated_primary_tumor_overrides: HashMap<String, String>,
    pub curated_tier_endpoint_overrides: HashMap<String, (Option<String>, Option<String>)>,
}

pub struct LiteratureSummaryStats {
    pub total_records: usize,
    pub primary_scored: usize,
    pub rescue_count: usize,
    pub concordant_count: usize,
}

pub struct LitRegexes {
    pub mech_map: Vec<(&'static str, Regex)>,
    pub tumor_patterns: Vec<(&'static str, Regex)>,
    pub target_re: Regex,
    pub conc_re: Regex,
    pub supp_title_re: Regex,
    pub pubmed_review_title_re: Regex,
    pub oa_review_title_re: Regex,
    pub clinical_cohort_re: Regex,
    pub patient_with_re: Regex,
    pub preclinical_exclude_re: Regex,
    pub in_vivo_re: Regex,
    pub in_vitro_title_re: Regex,
    pub ici_worse_re: Regex,
    pub ici_synergy_re: Regex,
    pub year_re: Regex,
    pub digits_re: Regex,
    pub biorxiv_silico_re: Regex,
}

impl LitRegexes {
    pub fn compile() -> Self {
        let re_ci = |pat: &str| {
            RegexBuilder::new(pat)
                .case_insensitive(true)
                .build()
                .expect("valid literature regex")
        };
        let clinical_cohort_re = RegexBuilder::new(
            r"\b(pilot clinical study|phase\s*[123i]+|patients?\s+with\s+recurrent|retrospective|prospective cohort)\b|\bretrospectiv\w*\b.{0,160}\b(?:cohort|patients?)\b",
        )
        .case_insensitive(true)
        .dot_matches_new_line(true)
        .build()
        .expect("valid clinical cohort regex");

        Self {
            mech_map: vec![
                ("apoptosis", re_ci(r"\b(apoptos\w*|caspase|bax|bcl-2|cytochrome c|cell death)\b")),
                ("er_stress_autophagy", re_ci(r"\b(autophag\w*|er stress|endoplasmic reticulum|trib3|p8\b|nupr1|chop|atf4|akt/mtor|mtor|lc3)\b")),
                ("angiogenesis", re_ci(r"\b(angiogen\w*|vegf|vascular endothelial|neovascular|microvessel)\b")),
                ("metastasis_invasion", re_ci(r"\b(metastas\w*|invasion|migration|id-1|mmp-?2|mmp-?9|emt\b|epithelial[- ]mesenchymal)\b")),
                ("ici_immunomodulation", re_ci(r"\b(checkpoint|pd-?1|pd-?l1|nivolumab|pembrolizumab|ctla-?4|immunotherapy|cd8|t[- ]cell|tumor microenvironment|tme|macrophage|microglia)\b")),
            ],
            tumor_patterns: vec![
                ("glioblastoma_or_cns", re_ci(r"\b(glioblastoma|glioma|gbm|astrocytoma|medulloblastoma|brain tumor)\b")),
                ("breast_cancer", re_ci(r"\b(breast cancer|mammary|tnbc|triple[- ]negative|her2)\b")),
                ("pancreatic_cancer", re_ci(r"\b(pancreatic cancer|pancreatic ductal adenocarcinoma|pdac|panc-1|mia paca)\b")),
                ("colorectal_cancer", re_ci(r"\b(colorectal|colon cancer|rectal cancer|crc)\b")),
                ("lung_cancer", re_ci(r"\b(lung cancer|nsclc|non-small cell lung)\b")),
                ("melanoma", re_ci(r"\b(melanoma|a375)\b")),
                ("prostate_cancer", re_ci(r"\b(prostate cancer|prostate carcinoma|pc-3)\b")),
                ("hepatocellular_carcinoma", re_ci(r"\b(hepatocellular|liver cancer|hcc)\b")),
                ("hematologic_malignancy", re_ci(r"\b(leukemia|leukaemia|lymphoma|myeloma|aml|dlbcl)\b")),
                ("renal_cell_carcinoma", re_ci(r"\b(renal cell|kidney cancer|rcc)\b")),
                ("pan_cancer_or_solid", re_ci(r"\b(cancer|tumor|tumour|carcinoma|oncology|malignan\w*)\b")),
            ],
            target_re: re_ci(
                r"\b(CB1|CB2|CNR1|CNR2|GPR55|GPR18|GPR119|TRPV1|TRPV2|TRPA1|TRPM8|PPAR[Gγ]|PPAR-?gamma|FAAH|MGLL|MAGL|ABCB1|P-gp|ABCG2|BCRP)\b",
            ),
            conc_re: re_ci(r"(\d+(?:\.\d+)?)\s*(nM|µM|μM|uM|mM)"),
            supp_title_re: re_ci(
                r"\b(antidepressant|neuropathic pain|symptom management|palliative|pain relief|nausea|vomiting|cachexia|insomnia|anxiety|pneumonitis)\b",
            ),
            pubmed_review_title_re: re_ci(r"\b(review|meta-analysis|editorial|overview|perspective)\b"),
            oa_review_title_re: re_ci(r"\b(review|minireview|guide to pharmacology)\b"),
            clinical_cohort_re,
            patient_with_re: re_ci(r"\bpatients?\s+with\b"),
            preclinical_exclude_re: re_ci(r"\b(mouse|mice|murine|xenograft|cell line|in vitro)\b"),
            in_vivo_re: re_ci(r"\b(xenograft|orthotopic|mouse|mice|murine|in vivo|rat)\b"),
            in_vitro_title_re: re_ci(r"\bin vitro\b"),
            ici_worse_re: re_ci(
                r"\b(worse|reduced|decreased|inferior|impaired|blunt\w*|suppress\w*|inhibit\w*.*t[- ]cell|lower response|shorter.*survival|negative\w*.*associat|detrimental|no significant beneficial)\b",
            ),
            ici_synergy_re: re_ci(r"\b(synerg\w*|enhanc\w*|improv\w*|sensitiz\w*)\b"),
            year_re: Regex::new(r"(19|20)\d{2}").expect("valid year regex"),
            digits_re: Regex::new(r"\D+").expect("valid digits regex"),
            biorxiv_silico_re: re_ci(r"\b(mendelian randomization|bioinformatics|microbiome)\b"),
        }
    }
}

pub fn classify_primary_tumor(
    config: &Phase1LiteratureConfig,
    regexes: &LitRegexes,
    pmid: Option<&str>,
    title: &str,
    abstract_text: &str,
) -> (String, Vec<String>) {
    let blob = format!("{title} {abstract_text}");
    let tumors: Vec<String> = regexes
        .tumor_patterns
        .iter()
        .filter(|(_, rx)| rx.is_match(&blob))
        .map(|(k, _)| (*k).to_string())
        .collect();
    if let Some(pm) = pmid
        && let Some(ov) = config.curated_primary_tumor_overrides.get(pm)
    {
        return (ov.clone(), tumors);
    }
    if let Some((k, _)) = regexes
        .tumor_patterns
        .iter()
        .find(|(k, rx)| *k != "pan_cancer_or_solid" && rx.is_match(title))
    {
        return ((*k).to_string(), tumors);
    }
    if let Some(spec) = tumors.iter().find(|t| t.as_str() != "pan_cancer_or_solid") {
        return (spec.clone(), tumors);
    }
    let primary = tumors
        .first()
        .cloned()
        .unwrap_or_else(|| "unspecified".to_string());
    (primary, tumors)
}

pub fn derive_peer_review_status(row: &Map<String, Value>) -> &'static str {
    let pubtypes = row
        .get("pubmed_publication_types")
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .filter_map(|x| x.as_str())
                .collect::<Vec<_>>()
                .join(" ")
                .to_lowercase()
        })
        .unwrap_or_default();
    let journal = row
        .get("journal")
        .and_then(|v| v.as_str())
        .unwrap_or("")
        .to_lowercase();
    let sources = row
        .get("source_databases")
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .filter_map(|x| x.as_str())
                .collect::<Vec<_>>()
                .join(" ")
                .to_lowercase()
        })
        .unwrap_or_default();
    if pubtypes.contains("preprint")
        || journal.contains("preprint")
        || sources.contains("biorxiv")
        || sources.contains("medrxiv")
    {
        return "preprint";
    }
    let has_pmid = row
        .get("pmid")
        .and_then(|v| v.as_str())
        .map(|s| !s.is_empty())
        .unwrap_or(false);
    let has_doi = row
        .get("doi")
        .and_then(|v| v.as_str())
        .map(|s| !s.is_empty())
        .unwrap_or(false);
    if has_pmid || has_doi {
        "peer_reviewed"
    } else {
        "unknown"
    }
}

pub fn derive_study_design(row: &Map<String, Value>) -> &'static str {
    if row
        .get("is_review_or_editorial")
        .and_then(|v| v.as_bool())
        == Some(true)
    {
        return "review_or_editorial";
    }
    let tier = row.get("evidence_tier").and_then(|v| v.as_str());
    let pubtypes = row
        .get("pubmed_publication_types")
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .filter_map(|x| x.as_str())
                .collect::<Vec<_>>()
                .join(" ")
                .to_lowercase()
        })
        .unwrap_or_default();
    match tier {
        Some("clinical") => {
            if pubtypes.contains("clinical trial") || pubtypes.contains("randomized controlled trial")
            {
                "interventional_clinical_trial"
            } else if pubtypes.contains("observational") {
                "observational_human"
            } else {
                "human_clinical_or_cohort"
            }
        }
        Some("in_vivo") => "preclinical_in_vivo",
        Some("in_vitro") => "preclinical_in_vitro",
        Some("in_silico") => "computational",
        _ => "bibliographic_or_unclassified",
    }
}

pub fn perturbation_class(config: &Phase1LiteratureConfig, pmid: Option<&str>) -> &'static str {
    let pm = pmid.unwrap_or("");
    if config.receptor_rescue_or_ko_pmids.iter().any(|p| p == pm) {
        PERTURBATION_RESCUE
    } else if config
        .concordant_target_validation_pmids
        .iter()
        .any(|p| p == pm)
    {
        PERTURBATION_CONCORDANT
    } else {
        PERTURBATION_NONE
    }
}

pub fn classify_ici_signal(
    regexes: &LitRegexes,
    pmid: Option<&str>,
    mechs: &[String],
    blob: &str,
) -> &'static str {
    if pmid == Some("40109334") {
        return "no_clinical_benefit_and_cb2_immunosuppression_concern";
    }
    if !mechs.iter().any(|m| m == "ici_immunomodulation") {
        return "not_applicable";
    }
    if regexes.ici_worse_re.is_match(blob) {
        return "potential_blunting_or_worse_outcome";
    }
    if regexes.ici_synergy_re.is_match(blob) {
        return "potential_synergy_or_enhancement";
    }
    "mixed_or_descriptive"
}

pub fn apply_review_metadata(row: &mut Map<String, Value>, config: &Phase1LiteratureConfig) {
    let pmid = row
        .get("pmid")
        .and_then(|v| v.as_str())
        .unwrap_or("")
        .to_string();
    if let Some(ov) = config.curated_primary_tumor_overrides.get(&pmid) {
        row.insert("primary_tumor".to_string(), Value::String(ov.clone()));
    }
    if let Some((t_ov, e_ov)) = config.curated_tier_endpoint_overrides.get(&pmid) {
        row.insert(
            "evidence_tier".to_string(),
            t_ov.as_ref().map(|s| Value::String(s.clone())).unwrap_or(Value::Null),
        );
        row.insert(
            "endpoint_class".to_string(),
            e_ov.as_ref().map(|s| Value::String(s.clone())).unwrap_or(Value::Null),
        );
    }

    let is_rev = row
        .get("is_review_or_editorial")
        .and_then(|v| v.as_bool())
        == Some(true);
    let tier = row.get("evidence_tier").and_then(|v| v.as_str()).map(str::to_string);
    if is_rev {
        row.insert(
            "evidence_type".to_string(),
            Value::String("review_or_editorial".to_string()),
        );
    } else if let Some(ref t) = tier {
        let ev_type = match t.as_str() {
            "clinical" => Some("human_clinical_or_cohort"),
            "in_vivo" => Some("preclinical_in_vivo_and_in_vitro"),
            "in_vitro" => Some("preclinical_in_vitro"),
            "in_silico" => Some("computational"),
            _ => None,
        };
        if let Some(et) = ev_type {
            row.insert("evidence_type".to_string(), Value::String(et.to_string()));
        }
    }

    let tumor_attributions: Vec<String> = if let Some(multi) = config.curated_multi_tumor_attributions.get(&pmid) {
        multi.clone()
    } else {
        let primary = row.get("primary_tumor").and_then(|v| v.as_str()).unwrap_or("");
        if matches!(primary, "" | "unspecified" | "non_oncology" | "pan_cancer_or_solid") {
            Vec::new()
        } else {
            vec![primary.to_string()]
        }
    };
    row.insert("tumor_attributions".to_string(), json!(tumor_attributions));

    let peer_status = derive_peer_review_status(row);
    row.insert("peer_review_status".to_string(), Value::String(peer_status.to_string()));
    let study_design = derive_study_design(row);
    row.insert("study_design".to_string(), Value::String(study_design.to_string()));

    let primary_tumor = row
        .get("primary_tumor")
        .and_then(|v| v.as_str())
        .unwrap_or("")
        .to_string();
    let endpoint = row
        .get("endpoint_class")
        .and_then(|v| v.as_str())
        .unwrap_or("")
        .to_string();
    let scope_status = if config.out_of_scope_pmids.contains_key(&pmid) {
        "out_of_scope"
    } else if config.indirect_scope_pmids.contains_key(&pmid) {
        "indirect_endocannabinoid"
    } else if primary_tumor == "non_oncology" {
        "non_oncology"
    } else if is_rev {
        "review_or_editorial"
    } else if endpoint == "ici_interaction" {
        "interaction_safety"
    } else if endpoint == "supportive_care" {
        "supportive_care"
    } else if endpoint == "antitumor" {
        "direct_cannabinoid"
    } else {
        "bibliographic_or_unclassified"
    };
    row.insert("scope_status".to_string(), Value::String(scope_status.to_string()));

    let direction = if let Some(ov) = config.curated_direction_overrides.get(&pmid) {
        ov.as_str()
    } else if matches!(scope_status, "out_of_scope" | "indirect_endocannabinoid" | "non_oncology") {
        "not_applicable"
    } else if endpoint == "ici_interaction" {
        "interaction_only"
    } else if endpoint == "supportive_care" {
        "supportive_care"
    } else {
        "not_assessed"
    };
    row.insert("evidence_direction".to_string(), Value::String(direction.to_string()));
    row.insert(
        "direction_note".to_string(),
        config
            .curated_direction_notes
            .get(&pmid)
            .map(|s| Value::String(s.clone()))
            .unwrap_or(Value::Null),
    );
    let scope_note = config
        .out_of_scope_pmids
        .get(&pmid)
        .or_else(|| config.indirect_scope_pmids.get(&pmid))
        .map(|s| Value::String(s.clone()))
        .unwrap_or(Value::Null);
    row.insert("scope_note".to_string(), scope_note);

    if let Some(ici_ov) = config.curated_ici_signal_overrides.get(&pmid) {
        row.insert("ici_interaction_signal".to_string(), Value::String(ici_ov.clone()));
    } else if scope_status == "out_of_scope" {
        row.insert(
            "ici_interaction_signal".to_string(),
            Value::String("not_applicable".to_string()),
        );
    }

    let tier_ok = matches!(tier.as_deref(), Some("in_vitro") | Some("in_vivo") | Some("clinical"));
    let eligible = !is_rev
        && tier_ok
        && endpoint == "antitumor"
        && scope_status == "direct_cannabinoid"
        && !matches!(direction, "does_not_support" | "not_applicable");
    row.insert(
        "include_in_primary_score".to_string(),
        Value::Bool(eligible && peer_status == "peer_reviewed"),
    );
    row.insert(
        "include_in_preprint_sensitivity".to_string(),
        Value::Bool(eligible && matches!(peer_status, "peer_reviewed" | "preprint")),
    );
    row.insert(
        "review_metadata_version".to_string(),
        Value::String("gate1_review_v1".to_string()),
    );
}

fn parse_pubmed_efetch_xml(xml: &str) -> Vec<Value> {
    let mut articles = Vec::new();
    for block in extract_xml_blocks(xml, "PubmedArticle") {
        let medline = extract_xml_blocks(&block, "MedlineCitation")
            .into_iter()
            .next()
            .unwrap_or_else(|| block.clone());
        let pmid = extract_xml_blocks(&medline, "PMID")
            .into_iter()
            .next()
            .map(|s| strip_xml_tags(&s))
            .unwrap_or_default();
        if pmid.is_empty() {
            continue;
        }
        let title = extract_xml_blocks(&medline, "ArticleTitle")
            .into_iter()
            .next()
            .map(|s| strip_xml_tags(&s))
            .unwrap_or_default();
        let abstract_parts: Vec<String> = extract_xml_blocks(&medline, "AbstractText")
            .into_iter()
            .map(|s| strip_xml_tags(&s))
            .collect();
        let abstract_text = abstract_parts.join(" ");
        let journal = extract_xml_blocks(&medline, "Journal")
            .into_iter()
            .next()
            .and_then(|j| extract_xml_blocks(&j, "Title").into_iter().next())
            .map(|s| strip_xml_tags(&s));
        let year = extract_xml_blocks(&medline, "PubDate")
            .into_iter()
            .next()
            .and_then(|pd| extract_xml_blocks(&pd, "Year").into_iter().next())
            .map(|s| strip_xml_tags(&s))
            .unwrap_or_default();
        let mut doi = String::new();
        for id_block in extract_xml_blocks(&block, "ArticleId") {
            let trimmed = strip_xml_tags(&id_block);
            if trimmed.starts_with("10.") {
                doi = trimmed;
                break;
            }
        }
        let mut authors = Vec::new();
        for auth in extract_xml_blocks(&medline, "Author") {
            let last = extract_xml_blocks(&auth, "LastName")
                .into_iter()
                .next()
                .map(|s| strip_xml_tags(&s))
                .unwrap_or_default();
            let init = extract_xml_blocks(&auth, "Initials")
                .into_iter()
                .next()
                .map(|s| strip_xml_tags(&s))
                .unwrap_or_default();
            if !last.is_empty() {
                authors.push(if init.is_empty() {
                    last
                } else {
                    format!("{last} {init}")
                });
            }
        }
        articles.push(json!({
            "pmid": pmid,
            "title": title,
            "abstract": abstract_text,
            "doi": doi,
            "pubdate": year,
            "authors": authors,
            "journal": journal,
        }));
    }
    articles
}

fn sorted_files_matching(dir: &Path, prefix: &str, suffix: &str) -> Result<Vec<std::path::PathBuf>> {
    let mut out: Vec<_> = fs::read_dir(dir)?
        .filter_map(|e| e.ok().map(|p| p.path()))
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .map(|n| n.starts_with(prefix) && n.ends_with(suffix))
                .unwrap_or(false)
        })
        .collect();
    out.sort();
    Ok(out)
}

async fn ensure_literature_caches(
    http: &IngestHttp,
    cache_dir: &Path,
    pubtypes_json: &Path,
    config: &Phase1LiteratureConfig,
) -> Result<()> {
    for q in &config.pubmed_queries {
        let out = cache_dir.join(format!("pm_search_{}.json", q.bucket));
        if !out.exists() {
            let retmax_str = q.retmax.to_string();
            let url = build_url(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                &[
                    ("db", "pubmed"),
                    ("term", &q.query),
                    ("retmax", &retmax_str),
                    ("retmode", "json"),
                ],
            )?;
            let raw: Value = serde_json::from_str(&http.get_text(&url).await?)?;
            let ids = raw
                .get("esearchresult")
                .and_then(|e| e.get("idlist"))
                .cloned()
                .unwrap_or_else(|| json!([]));
            write_pretty_json(&out, &ids)?;
        }
    }

    let mut all_pmids: BTreeSet<String> = BTreeSet::new();
    for f in sorted_files_matching(cache_dir, "pm_search_", ".json")? {
        let txt = fs::read_to_string(&f)?;
        let ids: Vec<Value> = serde_json::from_str(&txt)?;
        for id in ids {
            if let Some(s) = id.as_str() {
                all_pmids.insert(s.to_string());
            } else if let Some(n) = id.as_i64() {
                all_pmids.insert(n.to_string());
            }
        }
    }
    let pm_abs_existing = sorted_files_matching(cache_dir, "pm_abs_", ".json")?;
    let pmid_list: Vec<String> = all_pmids.into_iter().collect();

    if !pubtypes_json.exists() && !pmid_list.is_empty() {
        let mut pt_map: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for chunk in pmid_list.chunks(100) {
            let joined = chunk.join(",");
            let url = build_url(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                &[("db", "pubmed"), ("id", &joined), ("retmode", "json")],
            )?;
            let raw: Value = serde_json::from_str(&http.get_text(&url).await?)?;
            if let Some(res_obj) = raw.get("result").and_then(|v| v.as_object()) {
                for pm in chunk {
                    if let Some(pt_arr) = res_obj
                        .get(pm)
                        .and_then(|e| e.get("pubtype"))
                        .and_then(|v| v.as_array())
                    {
                        let pts: Vec<String> = pt_arr
                            .iter()
                            .filter_map(|x| x.as_str().map(str::to_string))
                            .collect();
                        pt_map.insert(pm.clone(), pts);
                    }
                }
            }
        }
        write_pretty_json(pubtypes_json, &json!(pt_map))?;
    }

    if pm_abs_existing.is_empty() && !pmid_list.is_empty() {
        for (idx, chunk) in pmid_list.chunks(100).enumerate() {
            let joined = chunk.join(",");
            let url = build_url(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                &[("db", "pubmed"), ("id", &joined), ("retmode", "xml")],
            )?;
            let xml = http.get_text(&url).await?;
            let parsed = parse_pubmed_efetch_xml(&xml);
            write_pretty_json(&cache_dir.join(format!("pm_abs_{idx}.json")), &json!(parsed))?;
        }
    }

    if sorted_files_matching(cache_dir, "oa_", ".json")?.is_empty() {
        let url = build_url(
            "https://api.openalex.org/works",
            &[
                ("search", "cannabinoid cancer"),
                ("per-page", "25"),
                ("sort", "cited_by_count:desc"),
            ],
        )?;
        let _ = http
            .get_json_cached(&cache_dir.join("oa_cannabinoid_cancer.json"), &url)
            .await?;
    }

    if sorted_files_matching(cache_dir, "epmc_", ".json")?.is_empty() {
        let url = build_url(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            &[
                ("query", "cannabinoid cancer"),
                ("format", "json"),
                ("resultType", "core"),
                ("pageSize", "25"),
            ],
        )?;
        let raw = http.get_text(&url).await?;
        let val: Value = serde_json::from_str(&raw)?;
        let results = val
            .get("resultList")
            .and_then(|r| r.get("result"))
            .cloned()
            .unwrap_or_else(|| json!([]));
        write_pretty_json(&cache_dir.join("epmc_cannabinoid_cancer.json"), &json!({ "results": results }))?;
    }

    Ok(())
}

pub async fn run_phase1_literature(
    repo_root: &Path,
    cache_dir: &Path,
    pubtypes_json: &Path,
    output_dir: &Path,
) -> Result<LiteratureSummaryStats> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Phase1LiteratureConfig =
        load_config_json(repo_root, "phase1_literature_curation.json")?;
    let http = IngestHttp::new(350)?;
    let now = utc_now_iso();

    ensure_literature_caches(&http, cache_dir, pubtypes_json, &config).await?;

    let mut pubtypes: HashMap<String, Vec<String>> = if pubtypes_json.exists() {
        serde_json::from_str(&fs::read_to_string(pubtypes_json)?)?
    } else {
        HashMap::new()
    };

    let mut pmid_to_queries: HashMap<String, Vec<String>> = HashMap::new();
    for f in sorted_files_matching(cache_dir, "pm_search_", ".json")? {
        let stem = f.file_stem().and_then(|s| s.to_str()).unwrap_or("");
        let tag = stem.strip_prefix("pm_search_").unwrap_or(stem).to_string();
        let ids: Vec<Value> = serde_json::from_str(&fs::read_to_string(&f)?)?;
        for id in ids {
            let pm = if let Some(s) = id.as_str() {
                s.to_string()
            } else if let Some(n) = id.as_i64() {
                n.to_string()
            } else {
                continue;
            };
            pmid_to_queries.entry(pm).or_default().push(tag.clone());
        }
    }

    let mut pubmed_articles: BTreeMap<String, Value> = BTreeMap::new();
    for f in sorted_files_matching(cache_dir, "pm_abs_", ".json")? {
        let arr: Vec<Value> = serde_json::from_str(&fs::read_to_string(&f)?)?;
        for rec in arr {
            let pm = rec
                .get("pmid")
                .map(|v| match v {
                    Value::String(s) => s.clone(),
                    Value::Number(n) => n.to_string(),
                    _ => String::new(),
                })
                .unwrap_or_default();
            if !pm.is_empty() {
                pubmed_articles.insert(pm, rec);
            }
        }
    }

    for extra in &config.supplemental_pubmed_articles {
        let abs = extra
            .abstract_text
            .as_deref()
            .or(extra.raw_abstract.as_deref())
            .unwrap_or("");
        pubmed_articles.entry(extra.pmid.clone()).or_insert_with(|| {
            json!({
                "pmid": extra.pmid,
                "title": extra.title,
                "abstract": abs,
                "doi": extra.doi.as_deref().unwrap_or(""),
                "pubdate": extra.pubdate.as_deref().unwrap_or(""),
                "authors": extra.authors,
                "journal": extra.journal,
            })
        });
        let buckets = pmid_to_queries.entry(extra.pmid.clone()).or_default();
        for bucket in &extra.query_buckets {
            if !buckets.contains(bucket) {
                buckets.push(bucket.clone());
            }
        }
        pubtypes
            .entry(extra.pmid.clone())
            .or_insert_with(|| extra.pubtypes.clone());
    }

    let mut oa_works: BTreeMap<String, Value> = BTreeMap::new();
    for f in sorted_files_matching(cache_dir, "oa_", ".json")? {
        if f.file_name().and_then(|s| s.to_str()) == Some("oa_biorxiv_cannabinoid_cancer.json") {
            continue;
        }
        let val: Value = serde_json::from_str(&fs::read_to_string(&f)?)?;
        if let Some(results) = val.get("results").and_then(|v| v.as_array()) {
            for w in results {
                if let Some(id) = w.get("id").and_then(|v| v.as_str()) {
                    oa_works.insert(id.to_string(), w.clone());
                }
            }
        }
    }

    let mut epmc_articles: HashMap<String, Value> = HashMap::new();
    for f in sorted_files_matching(cache_dir, "epmc_", ".json")? {
        let val: Value = serde_json::from_str(&fs::read_to_string(&f)?)?;
        let arr = val
            .get("results")
            .or_else(|| val.get("resultList").and_then(|r| r.get("result")))
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        for r in arr {
            let key = r
                .get("doi")
                .or_else(|| r.get("pmid"))
                .or_else(|| r.get("pmcid"))
                .and_then(|v| v.as_str())
                .map(str::to_lowercase);
            if let Some(k) = key {
                epmc_articles.insert(k, r);
            }
        }
    }

    let mut biorxiv_hits: Vec<Value> = Vec::new();
    for f in sorted_files_matching(cache_dir, "biorxiv_doi_", ".json")? {
        let obj: Value = serde_json::from_str(&fs::read_to_string(&f)?)?;
        if let Some(arr) = obj.as_array() {
            biorxiv_hits.extend(arr.iter().cloned());
        } else if obj.get("doi").and_then(|v| v.as_str()).is_some() {
            biorxiv_hits.push(obj);
        }
    }

    let regexes = LitRegexes::compile();
    let non_exp_pubtypes: HashSet<String> = config
        .non_experimental_pubtypes
        .iter()
        .map(|s| s.to_lowercase())
        .collect();
    let manual_rev_pmids: HashSet<&str> = config
        .manual_review_or_commentary_pmids
        .iter()
        .map(String::as_str)
        .collect();

    let mut doi_to_oa: HashMap<String, Value> = HashMap::new();
    let mut pmid_to_oa: HashMap<String, Value> = HashMap::new();
    for w in oa_works.values() {
        if let Some(doi_raw) = w.get("doi").and_then(|v| v.as_str()) {
            let d = doi_raw
                .replace("https://doi.org/", "")
                .trim()
                .to_lowercase();
            if !d.is_empty() {
                doi_to_oa.insert(d, w.clone());
            }
        }
        if let Some(pm_raw) = w
            .get("ids")
            .and_then(|i| i.get("pmid"))
            .and_then(|v| v.as_str())
        {
            let digits = regexes.digits_re.replace_all(pm_raw, "").to_string();
            if !digits.is_empty() {
                pmid_to_oa.insert(digits, w.clone());
            }
        }
    }

    let mut records: Vec<Value> = Vec::new();
    let mut seen_dois: HashSet<String> = HashSet::new();

    for (pm, rec) in &pubmed_articles {
        let title = rec.get("title").and_then(|v| v.as_str()).unwrap_or("");
        let abstract_text = rec.get("abstract").and_then(|v| v.as_str()).unwrap_or("");
        if title.is_empty() {
            continue;
        }
        let blob = format!("{title} {abstract_text}");
        let doi = rec
            .get("doi")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .trim()
            .to_lowercase();
        if !doi.is_empty() {
            seen_dois.insert(doi.clone());
        }
        let oa = doi_to_oa.get(&doi).or_else(|| pmid_to_oa.get(pm));
        let epmc = epmc_articles.get(&doi).or_else(|| epmc_articles.get(pm));
        let pts = pubtypes.get(pm).cloned().unwrap_or_default();
        let is_review_or_editorial = manual_rev_pmids.contains(pm.as_str())
            || pts.iter().any(|p| non_exp_pubtypes.contains(&p.to_lowercase()))
            || regexes.pubmed_review_title_re.is_match(title);

        let (primary_tumor, all_tumors) =
            classify_primary_tumor(&config, &regexes, Some(pm), title, abstract_text);
        let mechs: Vec<String> = regexes
            .mech_map
            .iter()
            .filter(|(_, rx)| rx.is_match(&blob))
            .map(|(k, _)| (*k).to_string())
            .collect();
        let targets: Vec<String> = regexes
            .target_re
            .find_iter(&blob)
            .map(|m| m.as_str().to_uppercase())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let concs: Vec<String> = regexes
            .conc_re
            .captures_iter(&blob)
            .take(6)
            .map(|c| format!("{} {}", &c[1], &c[2]))
            .collect();

        let (tier, ep, ev_type): (Option<String>, Option<String>, &str) =
            if let Some((t_ov, e_ov)) = config.curated_tier_endpoint_overrides.get(pm) {
                let et = if is_review_or_editorial {
                    "review_or_editorial"
                } else if t_ov.as_deref() == Some("clinical") {
                    "human_clinical_or_cohort"
                } else if t_ov.as_deref() == Some("in_vivo") {
                    "preclinical_in_vivo_and_in_vitro"
                } else {
                    "preclinical_in_vitro"
                };
                (t_ov.clone(), e_ov.clone(), et)
            } else if is_review_or_editorial {
                (None, None, "review_or_editorial")
            } else {
                let cohort_text = regexes.clinical_cohort_re.is_match(&blob)
                    || regexes.patient_with_re.is_match(title);
                let has_clin_pt = pts.iter().any(|p| {
                    matches!(
                        p.to_lowercase().as_str(),
                        "clinical trial"
                            | "clinical trial, phase i"
                            | "randomized controlled trial"
                            | "observational study"
                            | "case reports"
                    )
                });
                let (t_val, et_val) =
                    if has_clin_pt || (cohort_text && !regexes.preclinical_exclude_re.is_match(title)) {
                        ("clinical".to_string(), "human_clinical_or_cohort")
                    } else if regexes.in_vivo_re.is_match(&blob)
                        && !regexes.in_vitro_title_re.is_match(title)
                    {
                        ("in_vivo".to_string(), "preclinical_in_vivo_and_in_vitro")
                    } else {
                        ("in_vitro".to_string(), "preclinical_in_vitro")
                    };
                let ep_val = if primary_tumor == "non_oncology" {
                    None
                } else if regexes.supp_title_re.is_match(title) {
                    Some("supportive_care".to_string())
                } else {
                    Some("antitumor".to_string())
                };
                (Some(t_val), ep_val, et_val)
            };

        let pubdate_str = rec.get("pubdate").and_then(|v| v.as_str()).unwrap_or("");
        let year = regexes
            .year_re
            .find(pubdate_str)
            .and_then(|m| m.as_str().parse::<i64>().ok())
            .or_else(|| oa.and_then(|w| w.get("publication_year")).and_then(|v| v.as_i64()));
        let citations = oa
            .and_then(|w| w.get("cited_by_count"))
            .or_else(|| epmc.and_then(|e| e.get("citedByCount")))
            .cloned()
            .unwrap_or(Value::Null);
        let first_author = match rec.get("authors") {
            Some(Value::Array(arr)) => arr
                .first()
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string(),
            Some(Value::String(s)) => s.chars().take(60).collect(),
            _ => String::new(),
        };
        let mut src_dbs = BTreeSet::new();
        src_dbs.insert("PubMed");
        if oa.is_some() {
            src_dbs.insert("OpenAlex");
        }
        if epmc.is_some() {
            src_dbs.insert("EuropePMC");
        }
        let source_id = format!("PMID:{pm}");
        let prov_src_id = if doi.is_empty() {
            format!("PMID:{pm}")
        } else {
            format!("PMID:{pm}|DOI:{doi}")
        };
        let pert = perturbation_class(&config, Some(pm));
        let ici_sig = classify_ici_signal(&regexes, Some(pm), &mechs, &blob);

        let mut row_val = json!({
            "record_id": source_id,
            "pmid": pm,
            "pmcid": epmc.and_then(|e| e.get("pmcid")).cloned().unwrap_or(Value::Null),
            "doi": if doi.is_empty() { Value::Null } else { Value::String(doi.clone()) },
            "title": title,
            "first_author": first_author,
            "journal": rec.get("journal").cloned().unwrap_or(Value::Null),
            "year": year,
            "pubmed_publication_types": pts,
            "is_review_or_editorial": is_review_or_editorial,
            "cited_by_count": citations,
            "source_databases": src_dbs.into_iter().collect::<Vec<_>>(),
            "query_buckets": pmid_to_queries.get(pm).cloned().unwrap_or_default(),
            "evidence_type": ev_type,
            "primary_tumor": primary_tumor,
            "all_tumors_mentioned": all_tumors,
            "mechanisms": mechs,
            "targets_mentioned": targets,
            "mechanistic_perturbation_class": pert,
            "receptor_rescue_or_ko_verified": pert == PERTURBATION_RESCUE,
            "concordant_target_validation": pert == PERTURBATION_CONCORDANT,
            "concentrations_mentioned": concs,
            "ici_interaction_signal": ici_sig,
            "pubmed_url": format!("https://pubmed.ncbi.nlm.nih.gov/{pm}/"),
            "doi_url": if doi.is_empty() { Value::Null } else { Value::String(format!("https://doi.org/{doi}")) },
            "evidence_tier": tier,
            "endpoint_class": ep,
            "provenance": {
                "source_db": "PubMed+OpenAlex+EuropePMC",
                "source_id": prov_src_id,
                "paper_id": source_id,
                "source_type": "bibliographic_metadata",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Bibliographic_Metadata_Only_No_Abstract_Text",
            },
        });
        let map = row_val.as_object_mut().expect("object row");
        apply_review_metadata(map, &config);
        let final_tier = map.get("evidence_tier").and_then(|v| v.as_str()).map(str::to_string);
        let final_ep = map.get("endpoint_class").and_then(|v| v.as_str()).map(str::to_string);
        records.push(stamp_value(
            row_val,
            &source_id,
            final_tier.as_deref(),
            final_ep.as_deref(),
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    let mut oa_sorted: Vec<&Value> = oa_works.values().collect();
    oa_sorted.sort_by(|a, b| {
        let ca = a.get("cited_by_count").and_then(|v| v.as_i64()).unwrap_or(0);
        let cb = b.get("cited_by_count").and_then(|v| v.as_i64()).unwrap_or(0);
        cb.cmp(&ca)
    });

    for w in oa_sorted {
        let doi = w
            .get("doi")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .replace("https://doi.org/", "")
            .trim()
            .to_lowercase();
        if !doi.is_empty() && seen_dois.contains(&doi) {
            continue;
        }
        let pm_raw = w
            .get("ids")
            .and_then(|i| i.get("pmid"))
            .and_then(|v| v.as_str())
            .unwrap_or("");
        let pmid_num = regexes.digits_re.replace_all(pm_raw, "").to_string();
        if !pmid_num.is_empty() && pubmed_articles.contains_key(&pmid_num) {
            continue;
        }
        let title = w.get("display_name").and_then(|v| v.as_str()).unwrap_or("");
        if title.is_empty() {
            continue;
        }
        if !doi.is_empty() {
            seen_dois.insert(doi.clone());
        }
        let pts = if pmid_num.is_empty() {
            Vec::new()
        } else {
            pubtypes.get(&pmid_num).cloned().unwrap_or_default()
        };
        let pm_opt = if pmid_num.is_empty() { None } else { Some(pmid_num.as_str()) };
        let is_rev = pm_opt.map(|p| manual_rev_pmids.contains(p)).unwrap_or(false)
            || pts.iter().any(|p| non_exp_pubtypes.contains(&p.to_lowercase()))
            || regexes.oa_review_title_re.is_match(title);

        let (primary_tumor, all_tumors) =
            classify_primary_tumor(&config, &regexes, pm_opt, title, "");
        let mechs: Vec<String> = regexes
            .mech_map
            .iter()
            .filter(|(_, rx)| rx.is_match(title))
            .map(|(k, _)| (*k).to_string())
            .collect();
        let oa_id = w.get("id").and_then(|v| v.as_str()).unwrap_or("");
        let oa_short = oa_id.rsplit('/').next().unwrap_or("");
        let source_id = if !pmid_num.is_empty() {
            format!("PMID:{pmid_num}")
        } else if !doi.is_empty() {
            format!("DOI:{doi}")
        } else {
            oa_short.to_string()
        };

        let (tier, ep, ev_type): (Option<String>, Option<String>, &str) =
            if let Some(pm) = pm_opt
                && let Some((t_ov, e_ov)) = config.curated_tier_endpoint_overrides.get(pm)
            {
                let et = if t_ov.as_deref() == Some("clinical") {
                    "human_clinical_or_cohort"
                } else if t_ov.as_deref() == Some("in_vivo") {
                    "preclinical_in_vivo_and_in_vitro"
                } else {
                    "preclinical_in_vitro"
                };
                (t_ov.clone(), e_ov.clone(), et)
            } else if is_rev {
                (None, None, "review_or_editorial")
            } else {
                let ep_val = if regexes.supp_title_re.is_match(title) {
                    Some("supportive_care".to_string())
                } else {
                    None
                };
                (None, ep_val, "openalex_title_indexed_only")
            };

        let targets: Vec<String> = regexes
            .target_re
            .find_iter(title)
            .map(|m| m.as_str().to_uppercase())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let pert = perturbation_class(&config, pm_opt);
        let ici_sig = classify_ici_signal(&regexes, pm_opt, &mechs, title);
        let journal = w
            .get("primary_location")
            .and_then(|pl| pl.get("source"))
            .and_then(|s| s.get("display_name"))
            .cloned()
            .unwrap_or(Value::Null);

        let mut row_val = json!({
            "record_id": oa_short,
            "pmid": pm_opt,
            "pmcid": Value::Null,
            "doi": if doi.is_empty() { Value::Null } else { Value::String(doi.clone()) },
            "title": title,
            "first_author": Value::Null,
            "journal": journal,
            "year": w.get("publication_year").cloned().unwrap_or(Value::Null),
            "pubmed_publication_types": pts,
            "is_review_or_editorial": is_rev,
            "cited_by_count": w.get("cited_by_count").cloned().unwrap_or(Value::Null),
            "source_databases": ["OpenAlex"],
            "query_buckets": ["openalex_top_cited"],
            "evidence_type": ev_type,
            "primary_tumor": primary_tumor,
            "all_tumors_mentioned": all_tumors,
            "mechanisms": mechs,
            "targets_mentioned": targets,
            "mechanistic_perturbation_class": pert,
            "receptor_rescue_or_ko_verified": pert == PERTURBATION_RESCUE,
            "concordant_target_validation": pert == PERTURBATION_CONCORDANT,
            "concentrations_mentioned": [],
            "ici_interaction_signal": ici_sig,
            "pubmed_url": pm_opt.map(|p| format!("https://pubmed.ncbi.nlm.nih.gov/{p}/")),
            "doi_url": if doi.is_empty() { Value::String(oa_id.to_string()) } else { Value::String(format!("https://doi.org/{doi}")) },
            "evidence_tier": tier,
            "endpoint_class": ep,
            "provenance": {
                "source_db": "OpenAlex",
                "source_id": oa_id,
                "paper_id": oa_short,
                "source_type": "bibliographic_metadata",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "CC0",
            },
        });
        let map = row_val.as_object_mut().expect("object row");
        apply_review_metadata(map, &config);
        let final_tier = map.get("evidence_tier").and_then(|v| v.as_str()).map(str::to_string);
        let final_ep = map.get("endpoint_class").and_then(|v| v.as_str()).map(str::to_string);
        records.push(stamp_value(
            row_val,
            &source_id,
            final_tier.as_deref(),
            final_ep.as_deref(),
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    for b in &biorxiv_hits {
        let doi = b
            .get("doi")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .trim()
            .to_lowercase();
        if !doi.is_empty() && seen_dois.contains(&doi) {
            continue;
        }
        let title = b.get("title").and_then(|v| v.as_str()).unwrap_or("");
        let abstract_text = b.get("abstract").and_then(|v| v.as_str()).unwrap_or("");
        let blob = format!("{title} {abstract_text}");
        if !doi.is_empty() {
            seen_dois.insert(doi.clone());
        }
        let (primary_tumor, all_tumors) =
            classify_primary_tumor(&config, &regexes, None, title, abstract_text);
        let mechs: Vec<String> = regexes
            .mech_map
            .iter()
            .filter(|(_, rx)| rx.is_match(&blob))
            .map(|(k, _)| (*k).to_string())
            .collect();
        let tier = if regexes.biorxiv_silico_re.is_match(&blob) {
            Some("in_silico")
        } else {
            None
        };
        let ep = if primary_tumor == "glioblastoma_or_cns" {
            Some("antitumor")
        } else {
            None
        };
        let source_id = format!("DOI:{doi}");
        let year: i64 = b
            .get("date")
            .and_then(|v| v.as_str())
            .unwrap_or("2024")
            .chars()
            .take(4)
            .collect::<String>()
            .parse()
            .unwrap_or(2024);
        let server = b.get("server").and_then(|v| v.as_str()).unwrap_or("bioRxiv");
        let category = b.get("category").and_then(|v| v.as_str()).unwrap_or("");
        let first_author = b
            .get("authors")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .split(';')
            .next()
            .unwrap_or("")
            .trim()
            .to_string();
        let targets: Vec<String> = regexes
            .target_re
            .find_iter(&blob)
            .map(|m| m.as_str().to_uppercase())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let concs: Vec<String> = regexes
            .conc_re
            .captures_iter(&blob)
            .take(6)
            .map(|c| format!("{} {}", &c[1], &c[2]))
            .collect();
        let ici_sig = classify_ici_signal(&regexes, None, &mechs, &blob);

        let mut row_val = json!({
            "record_id": format!("bioRxiv:{doi}"),
            "pmid": Value::Null,
            "pmcid": Value::Null,
            "doi": doi,
            "title": title,
            "first_author": first_author,
            "journal": format!("{server} (preprint)"),
            "year": year,
            "pubmed_publication_types": ["Preprint"],
            "is_review_or_editorial": false,
            "cited_by_count": 0,
            "source_databases": ["bioRxiv"],
            "query_buckets": [format!("biorxiv_{category}")],
            "evidence_type": "preprint_not_peer_reviewed",
            "primary_tumor": primary_tumor,
            "all_tumors_mentioned": all_tumors,
            "mechanisms": mechs,
            "targets_mentioned": targets,
            "mechanistic_perturbation_class": PERTURBATION_NONE,
            "receptor_rescue_or_ko_verified": false,
            "concordant_target_validation": false,
            "concentrations_mentioned": concs,
            "ici_interaction_signal": ici_sig,
            "pubmed_url": Value::Null,
            "doi_url": format!("https://doi.org/{doi}"),
            "evidence_tier": tier,
            "endpoint_class": ep,
            "provenance": {
                "source_db": "bioRxiv",
                "source_id": doi,
                "paper_id": format!("bioRxiv:{doi}"),
                "source_type": "bibliographic_metadata",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Bibliographic_Metadata_Only_No_Abstract_Text",
            },
        });
        let map = row_val.as_object_mut().expect("object row");
        apply_review_metadata(map, &config);
        let final_tier = map.get("evidence_tier").and_then(|v| v.as_str()).map(str::to_string);
        let final_ep = map.get("endpoint_class").and_then(|v| v.as_str()).map(str::to_string);
        records.push(stamp_value(
            row_val,
            &source_id,
            final_tier.as_deref(),
            final_ep.as_deref(),
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    let summary = build_literature_summary(&records, &config, &now);
    write_pretty_json(
        &output_dir.join("1c_literature_mechanisms_ici.json"),
        &Value::Array(records.clone()),
    )?;
    write_pretty_json(&output_dir.join("1c_literature_summary.json"), &summary)?;

    Ok(LiteratureSummaryStats {
        total_records: records.len(),
        primary_scored: summary
            .get("primary_scored_experimental_records_count")
            .and_then(|v| v.as_u64())
            .unwrap_or(0) as usize,
        rescue_count: summary
            .get("verified_receptor_rescue_or_ko_count")
            .and_then(|v| v.as_u64())
            .unwrap_or(0) as usize,
        concordant_count: summary
            .get("concordant_target_validation_count")
            .and_then(|v| v.as_u64())
            .unwrap_or(0) as usize,
    })
}

fn count_str_field(records: &[Value], key: &str, as_opt: bool) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for r in records {
        let label = if as_opt {
            match r.get(key).and_then(|v| v.as_str()) {
                Some(s) => s.to_string(),
                None => "None".to_string(),
            }
        } else {
            r.get(key)
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_string()
        };
        *counts.entry(label).or_insert(0) += 1;
    }
    counts
}

fn attributed_counts(rows: &[&Value]) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    for r in rows {
        if let Some(arr) = r.get("tumor_attributions").and_then(|v| v.as_array()) {
            for t in arr {
                if let Some(s) = t.as_str() {
                    *counts.entry(s.to_string()).or_insert(0) += 1;
                }
            }
        }
    }
    counts
}

pub fn build_literature_summary(
    records: &[Value],
    config: &Phase1LiteratureConfig,
    now: &str,
) -> Value {
    let exp_antitumor: Vec<&Value> = records
        .iter()
        .filter(|r| r.get("include_in_primary_score").and_then(|v| v.as_bool()) == Some(true))
        .collect();
    let preprint_sensitivity: Vec<&Value> = records
        .iter()
        .filter(|r| {
            r.get("include_in_preprint_sensitivity")
                .and_then(|v| v.as_bool())
                == Some(true)
        })
        .collect();
    let mut exp_primary_tumor = BTreeMap::new();
    for r in &exp_antitumor {
        let pt = r
            .get("primary_tumor")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        *exp_primary_tumor.entry(pt).or_insert(0usize) += 1;
    }
    let mut rescue_pmids: Vec<String> = exp_antitumor
        .iter()
        .filter(|r| {
            r.get("mechanistic_perturbation_class")
                .and_then(|v| v.as_str())
                == Some(PERTURBATION_RESCUE)
        })
        .filter_map(|r| r.get("pmid").and_then(|v| v.as_str()).map(str::to_string))
        .collect();
    rescue_pmids.sort();
    let mut concordant_pmids: Vec<String> = exp_antitumor
        .iter()
        .filter(|r| {
            r.get("mechanistic_perturbation_class")
                .and_then(|v| v.as_str())
                == Some(PERTURBATION_CONCORDANT)
        })
        .filter_map(|r| r.get("pmid").and_then(|v| v.as_str()).map(str::to_string))
        .collect();
    concordant_pmids.sort();

    json!({
        "schema_version": "2.1",
        "generated_utc": now,
        "total_curated_records": records.len(),
        "primary_scored_experimental_records_count": exp_antitumor.len(),
        "experimental_antitumor_records_count": exp_antitumor.len(),
        "preprint_sensitivity_records_count": preprint_sensitivity.len(),
        "preprints_excluded_from_primary_count": records
            .iter()
            .filter(|r| {
                r.get("peer_review_status").and_then(|v| v.as_str()) == Some("preprint")
                    && r.get("include_in_preprint_sensitivity").and_then(|v| v.as_bool()) == Some(true)
            })
            .count(),
        "out_of_scope_records_count": records
            .iter()
            .filter(|r| r.get("scope_status").and_then(|v| v.as_str()) == Some("out_of_scope"))
            .count(),
        "indirect_endocannabinoid_records_count": records
            .iter()
            .filter(|r| r.get("scope_status").and_then(|v| v.as_str()) == Some("indirect_endocannabinoid"))
            .count(),
        "reviews_or_editorials_excluded_from_experimental_counts": records
            .iter()
            .filter(|r| r.get("is_review_or_editorial").and_then(|v| v.as_bool()) == Some(true))
            .count(),
        "counts_by_evidence_tier": count_str_field(records, "evidence_tier", true),
        "counts_by_endpoint_class": count_str_field(records, "endpoint_class", true),
        "counts_by_peer_review_status": count_str_field(records, "peer_review_status", false),
        "counts_by_study_design": count_str_field(records, "study_design", false),
        "counts_by_evidence_direction": count_str_field(records, "evidence_direction", false),
        "counts_by_scope_status": count_str_field(records, "scope_status", false),
        "primary_scored_by_attributed_tumor": attributed_counts(&exp_antitumor),
        "preprint_sensitivity_by_attributed_tumor": attributed_counts(&preprint_sensitivity),
        "experimental_antitumor_by_primary_tumor": exp_primary_tumor,
        "verified_receptor_rescue_or_ko_count": rescue_pmids.len(),
        "verified_receptor_rescue_pmids": rescue_pmids,
        "concordant_target_validation_count": concordant_pmids.len(),
        "concordant_target_validation_pmids": concordant_pmids,
        "mechanistic_perturbation_definition": config.rescue_ko_definition,
        "counts_by_ici_signal": count_str_field(records, "ici_interaction_signal", false),
        "primary_scoring_policy": "Peer-reviewed, direct-cannabinoid, antitumor-endpoint records only; preprints are retained in a separate sensitivity case.",
        "abstract_text_policy": "Publisher abstract excerpts omitted from curated JSON; bibliographic metadata and structured classifications only.",
    })
}

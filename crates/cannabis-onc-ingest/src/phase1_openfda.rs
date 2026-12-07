use crate::http::{IngestHttp, load_config_json, stamp_value, write_pretty_json};
use anyhow::Result;
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, utc_now_iso};
use regex::{Regex, RegexBuilder};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::fs;
use std::path::Path;
use std::sync::LazyLock;

static CYP_TRANSPORTER_RE: LazyLock<Regex> = LazyLock::new(|| {
    RegexBuilder::new(
        r"\b(CYP2C9|CYP2C19|CYP3A4|CYP1A2|CYP2B6|CYP2C8|UGT1A9|UGT2B7|P-gp|P-glycoprotein|ABCB1|BCRP|ABCG2|BSEP)\b",
    )
    .case_insensitive(true)
    .build()
    .expect("valid CYP transporter regex")
});

#[derive(Debug, Clone, Deserialize)]
pub struct FdaProductSpec {
    pub brand: String,
    pub generic: String,
    pub endpoint_class: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct OncologyDdiProbe {
    pub cannabinoid: String,
    pub partner_drug: String,
    pub probe_role: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase1OpenFdaConfig {
    pub schema_version: String,
    pub products: Vec<FdaProductSpec>,
    pub faers_drugs: Vec<String>,
    pub oncology_ddi_probes: Vec<OncologyDdiProbe>,
}

pub struct OpenFdaSummary {
    pub labels: usize,
    pub drug_summaries: usize,
    pub probes: usize,
}

pub fn extract_cyp_and_transporter_flags(text: &str) -> Vec<String> {
    let set: BTreeSet<String> = CYP_TRANSPORTER_RE
        .find_iter(text)
        .map(|m| m.as_str().to_string())
        .collect();
    set.into_iter().collect()
}

fn join_string_array(obj: &Value, key: &str) -> String {
    obj.get(key)
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .filter_map(|x| x.as_str())
                .collect::<Vec<_>>()
                .join(" ")
        })
        .unwrap_or_default()
}

pub fn openfda_drug_field(drug: &str) -> &'static str {
    if matches!(drug, "NABILONE" | "NABIXIMOLS") {
        "patient.drug.medicinalproduct"
    } else {
        "patient.drug.openfda.generic_name.exact"
    }
}

pub fn openfda_cache_prefix(drug: &str) -> &'static str {
    if matches!(drug, "NABILONE" | "NABIXIMOLS") {
        "faers_mp"
    } else {
        "faers"
    }
}

async fn fetch_fda_cached(
    http: &IngestHttp,
    cache_path: &Path,
    category: &str,
    endpoint: &str,
    search: &str,
    limit: Option<usize>,
    count: Option<&str>,
) -> Result<Option<Value>> {
    let mut url = format!("https://api.fda.gov/{category}/{endpoint}.json?search={search}");
    if let Some(lim) = limit {
        url.push_str(&format!("&limit={lim}"));
    }
    if let Some(cnt) = count {
        url.push_str(&format!("&count={cnt}"));
    }
    http.get_json_cached_allow_404(cache_path, &url).await
}

pub async fn run_phase1_openfda(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<OpenFdaSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Phase1OpenFdaConfig = load_config_json(repo_root, "phase1_openfda.json")?;
    let http = IngestHttp::new(260)?;
    let now = utc_now_iso();

    let mut labels_out = Vec::new();
    for prod in &config.products {
        let out_f = if prod.brand == "CESAMET" {
            cache_dir.join("label_nabilone_fallback.json")
        } else {
            cache_dir.join(format!("label_{}.json", prod.brand.to_lowercase()))
        };
        let query = if prod.brand == "CESAMET" {
            "\"nabilone\"+AND+\"cesamet\"".to_string()
        } else {
            format!("openfda.brand_name:\"{}\"", prod.brand)
        };
        let payload = match fetch_fda_cached(&http, &out_f, "drug", "label", &query, Some(5), None).await? {
            Some(v) => v,
            None => continue,
        };
        let results = payload
            .get("results")
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        if results.is_empty() {
            continue;
        }
        let best = results
            .iter()
            .max_by_key(|r| {
                join_string_array(r, "drug_interactions").len()
                    + join_string_array(r, "clinical_pharmacology").len()
            })
            .expect("non-empty results");
        let ofda = best.get("openfda").cloned().unwrap_or_else(|| json!({}));
        let di_text = join_string_array(best, "drug_interactions");
        let cp_text = join_string_array(best, "clinical_pharmacology");
        let warn_text = format!(
            "{} {}",
            join_string_array(best, "warnings_and_cautions"),
            join_string_array(best, "warnings")
        );
        let ind_text = join_string_array(best, "indications_and_usage");
        let full_blob = format!("{di_text} {cp_text} {warn_text}");
        let flags = extract_cyp_and_transporter_flags(&full_blob);
        let set_id = best
            .get("set_id")
            .or_else(|| best.get("id"))
            .and_then(|v| v.as_str())
            .unwrap_or(&prod.brand)
            .to_string();
        let source_id = format!("SPL:{set_id}");
        let row = json!({
            "brand_name": prod.brand,
            "generic_name": prod.generic,
            "openfda_brand_names": ofda.get("brand_name").cloned().unwrap_or_else(|| json!([prod.brand])),
            "openfda_generic_names": ofda.get("generic_name").cloned().unwrap_or_else(|| json!([prod.generic])),
            "application_number": ofda.get("application_number").cloned().unwrap_or_else(|| json!([])),
            "effective_time": best.get("effective_time").cloned().unwrap_or(Value::Null),
            "set_id": set_id,
            "approved_indications_excerpt": ind_text.chars().take(400).collect::<String>(),
            "cyp_and_transporter_flags": flags,
            "provenance": {
                "source_db": "openFDA_drug_label",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_CC0",
            },
        });
        labels_out.push(stamp_value(
            row,
            &source_id,
            Some("clinical"),
            prod.endpoint_class.as_deref(),
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    let mut drug_summaries = Vec::new();
    for drug in &config.faers_drugs {
        let prefix = openfda_cache_prefix(drug);
        let field = openfda_drug_field(drug);
        let lower = drug.to_lowercase();
        let tot_f = cache_dir.join(format!("{prefix}_tot_{lower}.json"));
        let rx_f = cache_dir.join(format!("{prefix}_rx_{lower}.json"));
        let ddi_f = cache_dir.join(format!("{prefix}_ddi_{lower}.json"));

        let base_q = format!("{field}:\"{drug}\"");
        let ddi_q = format!("{field}:\"{drug}\"+AND+(patient.reaction.reactionmeddrapt.exact:\"Drug+interaction\"+OR+patient.reaction.reactionmeddrapt.exact:\"Hepatotoxicity\")");
        let tot_val = fetch_fda_cached(&http, &tot_f, "drug", "event", &base_q, Some(1), None).await?;
        let ddi_val = fetch_fda_cached(&http, &ddi_f, "drug", "event", &ddi_q, Some(1), None).await?;
        let rx_val = fetch_fda_cached(
            &http,
            &rx_f,
            "drug",
            "event",
            &base_q,
            Some(25),
            Some("patient.reaction.reactionmeddrapt.exact"),
        )
        .await?;

        let total_events = tot_val
            .as_ref()
            .and_then(|v| v.get("meta"))
            .and_then(|m| m.get("results"))
            .and_then(|r| r.get("total"))
            .and_then(|t| t.as_u64())
            .unwrap_or(0);
        let ddi_total = ddi_val
            .as_ref()
            .and_then(|v| v.get("meta"))
            .and_then(|m| m.get("results"))
            .and_then(|r| r.get("total"))
            .and_then(|t| t.as_u64())
            .unwrap_or(0);
        let top_rx: Vec<Value> = rx_val
            .as_ref()
            .and_then(|v| v.get("results"))
            .and_then(|r| r.as_array())
            .map(|arr| arr.iter().take(15).cloned().collect())
            .unwrap_or_default();

        let source_id = format!("FAERS:{drug}");
        let row = json!({
            "generic_name": drug,
            "total_faers_reports": total_events,
            "ddi_or_hepatotoxicity_reports": ddi_total,
            "top_meddra_reactions": top_rx,
            "provenance": {
                "source_db": "openFDA_FAERS",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_CC0",
            },
        });
        drug_summaries.push(stamp_value(
            row,
            &source_id,
            Some("clinical"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    let mut probes_out = Vec::new();
    for probe in &config.oncology_ddi_probes {
        let c_low = probe.cannabinoid.to_lowercase();
        let p_low = probe.partner_drug.to_lowercase();
        let tot_f = cache_dir.join(format!("faers_pair_tot_{c_low}_{p_low}.json"));
        let rx_f = cache_dir.join(format!("faers_pair_{c_low}_{p_low}.json"));
        let c_field = openfda_drug_field(&probe.cannabinoid);
        let pair_q = format!(
            "{c_field}:\"{}\"+AND+patient.drug.openfda.generic_name.exact:\"{}\"",
            probe.cannabinoid, probe.partner_drug
        );
        let tot_val = fetch_fda_cached(&http, &tot_f, "drug", "event", &pair_q, Some(1), None).await?;
        let rx_val = fetch_fda_cached(
            &http,
            &rx_f,
            "drug",
            "event",
            &pair_q,
            Some(15),
            Some("patient.reaction.reactionmeddrapt.exact"),
        )
        .await?;
        let total_pair = tot_val
            .as_ref()
            .and_then(|v| v.get("meta"))
            .and_then(|m| m.get("results"))
            .and_then(|r| r.get("total"))
            .and_then(|t| t.as_u64())
            .unwrap_or(0);
        let top_rx: Vec<Value> = rx_val
            .as_ref()
            .and_then(|v| v.get("results"))
            .and_then(|r| r.as_array())
            .map(|arr| arr.iter().take(8).cloned().collect())
            .unwrap_or_default();
        let source_id = format!("FAERS_PAIR:{}+{}", probe.cannabinoid, probe.partner_drug);
        let row = json!({
            "cannabinoid": probe.cannabinoid,
            "oncology_or_control_partner": probe.partner_drug,
            "ddi_mechanism_pathway": probe.probe_role,
            "co_reported_faers_cases": total_pair,
            "top_co_reported_reactions": top_rx,
            "provenance": {
                "source_db": "openFDA_FAERS",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_CC0",
            },
        });
        probes_out.push(stamp_value(
            row,
            &source_id,
            Some("clinical"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    write_pretty_json(
        &output_dir.join("1d_openfda_labels_ddi.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "caveat": "openFDA label text reflects FDA-approved labeling for specific products (Epidiolex, Marinol, Syndros, Cesamet). FAERS counts are spontaneous reporting data and cannot establish incidence rates or causality.",
            "labels": labels_out,
        }),
    )?;
    write_pretty_json(
        &output_dir.join("1d_openfda_faers_signals.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "caveat": "FAERS is a spontaneous adverse event reporting system subject to reporting bias and confounding; co-reported counts identify pharmacovigilance hypotheses for CYP/transporter/ICI DDI screening, not causal risk ratios.",
            "drug_summaries": drug_summaries,
            "oncology_and_control_co_exposure_probes": probes_out,
        }),
    )?;

    Ok(OpenFdaSummary {
        labels: labels_out.len(),
        drug_summaries: drug_summaries.len(),
        probes: probes_out.len(),
    })
}

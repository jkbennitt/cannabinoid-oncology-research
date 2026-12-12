use crate::http::{IngestHttp, load_config_json, run_uv_command, write_pretty_json};
use crate::phase3_bioactivity::{median_f64, to_nm};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::LICENSE_LANE_SHARE_ALIKE_CC_BY_SA;
use cannabis_onc_core::tabular::write_json_records_to_parquet;
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3EndpointSpec {
    pub endpoint_id: String,
    pub target_symbol: String,
    pub target_chembl_id: String,
    pub standard_type: String,
    pub unit_probability: String,
    pub unit_potency: String,
    pub role: String,
    pub pubchem_reference_aid: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3CypEffluxConfig {
    pub schema_version: String,
    pub deterministic_seed: u64,
    pub active_cutoff_um: f64,
    pub active_cutoff_pic50: f64,
    pub min_tanimoto_ad: f64,
    pub max_pages_per_target: usize,
    pub endpoints: Vec<Gate3EndpointSpec>,
}

struct RawMeasurement {
    canonical_smiles: String,
    exact: bool,
    pic50: Option<f64>,
    document_chembl_id: String,
    document_year: Option<i64>,
    assay_chembl_id: String,
}

fn is_nonhuman_or_mutant_assay(desc: Option<&str>, organism: Option<&str>) -> bool {
    if let Some(org) = organism {
        let lower_org = org.to_ascii_lowercase();
        if !lower_org.is_empty() && !lower_org.contains("homo sapiens") {
            return true;
        }
    }
    let Some(d) = desc else {
        return false;
    };
    let lower = d.to_ascii_lowercase();
    for bad in [
        "mutant",
        "mutation",
        "rat ",
        "rats ",
        "mouse",
        "murine",
        "guinea pig",
        "rabbit",
        "dog ",
        "canine",
        "bovine",
        "porcine",
        "monkey",
        "cynomolgus",
        "baculovirus",
    ] {
        if bad == "baculovirus" {
            continue;
        }
        if lower.contains(bad) {
            return true;
        }
    }
    false
}

pub async fn ingest_gate3_cyp_efflux_training_datasets(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<(usize, BTreeMap<String, usize>)> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Gate3CypEffluxConfig = load_config_json(repo_root, "gate3_cyp_efflux_config.json")?;
    let http = IngestHttp::new(120)?;
    let cutoff_nm = config.active_cutoff_um * 1000.0;

    let mut all_rows: Vec<Value> = Vec::new();
    let mut counts_by_endpoint: BTreeMap<String, usize> = BTreeMap::new();

    for ep in &config.endpoints {
        let mut by_mol: BTreeMap<String, Vec<RawMeasurement>> = BTreeMap::new();
        let mut fetched_rows = 0usize;
        let mut expected_total: Option<usize> = None;
        let mut truncated = false;
        for page_idx in 0..config.max_pages_per_target {
            let offset = page_idx * 1000;
            let url = format!(
                "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={}&standard_type={}&standard_units=nM&limit=1000&offset={}",
                ep.target_chembl_id, ep.standard_type, offset
            );
            let cache_path = cache_dir.join(format!("chembl_{}_p{page_idx}.json", ep.endpoint_id));
            let page = http.get_json_cached(&cache_path, &url).await?;
            if expected_total.is_none() {
                expected_total = page
                    .get("page_meta")
                    .and_then(|pm| pm.get("total_count"))
                    .and_then(|v| v.as_u64())
                    .map(|n| n as usize);
            }
            let acts = page
                .get("activities")
                .and_then(|v| v.as_array())
                .cloned()
                .unwrap_or_default();
            fetched_rows += acts.len();
            if acts.is_empty() {
                break;
            }
            for act in &acts {
                let rel = act
                    .get("standard_relation")
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .trim();
                if !matches!(rel, "=" | ">" | ">=") {
                    continue;
                }
                if is_nonhuman_or_mutant_assay(
                    act.get("assay_description").and_then(|v| v.as_str()),
                    act.get("target_organism").and_then(|v| v.as_str()),
                ) {
                    continue;
                }
                let Some(val_nm) = to_nm(act) else {
                    continue;
                };
                if val_nm <= 0.0 || val_nm > 1e8 {
                    continue;
                }
                let (exact, pic50) = if rel == "=" {
                    let p = 9.0 - val_nm.log10();
                    if !p.is_finite() {
                        continue;
                    }
                    (true, Some(p))
                } else {
                    if val_nm < cutoff_nm {
                        continue;
                    }
                    (false, None)
                };
                let Some(mcid) = act
                    .get("molecule_chembl_id")
                    .and_then(|v| v.as_str())
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                else {
                    continue;
                };
                let Some(smi) = act
                    .get("canonical_smiles")
                    .and_then(|v| v.as_str())
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                else {
                    continue;
                };
                by_mol.entry(mcid.to_string()).or_default().push(RawMeasurement {
                    canonical_smiles: smi.to_string(),
                    exact,
                    pic50,
                    document_chembl_id: act
                        .get("document_chembl_id")
                        .and_then(|v| v.as_str())
                        .unwrap_or("")
                        .to_string(),
                    document_year: act.get("document_year").and_then(|v| v.as_i64()),
                    assay_chembl_id: act
                        .get("assay_chembl_id")
                        .and_then(|v| v.as_str())
                        .unwrap_or("")
                        .to_string(),
                });
            }
            let has_next = page
                .get("page_meta")
                .and_then(|pm| pm.get("next"))
                .and_then(|v| v.as_str())
                .is_some();
            if !has_next {
                break;
            }
            if page_idx + 1 == config.max_pages_per_target {
                truncated = true;
            }
        }
        if truncated {
            bail!(
                "ChEMBL pagination truncated for {} after {} pages (fetched {fetched_rows}, total_count={expected_total:?})",
                ep.endpoint_id,
                config.max_pages_per_target
            );
        }
        let tot_exp = expected_total.context("missing ChEMBL page_meta.total_count")?;
        if fetched_rows < tot_exp {
            bail!(
                "ChEMBL incomplete fetch for {}: fetched {fetched_rows} < total_count {tot_exp}",
                ep.endpoint_id
            );
        }

        let mut ep_count = 0usize;
        for (mcid, items) in by_mol {
            let exact_items: Vec<&RawMeasurement> = items.iter().filter(|x| x.exact).collect();
            let chosen_smiles = items[0].canonical_smiles.clone();
            let docs: BTreeSet<String> = items
                .iter()
                .filter(|x| !x.document_chembl_id.is_empty())
                .map(|x| x.document_chembl_id.clone())
                .collect();
            let min_year = items.iter().filter_map(|x| x.document_year).min();
            let (exact_flag, pic50_val, ic50_nm_val, active_flag, rel_label) =
                if !exact_items.is_empty() {
                    let pic50s: Vec<f64> = exact_items.iter().filter_map(|x| x.pic50).collect();
                    let med_p = median_f64(&pic50s);
                    let med_nm = 10f64.powf(9.0 - med_p);
                    (
                        true,
                        Some((med_p * 1_000_000.0).round() / 1_000_000.0),
                        Some((med_nm * 1000.0).round() / 1000.0),
                        med_nm <= cutoff_nm,
                        "=",
                    )
                } else {
                    (false, None, None, false, ">=")
                };
            all_rows.push(json!({
                "endpoint_id": ep.endpoint_id,
                "target_symbol": ep.target_symbol,
                "target_chembl_id": ep.target_chembl_id,
                "molecule_chembl_id": mcid,
                "canonical_smiles": chosen_smiles,
                "exact_ic50": exact_flag,
                "standard_relation": rel_label,
                "pic50": pic50_val,
                "ic50_nm": ic50_nm_val,
                "active_le_10um": if active_flag { 1i64 } else { 0i64 },
                "document_year_min": min_year,
                "document_chembl_ids": docs.into_iter().collect::<Vec<_>>().join(","),
                "assay_chembl_id": items[0].assay_chembl_id,
                "license_lane": LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
            }));
            ep_count += 1;
        }
        if ep_count < 200 {
            bail!(
                "endpoint {} yielded only {ep_count} clean human IC50 compounds (expected >= 200)",
                ep.endpoint_id
            );
        }
        counts_by_endpoint.insert(ep.endpoint_id.clone(), ep_count);
    }

    let parquet_path = output_dir.join("g3a_cyp_efflux_training_datasets_cc_by_sa.parquet");
    let total_rows = write_json_records_to_parquet(&all_rows, &parquet_path, false)?;
    let summary_cache = cache_dir.join("g3a_training_ingest_summary.json");
    write_pretty_json(
        &summary_cache,
        &json!({
            "total_rows": total_rows,
            "counts_by_endpoint": counts_by_endpoint,
            "parquet_path": parquet_path.display().to_string(),
        }),
    )?;
    Ok((total_rows, counts_by_endpoint))
}

pub fn run_gate3_cyp_efflux_kernel(
    repo_root: &Path,
    curated_dir: &Path,
    seed: u64,
) -> Result<String> {
    let kernel = repo_root
        .join("kernels")
        .join("gate3_cyp_efflux_predictor.py");
    if !kernel.is_file() {
        bail!("missing kernel {}", kernel.display());
    }
    let seed_s = seed.to_string();
    let curated_s = curated_dir.to_string_lossy().to_string();
    run_uv_command(
        repo_root,
        &kernel,
        &["--curated-dir", &curated_s, "--seed", &seed_s],
    )
}

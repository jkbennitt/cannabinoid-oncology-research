use crate::http::{
    IngestHttp, load_config_json, run_uv_command, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, py_round, utc_now_iso};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct LitTargetMeasurement {
    pub compound_id: String,
    pub target_symbol: String,
    pub assay_type: String,
    pub standard_relation: String,
    pub value_nm: f64,
    pub source_db: String,
    pub source_id: String,
    pub document_year: i64,
    pub notes: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct CellularOncologyRow {
    pub record_id: String,
    pub compound_id: String,
    pub tumor_cohort: String,
    pub cell_line: String,
    pub assay_type: String,
    pub value_nm: f64,
    pub antagonist_or_ko_verified: bool,
    pub normal_cell_selectivity_index: Option<f64>,
    pub evidence_tier: String,
    pub endpoint_class: String,
    pub source_db: String,
    pub source_id: String,
    pub notes: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct PreclinicalPathwayRow {
    pub record_id: String,
    pub tumor_cohort: String,
    pub compound_ids: Vec<String>,
    pub library_compound_matched: bool,
    pub target_axis: String,
    pub mechanism_direction: String,
    pub evidence_tier: String,
    #[serde(default)]
    pub evidence_tier_detail: Option<String>,
    #[serde(default)]
    pub endpoint_class: Option<String>,
    pub in_vitro_rescue_verified: bool,
    pub in_vivo_rescue_verified: bool,
    pub model_summary: String,
    pub source_db: String,
    pub source_id: String,
    pub doi: String,
    pub year: i64,
    #[serde(default)]
    pub fulltext_verified: Option<bool>,
    #[serde(default)]
    pub fulltext_source_url: Option<String>,
    pub notes: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase3BioactivityCurationConfig {
    pub schema_version: String,
    pub literature_target_measurements: Vec<LitTargetMeasurement>,
    pub cellular_oncology_evidence: Vec<CellularOncologyRow>,
    pub preclinical_pathway_evidence: Vec<PreclinicalPathwayRow>,
}

pub struct BioactivitySummary {
    pub named_targets: usize,
    pub cellular: usize,
    pub series_rows: usize,
    pub series_unique: usize,
    pub cb2_sel_scaffolds: usize,
}

pub fn molar_factor_to_nm(units: &str) -> Option<f64> {
    match units {
        "nM" | "nmol/L" | "nmol/l" => Some(1.0),
        "uM" | "µM" | "μM" | "umol/L" => Some(1_000.0),
        "mM" => Some(1_000_000.0),
        "M" => Some(1_000_000_000.0),
        "pM" => Some(0.001),
        _ => None,
    }
}

pub fn is_adme_category(cat: &str) -> bool {
    matches!(cat, "cyp450_enzyme" | "efflux_transporter")
}

pub fn is_pd_category(cat: &str) -> bool {
    matches!(cat, "receptor_channel" | "endocannabinoid_enzyme")
}

pub fn to_nm(act: &Value) -> Option<f64> {
    if let Some(norm) = act.get("normalized_value_nM").and_then(|v| v.as_f64())
        && norm > 0.0
        && norm.is_finite()
    {
        return Some(norm);
    }
    let raw_val = match act.get("standard_value") {
        Some(Value::Number(n)) => n.as_f64()?,
        Some(Value::String(s)) => s.parse::<f64>().ok()?,
        _ => return None,
    };
    let units = act.get("standard_units").and_then(|v| v.as_str())?;
    let factor = molar_factor_to_nm(units)?;
    let val = raw_val * factor;
    if val > 0.0 && val.is_finite() {
        Some(val)
    } else {
        None
    }
}

pub fn map_assay_type(standard_type: &str, target_symbol: &str, target_category: &str) -> String {
    match standard_type {
        "Ki" => "Ki".to_string(),
        "Kd" => "Kd".to_string(),
        "EC50" => "EC50_receptor".to_string(),
        "IC50" => {
            if is_adme_category(target_category)
                || (is_pd_category(target_category) && matches!(target_symbol, "FAAH" | "MGLL"))
            {
                "IC50_enzyme".to_string()
            } else {
                "IC50_receptor".to_string()
            }
        }
        other => other.to_string(),
    }
}

pub fn is_mutant_assay(desc: Option<&str>) -> bool {
    let Some(d) = desc else {
        return false;
    };
    let lower = d.to_lowercase();
    lower.contains("mutant") || lower.contains("mutation")
}

pub fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        s[n / 2]
    } else {
        (s[n / 2 - 1] + s[n / 2]) / 2.0
    }
}

async fn ensure_chembl_mol_activities(
    http: &IngestHttp,
    cache_dir: &Path,
    mid: &str,
) -> Result<Value> {
    let path = cache_dir.join(format!("ch_acts_mol_{mid}.json"));
    if path.exists() {
        return Ok(serde_json::from_str(&fs::read_to_string(&path)?)?);
    }
    let mut all_acts = Vec::new();
    let mut next_url = Some(format!(
        "https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={mid}&limit=1000"
    ));
    let mut pages = 0usize;
    while let Some(url) = next_url {
        pages += 1;
        let page: Value = serde_json::from_str(&http.get_text(&url).await?)?;
        if let Some(acts) = page.get("activities").and_then(|v| v.as_array()) {
            all_acts.extend(acts.iter().cloned());
        }
        next_url = page
            .get("page_meta")
            .and_then(|pm| pm.get("next"))
            .and_then(|v| v.as_str())
            .map(|n| format!("https://www.ebi.ac.uk{n}"));
        if pages >= 10 {
            break;
        }
    }
    let combined = json!({ "activities": all_acts });
    write_pretty_json(&path, &combined)?;
    Ok(combined)
}

async fn ensure_chembl_series_caches(
    http: &IngestHttp,
    cache_dir: &Path,
    target_map: &HashMap<String, Value>,
) -> Result<Vec<std::path::PathBuf>> {
    let mut existing: Vec<_> = fs::read_dir(cache_dir)?
        .filter_map(|e| e.ok().map(|p| p.path()))
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .map(|n| n.starts_with("ch_series_") && n.ends_with(".json"))
                .unwrap_or(false)
        })
        .collect();
    existing.sort();
    if !existing.is_empty() {
        return Ok(existing);
    }
    for (tid, tinfo) in target_map {
        let sym = tinfo.get("symbol").and_then(|v| v.as_str()).unwrap_or("");
        if !matches!(sym, "CNR2" | "CNR1" | "GPR55" | "TRPV1") {
            continue;
        }
        let path = cache_dir.join(format!("ch_series_{sym}.json"));
        let mut all_acts = Vec::new();
        let mut next_url = Some(format!(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id={tid}&standard_relation==&limit=1000"
        ));
        let mut pages = 0usize;
        while let Some(url) = next_url {
            pages += 1;
            let page: Value = serde_json::from_str(&http.get_text(&url).await?)?;
            if let Some(acts) = page.get("activities").and_then(|v| v.as_array()) {
                all_acts.extend(acts.iter().cloned());
            }
            next_url = page
                .get("page_meta")
                .and_then(|pm| pm.get("next"))
                .and_then(|v| v.as_str())
                .map(|n| format!("https://www.ebi.ac.uk{n}"));
            if pages >= 5 {
                break;
            }
        }
        write_pretty_json(&path, &json!({ "activities": all_acts }))?;
        existing.push(path);
    }
    existing.sort();
    Ok(existing)
}

#[derive(Clone)]
struct RawSeriesItem {
    molecule_chembl_id: String,
    target_symbol: String,
    target_chembl_id: String,
    assay_type: String,
    value_nm: f64,
    document_chembl_id: String,
    document_year: i64,
    input_smiles: String,
}

async fn build_congeneric_series(
    http: &IngestHttp,
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
    target_map: &HashMap<String, Value>,
    now: &str,
) -> Result<Value> {
    let series_files = ensure_chembl_series_caches(http, cache_dir, target_map).await?;
    let mut raw_rows: Vec<RawSeriesItem> = Vec::new();
    for path in series_files {
        let payload: Value = serde_json::from_str(&fs::read_to_string(&path)?)?;
        let acts = payload
            .get("activities")
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        for act in acts {
            let Some(tid) = act.get("target_chembl_id").and_then(|v| v.as_str()) else {
                continue;
            };
            let Some(tinfo) = target_map.get(tid) else {
                continue;
            };
            if act.get("standard_relation").and_then(|v| v.as_str()) != Some("=") {
                continue;
            }
            let Some(st) = act.get("standard_type").and_then(|v| v.as_str()) else {
                continue;
            };
            if !matches!(st, "Ki" | "EC50" | "IC50") {
                continue;
            }
            if is_mutant_assay(act.get("assay_description").and_then(|v| v.as_str())) {
                continue;
            }
            let Some(val_nm) = to_nm(&act) else {
                continue;
            };
            if val_nm > 1e7 {
                continue;
            }
            let Some(smi) = act.get("canonical_smiles").and_then(|v| v.as_str()) else {
                continue;
            };
            let Some(doc_year) = act.get("document_year").and_then(|v| v.as_i64()) else {
                continue;
            };
            let Some(m_cid) = act.get("molecule_chembl_id").and_then(|v| v.as_str()) else {
                continue;
            };
            let tsym = tinfo.get("symbol").and_then(|v| v.as_str()).unwrap_or("");
            let tcat = tinfo
                .get("panel_category")
                .and_then(|v| v.as_str())
                .unwrap_or("");
            raw_rows.push(RawSeriesItem {
                molecule_chembl_id: m_cid.to_string(),
                target_symbol: tsym.to_string(),
                target_chembl_id: tid.to_string(),
                assay_type: map_assay_type(st, tsym, tcat),
                value_nm: val_nm,
                document_chembl_id: act
                    .get("document_chembl_id")
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .to_string(),
                document_year: doc_year,
                input_smiles: smi.to_string(),
            });
        }
    }

    let mut seen_smiles = HashSet::new();
    let mut unique_inputs = Vec::new();
    for r in &raw_rows {
        if seen_smiles.insert(r.input_smiles.clone()) {
            unique_inputs.push(json!({
                "id": r.molecule_chembl_id,
                "input_smiles": r.input_smiles,
            }));
        }
    }

    let canon_in = cache_dir.join("3b_series_canon_in.json");
    let canon_out = cache_dir.join("3b_series_canon_out.json");
    write_pretty_json(&canon_in, &Value::Array(unique_inputs))?;
    let kernel_script = repo_root.join("kernels").join("phase3_rdkit_admet.py");
    run_uv_command(
        repo_root,
        &kernel_script,
        &[
            "canonicalize",
            "--input-json",
            &canon_in.to_string_lossy(),
            "--output-json",
            &canon_out.to_string_lossy(),
        ],
    )?;

    let canon_list: Vec<Value> = serde_json::from_str(&fs::read_to_string(&canon_out)?)?;
    let mut canon_by_input = HashMap::new();
    for rec in canon_list {
        if let Some(smi) = rec.get("input_smiles").and_then(|v| v.as_str()) {
            canon_by_input.insert(smi.to_string(), rec);
        }
    }

    type SeriesBucketMap<'a> = BTreeMap<(String, String, String), Vec<(&'a RawSeriesItem, Value)>>;
    let mut grouped: SeriesBucketMap<'_> = BTreeMap::new();
    for r in &raw_rows {
        let canon = canon_by_input
            .get(&r.input_smiles)
            .with_context(|| format!("missing canonicalized SMILES for {}", r.molecule_chembl_id))?
            .clone();
        let ik = canon
            .get("inchikey")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        grouped
            .entry((ik, r.target_symbol.clone(), r.assay_type.clone()))
            .or_default()
            .push((r, canon));
    }

    let mut curated_rows = Vec::new();
    let mut ki_by_ik_target: HashMap<(String, String), f64> = HashMap::new();
    let mut by_ik_meta: BTreeMap<String, Value> = BTreeMap::new();

    for ((ik, target_sym, assay_type), bucket) in grouped {
        let vals: Vec<f64> = bucket.iter().map(|(r, _)| r.value_nm).collect();
        let med_nm = median_f64(&vals);
        let min_nm = vals.iter().copied().fold(f64::INFINITY, f64::min);
        let max_nm = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let (rep, rep_canon) = bucket
            .iter()
            .min_by(|(a, _), (b, _)| {
                a.document_year.cmp(&b.document_year).then_with(|| {
                    (a.value_nm - med_nm)
                        .abs()
                        .total_cmp(&(b.value_nm - med_nm).abs())
                })
            })
            .expect("non-empty bucket");
        let doc_ids: Vec<String> = bucket
            .iter()
            .filter(|(r, _)| !r.document_chembl_id.is_empty())
            .map(|(r, _)| r.document_chembl_id.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let years: Vec<i64> = bucket
            .iter()
            .map(|(r, _)| r.document_year)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let first_doc = doc_ids.first().map(String::as_str).unwrap_or("");
        let src_id = format!("{}|{}|{first_doc}", rep.molecule_chembl_id, rep.target_chembl_id);
        let row = stamp_value(
            json!({
                "molecule_chembl_id": rep.molecule_chembl_id,
                "inchikey": ik,
                "isomeric_smiles": rep_canon.get("isomeric_smiles").cloned().unwrap_or(Value::Null),
                "murcko_scaffold_smiles": rep_canon.get("murcko_scaffold_smiles").cloned().unwrap_or(Value::Null),
                "target_symbol": target_sym,
                "target_chembl_id": rep.target_chembl_id,
                "assay_type": assay_type,
                "median_value_nm": py_round(med_nm, 4),
                "min_value_nm": py_round(min_nm, 4),
                "max_value_nm": py_round(max_nm, 4),
                "pchembl_median": py_round(9.0 - med_nm.log10(), 4),
                "n_measurements": bucket.len(),
                "earliest_document_year": years[0],
                "latest_document_year": years[years.len() - 1],
                "document_chembl_ids": doc_ids,
                "provenance": {
                    "source_db": "ChEMBL",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "CC-BY-SA-3.0",
                    "notes": format!("Aggregated {} WT human ChEMBL '=' {} records", bucket.len(), assay_type),
                },
            }),
            &src_id,
            Some("in_vitro"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        by_ik_meta.entry(ik.clone()).or_insert_with(|| {
            json!({
                "molecule_chembl_id": row["molecule_chembl_id"],
                "inchikey": row["inchikey"],
                "isomeric_smiles": row["isomeric_smiles"],
                "murcko_scaffold_smiles": row["murcko_scaffold_smiles"],
                "earliest_document_year": row["earliest_document_year"],
            })
        });
        if assay_type == "Ki" {
            ki_by_ik_target.insert((ik, target_sym), med_nm);
        }
        curated_rows.push(row);
    }

    let mut paired_cb2_cb1 = Vec::new();
    let mut scaffold_buckets: BTreeMap<String, Vec<Value>> = BTreeMap::new();
    for (ik, meta) in &by_ik_meta {
        if let (Some(&cb2_ki), Some(&cb1_ki)) = (
            ki_by_ik_target.get(&(ik.clone(), "CNR2".to_string())),
            ki_by_ik_target.get(&(ik.clone(), "CNR1".to_string())),
        ) {
            let sel = cb1_ki / cb2_ki;
            let entry = json!({
                "molecule_chembl_id": meta["molecule_chembl_id"],
                "inchikey": meta["inchikey"],
                "isomeric_smiles": meta["isomeric_smiles"],
                "murcko_scaffold_smiles": meta["murcko_scaffold_smiles"],
                "earliest_document_year": meta["earliest_document_year"],
                "cnr2_ki_nm": py_round(cb2_ki, 4),
                "cnr1_ki_nm": py_round(cb1_ki, 4),
                "cb2_over_cb1_selectivity": py_round(sel, 3),
            });
            paired_cb2_cb1.push(entry.clone());
            if let Some(scaf) = meta.get("murcko_scaffold_smiles").and_then(|v| v.as_str())
                && !scaf.is_empty()
            {
                scaffold_buckets
                    .entry(scaf.to_string())
                    .or_default()
                    .push(entry);
            }
        }
    }

    paired_cb2_cb1.sort_by(|a, b| {
        let sa = a["cb2_over_cb1_selectivity"].as_f64().unwrap_or(0.0);
        let sb = b["cb2_over_cb1_selectivity"].as_f64().unwrap_or(0.0);
        sb.total_cmp(&sa).then_with(|| {
            a["cnr2_ki_nm"]
                .as_f64()
                .unwrap_or(f64::INFINITY)
                .total_cmp(&b["cnr2_ki_nm"].as_f64().unwrap_or(f64::INFINITY))
        })
    });

    let mut top_scaffolds = Vec::new();
    for (scaffold, items) in scaffold_buckets {
        if items.len() < 15 {
            continue;
        }
        let potent_selective: Vec<&Value> = items
            .iter()
            .filter(|x| {
                x["cnr2_ki_nm"].as_f64().unwrap_or(f64::INFINITY) <= 1000.0
                    && x["cb2_over_cb1_selectivity"].as_f64().unwrap_or(0.0) >= 10.0
            })
            .collect();
        if potent_selective.is_empty() {
            continue;
        }
        let c2s: Vec<f64> = items.iter().filter_map(|x| x["cnr2_ki_nm"].as_f64()).collect();
        let c1s: Vec<f64> = items.iter().filter_map(|x| x["cnr1_ki_nm"].as_f64()).collect();
        let sels: Vec<f64> = items
            .iter()
            .filter_map(|x| x["cb2_over_cb1_selectivity"].as_f64())
            .collect();
        let min_year = items
            .iter()
            .filter_map(|x| x["earliest_document_year"].as_i64())
            .min()
            .unwrap_or(0);
        let max_year = items
            .iter()
            .filter_map(|x| x["earliest_document_year"].as_i64())
            .max()
            .unwrap_or(0);
        let exemplar = potent_selective
            .iter()
            .min_by(|a, b| {
                a["cnr2_ki_nm"]
                    .as_f64()
                    .unwrap_or(f64::INFINITY)
                    .total_cmp(&b["cnr2_ki_nm"].as_f64().unwrap_or(f64::INFINITY))
            })
            .expect("non-empty potent_selective");
        top_scaffolds.push(json!({
            "murcko_scaffold_smiles": scaffold,
            "paired_compound_count": items.len(),
            "potent_selective_count": potent_selective.len(),
            "median_cnr2_ki_nm": py_round(median_f64(&c2s), 3),
            "median_cnr1_ki_nm": py_round(median_f64(&c1s), 3),
            "median_cb2_over_cb1_selectivity": py_round(median_f64(&sels), 2),
            "min_year": min_year,
            "max_year": max_year,
            "exemplar_chembl_id": exemplar["molecule_chembl_id"],
            "exemplar_cnr2_ki_nm": exemplar["cnr2_ki_nm"],
            "exemplar_selectivity": exemplar["cb2_over_cb1_selectivity"],
        }));
    }
    top_scaffolds.sort_by(|a, b| {
        let ca = a["potent_selective_count"].as_u64().unwrap_or(0);
        let cb = b["potent_selective_count"].as_u64().unwrap_or(0);
        cb.cmp(&ca).then_with(|| {
            b["median_cb2_over_cb1_selectivity"]
                .as_f64()
                .unwrap_or(0.0)
                .total_cmp(&a["median_cb2_over_cb1_selectivity"].as_f64().unwrap_or(0.0))
        })
    });

    let parquet_in = cache_dir.join("3b_series_rows_for_parquet.json");
    let parquet_out = output_dir.join("3b_chembl_congeneric_series.parquet");
    write_pretty_json(&parquet_in, &Value::Array(curated_rows.clone()))?;
    run_uv_command(
        repo_root,
        &kernel_script,
        &[
            "export-parquet",
            "--input-json",
            &parquet_in.to_string_lossy(),
            "--output-parquet",
            &parquet_out.to_string_lossy(),
            "--flatten-3b",
        ],
    )?;

    let mut target_counts = BTreeMap::new();
    for sym in ["CNR2", "CNR1", "GPR55", "TRPV1"] {
        let cnt = curated_rows
            .iter()
            .filter(|r| r["target_symbol"].as_str() == Some(sym))
            .count();
        target_counts.insert(sym.to_string(), cnt);
    }

    let sel_1000_10x = paired_cb2_cb1
        .iter()
        .filter(|x| {
            x["cnr2_ki_nm"].as_f64().unwrap_or(f64::INFINITY) <= 1000.0
                && x["cb2_over_cb1_selectivity"].as_f64().unwrap_or(0.0) >= 10.0
        })
        .count();
    let top_50: Vec<Value> = paired_cb2_cb1
        .iter()
        .filter(|x| x["cnr2_ki_nm"].as_f64().unwrap_or(f64::INFINITY) <= 100.0)
        .take(50)
        .cloned()
        .collect();

    let summary_doc = json!({
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "parquet_file": "data/curated/3b_chembl_congeneric_series.parquet",
        "total_curated_measurements": curated_rows.len(),
        "unique_compounds": by_ik_meta.len(),
        "target_measurement_counts": target_counts,
        "paired_cb2_cb1_compound_count": paired_cb2_cb1.len(),
        "cb2_selective_le_1000nm_ge_10x_count": sel_1000_10x,
        "top_cb2_selective_scaffolds": top_scaffolds.into_iter().take(25).collect::<Vec<_>>(),
        "top_50_cb2_selective_compounds": top_50,
    });
    write_pretty_json(
        &output_dir.join("3b_chembl_congeneric_series.json"),
        &summary_doc,
    )?;
    Ok(summary_doc)
}

pub async fn run_phase3_bioactivity(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<BioactivitySummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Phase3BioactivityCurationConfig =
        load_config_json(repo_root, "phase3_bioactivity_curation.json")?;
    let http = IngestHttp::new(150)?;
    let now = utc_now_iso();

    let lib_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("3a_compound_library.json"),
    )?)?;
    let tgt_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("3a_target_pocket_context.json"),
    )?)?;
    let lib = lib_doc["compounds"]
        .as_array()
        .context("3a compounds missing")?;
    let targets = tgt_doc["targets"]
        .as_array()
        .context("3a targets missing")?;

    let mut target_map = HashMap::new();
    let mut target_by_sym = HashMap::new();
    for t in targets {
        if let Some(tid) = t.get("chembl_target_id").and_then(|v| v.as_str()) {
            target_map.insert(tid.to_string(), t.clone());
        }
        if let Some(sym) = t.get("symbol").and_then(|v| v.as_str()) {
            target_by_sym.insert(sym.to_string(), t.clone());
        }
    }

    let mut lib_by_id = HashMap::new();
    for comp in lib {
        if let Some(id) = comp.get("id").and_then(|v| v.as_str()) {
            lib_by_id.insert(id.to_string(), comp.clone());
        }
    }

    let mut named_measurements = Vec::new();
    let mut seen_chembl_acts: HashSet<(String, i64)> = HashSet::new();

    for comp in lib {
        let cid = comp.get("id").and_then(|v| v.as_str()).unwrap_or("");
        let cname = comp.get("name").and_then(|v| v.as_str()).unwrap_or("");
        let primary_mid = comp.get("chembl_id").and_then(|v| v.as_str()).unwrap_or("");
        let mut mol_ids = vec![primary_mid.to_string()];
        if let Some(alts) = comp.get("alternate_chembl_ids").and_then(|v| v.as_array()) {
            for a in alts {
                if let Some(s) = a.as_str()
                    && s != primary_mid
                {
                    mol_ids.push(s.to_string());
                }
            }
        }
        for mid in mol_ids {
            let payload = ensure_chembl_mol_activities(&http, cache_dir, &mid).await?;
            let acts = payload
                .get("activities")
                .and_then(|v| v.as_array())
                .cloned()
                .unwrap_or_default();
            for act in acts {
                let Some(tid) = act.get("target_chembl_id").and_then(|v| v.as_str()) else {
                    continue;
                };
                let Some(tinfo) = target_map.get(tid) else {
                    continue;
                };
                let Some(act_id) = act.get("activity_id").and_then(|v| v.as_i64()) else {
                    continue;
                };
                if !seen_chembl_acts.insert((cid.to_string(), act_id)) {
                    continue;
                }
                let Some(st) = act.get("standard_type").and_then(|v| v.as_str()) else {
                    continue;
                };
                if !matches!(st, "Ki" | "Kd" | "EC50" | "IC50") {
                    continue;
                }
                if is_mutant_assay(act.get("assay_description").and_then(|v| v.as_str())) {
                    continue;
                }
                let Some(val_nm) = to_nm(&act) else {
                    continue;
                };
                let tsym = tinfo.get("symbol").and_then(|v| v.as_str()).unwrap_or("");
                let tcat = tinfo
                    .get("panel_category")
                    .and_then(|v| v.as_str())
                    .unwrap_or("");
                let assay_type = map_assay_type(st, tsym, tcat);
                let rel = act
                    .get("standard_relation")
                    .and_then(|v| v.as_str())
                    .unwrap_or("=");
                let is_exact = rel == "=";
                let is_thca_artifact = cid == "thca_a" && matches!(tsym, "CNR1" | "CNR2");
                let doc_id = act
                    .get("document_chembl_id")
                    .and_then(|v| v.as_str())
                    .unwrap_or("None");
                let src_id = format!("{mid}|{tid}|{doc_id}|ACT:{act_id}");
                let rounded_nm = py_round(val_nm, 4);
                let row = stamp_value(
                    json!({
                        "record_id": format!("chembl_{cid}_{act_id}"),
                        "compound_id": cid,
                        "compound_name": cname,
                        "molecule_chembl_id": mid,
                        "target_symbol": tsym,
                        "target_chembl_id": tid,
                        "target_category": if is_adme_category(tcat) { "adme_ddi" } else { "pharmacodynamic" },
                        "assay_type": assay_type,
                        "standard_type_raw": st,
                        "standard_relation": rel,
                        "exact_measurement": is_exact && !is_thca_artifact,
                        "artifact_or_caveat_flag": if is_thca_artifact {
                            Value::String("PMID:28861508 warns THCA-A CB1/CB2 nM binding can reflect ~2% THC decarboxylation contamination".to_string())
                        } else {
                            Value::Null
                        },
                        "value_nm": rounded_nm,
                        "antagonist_or_ko_verified": false,
                        "normal_cell_selectivity_index": Value::Null,
                        "pains_alerts": 0,
                        "assay_chembl_id": act.get("assay_chembl_id").cloned().unwrap_or(Value::Null),
                        "document_chembl_id": act.get("document_chembl_id").cloned().unwrap_or(Value::Null),
                        "document_year": act.get("document_year").cloned().unwrap_or(Value::Null),
                        "assay_description": act.get("assay_description").cloned().unwrap_or(Value::Null),
                        "provenance": {
                            "source_db": "ChEMBL",
                            "source_id": src_id,
                            "retrieved_utc": now,
                            "license_lane": LICENSE_LANE_PERMISSIVE,
                            "upstream_license": "CC-BY-SA-3.0",
                            "notes": format!("Human {tsym} {st}{rel}{val_nm:.4} nM"),
                        },
                    }),
                    &src_id,
                    Some("in_vitro"),
                    None,
                    LICENSE_LANE_PERMISSIVE,
                )?;
                named_measurements.push(row);
            }
        }
    }

    for lit in &config.literature_target_measurements {
        let comp = lib_by_id
            .get(&lit.compound_id)
            .with_context(|| format!("missing compound {} in library", lit.compound_id))?;
        let tinfo = target_by_sym.get(&lit.target_symbol);
        let tcat = tinfo
            .and_then(|t| t.get("panel_category"))
            .and_then(|v| v.as_str())
            .unwrap_or("non_panel_enzyme");
        let target_category = if is_adme_category(tcat) {
            "adme_ddi"
        } else if tinfo.is_some() {
            "pharmacodynamic"
        } else {
            "non_panel_pharmacodynamic"
        };
        let row = stamp_value(
            json!({
                "record_id": format!("lit_{}_{}_{}", lit.compound_id, lit.target_symbol.to_lowercase(), lit.document_year),
                "compound_id": lit.compound_id,
                "compound_name": comp["name"],
                "molecule_chembl_id": comp["chembl_id"],
                "target_symbol": lit.target_symbol,
                "target_chembl_id": tinfo.and_then(|t| t.get("chembl_target_id")).cloned().unwrap_or(Value::Null),
                "target_category": target_category,
                "assay_type": lit.assay_type,
                "standard_type_raw": lit.assay_type,
                "standard_relation": lit.standard_relation,
                "exact_measurement": true,
                "artifact_or_caveat_flag": Value::Null,
                "value_nm": lit.value_nm,
                "antagonist_or_ko_verified": false,
                "normal_cell_selectivity_index": Value::Null,
                "pains_alerts": 0,
                "assay_chembl_id": Value::Null,
                "document_chembl_id": Value::Null,
                "document_year": lit.document_year,
                "assay_description": lit.notes,
                "provenance": {
                    "source_db": lit.source_db,
                    "source_id": lit.source_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "PubMed_Metadata_CC-BY-4.0",
                    "notes": lit.notes,
                },
            }),
            &lit.source_id,
            Some("in_vitro"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        named_measurements.push(row);
    }

    let mut cellular_rows = Vec::with_capacity(config.cellular_oncology_evidence.len());
    for cell in &config.cellular_oncology_evidence {
        let comp = lib_by_id
            .get(&cell.compound_id)
            .with_context(|| format!("missing compound {} in library", cell.compound_id))?;
        let row = stamp_value(
            json!({
                "record_id": cell.record_id,
                "compound_id": cell.compound_id,
                "compound_name": comp["name"],
                "tumor_cohort": cell.tumor_cohort,
                "cell_line": cell.cell_line,
                "target_symbol": cell.tumor_cohort,
                "assay_type": cell.assay_type,
                "value_nm": cell.value_nm,
                "antagonist_or_ko_verified": cell.antagonist_or_ko_verified,
                "normal_cell_selectivity_index": cell.normal_cell_selectivity_index,
                "pains_alerts": 0,
                "provenance": {
                    "source_db": cell.source_db,
                    "source_id": cell.source_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "PubMed+ChEMBL_CC-BY-4.0",
                    "notes": cell.notes,
                },
            }),
            &cell.source_id,
            Some(&cell.evidence_tier),
            Some(&cell.endpoint_class),
            LICENSE_LANE_PERMISSIVE,
        )?;
        cellular_rows.push(row);
    }

    let mut pathway_rows = Vec::with_capacity(config.preclinical_pathway_evidence.len());
    for item in &config.preclinical_pathway_evidence {
        let ep_class = item.endpoint_class.as_deref().unwrap_or("antitumor");
        let mut row = json!({
            "record_id": item.record_id,
            "tumor_cohort": item.tumor_cohort,
            "compound_ids": item.compound_ids,
            "library_compound_matched": item.library_compound_matched,
            "target_axis": item.target_axis,
            "mechanism_direction": item.mechanism_direction,
            "in_vitro_rescue_verified": item.in_vitro_rescue_verified,
            "in_vivo_rescue_verified": item.in_vivo_rescue_verified,
            "model_summary": item.model_summary,
            "year": item.year,
            "doi": item.doi,
            "antitumor_efficacy_evidence": ep_class == "antitumor",
            "include_in_antitumor_pathway_counts": ep_class == "antitumor",
            "provenance": {
                "source_db": item.source_db,
                "source_id": item.source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "PubMed_Metadata_CC-BY-4.0",
                "notes": item.notes,
            },
        });
        if let Some(detail) = &item.evidence_tier_detail {
            row["evidence_tier_detail"] = Value::String(detail.clone());
        }
        if item.fulltext_verified == Some(true) {
            row["fulltext_verified"] = Value::Bool(true);
            if let Some(url) = &item.fulltext_source_url {
                row["fulltext_source_url"] = Value::String(url.clone());
            }
        }
        pathway_rows.push(stamp_value(
            row,
            &item.source_id,
            Some(&item.evidence_tier),
            Some(ep_class),
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    let mut by_comp_target: BTreeMap<(String, String), Vec<&Value>> = BTreeMap::new();
    for row in &named_measurements {
        if row["exact_measurement"].as_bool() != Some(true) {
            continue;
        }
        let cat = row["target_category"].as_str().unwrap_or("");
        let atype = row["assay_type"].as_str().unwrap_or("");
        if cat != "adme_ddi"
            && !matches!(atype, "Ki" | "Kd" | "EC50_receptor" | "IC50_enzyme")
        {
            continue;
        }
        let cid = row["compound_id"].as_str().unwrap_or("").to_string();
        let tsym = row["target_symbol"].as_str().unwrap_or("").to_string();
        by_comp_target.entry((cid, tsym)).or_default().push(row);
    }

    let mut compound_summaries = Vec::with_capacity(lib.len());
    for comp in lib {
        let cid = comp["id"].as_str().unwrap_or("");
        let mut pd_medians: BTreeMap<String, Value> = BTreeMap::new();
        let mut adme_medians: BTreeMap<String, Value> = BTreeMap::new();
        for ((row_cid, tsym), bucket) in &by_comp_target {
            if row_cid != cid {
                continue;
            }
            let vals: Vec<f64> = bucket
                .iter()
                .filter_map(|b| b["value_nm"].as_f64())
                .collect();
            let med = py_round(median_f64(&vals), 4);
            let min_v = py_round(vals.iter().copied().fold(f64::INFINITY, f64::min), 4);
            let max_v = py_round(vals.iter().copied().fold(f64::NEG_INFINITY, f64::max), 4);
            let assay_types: Vec<String> = bucket
                .iter()
                .filter_map(|b| b["assay_type"].as_str().map(str::to_string))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let sources: Vec<String> = bucket
                .iter()
                .filter_map(|b| b["provenance"]["source_id"].as_str().map(str::to_string))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .take(5)
                .collect();
            let entry = json!({
                "median_nm": med,
                "min_nm": min_v,
                "max_nm": max_v,
                "n_exact": vals.len(),
                "assay_types": assay_types,
                "sources": sources,
            });
            if bucket[0]["target_category"].as_str() == Some("adme_ddi") {
                adme_medians.insert(tsym.clone(), entry);
            } else {
                pd_medians.insert(tsym.clone(), entry);
            }
        }
        let cb2_ki = pd_medians.get("CNR2").and_then(|v| v["median_nm"].as_f64());
        let cb1_ki = pd_medians.get("CNR1").and_then(|v| v["median_nm"].as_f64());
        let cb2_cb1_sel = match (cb2_ki, cb1_ki) {
            (Some(c2), Some(c1)) if c2 > 0.0 => Some(py_round(c1 / c2, 2)),
            _ => None,
        };
        let best_pd = pd_medians
            .iter()
            .filter(|(k, _)| target_by_sym.contains_key(k.as_str()))
            .min_by(|a, b| {
                a.1["median_nm"]
                    .as_f64()
                    .unwrap_or(f64::INFINITY)
                    .total_cmp(&b.1["median_nm"].as_f64().unwrap_or(f64::INFINITY))
            });
        let comp_src = comp["provenance"]["source_id"].as_str().unwrap_or("");
        let row = stamp_value(
            json!({
                "compound_id": cid,
                "name": comp["name"],
                "tier": comp["tier"],
                "best_human_pd_target": best_pd.map(|(k, _)| Value::String(k.clone())).unwrap_or(Value::Null),
                "best_human_pd_nm": best_pd.and_then(|(_, v)| v.get("median_nm")).cloned().unwrap_or(Value::Null),
                "cb2_median_nm": cb2_ki,
                "cb1_median_nm": cb1_ki,
                "cb2_over_cb1_selectivity": cb2_cb1_sel,
                "pharmacodynamic_targets": pd_medians,
                "adme_ddi_targets": adme_medians,
            }),
            comp_src,
            Some("in_vitro"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        compound_summaries.push(row);
    }

    let series_summary =
        build_congeneric_series(&http, repo_root, cache_dir, output_dir, &target_map, &now)
            .await?;

    let bio_doc = json!({
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "unit_standard": "nM",
        "named_compound_count": compound_summaries.len(),
        "named_target_measurement_count": named_measurements.len(),
        "cellular_oncology_record_count": cellular_rows.len(),
        "preclinical_pathway_record_count": pathway_rows.len(),
        "congeneric_series_overview": {
            "total_curated_measurements": series_summary["total_curated_measurements"],
            "unique_compounds": series_summary["unique_compounds"],
            "paired_cb2_cb1_compound_count": series_summary["paired_cb2_cb1_compound_count"],
            "cb2_selective_le_1000nm_ge_10x_count": series_summary["cb2_selective_le_1000nm_ge_10x_count"],
        },
        "compound_target_summaries": compound_summaries,
        "named_target_measurements": named_measurements,
        "cellular_oncology_measurements": cellular_rows,
        "preclinical_pathway_evidence": pathway_rows,
    });
    write_pretty_json(&output_dir.join("3b_bioactivity_curated.json"), &bio_doc)?;

    Ok(BioactivitySummary {
        named_targets: named_measurements.len(),
        cellular: cellular_rows.len(),
        series_rows: series_summary["total_curated_measurements"]
            .as_u64()
            .unwrap_or(0) as usize,
        series_unique: series_summary["unique_compounds"].as_u64().unwrap_or(0) as usize,
        cb2_sel_scaffolds: series_summary["top_cb2_selective_scaffolds"]
            .as_array()
            .map(Vec::len)
            .unwrap_or(0),
    })
}

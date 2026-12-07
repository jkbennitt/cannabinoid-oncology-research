use crate::http::{
    IngestHttp, build_url, run_bounded_concurrent, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result};
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, LICENSE_LANE_SHARE_ALIKE_CC_BY_SA, py_round, utc_now_iso,
};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::sync::Arc;

pub struct GtexHpaSummary {
    pub gtex_rows: usize,
    pub hpa_rows: usize,
}

pub fn evaluate_gtex_controls(by_sym: &BTreeMap<String, Value>) -> Result<Value> {
    let cnr1 = by_sym.get("CNR1").context("CNR1 missing from GTEx profiles")?;
    let cnr2 = by_sym.get("CNR2").context("CNR2 missing from GTEx profiles")?;
    let cyp3a4 = by_sym
        .get("CYP3A4")
        .context("CYP3A4 missing from GTEx profiles")?;

    let cnr1_cns = cnr1
        .get("gtex_cns_max_tpm")
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0);
    let cnr1_imm = cnr1
        .get("gtex_immune_max_tpm")
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0);
    let cnr2_cns = cnr2
        .get("gtex_cns_max_tpm")
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0);
    let cnr2_imm = cnr2
        .get("gtex_immune_max_tpm")
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0);
    let cyp_liver = cyp3a4
        .get("gtex_liver_tpm")
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0);
    let cyp_cns = cyp3a4
        .get("gtex_cns_max_tpm")
        .and_then(|v| v.as_f64())
        .unwrap_or(0.0);

    Ok(json!({
        "cnr1_cns_enriched_positive_control": {
            "passed": cnr1_cns > 5.0 && cnr1_cns > 5.0 * cnr1_imm.max(0.01),
            "cnr1_cns_max_tpm": cnr1_cns,
            "cnr1_immune_max_tpm": cnr1_imm,
            "ratio": cnr1.get("gtex_cns_to_immune_ratio").cloned().unwrap_or(Value::Null),
        },
        "cnr2_immune_vs_cns_positive_control": {
            "passed": cnr2_imm > cnr2_cns && cnr2_cns < 1.0,
            "cnr2_immune_max_tpm": cnr2_imm,
            "cnr2_cns_max_tpm": cnr2_cns,
            "ratio": cnr2.get("gtex_cns_to_immune_ratio").cloned().unwrap_or(Value::Null),
        },
        "cyp3a4_hepatic_adme_positive_control": {
            "passed": cyp_liver > 50.0 && cyp_cns < 1.0,
            "cyp3a4_liver_tpm": cyp3a4.get("gtex_liver_tpm").cloned().unwrap_or(Value::Null),
            "cyp3a4_cns_max_tpm": cyp_cns,
        },
    }))
}

async fn resolve_gtex_gencode_id(
    http: &IngestHttp,
    cache_dir: &Path,
    sym: &str,
) -> Result<Option<String>> {
    let gid_f = cache_dir.join(format!("gtex_id_{sym}.json"));
    if gid_f.exists() {
        let gd: Value = serde_json::from_str(&fs::read_to_string(&gid_f)?)?;
        let direct = gd
            .get("gencode_id")
            .or_else(|| gd.get("gencodeId"))
            .and_then(|v| v.as_str())
            .map(str::to_string);
        if direct.is_some() {
            return Ok(direct);
        }
        if let Some(arr) = gd.get("data").and_then(|v| v.as_array())
            && let Some(first) = arr.first()
        {
            return Ok(first
                .get("gencodeId")
                .and_then(|v| v.as_str())
                .map(str::to_string));
        }
    }
    let url = build_url(
        "https://gtexportal.org/api/v2/reference/gene",
        &[("geneId", sym), ("datasetId", "gtex_v8")],
    )?;
    let raw = http.get_json_cached(&gid_f, &url).await?;
    let genes = raw
        .get("data")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    let sym_upper = sym.to_uppercase();
    let picked = genes
        .iter()
        .find(|g| {
            g.get("geneSymbol")
                .and_then(|v| v.as_str())
                .map(|s| s.to_uppercase() == sym_upper)
                .unwrap_or(false)
        })
        .or_else(|| genes.first());
    Ok(picked
        .and_then(|g| g.get("gencodeId"))
        .and_then(|v| v.as_str())
        .map(str::to_string))
}

pub async fn run_phase2_gtex_hpa(cache_dir: &Path, output_dir: &Path) -> Result<GtexHpaSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let http = IngestHttp::new(150)?;
    let now = utc_now_iso();

    let targets_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("1a_target_panel_standardized.json"),
    )?)?;
    let targets = targets_doc
        .get("targets")
        .and_then(|v| v.as_array())
        .context("1a targets missing")?;

    let http_arc = Arc::new(http);
    let cache_buf = cache_dir.to_path_buf();
    let target_results = run_bounded_concurrent(targets.to_vec(), 4, |t| {
        let http_c = Arc::clone(&http_arc);
        let cdir = cache_buf.clone();
        let now_c = now.clone();
        async move {
            let sym = t
                .get("symbol")
                .and_then(|v| v.as_str())
                .context("target missing symbol")?;
            let ens = t
                .get("ensembl_gene_id")
                .and_then(|v| v.as_str())
                .context("target missing ensembl_gene_id")?;

            let gencode_id = resolve_gtex_gencode_id(&http_c, &cdir, sym).await?;
            let gexpr_f = cdir.join(format!("gtex_expr_{sym}.json"));
            let ed = if gexpr_f.exists() {
                serde_json::from_str(&fs::read_to_string(&gexpr_f)?)?
            } else if let Some(ref gid) = gencode_id {
                let url = build_url(
                    "https://gtexportal.org/api/v2/expression/medianGeneExpression",
                    &[("gencodeId", gid), ("datasetId", "gtex_v8")],
                )?;
                http_c.get_json_cached(&gexpr_f, &url).await?
            } else {
                json!([])
            };

            let rows: Vec<Value> = if let Some(arr) = ed.as_array() {
                arr.clone()
            } else {
                ed.get("data")
                    .or_else(|| ed.get("expression"))
                    .and_then(|v| v.as_array())
                    .cloned()
                    .unwrap_or_default()
            };

            let mut tissue_tpm: BTreeMap<String, f64> = BTreeMap::new();
            for r in rows {
                let tid = r
                    .get("tissueSiteDetailId")
                    .or_else(|| r.get("tissue_id"))
                    .or_else(|| r.get("tissue"))
                    .and_then(|v| v.as_str());
                let val = r
                    .get("median")
                    .or_else(|| r.get("median_tpm"))
                    .and_then(|v| v.as_f64());
                if let (Some(tname), Some(num)) = (tid, val) {
                    tissue_tpm.insert(tname.to_string(), py_round(num, 4));
                }
            }

            let cns_vals: Vec<f64> = tissue_tpm
                .iter()
                .filter(|(k, _)| k.starts_with("Brain") || k.contains("Spinal"))
                .map(|(_, v)| *v)
                .collect();
            let immune_vals: Vec<f64> = tissue_tpm
                .iter()
                .filter(|(k, _)| {
                    matches!(
                        k.as_str(),
                        "Spleen" | "Whole_Blood" | "Whole Blood" | "Cells_EBV-transformed_lymphocytes"
                    )
                })
                .map(|(_, v)| *v)
                .collect();

            let cns_max = cns_vals.iter().copied().fold(0.0_f64, f64::max);
            let cns_mean = if cns_vals.is_empty() {
                0.0
            } else {
                py_round(cns_vals.iter().sum::<f64>() / cns_vals.len() as f64, 4)
            };
            let immune_max = immune_vals.iter().copied().fold(0.0_f64, f64::max);
            let mut sorted_tissues: Vec<(&String, &f64)> = tissue_tpm.iter().collect();
            sorted_tissues.sort_by(|a, b| b.1.total_cmp(a.1));
            let top5: Vec<Value> = sorted_tissues
                .into_iter()
                .take(5)
                .map(|(k, v)| json!({"tissue": k, "median_tpm": v}))
                .collect();

            let gid_str = gencode_id.clone().unwrap_or_else(|| "None".to_string());
            let grow = stamp_value(
                json!({
                    "symbol": sym,
                    "ensembl_gene_id": ens,
                    "gencode_id": gencode_id,
                    "panel_category": t.get("panel_category").cloned().unwrap_or(Value::Null),
                    "gtex_cns_max_tpm": py_round(cns_max, 4),
                    "gtex_cns_mean_tpm": cns_mean,
                    "gtex_immune_max_tpm": py_round(immune_max, 4),
                    "gtex_spleen_tpm": tissue_tpm.get("Spleen").copied(),
                    "gtex_whole_blood_tpm": tissue_tpm.get("Whole_Blood").copied(),
                    "gtex_liver_tpm": tissue_tpm.get("Liver").copied(),
                    "gtex_cns_to_immune_ratio": py_round((cns_max + 0.01) / (immune_max + 0.01), 3),
                    "gtex_top5_tissues_tpm": top5,
                    "gtex_all_tissues_tpm": tissue_tpm,
                    "provenance": {
                        "source_db": "GTEx_APIv2",
                        "source_id": gid_str,
                        "retrieved_utc": now_c,
                        "license_lane": LICENSE_LANE_PERMISSIVE,
                        "upstream_license": "GTEx_Open_Access",
                    },
                }),
                &gid_str,
                Some("in_silico"),
                None,
                LICENSE_LANE_PERMISSIVE,
            )?;

            let hpa_f = cdir.join(format!("hpa_{sym}.json"));
            let hpa_t_f = cdir.join(format!("hpa_tissue_{sym}.json"));
            let hpa_url = format!("https://www.proteinatlas.org/{ens}.json");
            let hd_raw = http_c
                .get_json_cached_allow_404(&hpa_f, &hpa_url)
                .await?
                .unwrap_or_else(|| json!({}));
            let hd = if let Some(arr) = hd_raw.as_array()
                && !arr.is_empty()
            {
                arr[0].clone()
            } else {
                hd_raw
            };
            let htd: Value = if hpa_t_f.exists() {
                serde_json::from_str(&fs::read_to_string(&hpa_t_f)?)?
            } else {
                json!({})
            };
            let hpa_tissue_summary = if let Some(obj) = htd.as_object() {
                obj.get("tissue_expression")
                    .or_else(|| obj.get("tissues"))
                    .cloned()
                    .unwrap_or_else(|| htd.clone())
            } else {
                htd
            };

            let hrow = stamp_value(
                json!({
                    "symbol": sym,
                    "ensembl_gene_id": ens,
                    "panel_category": t.get("panel_category").cloned().unwrap_or(Value::Null),
                    "hpa_rna_tissue_specificity": hd.get("RNA tissue specificity").cloned().unwrap_or(Value::Null),
                    "hpa_rna_tissue_distribution": hd.get("RNA tissue distribution").cloned().unwrap_or(Value::Null),
                    "hpa_rna_protein_agreement": hd.get("RNA_protein_agreement").cloned().unwrap_or(Value::Null),
                    "hpa_subcellular_main_location": hd
                        .get("Subcellular main location")
                        .or_else(|| hd.get("Subcellular location"))
                        .cloned()
                        .unwrap_or_else(|| json!([])),
                    "hpa_tissue_expression_summary": hpa_tissue_summary,
                    "provenance": {
                        "source_db": "HumanProteinAtlas_Latest",
                        "source_id": ens,
                        "retrieved_utc": now_c,
                        "license_lane": LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
                        "upstream_license": "CC-BY-SA-3.0",
                    },
                }),
                ens,
                Some("in_silico"),
                None,
                LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
            )?;
            Ok((sym.to_string(), grow, hrow))
        }
    })
    .await?;

    let mut gtex_profiles = Vec::with_capacity(target_results.len());
    let mut hpa_profiles = Vec::with_capacity(target_results.len());
    let mut by_sym: BTreeMap<String, Value> = BTreeMap::new();
    for (sym, grow, hrow) in target_results {
        by_sym.insert(sym, grow.clone());
        gtex_profiles.push(grow);
        hpa_profiles.push(hrow);
    }

    let controls = evaluate_gtex_controls(&by_sym)?;
    write_pretty_json(
        &output_dir.join("2b_gtex_expression.json"),
        &json!({
            "schema_version": "2.0",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "biological_controls": controls,
            "expression_profiles": gtex_profiles,
        }),
    )?;
    write_pretty_json(
        &output_dir.join("2b_hpa_cc_by_sa.json"),
        &json!({
            "schema_version": "2.0",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
            "license_notice": "Human Protein Atlas data is licensed under CC BY-SA 3.0 (https://www.proteinatlas.org/about/licence) and is isolated from permissive_core CC-BY 4.0 datasets.",
            "expression_profiles": hpa_profiles,
        }),
    )?;

    Ok(GtexHpaSummary {
        gtex_rows: gtex_profiles.len(),
        hpa_rows: hpa_profiles.len(),
    })
}

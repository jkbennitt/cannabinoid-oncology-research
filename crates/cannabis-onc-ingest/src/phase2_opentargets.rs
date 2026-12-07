use crate::http::{IngestHttp, run_bounded_concurrent, stamp_value, write_pretty_json};
use anyhow::{Context, Result};
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, py_round, therapeutic_symbols, utc_now_iso,
};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::Arc;

pub const OPENTARGETS_GRAPHQL_URL: &str = "https://api.platform.opentargets.org/api/v4/graphql";

pub const DISEASE_PANEL_QUERY: &str = r#"
query DiseasePanelTargets($efoId: String!, $targets: [String!]!) {
  disease(efoId: $efoId) {
    id
    name
    default: associatedTargets(Bs: $targets, page: {index: 0, size: 50}) {
      count
      rows {
        score
        target {
          id
          approvedSymbol
        }
        datatypeScores {
          id
          score
        }
        datasourceScores {
          id
          score
        }
      }
    }
    direct: associatedTargets(Bs: $targets, enableIndirect: false, page: {index: 0, size: 50}) {
      count
      rows {
        score
        target {
          id
          approvedSymbol
        }
        datatypeScores {
          id
          score
        }
        datasourceScores {
          id
          score
        }
      }
    }
  }
}
"#;

pub const TARGET_DRUGGABILITY_QUERY: &str = r#"
query TargetDruggability($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    tractability {
      label
      modality
      value
    }
    safetyLiabilities {
      event
      eventId
      effects {
        direction
      }
      biosamples {
        tissueLabel
        cellLabel
      }
    }
  }
}
"#;

pub struct OpenTargetsSummary {
    pub targets: usize,
    pub tumors: usize,
}

#[derive(Debug, Clone)]
pub struct AssociationSummary {
    pub panel_targets_associated: usize,
    pub therapeutic_targets_associated: usize,
    pub sum_official_therapeutic_ot_score: f64,
    pub max_official_therapeutic_ot_score: f64,
    pub literature_sum: f64,
    pub genetic_plus_somatic_sum: f64,
    pub clinical_sum: f64,
    pub official_scores_by_gene: BTreeMap<String, f64>,
    pub datatype_scores_by_gene: BTreeMap<String, BTreeMap<String, f64>>,
}

pub fn summarize_association_rows(rows: &[Value]) -> AssociationSummary {
    let ther_syms: HashSet<&'static str> = therapeutic_symbols();
    let mut scores_by_gene: BTreeMap<String, f64> = BTreeMap::new();
    let mut datatypes_by_gene: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();

    for row in rows {
        let Some(symbol) = row
            .get("target")
            .and_then(|t| t.get("approvedSymbol"))
            .and_then(|v| v.as_str())
        else {
            continue;
        };
        let score = row.get("score").and_then(|v| v.as_f64()).unwrap_or(0.0);
        scores_by_gene.insert(symbol.to_string(), py_round(score, 4));
        let mut dt_map = BTreeMap::new();
        if let Some(dt_arr) = row.get("datatypeScores").and_then(|v| v.as_array()) {
            for dt in dt_arr {
                let val = dt.get("score").and_then(|v| v.as_f64()).unwrap_or(0.0);
                if val > 0.0
                    && let Some(id) = dt.get("id").and_then(|v| v.as_str())
                {
                    dt_map.insert(id.to_string(), py_round(val, 4));
                }
            }
        }
        datatypes_by_gene.insert(symbol.to_string(), dt_map);
    }

    let ther_scores: Vec<(&String, f64)> = scores_by_gene
        .iter()
        .filter(|(k, _)| ther_syms.contains(k.as_str()))
        .map(|(k, v)| (k, *v))
        .collect();
    let mut genetic = 0.0;
    let mut literature = 0.0;
    let mut clinical = 0.0;
    for (k, _) in &ther_scores {
        if let Some(dts) = datatypes_by_gene.get(*k) {
            genetic += dts.get("genetic_association").copied().unwrap_or(0.0)
                + dts.get("somatic_mutation").copied().unwrap_or(0.0);
            literature += dts.get("literature").copied().unwrap_or(0.0);
            clinical += dts.get("clinical").copied().unwrap_or(0.0);
        }
    }
    let sum_ther: f64 = ther_scores.iter().map(|(_, v)| *v).sum();
    let max_ther = ther_scores
        .iter()
        .map(|(_, v)| *v)
        .fold(f64::NEG_INFINITY, f64::max);

    AssociationSummary {
        panel_targets_associated: scores_by_gene.len(),
        therapeutic_targets_associated: ther_scores.len(),
        sum_official_therapeutic_ot_score: py_round(sum_ther, 4),
        max_official_therapeutic_ot_score: if ther_scores.is_empty() {
            0.0
        } else {
            py_round(max_ther, 4)
        },
        literature_sum: py_round(literature, 4),
        genetic_plus_somatic_sum: py_round(genetic, 4),
        clinical_sum: py_round(clinical, 4),
        official_scores_by_gene: scores_by_gene,
        datatype_scores_by_gene: datatypes_by_gene,
    }
}

pub async fn run_phase2_opentargets(
    cache_dir: &Path,
    drug_cache_dir: &Path,
    output_dir: &Path,
) -> Result<OpenTargetsSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(drug_cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let http = Arc::new(IngestHttp::new(150)?);
    let now = utc_now_iso();

    let targets_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("1a_target_panel_standardized.json"),
    )?)?;
    let tumors_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("1a_tumor_tissue_ontologies.json"),
    )?)?;
    let targets_meta = targets_doc
        .get("targets")
        .and_then(|v| v.as_array())
        .context("1a targets missing")?;
    let tumors_meta = tumors_doc
        .get("tumors")
        .and_then(|v| v.as_array())
        .context("1a tumors missing")?;
    let ensembl_ids: Vec<String> = targets_meta
        .iter()
        .filter_map(|t| t.get("ensembl_gene_id").and_then(|v| v.as_str()).map(str::to_string))
        .collect();

    let cache_buf = cache_dir.to_path_buf();
    let ensembl_arc = Arc::new(ensembl_ids);
    let mut tumor_matrix = run_bounded_concurrent(tumors_meta.clone(), 4, |tm| {
        let http_c = Arc::clone(&http);
        let cdir = cache_buf.clone();
        let eids = Arc::clone(&ensembl_arc);
        let now_c = now.clone();
        async move {
            let did = tm
                .get("opentargets_disease_id")
                .and_then(|v| v.as_str())
                .context("tumor missing opentargets_disease_id")?;
            let out_f = cdir.join(format!("ot_disease_v2_{did}.json"));
            let body = json!({
                "query": DISEASE_PANEL_QUERY,
                "variables": {"efoId": did, "targets": *eids},
            });
            let raw = http_c
                .post_json_cached(&out_f, OPENTARGETS_GRAPHQL_URL, &body)
                .await?;
            let dis = raw
                .get("disease")
                .or_else(|| raw.get("data").and_then(|d| d.get("disease")))
                .cloned()
                .unwrap_or_else(|| json!({}));
            let def_rows = dis
                .get("default")
                .and_then(|d| d.get("rows"))
                .and_then(|r| r.as_array())
                .cloned()
                .unwrap_or_default();
            let dir_rows = dis
                .get("direct")
                .and_then(|d| d.get("rows"))
                .and_then(|r| r.as_array())
                .cloned()
                .unwrap_or_default();

            let def_sum = summarize_association_rows(&def_rows);
            let dir_sum = summarize_association_rows(&dir_rows);
            let row = json!({
                "tumor_name": tm.get("query_term").cloned().unwrap_or(Value::Null),
                "compartment": tm.get("compartment").cloned().unwrap_or(Value::Null),
                "disease_id": did,
                "opentargets_disease_name": dis.get("name").cloned().unwrap_or(Value::Null),
                "panel_targets_associated": def_sum.panel_targets_associated,
                "therapeutic_targets_associated": def_sum.therapeutic_targets_associated,
                "sum_official_therapeutic_ot_score": def_sum.sum_official_therapeutic_ot_score,
                "max_official_therapeutic_ot_score": def_sum.max_official_therapeutic_ot_score,
                "therapeutic_datatype_sums": {
                    "literature": def_sum.literature_sum,
                    "genetic_plus_somatic": def_sum.genetic_plus_somatic_sum,
                    "clinical": def_sum.clinical_sum,
                },
                "official_scores_by_gene": def_sum.official_scores_by_gene,
                "datatype_scores_by_gene": def_sum.datatype_scores_by_gene,
                "direct_panel_targets_associated": dir_sum.panel_targets_associated,
                "direct_therapeutic_targets_associated": dir_sum.therapeutic_targets_associated,
                "direct_sum_official_therapeutic_ot_score": dir_sum.sum_official_therapeutic_ot_score,
                "direct_max_official_therapeutic_ot_score": dir_sum.max_official_therapeutic_ot_score,
                "direct_therapeutic_datatype_sums": {
                    "literature": dir_sum.literature_sum,
                    "genetic_plus_somatic": dir_sum.genetic_plus_somatic_sum,
                    "clinical": dir_sum.clinical_sum,
                },
                "direct_official_scores_by_gene": dir_sum.official_scores_by_gene,
                "direct_datatype_scores_by_gene": dir_sum.datatype_scores_by_gene,
                "provenance": {
                    "source_db": "OpenTargets_Platform_GraphQL_Official_AssociatedTargets",
                    "source_id": did,
                    "retrieved_utc": now_c,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "OpenTargets_Open_Access",
                },
            });
            stamp_value(row, did, Some("in_silico"), None, LICENSE_LANE_PERMISSIVE)
        }
    })
    .await?;

    tumor_matrix.sort_by(|a, b| {
        let sa = a
            .get("sum_official_therapeutic_ot_score")
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0);
        let sb = b
            .get("sum_official_therapeutic_ot_score")
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0);
        sb.total_cmp(&sa)
    });

    let drug_buf = drug_cache_dir.to_path_buf();
    let matrix_arc = Arc::new(tumor_matrix.clone());
    let targets_out = run_bounded_concurrent(targets_meta.clone(), 4, |t| {
        let http_c = Arc::clone(&http);
        let ddir = drug_buf.clone();
        let m_arc = Arc::clone(&matrix_arc);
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
            let drug_f = ddir.join(format!("ot_drug_{sym}.json"));
            let body = json!({
                "query": TARGET_DRUGGABILITY_QUERY,
                "variables": {"ensemblId": ens},
            });
            let dd = http_c
                .post_json_cached(&drug_f, OPENTARGETS_GRAPHQL_URL, &body)
                .await?;
            let t_node = dd
                .get("target")
                .or_else(|| dd.get("data").and_then(|d| d.get("target")))
                .unwrap_or(&dd);
            let tract = t_node
                .get("tractability")
                .and_then(|v| v.as_array())
                .cloned()
                .unwrap_or_default();
            let sm_tract: Vec<String> = tract
                .iter()
                .filter(|x| {
                    x.get("modality").and_then(|v| v.as_str()) == Some("SM")
                        && x.get("value").and_then(|v| v.as_bool()) == Some(true)
                })
                .filter_map(|x| x.get("label").and_then(|v| v.as_str()).map(str::to_string))
                .collect();
            let ab_tract: Vec<String> = tract
                .iter()
                .filter(|x| {
                    x.get("modality").and_then(|v| v.as_str()) == Some("AB")
                        && x.get("value").and_then(|v| v.as_bool()) == Some(true)
                })
                .filter_map(|x| x.get("label").and_then(|v| v.as_str()).map(str::to_string))
                .collect();
            let safety = t_node
                .get("safetyLiabilities")
                .and_then(|v| v.as_array())
                .cloned()
                .unwrap_or_default();
            let safety_sample: Vec<Value> = safety
                .iter()
                .take(8)
                .map(|s| {
                    let effects: Vec<Value> = s
                        .get("effects")
                        .and_then(|v| v.as_array())
                        .map(|arr| {
                            arr.iter()
                                .filter(|e| e.is_object())
                                .map(|e| e.get("direction").cloned().unwrap_or(Value::Null))
                                .collect()
                        })
                        .unwrap_or_default();
                    let biosamples: Vec<Value> = s
                        .get("biosamples")
                        .and_then(|v| v.as_array())
                        .map(|arr| {
                            arr.iter()
                                .filter(|b| b.is_object())
                                .take(4)
                                .map(|b| {
                                    b.get("tissueLabel")
                                        .or_else(|| b.get("cellLabel"))
                                        .cloned()
                                        .unwrap_or(Value::Null)
                                })
                                .collect()
                        })
                        .unwrap_or_default();
                    json!({
                        "event": s.get("event").or_else(|| s.get("eventId")).cloned().unwrap_or(Value::Null),
                        "effects": effects,
                        "biosamples": biosamples,
                    })
                })
                .collect();

            let mut per_tumor = BTreeMap::new();
            for row in m_arc.iter() {
                if let Some(score_val) = row
                    .get("official_scores_by_gene")
                    .and_then(|m| m.get(sym))
                    .cloned()
                    && let Some(tname) = row.get("tumor_name").and_then(|v| v.as_str())
                {
                    per_tumor.insert(
                        tname.to_string(),
                        json!({
                            "disease_id": row.get("disease_id").cloned().unwrap_or(Value::Null),
                            "official_overall_score": score_val,
                            "datatype_scores": row
                                .get("datatype_scores_by_gene")
                                .and_then(|m| m.get(sym))
                                .cloned()
                                .unwrap_or_else(|| json!({})),
                            "direct_official_overall_score": row
                                .get("direct_official_scores_by_gene")
                                .and_then(|m| m.get(sym))
                                .cloned()
                                .unwrap_or(Value::Null),
                            "direct_datatype_scores": row
                                .get("direct_datatype_scores_by_gene")
                                .and_then(|m| m.get(sym))
                                .cloned()
                                .unwrap_or_else(|| json!({})),
                        }),
                    );
                }
            }

            let trow = json!({
                "symbol": sym,
                "ensembl_gene_id": ens,
                "panel_category": t.get("panel_category").cloned().unwrap_or(Value::Null),
                "small_molecule_tractability": sm_tract,
                "antibody_tractability": ab_tract,
                "safety_liability_count": safety.len(),
                "safety_liabilities_sample": safety_sample,
                "official_panel_tumor_scores": per_tumor,
                "provenance": {
                    "source_db": "OpenTargets_Platform_GraphQL_Official",
                    "source_id": ens,
                    "retrieved_utc": now_c,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "OpenTargets_Open_Access",
                },
            });
            stamp_value(trow, ens, Some("in_silico"), None, LICENSE_LANE_PERMISSIVE)
        }
    })
    .await?;

    write_pretty_json(
        &output_dir.join("2a_opentargets_pancancer.json"),
        &json!({
            "schema_version": "2.1",
            "generated_utc": now,
            "query_method": "Direct Open Targets GraphQL disease(efoId).associatedTargets(Bs: [17 Ensembl IDs]) with default ontology-propagated and enableIndirect:false direct association rows, official overall scores, and datatypeScores without top-N truncation.",
            "targets": targets_out,
            "pan_cancer_tumor_matrix": tumor_matrix,
        }),
    )?;

    Ok(OpenTargetsSummary {
        targets: targets_out.len(),
        tumors: tumor_matrix.len(),
    })
}

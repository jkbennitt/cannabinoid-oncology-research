use crate::http::{
    IngestHttp, build_url, parse_tsv_records, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, therapeutic_symbols, utc_now_iso};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;

pub struct PathwaysSummary {
    pub quickgo_targets: usize,
    pub reactome_all17: usize,
    pub reactome_ther12: usize,
}

fn parse_reactome(path: &Path, _now: &str) -> Result<Vec<Value>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let d: Value = serde_json::from_str(&fs::read_to_string(path)?)?;
    let pathways = d
        .get("pathways")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    let mut out = Vec::new();
    for p in pathways.into_iter().take(25) {
        let ent = p.get("entities").cloned().unwrap_or_else(|| json!({}));
        let st_id = p
            .get("stId")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        let row = json!({
            "stId": st_id,
            "name": p.get("name").cloned().unwrap_or(Value::Null),
            "species": p.get("species").and_then(|s| s.get("name")).cloned().unwrap_or(Value::Null),
            "found_entities": ent.get("found").cloned().unwrap_or(Value::Null),
            "total_entities": ent.get("total").cloned().unwrap_or(Value::Null),
            "p_value": ent.get("pValue").cloned().unwrap_or(Value::Null),
            "fdr": ent.get("fdr").cloned().unwrap_or(Value::Null),
        });
        out.push(stamp_value(
            row,
            &st_id,
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?);
    }
    Ok(out)
}

fn read_tsv_path(path: &Path) -> Result<Vec<BTreeMap<String, String>>> {
    if !path.exists() {
        return Ok(Vec::new());
    }
    let txt = fs::read_to_string(path)?;
    Ok(parse_tsv_records(&txt))
}

pub async fn run_phase2_pathways_ppi(cache_dir: &Path, output_dir: &Path) -> Result<PathwaysSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let http = IngestHttp::new(150)?;
    let now = utc_now_iso();
    let ther_set: HashSet<&'static str> = therapeutic_symbols();

    let targets_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("1a_target_panel_standardized.json"),
    )?)?;
    let targets = targets_doc
        .get("targets")
        .and_then(|v| v.as_array())
        .context("1a targets missing")?;
    let symbols: Vec<String> = targets
        .iter()
        .filter_map(|t| t.get("symbol").and_then(|v| v.as_str()).map(str::to_string))
        .collect();
    let ther_syms: Vec<String> = symbols
        .iter()
        .filter(|s| ther_set.contains(s.as_str()))
        .cloned()
        .collect();

    let react_all_f = cache_dir.join("reactome_all17.json");
    let react_ther_f = cache_dir.join("reactome_ther12.json");
    if !react_all_f.exists() {
        let resp = http
            .post_text_cached(
                &react_all_f,
                "https://reactome.org/AnalysisService/identifiers/?interactors=false&pageSize=40&page=1",
                &symbols.join("\n"),
                "text/plain",
            )
            .await;
        let _ = resp;
    }
    if !react_ther_f.exists() {
        let _ = http
            .post_text_cached(
                &react_ther_f,
                "https://reactome.org/AnalysisService/identifiers/?interactors=false&pageSize=40&page=1",
                &ther_syms.join("\n"),
                "text/plain",
            )
            .await;
    }

    let str_map_f = cache_dir.join("string_map.tsv");
    let str_net_f = cache_dir.join("string_network.tsv");
    let str_ext_f = cache_dir.join("string_extended.tsv");
    let all_id_param = symbols.join("\r");
    let ther_id_param = ther_syms.join("\r");
    if !str_map_f.exists() {
        let url = build_url(
            "https://version-12-0.string-db.org/api/tsv/get_string_ids",
            &[("identifiers", &all_id_param), ("species", "9606")],
        )?;
        let _ = http.get_text_cached(&str_map_f, &url).await;
    }
    if !str_net_f.exists() {
        let url = build_url(
            "https://version-12-0.string-db.org/api/tsv/network",
            &[
                ("identifiers", &all_id_param),
                ("species", "9606"),
                ("required_score", "400"),
            ],
        )?;
        let _ = http.get_text_cached(&str_net_f, &url).await;
    }
    if !str_ext_f.exists() {
        let url = build_url(
            "https://version-12-0.string-db.org/api/tsv/network",
            &[
                ("identifiers", &ther_id_param),
                ("species", "9606"),
                ("required_score", "700"),
                ("add_nodes", "10"),
            ],
        )?;
        let _ = http.get_text_cached(&str_ext_f, &url).await;
    }

    let mut go_summary: Vec<Value> = Vec::new();
    let mut go_ids_all: BTreeSet<String> = BTreeSet::new();
    for t in targets {
        let sym = t.get("symbol").and_then(|v| v.as_str()).context("missing symbol")?;
        let acc = t
            .get("uniprot_accession")
            .and_then(|v| v.as_str())
            .context("missing uniprot_accession")?;
        let gf = cache_dir.join(format!("qgo_{sym}.json"));
        let gp = format!("UniProtKB:{acc}");
        let url = build_url(
            "https://www.ebi.ac.uk/QuickGO/services/annotation/search",
            &[
                ("geneProductId", &gp),
                ("taxonId", "9606"),
                ("evidenceCode", "ECO:0000269"),
                ("limit", "50"),
            ],
        )?;
        let payload = http
            .get_json_cached_allow_404(&gf, &url)
            .await?
            .unwrap_or_else(|| json!({}));
        let rows = payload
            .get("results")
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();

        let mut seen_order: Vec<String> = Vec::new();
        let mut seen_map: HashMap<String, Value> = HashMap::new();
        for r in rows {
            if let Some(gid) = r.get("goId").and_then(|v| v.as_str())
                && !seen_map.contains_key(gid)
            {
                seen_order.push(gid.to_string());
                seen_map.insert(
                    gid.to_string(),
                    json!({
                        "go_id": gid,
                        "aspect": r.get("goAspect").cloned().unwrap_or(Value::Null),
                        "qualifier": r.get("qualifier").cloned().unwrap_or(Value::Null),
                        "reference": r.get("reference").cloned().unwrap_or(Value::Null),
                        "eco_id": r.get("goEvidence").or_else(|| r.get("evidenceCode")).cloned().unwrap_or(Value::Null),
                    }),
                );
                go_ids_all.insert(gid.to_string());
            }
        }
        let go_annotations: Vec<Value> = seen_order
            .into_iter()
            .take(25)
            .filter_map(|id| seen_map.remove(&id))
            .collect();
        go_summary.push(json!({
            "symbol": sym,
            "uniprot_accession": acc,
            "experimental_go_term_count": seen_map.len() + go_annotations.len(),
            "go_annotations": go_annotations,
        }));
    }

    let mut go_names: HashMap<String, Value> = HashMap::new();
    let go_id_list: Vec<String> = go_ids_all.into_iter().collect();
    for (idx, chunk) in go_id_list.chunks(40).enumerate() {
        let i = idx * 40;
        let tf = cache_dir.join(format!("qgo_terms_{i}.json"));
        let url = format!(
            "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{}",
            chunk.join(",")
        );
        if let Some(td) = http.get_json_cached_allow_404(&tf, &url).await?
            && let Some(results) = td.get("results").and_then(|v| v.as_array())
        {
            for term in results {
                if let Some(id) = term.get("id").and_then(|v| v.as_str()) {
                    go_names.insert(id.to_string(), term.get("name").cloned().unwrap_or(Value::Null));
                }
            }
        }
    }

    let mut go_stamped = Vec::with_capacity(go_summary.len());
    for mut g in go_summary {
        let acc = g
            .get("uniprot_accession")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        if let Some(anns) = g.get_mut("go_annotations").and_then(|v| v.as_array_mut()) {
            for ann in anns {
                let gid = ann
                    .get("go_id")
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .to_string();
                if let Some(obj) = ann.as_object_mut() {
                    obj.insert(
                        "go_name".to_string(),
                        go_names.get(&gid).cloned().unwrap_or(Value::Null),
                    );
                }
            }
        }
        go_stamped.push(stamp_value(
            g,
            &format!("UniProtKB:{acc}"),
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?);
    }

    let reactome_all = parse_reactome(&react_all_f, &now)?;
    let reactome_ther = parse_reactome(&react_ther_f, &now)?;
    let react_all_len = reactome_all.len();
    let react_ther_len = reactome_ther.len();
    let go_len = go_stamped.len();

    write_pretty_json(
        &output_dir.join("2c_pathways_ppi_go.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "species_taxon_id": 9606,
            "reactome_all17_fdr05": reactome_all,
            "reactome_therapeutic12_fdr05": reactome_ther,
            "string_mapped_proteins": read_tsv_path(&str_map_f)?,
            "string_intrapanel_edges_ge400": read_tsv_path(&str_net_f)?,
            "string_therapeutic_extended_edges_ge700": read_tsv_path(&str_ext_f)?,
            "quickgo_experimental_annotations": go_stamped,
            "provenance": {
                "source_db": "Reactome+STRING_9606+QuickGO_ECO0000269",
                "source_id": "17-gene-panel-human",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "CC0/CC-BY-4.0",
            },
        }),
    )?;

    Ok(PathwaysSummary {
        quickgo_targets: go_len,
        reactome_all17: react_all_len,
        reactome_ther12: react_ther_len,
    })
}

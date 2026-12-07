use crate::http::{
    IngestHttp, load_config_json, run_uv_command, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, utc_now_iso};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::HashMap;
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct DecarbPairSpec {
    pub acid_id: String,
    pub neutral_id: String,
    pub description: String,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct LiteratureRouteNote {
    pub ref_id: String,
    pub note: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase3SynthesisConfig {
    pub schema_version: String,
    pub decarb_pairs: Vec<DecarbPairSpec>,
    pub precedent_named_ids: Vec<String>,
    pub literature_route_notes: HashMap<String, Vec<LiteratureRouteNote>>,
}

pub struct SynthesisSummary {
    pub decarb_conserved: usize,
    pub targets_evaluated: usize,
    pub targets_with_ord: usize,
    pub targets_with_patents: usize,
}

async fn fetch_patent_xrefs(http: &IngestHttp, cid: u64, cache_dir: &Path) -> Result<Vec<String>> {
    let out = cache_dir.join(format!("pc_patents_{cid}.json"));
    let url =
        format!("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/xrefs/PatentID/JSON");
    let Some(data) = http.get_json_cached_allow_404(&out, &url).await? else {
        return Ok(Vec::new());
    };
    if let Some(infos) = data
        .get("InformationList")
        .and_then(|il| il.get("Information"))
        .and_then(|v| v.as_array())
    {
        for info in infos {
            if let Some(pats) = info.get("PatentID").and_then(|v| v.as_array())
                && !pats.is_empty()
            {
                return Ok(pats
                    .iter()
                    .map(|p| match p {
                        Value::String(s) => s.clone(),
                        other => other.to_string(),
                    })
                    .collect());
            }
        }
    }
    Ok(Vec::new())
}

fn run_decarb_pair(
    repo_root: &Path,
    acid: &Value,
    neutral: &Value,
    pair: &DecarbPairSpec,
    cache_dir: &Path,
    config: &Phase3SynthesisConfig,
    now: &str,
) -> Result<Value> {
    let acid_id = acid["id"].as_str().unwrap_or("");
    let neut_id = neutral["id"].as_str().unwrap_or("");
    let pre_smi = acid["isomeric_smiles"]
        .as_str()
        .context("acid missing isomeric_smiles")?;
    let prod_smi = neutral["isomeric_smiles"]
        .as_str()
        .context("neutral missing isomeric_smiles")?;
    let out_json = cache_dir.join(format!("decarb_{acid_id}_{neut_id}.json"));
    let kernel_script = repo_root.join("kernels").join("phase3_rdkit_admet.py");
    run_uv_command(
        repo_root,
        &kernel_script,
        &[
            "decarb-check",
            "--precursor",
            pre_smi,
            "--product",
            prod_smi,
            "--output-json",
            &out_json.to_string_lossy(),
        ],
    )?;
    let check: Value = serde_json::from_str(&fs::read_to_string(&out_json)?)?;
    let conserved = check
        .get("conserved")
        .or_else(|| check.get("valid"))
        .and_then(|v| v.as_bool())
        == Some(true);
    let stereo_retained = check
        .get("stereocenters_retained")
        .and_then(|v| v.as_bool())
        .unwrap_or(true);
    if !conserved {
        bail!("Decarboxylation stoichiometry failed for {acid_id} -> {neut_id}: {check}");
    }
    let acid_cid = acid["pubchem_cid"].as_u64().unwrap_or(0);
    let neut_cid = neutral["pubchem_cid"].as_u64().unwrap_or(0);
    let src_id = format!("CID:{acid_cid}>>CID:{neut_cid}");
    let notes = config
        .literature_route_notes
        .get(acid_id)
        .cloned()
        .unwrap_or_default();

    let row = json!({
        "reaction_id": format!("decarb_{acid_id}_to_{neut_id}"),
        "description": pair.description,
        "precursor_id": acid_id,
        "precursor_smiles": pre_smi,
        "product_id": neut_id,
        "product_smiles": prod_smi,
        "byproduct_smiles": "O=C=O",
        "atom_conserved": conserved,
        "stoichiometry_audit": check,
        "stereogenesis_check_summary": [
            format!("conserved={conserved}"),
            format!("stereocenters_retained={stereo_retained}"),
        ],
        "literature_precedents": notes,
        "provenance": {
            "source_db": "RDKit_Reactions+PubMed",
            "source_id": src_id,
            "retrieved_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "upstream_license": "Apache-2.0+RDKit_BSD-3",
            "notes": pair.description,
        },
    });
    stamp_value(
        row,
        &src_id,
        Some("in_silico"),
        None,
        LICENSE_LANE_PERMISSIVE,
    )
}

pub async fn run_phase3_synthesis(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
    plugins_dir: &Path,
) -> Result<SynthesisSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Phase3SynthesisConfig =
        load_config_json(repo_root, "phase3_synthesis_config.json")?;
    let http = IngestHttp::new(150)?;
    let now = utc_now_iso();

    let lib_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("3a_compound_library.json"),
    )?)?;
    let series_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("3b_chembl_congeneric_series.json"),
    )?)?;
    let lib = lib_doc["compounds"]
        .as_array()
        .context("3a compounds missing")?;
    let mut by_id = HashMap::new();
    for c in lib {
        if let Some(id) = c["id"].as_str() {
            by_id.insert(id.to_string(), c.clone());
        }
    }
    let top_scaffolds = series_doc["top_cb2_selective_scaffolds"]
        .as_array()
        .cloned()
        .unwrap_or_default();
    let mut top_series_by_id = HashMap::new();
    if let Some(arr) = series_doc["top_50_cb2_selective_compounds"].as_array() {
        for s in arr {
            if let Some(mcid) = s["molecule_chembl_id"].as_str() {
                top_series_by_id.insert(mcid.to_string(), s.clone());
            }
        }
    }

    let mut decarb_rows = Vec::with_capacity(config.decarb_pairs.len());
    for pair in &config.decarb_pairs {
        let acid = by_id
            .get(&pair.acid_id)
            .with_context(|| format!("missing acid {}", pair.acid_id))?;
        let neut = by_id
            .get(&pair.neutral_id)
            .with_context(|| format!("missing neutral {}", pair.neutral_id))?;
        decarb_rows.push(run_decarb_pair(
            repo_root, acid, neut, pair, cache_dir, &config, &now,
        )?);
    }

    let mut steps_payload = Vec::new();
    for cid in &config.precedent_named_ids {
        if let Some(comp) = by_id.get(cid) {
            steps_payload.push(json!({
                "proposal_id": cid,
                "step_id": cid,
                "title": comp["name"],
                "product": comp["isomeric_smiles"],
                "api": "all",
                "include_patents": true,
                "max_patents": 5,
                "limit": 10,
            }));
        }
    }
    for sc in top_scaffolds.iter().take(3) {
        if let Some(ex_id) = sc["exemplar_chembl_id"].as_str()
            && let Some(ex_obj) = top_series_by_id.get(ex_id)
            && let Some(ex_smi) = ex_obj["isomeric_smiles"].as_str()
        {
            steps_payload.push(json!({
                "proposal_id": ex_id,
                "step_id": ex_id,
                "title": format!("ChEMBL CB2 scaffold exemplar {ex_id}"),
                "product": ex_smi,
                "api": "all",
                "include_patents": true,
                "max_patents": 5,
                "limit": 10,
            }));
        }
    }

    let batch_in = cache_dir.join("3d_precedent_batch.json");
    let batch_out = cache_dir.join("3d_precedent_out.json");
    let batch_md = cache_dir.join("3d_precedent_out.md");
    write_pretty_json(&batch_in, &json!({ "steps": steps_payload }))?;
    if !batch_out.exists() {
        let doc2mol_dir = plugins_dir
            .join("chemistry")
            .join("skills")
            .join("cheminformatics_doc2mol");
        let prec_script = doc2mol_dir.join("scripts").join("precedent_lookup.py");
        if prec_script.exists() {
            let _ = run_uv_command(
                &doc2mol_dir,
                Path::new("scripts/precedent_lookup.py"),
                &[
                    "--batch-json",
                    &batch_in.to_string_lossy(),
                    "--api",
                    "all",
                    "--output-json",
                    &batch_out.to_string_lossy(),
                    "--output-markdown",
                    &batch_md.to_string_lossy(),
                ],
            );
        }
    }
    let precedent_raw: Value = if batch_out.exists() {
        serde_json::from_str(&fs::read_to_string(&batch_out)?)?
    } else {
        json!({ "steps": [] })
    };
    let raw_steps = if let Some(arr) = precedent_raw.get("steps").and_then(|v| v.as_array()) {
        arr.clone()
    } else if let Some(arr) = precedent_raw.as_array() {
        arr.clone()
    } else {
        Vec::new()
    };
    let mut prec_by_step = HashMap::new();
    for s in raw_steps {
        if let Some(sid) = s
            .get("step_id")
            .or_else(|| s.get("proposal_id"))
            .and_then(|v| v.as_str())
        {
            prec_by_step.insert(sid.to_string(), s);
        }
    }

    let mut patents_by_cid = HashMap::new();
    for cid in &config.precedent_named_ids {
        if let Some(comp) = by_id.get(cid)
            && let Some(pcid) = comp["pubchem_cid"].as_u64()
        {
            patents_by_cid.insert(pcid, fetch_patent_xrefs(&http, pcid, cache_dir).await?);
        }
    }

    let mut target_rows = Vec::with_capacity(steps_payload.len());
    for step in &steps_payload {
        let sid = step["step_id"].as_str().unwrap_or("");
        let res = prec_by_step.get(sid).cloned().unwrap_or_else(|| json!({}));
        let all_precs = res
            .get("precedents")
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        let ord_hits: Vec<Value> = all_precs
            .iter()
            .filter(|p| {
                p.is_object()
                    && p.get("source")
                        .and_then(|v| v.as_str())
                        .map(|s| s.starts_with("ORD"))
                        .unwrap_or(false)
            })
            .cloned()
            .collect();
        let patent_hits: Vec<Value> = all_precs
            .iter()
            .filter(|p| {
                p.is_object()
                    && p.get("source")
                        .and_then(|v| v.as_str())
                        .map(|s| s.contains("Patent"))
                        .unwrap_or(false)
            })
            .cloned()
            .collect();

        let (xref_pats, src_id) = if let Some(comp) = by_id.get(sid) {
            let pcid = comp["pubchem_cid"].as_u64().unwrap_or(0);
            let ch_id = comp["chembl_id"].as_str().unwrap_or("");
            (
                patents_by_cid.get(&pcid).cloned().unwrap_or_default(),
                format!("CID:{pcid}|{ch_id}"),
            )
        } else {
            (Vec::new(), sid.to_string())
        };
        let lit_notes = config
            .literature_route_notes
            .get(sid)
            .cloned()
            .unwrap_or_default();
        let ord_sample: Vec<Value> = ord_hits
            .iter()
            .take(5)
            .map(|h| {
                json!({
                    "reaction_id": h.get("reaction_id").cloned().unwrap_or(Value::Null),
                    "citation": h.get("citation").cloned().unwrap_or(Value::Null),
                    "yield_percent": h.get("yield_percent").cloned().unwrap_or(Value::Null),
                    "similarity_score": h.get("similarity_score").cloned().unwrap_or(Value::Null),
                })
            })
            .collect();
        let pat_sample: Vec<Value> = patent_hits
            .iter()
            .take(5)
            .map(|p| {
                json!({
                    "citation": p.get("citation").cloned().unwrap_or(Value::Null),
                    "title": p.get("title").cloned().unwrap_or(Value::Null),
                    "url": p.get("url").cloned().unwrap_or(Value::Null),
                    "similarity_score": p.get("similarity_score").cloned().unwrap_or(Value::Null),
                })
            })
            .collect();
        let warnings: Vec<String> = res
            .get("errors")
            .and_then(|v| v.as_array())
            .map(|arr| {
                arr.iter()
                    .take(3)
                    .map(|e| e.to_string().chars().take(180).collect())
                    .collect()
            })
            .unwrap_or_default();

        let row = stamp_value(
            json!({
                "target_id": sid,
                "title": step["title"],
                "product_smiles": step["product"],
                "ord_hit_count": ord_hits.len(),
                "ord_citations_sample": ord_sample,
                "google_patents_hit_count": patent_hits.len(),
                "google_patents_sample": pat_sample,
                "condition_cluster_count": res.get("clusters").and_then(|v| v.as_array()).map(Vec::len).unwrap_or(0),
                "pubchem_patent_xref_count": xref_pats.len(),
                "pubchem_patent_xref_sample": xref_pats.iter().take(8).cloned().collect::<Vec<_>>(),
                "literature_precedents": lit_notes,
                "lookup_warnings": warnings,
                "provenance": {
                    "source_db": "ORD_v2+GooglePatents+PubChem+PubMed",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "ORD_CC-BY-SA-4.0+PubChem_PublicDomain",
                    "notes": format!(
                        "ORD hits={}, Google Patents hits={}, PubChem PatentID xrefs={}",
                        ord_hits.len(),
                        patent_hits.len(),
                        xref_pats.len()
                    ),
                },
            }),
            &src_id,
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        target_rows.push(row);
    }

    let decarb_conserved = decarb_rows
        .iter()
        .filter(|r| r["atom_conserved"].as_bool() == Some(true))
        .count();
    let targets_with_ord = target_rows
        .iter()
        .filter(|r| r["ord_hit_count"].as_u64().unwrap_or(0) > 0)
        .count();
    let targets_with_patents = target_rows
        .iter()
        .filter(|r| {
            r["pubchem_patent_xref_count"].as_u64().unwrap_or(0) > 0
                || r["google_patents_hit_count"].as_u64().unwrap_or(0) > 0
        })
        .count();

    let summary_obj = json!({
        "decarboxylation_routes_conserved": decarb_conserved,
        "targets_evaluated": target_rows.len(),
        "targets_with_ord_hits": targets_with_ord,
        "targets_with_patent_xrefs_or_hits": targets_with_patents,
    });
    write_pretty_json(
        &output_dir.join("3d_synthesis_precedents.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "decarboxylation_routes": decarb_rows,
            "synthesis_precedents": target_rows,
            "summary": summary_obj,
        }),
    )?;

    Ok(SynthesisSummary {
        decarb_conserved,
        targets_evaluated: target_rows.len(),
        targets_with_ord,
        targets_with_patents,
    })
}

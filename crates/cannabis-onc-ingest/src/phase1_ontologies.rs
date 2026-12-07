use crate::http::{
    IngestHttp, build_url, load_config_json, run_bounded_concurrent, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{CORE_PANEL_WITH_CATEGORIES, LICENSE_LANE_PERMISSIVE, utc_now_iso};
use serde::Deserialize;
use serde_json::{Value, json};
use std::path::Path;
use std::sync::Arc;

#[derive(Debug, Clone, Deserialize)]
pub struct TumorPanelEntry {
    pub name: String,
    pub compartment: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct TissuePanelEntry {
    pub name: String,
    pub ontology: String,
    pub category: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase1OntologiesConfig {
    pub schema_version: String,
    pub tumor_panel: Vec<TumorPanelEntry>,
    pub tissue_panel: Vec<TissuePanelEntry>,
}

pub struct OntologiesSummary {
    pub targets: usize,
    pub tumors: usize,
    pub tissues_and_cells: usize,
}

pub fn select_mane_or_canonical_transcript(tx_json: &Value) -> (Option<String>, Option<String>, Option<String>) {
    let txs = tx_json
        .get("Transcript")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    let mut chosen: Option<&Value> = None;
    let mut mane_refseq: Option<String> = None;
    for tx in &txs {
        if let Some(mane_arr) = tx.get("MANE").and_then(|v| v.as_array()) {
            for m in mane_arr {
                if m.get("type").and_then(|v| v.as_str()) == Some("MANE_Select") {
                    chosen = Some(tx);
                    mane_refseq = m
                        .get("refseq_match")
                        .and_then(|v| v.as_str())
                        .map(str::to_string);
                    break;
                }
            }
            if chosen.is_some() {
                break;
            }
        }
    }
    if chosen.is_none() {
        chosen = txs
            .iter()
            .find(|t| t.get("is_canonical").and_then(|v| v.as_i64()) == Some(1))
            .or_else(|| txs.first());
    }
    let mane_tx = chosen
        .and_then(|t| t.get("id"))
        .and_then(|v| v.as_str())
        .map(str::to_string);
    let ensp_id = chosen
        .and_then(|t| t.get("Translation"))
        .and_then(|tr| tr.get("id"))
        .and_then(|v| v.as_str())
        .map(str::to_string);
    (mane_tx, mane_refseq, ensp_id)
}

pub fn pick_primary_uniprot_entry<'a>(up_json: &'a Value, sym: &str) -> Result<&'a Value> {
    let results = up_json
        .get("results")
        .and_then(|v| v.as_array())
        .context("UniProt payload missing results array")?;
    if results.is_empty() {
        bail!("UniProt returned empty results for {sym}");
    }
    let sym_upper = sym.to_uppercase();
    for entry in results {
        if let Some(genes) = entry.get("genes").and_then(|v| v.as_array()) {
            let matched = genes.iter().any(|g| {
                g.get("geneName")
                    .and_then(|gn| gn.get("value"))
                    .and_then(|v| v.as_str())
                    .map(|s| s.to_uppercase() == sym_upper)
                    .unwrap_or(false)
            });
            if matched {
                return Ok(entry);
            }
        }
    }
    Ok(&results[0])
}

pub fn pick_best_ols_term(data: &Value, query_name: &str, preferred_prefix: &str) -> Option<Value> {
    let terms = data
        .get("terms")
        .and_then(|v| v.as_array())
        .or_else(|| {
            data.get("response")
                .and_then(|r| r.get("docs"))
                .and_then(|v| v.as_array())
        })?;
    if terms.is_empty() {
        return None;
    }
    let lower = query_name.to_lowercase();
    for term in terms {
        let label = term.get("label").and_then(|v| v.as_str()).unwrap_or("");
        let obo = term.get("obo_id").and_then(|v| v.as_str()).unwrap_or("");
        if label.to_lowercase() == lower && obo.starts_with(preferred_prefix) {
            return Some(term.clone());
        }
    }
    for term in terms {
        let label = term.get("label").and_then(|v| v.as_str()).unwrap_or("");
        if label.to_lowercase() == lower {
            return Some(term.clone());
        }
    }
    for term in terms {
        let obo = term
            .get("obo_id")
            .or_else(|| term.get("short_form"))
            .and_then(|v| v.as_str())
            .unwrap_or("");
        if obo.starts_with(preferred_prefix) {
            return Some(term.clone());
        }
    }
    Some(terms[0].clone())
}

fn is_standard_chromosome(seq_region_name: Option<&str>) -> bool {
    let Some(name) = seq_region_name else {
        return false;
    };
    matches!(name, "X" | "Y" | "MT")
        || name
            .parse::<u8>()
            .map(|n| (1..=22).contains(&n))
            .unwrap_or(false)
}

async fn resolve_ensembl_gene(http: &IngestHttp, cache_dir: &Path, sym: &str) -> Result<Value> {
    let cache_path = cache_dir.join(format!("ens_{sym}.json"));
    if cache_path.exists() {
        let txt = std::fs::read_to_string(&cache_path)?;
        return Ok(serde_json::from_str(&txt)?);
    }
    let xref_url = format!(
        "https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{sym}?content-type=application/json"
    );
    let xref_txt = http.get_text(&xref_url).await?;
    let xref_vals: Vec<Value> = serde_json::from_str(&xref_txt)?;
    let ens_id = xref_vals
        .iter()
        .find_map(|v| {
            let id = v.get("id").and_then(|s| s.as_str())?;
            if id.starts_with("ENSG") {
                Some(id.to_string())
            } else {
                None
            }
        })
        .with_context(|| format!("Ensembl xrefs returned no ENSG ID for {sym}"))?;
    let lookup_url =
        format!("https://rest.ensembl.org/lookup/id/{ens_id}?content-type=application/json");
    http.get_json_cached(&cache_path, &lookup_url).await
}

async fn fetch_ols_cached(
    http: &IngestHttp,
    cache_path: &Path,
    query: &str,
    ontology: &str,
    exact: bool,
) -> Result<Value> {
    if cache_path.exists() {
        let txt = std::fs::read_to_string(cache_path)?;
        return Ok(serde_json::from_str(&txt)?);
    }
    let mut params = vec![
        ("q", query),
        ("ontology", ontology),
        ("rows", "5"),
    ];
    if exact {
        params.push(("exact", "true"));
    }
    let url = build_url("https://www.ebi.ac.uk/ols4/api/search", &params)?;
    let raw_txt = http.get_text(&url).await?;
    let raw: Value = serde_json::from_str(&raw_txt)?;
    let docs = raw
        .get("response")
        .and_then(|r| r.get("docs"))
        .cloned()
        .unwrap_or_else(|| json!([]));
    let normalized = json!({ "terms": docs, "raw": raw });
    write_pretty_json(cache_path, &normalized)?;
    Ok(normalized)
}

pub async fn run_phase1_ontologies(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<OntologiesSummary> {
    std::fs::create_dir_all(cache_dir)?;
    std::fs::create_dir_all(output_dir)?;
    let config: Phase1OntologiesConfig = load_config_json(repo_root, "phase1_ontologies.json")?;
    let http = Arc::new(IngestHttp::new(80)?);
    let now = utc_now_iso();
    let cache_buf = cache_dir.to_path_buf();

    let targets_out = run_bounded_concurrent(
        CORE_PANEL_WITH_CATEGORIES.to_vec(),
        4,
        |(sym, category, desc)| {
            let http_c = Arc::clone(&http);
            let cdir = cache_buf.clone();
            let now_c = now.clone();
            async move {
                let mut ed = resolve_ensembl_gene(&http_c, &cdir, sym).await?;
                let mut ens_id = ed
                    .get("id")
                    .and_then(|v| v.as_str())
                    .map(str::to_string);
                if ens_id.is_none()
                    && let Some(matches) = ed.get("matches").and_then(|v| v.as_array())
                {
                    for m in matches {
                        let id_ok = m
                            .get("id")
                            .and_then(|v| v.as_str())
                            .map(|s| s.starts_with("ENSG"))
                            .unwrap_or(false);
                        let chr_ok = is_standard_chromosome(
                            m.get("seq_region_name").and_then(|v| v.as_str()),
                        );
                        if id_ok && chr_ok {
                            ens_id = m.get("id").and_then(|v| v.as_str()).map(str::to_string);
                            ed = m.clone();
                            break;
                        }
                    }
                }
                let ens_id = ens_id.with_context(|| format!("missing Ensembl gene ID for {sym}"))?;

                let tx_path = cdir.join(format!("tx_{sym}.json"));
                let tx_url = format!(
                    "https://rest.ensembl.org/lookup/id/{ens_id}?expand=1;mane=1;content-type=application/json"
                );
                let td = http_c.get_json_cached(&tx_path, &tx_url).await?;
                let (mane_tx, mane_refseq, ensp_id) = select_mane_or_canonical_transcript(&td);

                let up_path = cdir.join(format!("up_{sym}.json"));
                let up_query = format!("gene_exact:{sym} AND organism_id:9606 AND reviewed:true");
                let up_url = build_url(
                    "https://rest.uniprot.org/uniprotkb/search",
                    &[("query", &up_query), ("format", "json"), ("size", "5")],
                )?;
                let ud = http_c.get_json_cached(&up_path, &up_url).await?;
                let r0 = pick_primary_uniprot_entry(&ud, sym)?;
                let uniprot_acc = r0
                    .get("primaryAccession")
                    .and_then(|v| v.as_str())
                    .context("missing primaryAccession in UniProt entry")?;
                let hgnc_id = r0
                    .get("uniProtKBCrossReferences")
                    .and_then(|v| v.as_array())
                    .and_then(|arr| {
                        arr.iter().find_map(|x| {
                            if x.get("database").and_then(|d| d.as_str()) == Some("HGNC") {
                                x.get("id").and_then(|i| i.as_str()).map(str::to_string)
                            } else {
                                None
                            }
                        })
                    });
                let source_id = format!("{ens_id}|{uniprot_acc}");
                let row = json!({
                    "symbol": sym,
                    "panel_category": category,
                    "panel_description": desc,
                    "hgnc_id": hgnc_id,
                    "ensembl_gene_id": ens_id,
                    "mane_or_canonical_transcript": mane_tx,
                    "mane_refseq_match": mane_refseq,
                    "ensembl_protein_id": ensp_id,
                    "chromosome": ed.get("seq_region_name").cloned().unwrap_or(Value::Null),
                    "grch38_start": ed.get("start").cloned().unwrap_or(Value::Null),
                    "grch38_end": ed.get("end").cloned().unwrap_or(Value::Null),
                    "strand": ed.get("strand").cloned().unwrap_or(Value::Null),
                    "biotype": ed.get("biotype").cloned().unwrap_or(Value::Null),
                    "ensembl_description": ed.get("description").cloned().unwrap_or(Value::Null),
                    "uniprot_accession": uniprot_acc,
                    "uniprot_entry_name": r0.get("uniProtkbId").cloned().unwrap_or(Value::Null),
                    "uniprot_protein_name": r0.get("proteinDescription")
                        .and_then(|pd| pd.get("recommendedName"))
                        .and_then(|rn| rn.get("fullName"))
                        .and_then(|fnm| fnm.get("value"))
                        .cloned()
                        .unwrap_or(Value::Null),
                    "protein_length_aa": r0.get("sequence")
                        .and_then(|seq| seq.get("length"))
                        .cloned()
                        .unwrap_or(Value::Null),
                    "provenance": {
                        "source_db": "Ensembl_GRCh38+UniProtKB_SwissProt",
                        "source_id": source_id,
                        "retrieved_utc": now_c,
                        "license_lane": LICENSE_LANE_PERMISSIVE,
                        "upstream_license": "Apache-2.0/CC-BY-4.0",
                    },
                });
                stamp_value(row, &source_id, Some("in_silico"), None, LICENSE_LANE_PERMISSIVE)
            }
        },
    )
    .await?;

    let tumors_out = run_bounded_concurrent(config.tumor_panel, 4, |tumor| {
        let http_c = Arc::clone(&http);
        let cdir = cache_buf.clone();
        let now_c = now.clone();
        async move {
            let slug = tumor.name.replace([' ', '-'], "_");
            let exact_m = cdir.join(format!("mondo_{slug}_exact.json"));
            let m_path = if exact_m.exists() {
                exact_m
            } else {
                cdir.join(format!("mondo_{slug}.json"))
            };
            let m_data = fetch_ols_cached(
                &http_c,
                &m_path,
                &tumor.name,
                "mondo",
                tumor.name == "astrocytoma",
            )
            .await?;

            let exact_e = cdir.join(format!("efo_{slug}_exact.json"));
            let e_path = if exact_e.exists() {
                exact_e
            } else {
                cdir.join(format!("efo_{slug}.json"))
            };
            let e_data = fetch_ols_cached(
                &http_c,
                &e_path,
                &tumor.name,
                "efo",
                tumor.name == "astrocytoma",
            )
            .await?;

            let m = pick_best_ols_term(&m_data, &tumor.name, "MONDO")
                .with_context(|| format!("no MONDO OLS term for {}", tumor.name))?;
            let e = pick_best_ols_term(&e_data, &tumor.name, "EFO");
            let mondo_id = m
                .get("obo_id")
                .and_then(|v| v.as_str())
                .with_context(|| format!("MONDO term missing obo_id for {}", tumor.name))?
                .to_string();
            let mondo_label = m
                .get("label")
                .and_then(|v| v.as_str())
                .unwrap_or(&tumor.name)
                .to_string();
            let efo_id = if tumor.name == "clear cell renal cell carcinoma" {
                mondo_id.clone()
            } else {
                e.as_ref()
                    .and_then(|et| et.get("obo_id").or_else(|| et.get("short_form")))
                    .and_then(|v| v.as_str())
                    .map(str::to_string)
                    .unwrap_or_else(|| mondo_id.clone())
            };
            let efo_label = if tumor.name == "clear cell renal cell carcinoma" {
                mondo_label.clone()
            } else {
                e.as_ref()
                    .and_then(|et| et.get("label"))
                    .and_then(|v| v.as_str())
                    .map(str::to_string)
                    .unwrap_or_else(|| mondo_label.clone())
            };
            let source_id = format!("{mondo_id}|{efo_id}");
            let row = json!({
                "query_term": tumor.name,
                "compartment": tumor.compartment,
                "mondo_id": mondo_id,
                "mondo_label": mondo_label,
                "efo_id": efo_id,
                "efo_label": efo_label,
                "opentargets_disease_id": mondo_id.replace(':', "_"),
                "provenance": {
                    "source_db": "EMBL-EBI_OLS4",
                    "source_id": source_id,
                    "retrieved_utc": now_c,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "CC-BY-4.0",
                },
            });
            stamp_value(row, &source_id, Some("in_silico"), None, LICENSE_LANE_PERMISSIVE)
        }
    })
    .await?;

    let tissues_out = run_bounded_concurrent(config.tissue_panel, 4, |tissue| {
        let http_c = Arc::clone(&http);
        let cdir = cache_buf.clone();
        let now_c = now.clone();
        async move {
            let slug = tissue.name.replace(' ', "_");
            let tf_path = cdir.join(format!("{}_{}.json", tissue.ontology, slug));
            let t_data =
                fetch_ols_cached(&http_c, &tf_path, &tissue.name, &tissue.ontology, false).await?;
            let prefix = tissue.ontology.to_uppercase();
            let best = pick_best_ols_term(&t_data, &tissue.name, &prefix)
                .with_context(|| format!("no OLS term for {} ({})", tissue.name, prefix))?;
            let obo_id = best
                .get("obo_id")
                .and_then(|v| v.as_str())
                .with_context(|| format!("OLS term missing obo_id for {}", tissue.name))?
                .to_string();
            let row = json!({
                "query_term": tissue.name,
                "ontology": prefix,
                "compartment": tissue.category,
                "obo_id": obo_id,
                "label": best.get("label").cloned().unwrap_or(Value::Null),
                "iri": best.get("iri").cloned().unwrap_or(Value::Null),
                "provenance": {
                    "source_db": "EMBL-EBI_OLS4",
                    "source_id": obo_id,
                    "retrieved_utc": now_c,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "CC-BY-3.0/CC-BY-4.0",
                },
            });
            stamp_value(row, &obo_id, Some("in_silico"), None, LICENSE_LANE_PERMISSIVE)
        }
    })
    .await?;

    write_pretty_json(
        &output_dir.join("1a_target_panel_standardized.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "species": "Homo sapiens (GRCh38)",
            "note_panel_count": "17 standardized human genes (10 receptors/channels, 2 endocannabinoid hydrolases, 2 ABC efflux transporters, 3 CYP450 enzymes)",
            "targets": targets_out,
        }),
    )?;
    write_pretty_json(
        &output_dir.join("1a_tumor_tissue_ontologies.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "attribution": "EMBL-EBI OLS4; Uberon (https://purl.obolibrary.org/obo/uberon.owl, Mungall et al. Genome Biology 2012, CC BY 3.0); CL (CC BY 4.0); MONDO (CC BY 4.0); EFO (Apache-2.0).",
            "tumors": tumors_out,
            "tissues_and_cells": tissues_out,
        }),
    )?;

    Ok(OntologiesSummary {
        targets: targets_out.len(),
        tumors: tumors_out.len(),
        tissues_and_cells: tissues_out.len(),
    })
}

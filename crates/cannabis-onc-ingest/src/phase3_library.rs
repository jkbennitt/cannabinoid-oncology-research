use crate::http::{
    IngestHttp, build_url, load_config_json, run_bounded_concurrent, run_uv_command, stamp_value,
    write_pretty_json,
};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, py_round, utc_now_iso};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::Arc;

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct CompoundSpec {
    pub id: String,
    pub name: String,
    pub tier: String,
    pub pubchem_cid: u64,
    pub chembl_id: String,
    pub alternate_chembl_ids: Vec<String>,
    pub stereochemistry_note: String,
    pub acid_neutral_pair: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Phase3CompoundLibraryConfig {
    pub schema_version: String,
    pub compounds: Vec<CompoundSpec>,
    pub pocket_targets: Vec<String>,
    pub co2_exact_mass: f64,
}

pub struct LibraryBuildSummary {
    pub compound_count: usize,
    pub target_count: usize,
    pub controls_passed: bool,
}

pub fn verify_stereochemical_controls(
    by_id: &HashMap<String, Value>,
    enantiomer_canon: &Value,
    co2_exact_mass: f64,
) -> Result<Value> {
    let d9 = by_id.get("d9_thc").context("d9_thc missing from library")?;
    let d8 = by_id.get("d8_thc").context("d8_thc missing from library")?;

    if d9.get("molecular_formula") != d8.get("molecular_formula") {
        bail!("Δ9-THC and Δ8-THC must share molecular formula");
    }
    if d9.get("inchikey") == d8.get("inchikey")
        || d9.get("isomeric_smiles") == d8.get("isomeric_smiles")
    {
        bail!("Δ9-THC and Δ8-THC failed isomer separation control");
    }
    if d9.get("inchikey_connectivity") != enantiomer_canon.get("inchikey_connectivity") {
        bail!("(-)-trans-Δ9-THC vs (+)-trans-Δ9-THC connectivity mismatch");
    }
    if d9.get("inchikey_stereo") == enantiomer_canon.get("inchikey_stereo") {
        bail!("(-)-trans-Δ9-THC vs (+)-trans-Δ9-THC failed chiral stereo block separation");
    }

    let mut acid_deltas = serde_json::Map::new();
    acid_deltas.insert("passed".to_string(), Value::Bool(true));
    for (acid_id, neutral_id) in [("thca_a", "d9_thc"), ("cbda", "cbd"), ("cbga", "cbg")] {
        let acid = by_id
            .get(acid_id)
            .with_context(|| format!("missing acid {acid_id}"))?;
        let neutral = by_id
            .get(neutral_id)
            .with_context(|| format!("missing neutral {neutral_id}"))?;
        if acid.get("inchikey") == neutral.get("inchikey") {
            bail!("Acid {acid_id} and neutral {neutral_id} must have distinct InChIKeys");
        }
        let acid_mass = acid
            .get("exact_monoisotopic_mass")
            .and_then(|v| v.as_f64())
            .with_context(|| format!("missing mass on {acid_id}"))?;
        let neut_mass = neutral
            .get("exact_monoisotopic_mass")
            .and_then(|v| v.as_f64())
            .with_context(|| format!("missing mass on {neutral_id}"))?;
        let delta = py_round(acid_mass - neut_mass, 6);
        if (delta - co2_exact_mass).abs() > 1e-4 {
            bail!(
                "Unexpected decarboxylation mass delta for {acid_id} -> {neutral_id}: {delta}"
            );
        }
        acid_deltas.insert(format!("{acid_id}_minus_{neutral_id}"), json!(delta));
    }

    Ok(json!({
        "delta9_vs_delta8_distinct_inchikey": {
            "passed": true,
            "d9_inchikey": d9.get("inchikey").cloned().unwrap_or(Value::Null),
            "d8_inchikey": d8.get("inchikey").cloned().unwrap_or(Value::Null),
        },
        "enantiomer_stereo_block_distinct": {
            "passed": true,
            "natural_minus_d9_thc": d9.get("inchikey").cloned().unwrap_or(Value::Null),
            "synthetic_plus_d9_thc": enantiomer_canon.get("inchikey").cloned().unwrap_or(Value::Null),
        },
        "acid_neutral_decarboxylation_deltas_da": Value::Object(acid_deltas),
    }))
}

async fn fetch_pubchem_props(
    http: &IngestHttp,
    cid: u64,
    cache_dir: &Path,
) -> Result<Value> {
    let out = cache_dir.join(format!("pc_struct_cid_{cid}.json"));
    let url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/SMILES,ConnectivitySMILES,InChI,InChIKey/JSON"
    );
    let data = http.get_json_cached(&out, &url).await?;
    let props = data
        .get("PropertyTable")
        .and_then(|pt| pt.get("Properties"))
        .and_then(|v| v.as_array())
        .and_then(|arr| arr.first())
        .cloned()
        .with_context(|| format!("PubChem CID {cid} returned empty properties"))?;
    Ok(props)
}

async fn fetch_chembl_mol(
    http: &IngestHttp,
    chembl_id: &str,
    cache_dir: &Path,
) -> Result<Value> {
    let out = cache_dir.join(format!("ch_mol_{chembl_id}.json"));
    let url = format!("https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json");
    http.get_json_cached(&out, &url).await
}

async fn fetch_chembl_target(
    http: &IngestHttp,
    sym: &str,
    acc: &str,
    cache_dir: &Path,
) -> Result<Value> {
    let out = cache_dir.join(format!("ch_target_{sym}.json"));
    let filter_param = format!("target_components__accession={acc}");
    let url = build_url(
        "https://www.ebi.ac.uk/chembl/api/data/target.json",
        &[("target_components__accession", acc), ("limit", "10")],
    )?;
    let _ = filter_param;
    let payload = http.get_json_cached(&out, &url).await?;
    let targets = payload
        .get("targets")
        .and_then(|v| v.as_array())
        .cloned()
        .unwrap_or_default();
    targets
        .into_iter()
        .find(|t| {
            t.get("organism").and_then(|v| v.as_str()) == Some("Homo sapiens")
                && t.get("target_type").and_then(|v| v.as_str()) == Some("SINGLE PROTEIN")
        })
        .with_context(|| format!("No human SINGLE PROTEIN ChEMBL target found for {sym} ({acc})"))
}

async fn fetch_pdb_and_interpro(
    http: &IngestHttp,
    sym: &str,
    acc: &str,
    cache_dir: &Path,
) -> Result<(Vec<Value>, usize, Vec<Value>)> {
    let search_out = cache_dir.join(format!("pdb_search_{sym}.json"));
    let search_data = if search_out.exists() {
        serde_json::from_str(&fs::read_to_string(&search_out)?)?
    } else {
        let query_obj = json!({
            "query": {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match",
                    "value": acc,
                },
            },
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": 50}},
        });
        http.post_json_cached(
            &search_out,
            "https://search.rcsb.org/rcsbsearch/v2/query",
            &query_obj,
        )
        .await?
    };

    let total_count = search_data
        .get("total_count")
        .and_then(|v| v.as_u64())
        .unwrap_or(0) as usize;
    let ids: Vec<String> = search_data
        .get("result_set")
        .and_then(|v| v.as_array())
        .map(|arr| {
            arr.iter()
                .filter_map(|r| r.get("identifier").and_then(|v| v.as_str()).map(str::to_string))
                .collect()
        })
        .unwrap_or_default();

    let mut pdb_entries = Vec::new();
    if !ids.is_empty() {
        let meta_out = cache_dir.join(format!("pdb_meta_{sym}.json"));
        let sample_ids: Vec<&str> = ids.iter().take(25).map(String::as_str).collect();
        let gql = format!(
            "{{ entries(entry_ids: {}) {{ rcsb_id struct {{ title }} exptl {{ method }} rcsb_entry_info {{ resolution_combined }} nonpolymer_entities {{ nonpolymer_comp {{ chem_comp {{ id name }} }} }} }} }}",
            serde_json::to_string(&sample_ids)?
        );
        let meta_data = http
            .post_json_cached(
                &meta_out,
                "https://data.rcsb.org/graphql",
                &json!({"query": gql}),
            )
            .await?;
        let entries = meta_data
            .get("data")
            .and_then(|d| d.get("entries"))
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        for entry in entries {
            let mut ligands = Vec::new();
            if let Some(np_arr) = entry.get("nonpolymer_entities").and_then(|v| v.as_array()) {
                for np_ent in np_arr {
                    if let Some(comp) = np_ent
                        .get("nonpolymer_comp")
                        .and_then(|nc| nc.get("chem_comp"))
                        && let Some(cid) = comp.get("id").and_then(|v| v.as_str())
                    {
                        ligands.push(json!({
                            "comp_id": cid,
                            "name": comp.get("name").cloned().unwrap_or(Value::Null),
                        }));
                    }
                }
            }
            let method = entry
                .get("exptl")
                .and_then(|v| v.as_array())
                .map(|arr| {
                    arr.iter()
                        .filter_map(|m| m.get("method").and_then(|v| v.as_str()))
                        .collect::<Vec<_>>()
                        .join(", ")
                })
                .unwrap_or_default();
            let res_ang = entry
                .get("rcsb_entry_info")
                .and_then(|r| r.get("resolution_combined"))
                .and_then(|v| v.as_array())
                .and_then(|arr| arr.first())
                .cloned()
                .unwrap_or(Value::Null);
            pdb_entries.push(json!({
                "pdb_id": entry.get("rcsb_id").cloned().unwrap_or(Value::Null),
                "title": entry.get("struct").and_then(|s| s.get("title")).cloned().unwrap_or(Value::Null),
                "method": method,
                "resolution_angstrom": res_ang,
                "nonpolymer_ligands": ligands,
            }));
        }
    }

    let ipr_out = cache_dir.join(format!("interpro_{sym}.jsonl"));
    if !ipr_out.exists() {
        let mut lines = Vec::new();
        let mut next_url = Some(format!(
            "https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/{acc}/?page_size=50"
        ));
        while let Some(url) = next_url {
            let txt = http.get_text(&url).await?;
            let page: Value = serde_json::from_str(&txt)?;
            if let Some(results) = page.get("results").and_then(|v| v.as_array()) {
                for item in results {
                    lines.push(serde_json::to_string(item)?);
                }
            }
            next_url = page
                .get("next")
                .and_then(|v| v.as_str())
                .map(str::to_string);
        }
        fs::write(&ipr_out, format!("{}\n", lines.join("\n")))?;
    }

    let mut ipr_domains = Vec::new();
    for line in fs::read_to_string(&ipr_out)?.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let item: Value = serde_json::from_str(trimmed)?;
        let meta = item.get("metadata").cloned().unwrap_or_else(|| json!({}));
        ipr_domains.push(json!({
            "accession": meta.get("accession").cloned().unwrap_or(Value::Null),
            "name": meta.get("name").cloned().unwrap_or(Value::Null),
            "type": meta.get("type").cloned().unwrap_or(Value::Null),
            "source_database": meta.get("source_database").cloned().unwrap_or(Value::Null),
        }));
    }

    Ok((pdb_entries, total_count, ipr_domains))
}

pub async fn run_phase3_library(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<LibraryBuildSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let config: Phase3CompoundLibraryConfig =
        load_config_json(repo_root, "phase3_compound_library.json")?;
    let http = Arc::new(IngestHttp::new(150)?);
    let now = utc_now_iso();
    let cache_buf = cache_dir.to_path_buf();

    let mut raw_records = run_bounded_concurrent(config.compounds, 4, |spec| {
        let http_c = Arc::clone(&http);
        let cdir = cache_buf.clone();
        async move {
            let pc_props = fetch_pubchem_props(&http_c, spec.pubchem_cid, &cdir).await?;
            let ch_mol = fetch_chembl_mol(&http_c, &spec.chembl_id, &cdir).await?;
            let pc_smiles = pc_props
                .get("SMILES")
                .or_else(|| pc_props.get("IsomericSMILES"))
                .cloned()
                .unwrap_or(Value::Null);
            let ch_struct = ch_mol
                .get("molecule_structures")
                .cloned()
                .unwrap_or_else(|| json!({}));
            Ok(json!({
                "id": spec.id,
                "name": spec.name,
                "tier": spec.tier,
                "pubchem_cid": spec.pubchem_cid,
                "chembl_id": spec.chembl_id,
                "alternate_chembl_ids": spec.alternate_chembl_ids,
                "stereochemistry_note": spec.stereochemistry_note,
                "acid_neutral_pair": spec.acid_neutral_pair,
                "input_smiles": pc_smiles,
                "pubchem_inchikey": pc_props.get("InChIKey").cloned().unwrap_or(Value::Null),
                "chembl_pref_name": ch_mol.get("pref_name").cloned().unwrap_or(Value::Null),
                "chembl_inchikey": ch_struct.get("standard_inchi_key").cloned().unwrap_or(Value::Null),
            }))
        }
    })
    .await?;

    let plus_d9 = fetch_pubchem_props(&http, 134740, cache_dir).await?;
    raw_records.push(json!({
        "id": "_control_plus_d9_thc",
        "name": "(+)-trans-Δ9-THC (enantiomer control)",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 134740,
        "chembl_id": Value::Null,
        "input_smiles": plus_d9.get("SMILES").or_else(|| plus_d9.get("IsomericSMILES")).cloned().unwrap_or(Value::Null),
    }));

    let canon_in = cache_dir.join("3a_canon_in.json");
    let canon_out = cache_dir.join("3a_canon_out.json");
    write_pretty_json(&canon_in, &Value::Array(raw_records))?;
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

    let canon_records: Vec<Value> = serde_json::from_str(&fs::read_to_string(&canon_out)?)?;
    let enantiomer_canon = canon_records
        .iter()
        .find(|r| r.get("id").and_then(|v| v.as_str()) == Some("_control_plus_d9_thc"))
        .cloned()
        .context("_control_plus_d9_thc missing from canonicalized output")?;

    let mut library_rows = Vec::new();
    let mut by_id = HashMap::new();
    for rec in canon_records {
        let rid = rec.get("id").and_then(|v| v.as_str()).unwrap_or("");
        if rid.starts_with("_control_") {
            continue;
        }
        let ik = rec.get("inchikey").and_then(|v| v.as_str()).unwrap_or("");
        let pc_ik = rec
            .get("pubchem_inchikey")
            .and_then(|v| v.as_str())
            .unwrap_or("");
        if ik != pc_ik {
            bail!("RDKit InChIKey {ik} != PubChem InChIKey {pc_ik} for {rid}");
        }
        let pc_cid = rec
            .get("pubchem_cid")
            .and_then(|v| v.as_u64())
            .unwrap_or(0);
        let ch_id = rec.get("chembl_id").and_then(|v| v.as_str()).unwrap_or("");
        let src_id = format!("CID:{pc_cid}|{ch_id}");
        let note = rec
            .get("stereochemistry_note")
            .and_then(|v| v.as_str())
            .unwrap_or("");
        let row = stamp_value(
            json!({
                "id": rid,
                "name": rec.get("name").cloned().unwrap_or(Value::Null),
                "tier": rec.get("tier").cloned().unwrap_or(Value::Null),
                "isomeric_smiles": rec.get("isomeric_smiles").cloned().unwrap_or(Value::Null),
                "canonical_flat_smiles": rec.get("canonical_flat_smiles").cloned().unwrap_or(Value::Null),
                "inchi": rec.get("inchi").cloned().unwrap_or(Value::Null),
                "inchikey": ik,
                "inchikey_connectivity": rec.get("inchikey_connectivity").cloned().unwrap_or(Value::Null),
                "inchikey_stereo": rec.get("inchikey_stereo").cloned().unwrap_or(Value::Null),
                "molecular_formula": rec.get("molecular_formula").cloned().unwrap_or(Value::Null),
                "exact_monoisotopic_mass": rec.get("exact_monoisotopic_mass").cloned().unwrap_or(Value::Null),
                "theoretical_mh_plus_mz": rec.get("theoretical_mh_plus_mz").cloned().unwrap_or(Value::Null),
                "theoretical_mh_minus_mz": rec.get("theoretical_mh_minus_mz").cloned().unwrap_or(Value::Null),
                "assigned_chiral_centers": rec.get("assigned_chiral_centers").cloned().unwrap_or(Value::Null),
                "unassigned_chiral_centers": rec.get("unassigned_chiral_centers").cloned().unwrap_or(Value::Null),
                "ez_double_bonds": rec.get("ez_double_bonds").cloned().unwrap_or(Value::Null),
                "murcko_scaffold_smiles": rec.get("murcko_scaffold_smiles").cloned().unwrap_or(Value::Null),
                "pubchem_cid": pc_cid,
                "chembl_id": ch_id,
                "alternate_chembl_ids": rec.get("alternate_chembl_ids").cloned().unwrap_or_else(|| json!([])),
                "chembl_pref_name": rec.get("chembl_pref_name").cloned().unwrap_or(Value::Null),
                "chembl_inchikey": rec.get("chembl_inchikey").cloned().unwrap_or(Value::Null),
                "acid_neutral_pair": rec.get("acid_neutral_pair").cloned().unwrap_or(Value::Null),
                "stereochemistry_note": note,
                "clogp": Value::Null,
                "cns_mpo": Value::Null,
                "pains_alerts": 0,
                "provenance": {
                    "source_db": "PubChem+ChEMBL+RDKit",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "PubChem_PublicDomain+ChEMBL_CC-BY-SA-3.0+RDKit_BSD-3",
                    "notes": note,
                },
            }),
            &src_id,
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        by_id.insert(rid.to_string(), row.clone());
        library_rows.push(row);
    }

    let controls = verify_stereochemical_controls(&by_id, &enantiomer_canon, config.co2_exact_mass)?;
    let mut tier_counts = BTreeMap::new();
    for tier in [
        "neutral_phytocannabinoid",
        "acidic_precursor_or_metabolite",
        "terpene_or_cannflavin",
        "cb2_selective_analogue",
        "reference_antagonist",
    ] {
        let cnt = library_rows
            .iter()
            .filter(|r| r.get("tier").and_then(|v| v.as_str()) == Some(tier))
            .count();
        tier_counts.insert(tier.to_string(), cnt);
    }

    write_pretty_json(
        &output_dir.join("3a_compound_library.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "compound_count": library_rows.len(),
            "tier_counts": tier_counts,
            "stereochemical_controls": controls,
            "compounds": library_rows,
        }),
    )?;

    let panel_1a: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("1a_target_panel_standardized.json"),
    )?)?;
    let panel_targets = panel_1a
        .get("targets")
        .and_then(|v| v.as_array())
        .context("1a targets missing")?;
    let pocket_set: Arc<HashSet<String>> = Arc::new(config.pocket_targets.iter().cloned().collect());
    let target_rows = run_bounded_concurrent(panel_targets.clone(), 4, |t| {
        let http_c = Arc::clone(&http);
        let cdir = cache_buf.clone();
        let pset = Arc::clone(&pocket_set);
        async move {
            let sym = t.get("symbol").and_then(|v| v.as_str()).context("missing symbol")?;
            let acc = t
                .get("uniprot_accession")
                .and_then(|v| v.as_str())
                .context("missing uniprot_accession")?;
            let ch_t = fetch_chembl_target(&http_c, sym, acc, &cdir).await?;
            let queried = pset.contains(sym);
            let (pdb_entries, pdb_total, ipr_domains) = if queried {
                fetch_pdb_and_interpro(&http_c, sym, acc, &cdir).await?
            } else {
                (Vec::new(), 0, Vec::new())
            };
            let ens_id = t
                .get("ensembl_gene_id")
                .and_then(|v| v.as_str())
                .unwrap_or("");
            let ch_tid = ch_t
                .get("target_chembl_id")
                .and_then(|v| v.as_str())
                .unwrap_or("");
            let src_id = format!("{ens_id}|{acc}|{ch_tid}");
            stamp_value(
                json!({
                    "symbol": sym,
                    "panel_category": t.get("panel_category").cloned().unwrap_or(Value::Null),
                    "panel_description": t.get("panel_description").cloned().unwrap_or(Value::Null),
                    "ensembl_gene_id": ens_id,
                    "uniprot_accession": acc,
                    "protein_length_aa": t.get("protein_length_aa").cloned().unwrap_or(Value::Null),
                    "chembl_target_id": ch_tid,
                    "chembl_target_pref_name": ch_t.get("pref_name").cloned().unwrap_or(Value::Null),
                    "chembl_target_organism": ch_t.get("organism").cloned().unwrap_or(Value::Null),
                    "chembl_target_type": ch_t.get("target_type").cloned().unwrap_or(Value::Null),
                    "pocket_context_queried": queried,
                    "pdb_total_entries": pdb_total,
                    "pdb_sample_entries": pdb_entries,
                    "interpro_domains": ipr_domains,
                }),
                &src_id,
                Some("in_silico"),
                None,
                LICENSE_LANE_PERMISSIVE,
            )
        }
    })
    .await?;

    write_pretty_json(
        &output_dir.join("3a_target_pocket_context.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "species": "Homo sapiens",
            "target_count": target_rows.len(),
            "pocket_targets": config.pocket_targets,
            "targets": target_rows,
        }),
    )?;

    Ok(LibraryBuildSummary {
        compound_count: library_rows.len(),
        target_count: target_rows.len(),
        controls_passed: true,
    })
}

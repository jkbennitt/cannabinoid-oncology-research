use crate::http::{
    IngestHttp, run_bounded_concurrent, run_uv_command, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, py_round, utc_now_iso};
use serde_json::{Map, Value, json};
use std::collections::{BTreeSet, HashMap};
use std::fs;
use std::path::Path;
use std::sync::Arc;

pub const RHODANINE_PAINS_CONTROL_SMILES: &str = "O=C1NC(=S)SC1=Cc2ccccc2";
pub const ACIDIC_COMPOUND_IDS: &[&str] =
    &["thca_a", "cbda", "cbga", "11_cooh_d9_thc", "7_cooh_cbd"];
pub const NEUTRAL_PHYTO_IDS: &[&str] = &[
    "d9_thc", "d8_thc", "cbd", "cbg", "cbc", "cbn", "d9_thcv", "cbdv",
];

pub struct AdmetSummary {
    pub named: usize,
    pub series_admet: usize,
    pub mpo_ge_4: usize,
    pub pains_clean: usize,
    pub vendors: usize,
}

pub fn is_valid_cas_mod10(cas: &str) -> bool {
    let bytes = cas.as_bytes();
    let n = bytes.len();
    if !(6..=12).contains(&n) || bytes[n - 2] != b'-' || bytes[n - 5] != b'-' {
        return false;
    }
    if !bytes[n - 1].is_ascii_digit()
        || !bytes[n - 3].is_ascii_digit()
        || !bytes[n - 4].is_ascii_digit()
    {
        return false;
    }
    let prefix = &bytes[..n - 5];
    if !(2..=7).contains(&prefix.len()) || !prefix.iter().all(u8::is_ascii_digit) {
        return false;
    }
    let check_digit = (bytes[n - 1] - b'0') as usize;
    let mut weight = 1usize;
    let mut total = ((bytes[n - 3] - b'0') as usize) * weight;
    weight += 1;
    total += ((bytes[n - 4] - b'0') as usize) * weight;
    for &b in prefix.iter().rev() {
        weight += 1;
        total += ((b - b'0') as usize) * weight;
    }
    (total % 10) == check_digit
}

pub fn verify_admet_controls(
    by_id: &HashMap<String, Value>,
    pains_ctrl: &Value,
) -> Result<Value> {
    for &aid in ACIDIC_COMPOUND_IDS {
        let rec = by_id
            .get(aid)
            .with_context(|| format!("missing acidic compound {aid}"))?;
        if rec["ph74_formal_charge"].as_i64() != Some(-1)
            || rec["ph74_ionization_class"].as_str() != Some("anion")
        {
            bail!(
                "Acidic compound {aid} failed pH 7.4 anionic control: {}",
                rec["ph74_formal_charge"]
            );
        }
    }
    for &nid in NEUTRAL_PHYTO_IDS {
        let rec = by_id
            .get(nid)
            .with_context(|| format!("missing neutral cannabinoid {nid}"))?;
        if rec["ph74_formal_charge"].as_i64() != Some(0)
            || rec["ph74_ionization_class"].as_str() != Some("neutral")
        {
            bail!(
                "Neutral cannabinoid {nid} failed pH 7.4 neutral control: {}",
                rec["ph74_formal_charge"]
            );
        }
    }
    if pains_ctrl["pains_alerts"].as_u64().unwrap_or(0) < 1 {
        bail!("Rhodanine PAINS positive control returned 0 PAINS alerts");
    }
    for clean_id in ["jwh_133", "d9_thc", "cbd"] {
        let rec = by_id
            .get(clean_id)
            .with_context(|| format!("missing negative PAINS control {clean_id}"))?;
        if rec["pains_alerts"].as_u64() != Some(0) {
            bail!("Clean cannabinoid {clean_id} unexpectedly flagged for PAINS");
        }
    }

    Ok(json!({
        "ph74_acids_anionic_minus1": {
            "passed": true,
            "compound_ids": ACIDIC_COMPOUND_IDS,
        },
        "ph74_neutral_phytocannabinoids_zero": {
            "passed": true,
            "compound_ids": NEUTRAL_PHYTO_IDS,
        },
        "pains_positive_vs_negative_control": {
            "passed": true,
            "positive_control_smiles": RHODANINE_PAINS_CONTROL_SMILES,
            "positive_control_pains_alerts": pains_ctrl["pains_alerts"],
            "positive_control_names": pains_ctrl["pains_alert_names"],
            "negative_controls_clean": ["jwh_133", "d9_thc", "cbd"],
        },
    }))
}

async fn fetch_vendor_and_cas(
    http: &IngestHttp,
    cid: u64,
    cache_dir: &Path,
) -> Result<(Vec<String>, Option<String>, bool, String)> {
    let syn_out = cache_dir.join(format!("pc_syn_{cid}.json"));
    let syn_url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON"
    );
    let mut cas_list = Vec::new();
    if let Some(syn_data) = http.get_json_cached_allow_404(&syn_out, &syn_url).await?
        && let Some(infos) = syn_data
            .get("InformationList")
            .and_then(|il| il.get("Information"))
            .and_then(|v| v.as_array())
    {
        for info in infos {
            if let Some(syns) = info.get("Synonym").and_then(|v| v.as_array()) {
                for s in syns {
                    if let Some(st) = s.as_str()
                        && is_valid_cas_mod10(st)
                        && !cas_list.contains(&st.to_string())
                    {
                        cas_list.push(st.to_string());
                    }
                }
            }
        }
    }

    let vend_out = cache_dir.join(format!("pc_vend_{cid}.json"));
    let vend_url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON?heading=Chemical+Vendors"
    );
    let mut has_pubchem_vendors = false;
    if let Some(vend_data) = http.get_json_cached_allow_404(&vend_out, &vend_url).await?
        && let Some(sections) = vend_data
            .get("Record")
            .and_then(|r| r.get("Section"))
            .and_then(|v| v.as_array())
    {
        'outer: for sec in sections {
            if let Some(infos) = sec.get("Information").and_then(|v| v.as_array()) {
                for info in infos {
                    if let Some(bools) = info
                        .get("Value")
                        .and_then(|val| val.get("Boolean"))
                        .and_then(|v| v.as_array())
                        && bools.iter().any(|b| b.as_bool() == Some(true))
                    {
                        has_pubchem_vendors = true;
                        break 'outer;
                    }
                }
            }
        }
    }

    let verified_cas: Vec<String> = cas_list.into_iter().take(5).collect();
    let primary_cas = verified_cas.first().cloned();
    let vendor_url = format!("https://pubchem.ncbi.nlm.nih.gov/compound/{cid}#section=Chemical-Vendors");
    Ok((verified_cas, primary_cas, has_pubchem_vendors, vendor_url))
}

fn csv_escape(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

pub async fn run_phase3_admet(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
    grid_html: Option<&Path>,
) -> Result<AdmetSummary> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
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
    let top_series = series_doc["top_50_cb2_selective_compounds"]
        .as_array()
        .context("3b top_50_cb2_selective_compounds missing")?;

    let mut admet_inputs = Vec::new();
    for c in lib {
        admet_inputs.push(json!({
            "id": c["id"],
            "name": c["name"],
            "tier": c["tier"],
            "input_smiles": c["isomeric_smiles"],
        }));
    }
    admet_inputs.push(json!({
        "id": "_control_rhodanine_pains",
        "name": "Rhodanine PAINS positive control",
        "tier": "control",
        "input_smiles": RHODANINE_PAINS_CONTROL_SMILES,
    }));
    for s in top_series {
        let mcid = s["molecule_chembl_id"].as_str().unwrap_or("");
        admet_inputs.push(json!({
            "id": format!("series_{mcid}"),
            "name": mcid,
            "tier": "chembl_cb2_selective_series",
            "input_smiles": s["isomeric_smiles"],
        }));
    }

    let admet_in = cache_dir.join("3c_admet_in.json");
    let admet_out = cache_dir.join("3c_admet_out.json");
    write_pretty_json(&admet_in, &Value::Array(admet_inputs))?;
    let kernel_script = repo_root.join("kernels").join("phase3_rdkit_admet.py");
    run_uv_command(
        repo_root,
        &kernel_script,
        &[
            "admet",
            "--input-json",
            &admet_in.to_string_lossy(),
            "--output-json",
            &admet_out.to_string_lossy(),
        ],
    )?;

    let admet_results: Vec<Value> = serde_json::from_str(&fs::read_to_string(&admet_out)?)?;
    let unique_cids: Vec<u64> = lib
        .iter()
        .map(|c| c["pubchem_cid"].as_u64().context("missing pubchem_cid"))
        .collect::<Result<BTreeSet<_>>>()?
        .into_iter()
        .collect();
    let http_arc = Arc::new(http);
    let cache_buf = cache_dir.to_path_buf();
    let vendor_rows = run_bounded_concurrent(unique_cids, 4, |cid| {
        let http_c = Arc::clone(&http_arc);
        let cdir = cache_buf.clone();
        async move {
            let vinfo = fetch_vendor_and_cas(&http_c, cid, &cdir).await?;
            Ok((cid, vinfo))
        }
    })
    .await?;
    let vendor_by_cid: HashMap<u64, (Vec<String>, Option<String>, bool, String)> =
        vendor_rows.into_iter().collect();

    let mut lib_by_id = HashMap::new();
    for c in lib {
        if let Some(id) = c["id"].as_str() {
            lib_by_id.insert(id.to_string(), c.clone());
        }
    }
    let mut series_by_id = HashMap::new();
    for s in top_series {
        if let Some(mcid) = s["molecule_chembl_id"].as_str() {
            series_by_id.insert(format!("series_{mcid}"), s.clone());
        }
    }

    let mut named_admet = Vec::new();
    let mut series_admet = Vec::new();
    let mut pains_ctrl = json!({});
    let mut named_by_id = HashMap::new();

    for rec in admet_results {
        let rid = rec["id"].as_str().unwrap_or("");
        if rid == "_control_rhodanine_pains" {
            pains_ctrl = rec;
            continue;
        }
        if let Some(comp) = lib_by_id.get(rid) {
            let cid = comp["pubchem_cid"].as_u64().unwrap_or(0);
            let ch_id = comp["chembl_id"].as_str().unwrap_or("");
            let (verified_cas, primary_cas, has_vendors, vendor_url) = vendor_by_cid
                .get(&cid)
                .cloned()
                .unwrap_or_else(|| (Vec::new(), None, false, String::new()));
            let mut merged: Map<String, Value> =
                rec.as_object().cloned().unwrap_or_default();
            let src_id = format!("CID:{cid}|{ch_id}");
            merged.insert("pubchem_cid".to_string(), json!(cid));
            merged.insert("chembl_id".to_string(), json!(ch_id));
            merged.insert("primary_cas".to_string(), json!(primary_cas));
            merged.insert("verified_cas_numbers".to_string(), json!(verified_cas));
            merged.insert("has_pubchem_chemical_vendors".to_string(), json!(has_vendors));
            merged.insert("pubchem_vendor_url".to_string(), json!(vendor_url));
            merged.insert(
                "provenance".to_string(),
                json!({
                    "source_db": "RDKit+cheminformatics_core+PubChem",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "RDKit_BSD-3+PubChem_PublicDomain",
                    "notes": format!(
                        "pH7.4={}({}), CNS_MPO={}, PAINS={}, Brenk={}",
                        rec["ph74_ionization_class"].as_str().unwrap_or(""),
                        rec["ph74_formal_charge"],
                        rec["cns_mpo"],
                        rec["pains_alerts"],
                        rec["brenk_alerts"]
                    ),
                }),
            );
            let stamped = stamp_value(
                Value::Object(merged),
                &src_id,
                Some("in_silico"),
                None,
                LICENSE_LANE_PERMISSIVE,
            )?;
            named_by_id.insert(rid.to_string(), stamped.clone());
            named_admet.push(stamped);
        } else if let Some(s_meta) = series_by_id.get(rid) {
            let mcid = s_meta["molecule_chembl_id"].as_str().unwrap_or("");
            let src_id = format!("{mcid}|CNR2_KI");
            let mut merged: Map<String, Value> =
                rec.as_object().cloned().unwrap_or_default();
            merged.insert("molecule_chembl_id".to_string(), json!(mcid));
            merged.insert("cnr2_ki_nm".to_string(), s_meta["cnr2_ki_nm"].clone());
            merged.insert("cnr1_ki_nm".to_string(), s_meta["cnr1_ki_nm"].clone());
            merged.insert(
                "cb2_over_cb1_selectivity".to_string(),
                s_meta["cb2_over_cb1_selectivity"].clone(),
            );
            merged.insert(
                "provenance".to_string(),
                json!({
                    "source_db": "RDKit+cheminformatics_core+ChEMBL",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "RDKit_BSD-3+ChEMBL_CC-BY-SA-3.0",
                    "notes": format!(
                        "Top CB2-selective ChEMBL series representative (Ki={} nM, sel={}x)",
                        s_meta["cnr2_ki_nm"],
                        s_meta["cb2_over_cb1_selectivity"]
                    ),
                }),
            );
            series_admet.push(stamp_value(
                Value::Object(merged),
                &src_id,
                Some("in_silico"),
                None,
                LICENSE_LANE_PERMISSIVE,
            )?);
        }
    }

    let controls = verify_admet_controls(&named_by_id, &pains_ctrl)?;

    if let Some(html_path) = grid_html {
        let grid_csv = cache_dir.join("3c_grid_compounds.csv");
        let mut csv_lines = vec![
            "Name,SMILES,Tier,MW,cLogP,TPSA,CNS_MPO,pH74_Charge,PAINS,Brenk,SA_Score".to_string(),
        ];
        for r in &named_admet {
            csv_lines.push(format!(
                "{},{},{},{},{},{},{},{},{},{},{}",
                csv_escape(r["name"].as_str().unwrap_or("")),
                csv_escape(r["isomeric_smiles"].as_str().unwrap_or("")),
                csv_escape(r["tier"].as_str().unwrap_or("")),
                py_round(r["molecular_weight"].as_f64().unwrap_or(0.0), 2),
                py_round(r["clogp"].as_f64().unwrap_or(0.0), 2),
                py_round(r["tpsa"].as_f64().unwrap_or(0.0), 1),
                py_round(r["cns_mpo"].as_f64().unwrap_or(0.0), 2),
                r["ph74_formal_charge"].as_i64().unwrap_or(0),
                r["pains_alerts"].as_u64().unwrap_or(0),
                r["brenk_alerts"].as_u64().unwrap_or(0),
                py_round(r["sa_score"].as_f64().unwrap_or(0.0), 2),
            ));
        }
        fs::write(&grid_csv, format!("{}\n", csv_lines.join("\n")))?;
        let grid_script = repo_root
            .join("kernels")
            .join("vendor")
            .join("chemistry")
            .join("skills")
            .join("rdkit_general")
            .join("scripts")
            .join("interactive_grid_viewer.py");
        run_uv_command(
            repo_root,
            &grid_script,
            &[
                "--input",
                &grid_csv.to_string_lossy(),
                "--smiles_col",
                "SMILES",
                "--id_col",
                "Name",
                "--output",
                &html_path.to_string_lossy(),
                "--title",
                "Phase 3 4-Tier Cannabinoid Oncology Compound Library",
                "--all_compounds",
            ],
        )?;
    }

    let mpo_ge_4 = named_admet
        .iter()
        .filter(|r| r["gbm_cns_mpo_pass"].as_bool() == Some(true))
        .count();
    let pains_clean = named_admet
        .iter()
        .filter(|r| r["pains_alerts"].as_u64() == Some(0))
        .count();
    let ph74_anionic = named_admet
        .iter()
        .filter(|r| r["ph74_formal_charge"].as_i64() == Some(-1))
        .count();
    let vendors = named_admet
        .iter()
        .filter(|r| r["has_pubchem_chemical_vendors"].as_bool() == Some(true))
        .count();

    write_pretty_json(
        &output_dir.join("3c_admet_physchem.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "named_compound_count": named_admet.len(),
            "top_series_admet_count": series_admet.len(),
            "controls": controls,
            "summary": {
                "gbm_cns_mpo_ge_4_count": mpo_ge_4,
                "pains_clean_named_count": pains_clean,
                "ph74_anionic_named_count": ph74_anionic,
                "commercial_vendors_verified_count": vendors,
            },
            "named_compounds_admet": named_admet,
            "top_cb2_series_admet": series_admet,
        }),
    )?;

    Ok(AdmetSummary {
        named: named_admet.len(),
        series_admet: series_admet.len(),
        mpo_ge_4,
        pains_clean,
        vendors,
    })
}

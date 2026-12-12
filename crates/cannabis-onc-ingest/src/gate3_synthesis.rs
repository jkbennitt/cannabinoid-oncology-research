use crate::http::{
    IngestHttp, load_config_json, run_uv_command, stamp_value, write_pretty_json,
};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, sha256_bytes, utc_now_iso};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct FamilySpec {
    pub family_name: String,
    pub primary_synthesis_pmid: String,
    pub primary_synthesis_doi: String,
    pub representative_reactions: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct BuildingBlockSpec {
    pub name: String,
    pub smiles: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ReactionStepSpec {
    pub smarts: String,
    pub reactants: Vec<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct LeadRouteSpec {
    pub candidate_id: String,
    pub family_id: String,
    pub parent_id: String,
    pub estimated_step_count: usize,
    pub precedent_scope: String,
    pub stereochemical_resolution_note: String,
    pub route_steps: Vec<String>,
    pub reaction_steps: Vec<ReactionStepSpec>,
    pub building_blocks: Vec<BuildingBlockSpec>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3SynthesisRoutesConfig {
    pub schema_version: String,
    pub families: BTreeMap<String, FamilySpec>,
    pub lead_routes: Vec<LeadRouteSpec>,
}

fn percent_encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len() * 3);
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

async fn parse_cid_response(
    http: &IngestHttp,
    cache: &Path,
    url: &str,
) -> Result<Option<u64>> {
    let Some(data) = http.get_json_cached_allow_404(cache, url).await? else {
        return Ok(None);
    };
    let cid = data["IdentifierList"]["CID"]
        .as_array()
        .and_then(|a| a.first())
        .and_then(|v| v.as_u64())
        .filter(|&c| c > 0);
    Ok(cid)
}

async fn pubchem_cid_by_inchikey(
    http: &IngestHttp,
    cache_dir: &Path,
    tag: &str,
    inchikey: &str,
) -> Result<Option<u64>> {
    let cache = cache_dir.join(format!("pc_cid_{tag}_{inchikey}.json"));
    let url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{inchikey}/cids/JSON"
    );
    parse_cid_response(http, &cache, &url).await
}

async fn pubchem_cid_for_bb(
    http: &IngestHttp,
    cache_dir: &Path,
    bb_ik: &str,
    bb_name: &str,
    bb_smiles: &str,
) -> Result<Option<u64>> {
    if let Some(c) = pubchem_cid_by_inchikey(http, cache_dir, "bb", bb_ik).await? {
        return Ok(Some(c));
    }
    let name_cache = cache_dir.join(format!("pc_cid_bbname_{bb_ik}.json"));
    let name_url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}/cids/JSON",
        percent_encode(bb_name)
    );
    if let Some(c) = parse_cid_response(http, &name_cache, &name_url).await? {
        return Ok(Some(c));
    }
    let smi_cache = cache_dir.join(format!("pc_cid_bbsmi_{bb_ik}.json"));
    let smi_url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{}/cids/JSON",
        percent_encode(bb_smiles)
    );
    parse_cid_response(http, &smi_cache, &smi_url).await
}

async fn pubchem_patents_for_cid(
    http: &IngestHttp,
    cache_dir: &Path,
    cid: u64,
) -> Result<(usize, Vec<String>)> {
    let cache = cache_dir.join(format!("pc_pat_{cid}.json"));
    let url =
        format!("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/xrefs/PatentID/JSON");
    let Some(data) = http.get_json_cached_allow_404(&cache, &url).await? else {
        return Ok((0, Vec::new()));
    };
    let mut raw_cnt = 0usize;
    let mut dedup = BTreeSet::new();
    if let Some(infos) = data["InformationList"]["Information"].as_array() {
        for info in infos {
            if let Some(arr) = info["PatentID"].as_array() {
                for p in arr {
                    if let Some(s) = p.as_str() {
                        raw_cnt += 1;
                        dedup.insert(normalize_patent_pub(s));
                    }
                }
            }
        }
    }
    Ok((raw_cnt, dedup.into_iter().collect()))
}

pub fn normalize_patent_pub(raw: &str) -> String {
    let cleaned: String = raw
        .trim()
        .to_ascii_uppercase()
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect();
    let bytes = cleaned.as_bytes();
    if bytes.len() >= 7
        && bytes[bytes.len() - 2].is_ascii_alphabetic()
        && bytes[bytes.len() - 1].is_ascii_digit()
        && bytes[bytes.len() - 3].is_ascii_digit()
    {
        return cleaned[..cleaned.len() - 2].to_string();
    }
    if bytes.len() >= 6
        && bytes[bytes.len() - 1].is_ascii_alphabetic()
        && bytes[bytes.len() - 2].is_ascii_digit()
    {
        return cleaned[..cleaned.len() - 1].to_string();
    }
    cleaned
}

fn is_non_vendor_source(name: &str) -> bool {
    let t = name.trim();
    t.is_empty()
        || t.eq_ignore_ascii_case("PubChem")
        || t.eq_ignore_ascii_case("PubChem Compound")
        || t.eq_ignore_ascii_case("ChemIDplus")
}

async fn pubchem_vendors_for_cid(
    http: &IngestHttp,
    cache_dir: &Path,
    cid: u64,
) -> Result<(bool, usize, Vec<String>)> {
    let cache = cache_dir.join(format!("pc_catvend_{cid}.json"));
    let url = format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/categories/compound/{cid}/JSON"
    );
    let Some(data) = http.get_json_cached_allow_404(&cache, &url).await? else {
        return Ok((false, 0, Vec::new()));
    };
    let mut names = BTreeSet::new();
    if let Some(cats) = data["SourceCategories"]["Categories"].as_array() {
        for cat in cats {
            if cat["Category"].as_str() == Some("Chemical Vendors")
                && let Some(srcs) = cat["Sources"].as_array()
            {
                for src in srcs {
                    if let Some(nm) = src["SourceName"].as_str()
                        && !is_non_vendor_source(nm)
                    {
                        names.insert(nm.trim().to_string());
                    }
                }
            }
        }
    }
    let cnt = names.len();
    let has_vendors = cnt > 0;
    Ok((has_vendors, cnt, names.into_iter().take(10).collect()))
}

async fn ord_query_product(
    http: &IngestHttp,
    cache_dir: &Path,
    tag: &str,
    smiles: &str,
    op: &str,
    threshold: Option<f64>,
) -> Result<Vec<String>> {
    let cache = cache_dir.join(format!("ord_{op}_{tag}.json"));
    let mut inner = json!({
        "op": op,
        "path": "smiles",
        "smiles": smiles,
    });
    if let Some(thr) = threshold {
        inner["threshold"] = json!(thr);
    }
    let body = json!({
        "query": {
            "where": {
                "op": "exists",
                "path": "outcomes.products",
                "where": inner,
            },
            "limit": 10,
            "order_by": [{"key": "reaction_id"}],
        }
    });
    let resp = match http
        .post_json_cached(&cache, "https://open-reaction-database.org/api/search", &body)
        .await
    {
        Ok(v) => v,
        Err(_) => return Ok(Vec::new()),
    };
    let ids = resp["reaction_ids"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|v| v.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    Ok(ids)
}

#[derive(Debug, Clone)]
pub struct ParentMetadata {
    pub inchikey: String,
    pub pubchem_cid: Option<u64>,
    pub raw_patent_xref_count: usize,
    pub patents: Vec<String>,
    pub has_vendors: bool,
    pub named_vendor_count: usize,
    pub vendor_sample: Vec<String>,
    pub ord_exact_ids: Vec<String>,
}

#[derive(Debug, Clone, Copy)]
pub struct AttestationInputs<'a> {
    pub has_unassigned_stereo: bool,
    pub candidate_has_vendors: bool,
    pub candidate_ord_hits: usize,
    pub parent_ord_hits: usize,
    pub parent_has_vendors: bool,
    pub lit_pmid: Option<&'a str>,
    pub rdkit_route_valid: bool,
    pub rdkit_product_verified: bool,
    pub all_bbs_consumed: bool,
    pub verified_bb_count: usize,
    pub total_bb_count: usize,
}

async fn fetch_parent_metadata(
    http: &IngestHttp,
    cache_dir: &Path,
    parent_id: &str,
) -> Result<ParentMetadata> {
    let mol_cache = cache_dir.join(format!("chembl_mol_{parent_id}.json"));
    let mol_url = format!("https://www.ebi.ac.uk/chembl/api/data/molecule/{parent_id}.json");
    let mol = http.get_json_cached(&mol_cache, &mol_url).await?;
    let ik = mol["molecule_structures"]["standard_inchi_key"]
        .as_str()
        .unwrap_or("")
        .to_string();
    let smi = mol["molecule_structures"]["canonical_smiles"]
        .as_str()
        .unwrap_or("")
        .to_string();

    let cid = if !ik.is_empty() {
        pubchem_cid_by_inchikey(http, cache_dir, parent_id, &ik).await?
    } else {
        None
    };
    let (raw_pats, pats) = if let Some(c) = cid {
        pubchem_patents_for_cid(http, cache_dir, c).await?
    } else {
        (0, Vec::new())
    };
    let (has_vend, vend_cnt, vend_sample) = if let Some(c) = cid {
        pubchem_vendors_for_cid(http, cache_dir, c).await?
    } else {
        (false, 0, Vec::new())
    };
    let ord_exact = if !smi.is_empty() {
        ord_query_product(http, cache_dir, parent_id, &smi, "same_parent", None).await?
    } else {
        Vec::new()
    };
    Ok(ParentMetadata {
        inchikey: ik,
        pubchem_cid: cid,
        raw_patent_xref_count: raw_pats,
        patents: pats,
        has_vendors: has_vend,
        named_vendor_count: vend_cnt,
        vendor_sample: vend_sample,
        ord_exact_ids: ord_exact,
    })
}

pub fn derive_attestation_tier(inp: AttestationInputs<'_>) -> (&'static str, bool) {
    if inp.has_unassigned_stereo {
        return ("tier_4_blocked_unassigned_stereo", false);
    }
    let has_verified_route = inp.rdkit_route_valid
        && inp.rdkit_product_verified
        && inp.all_bbs_consumed
        && inp.total_bb_count >= 2
        && inp.verified_bb_count == inp.total_bb_count;
    if !has_verified_route {
        return ("tier_4_unattested_blocked", false);
    }
    if inp.candidate_has_vendors {
        return ("tier_1_direct_commercial", true);
    }
    if inp.parent_has_vendors || inp.candidate_ord_hits > 0 || inp.parent_ord_hits > 0 {
        return ("tier_2_commercial_parent_or_ord_plus_verified_route", true);
    }
    let has_lit = inp.lit_pmid.is_some_and(|s| !s.trim().is_empty());
    if has_lit {
        return ("tier_3_rdkit_verified_scaffold_wetlab_plan", true);
    }
    ("tier_4_unattested_blocked", false)
}

pub async fn ingest_gate3_synthesis(
    repo_root: &Path,
    cache_dir: &Path,
    output_dir: &Path,
) -> Result<(usize, BTreeMap<String, usize>)> {
    fs::create_dir_all(cache_dir)?;
    fs::create_dir_all(output_dir)?;
    let routes_cfg: Gate3SynthesisRoutesConfig =
        load_config_json(repo_root, "gate3_synthesis_routes_config.json")?;
    let pkg5e: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("5e_gate3_evidence_package.json"),
    )?)?;
    let leads = pkg5e["lead_gate3_evidence_candidates"]
        .as_array()
        .context("5e lead_gate3_evidence_candidates missing")?;
    let http = IngestHttp::new(120)?;
    let now = utc_now_iso();

    let route_val_out = cache_dir.join("g3c_rdkit_route_validation.json");
    run_uv_command(
        repo_root,
        &repo_root.join("kernels").join("gate3_route_validator.py"),
        &[
            "--pkg5e",
            &output_dir.join("5e_gate3_evidence_package.json").to_string_lossy(),
            "--routes-config",
            &repo_root
                .join("data")
                .join("config")
                .join("gate3_synthesis_routes_config.json")
                .to_string_lossy(),
            "--output-json",
            &route_val_out.to_string_lossy(),
        ],
    )?;
    let route_val: Value = serde_json::from_str(&fs::read_to_string(&route_val_out)?)?;
    let mut rdkit_by_cid: BTreeMap<String, Value> = BTreeMap::new();
    for item in route_val["validated_routes"]
        .as_array()
        .context("validated_routes missing")?
    {
        if let Some(cid) = item["candidate_id"].as_str() {
            rdkit_by_cid.insert(cid.to_string(), item.clone());
        }
    }

    let synth_pmids: Vec<String> = routes_cfg
        .families
        .values()
        .map(|f| f.primary_synthesis_pmid.clone())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let esum_cache = cache_dir.join("pubmed_synth_esummary.json");
    let esum_url = format!(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={}",
        synth_pmids.join(",")
    );
    let esum = http.get_json_cached(&esum_cache, &esum_url).await?;
    let pm_res = &esum["result"];

    let mut parent_meta_map: BTreeMap<String, ParentMetadata> = BTreeMap::new();
    for lead in leads {
        let pid = lead["parent_id"].as_str().context("missing parent_id")?;
        if !parent_meta_map.contains_key(pid) {
            let meta = fetch_parent_metadata(&http, cache_dir, pid).await?;
            parent_meta_map.insert(pid.to_string(), meta);
        }
    }

    let mut route_by_cid: BTreeMap<String, &LeadRouteSpec> = BTreeMap::new();
    for r in &routes_cfg.lead_routes {
        route_by_cid.insert(r.candidate_id.clone(), r);
    }

    let mut bb_cache_by_ik: BTreeMap<String, (Option<u64>, bool, usize, Vec<String>)> =
        BTreeMap::new();
    let mut tier_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut attestations: Vec<Value> = Vec::with_capacity(leads.len());

    for lead in leads {
        let cid = lead["candidate_id"]
            .as_str()
            .context("missing candidate_id")?;
        let pid = lead["parent_id"].as_str().context("missing parent_id")?;
        let smi = lead["isomeric_smiles"]
            .as_str()
            .context("missing isomeric_smiles")?;
        let rspec = route_by_cid
            .get(cid)
            .with_context(|| format!("missing route spec for {cid}"))?;
        let fam = routes_cfg
            .families
            .get(&rspec.family_id)
            .with_context(|| format!("missing family spec {}", rspec.family_id))?;
        let rval = rdkit_by_cid
            .get(cid)
            .with_context(|| format!("missing RDKit route validation for {cid}"))?;
        let cand_ik = rval["inchikey"]
            .as_str()
            .context("missing RDKit inchikey")?;
        let rdkit_valid = rval["rdkit_route_valid"].as_bool().unwrap_or(false);
        let rdkit_prod_ok = rval["rdkit_product_verified"].as_bool().unwrap_or(false);
        let all_bbs_consumed = rval["all_building_blocks_consumed"]
            .as_bool()
            .unwrap_or(false);
        let has_unassigned_stereo = rval["has_unassigned_stereochemistry_flag"]
            .as_bool()
            .unwrap_or(true);

        let cand_cid = pubchem_cid_by_inchikey(&http, cache_dir, cid, cand_ik).await?;
        let (cand_raw_pats, cand_pats) = if let Some(pc) = cand_cid {
            pubchem_patents_for_cid(&http, cache_dir, pc).await?
        } else {
            (0, Vec::new())
        };
        let (cand_has_vend, cand_vend_cnt, cand_vend_sample) = if let Some(pc) = cand_cid {
            pubchem_vendors_for_cid(&http, cache_dir, pc).await?
        } else {
            (false, 0, Vec::new())
        };
        let cand_ord_exact =
            ord_query_product(&http, cache_dir, cid, smi, "same_parent", None).await?;
        let cand_ord_sim =
            ord_query_product(&http, cache_dir, cid, smi, "similarity", Some(0.60)).await?;

        let pmeta = parent_meta_map.get(pid).cloned().unwrap_or(ParentMetadata {
            inchikey: String::new(),
            pubchem_cid: None,
            raw_patent_xref_count: 0,
            patents: Vec::new(),
            has_vendors: false,
            named_vendor_count: 0,
            vendor_sample: Vec::new(),
            ord_exact_ids: Vec::new(),
        });

        let mut bb_records = Vec::new();
        let mut verified_bb_count = 0usize;
        let bbs_arr = rval["building_blocks"]
            .as_array()
            .context("building_blocks missing")?;
        for bb in bbs_arr {
            let bb_ik = bb["inchikey"].as_str().unwrap_or("");
            let bb_name = bb["name"].as_str().unwrap_or("");
            let bb_smiles = bb["smiles"].as_str().unwrap_or("");
            let (bb_cid, bb_vend, bb_vend_cnt, bb_vend_sample) =
                if let Some(cached) = bb_cache_by_ik.get(bb_ik) {
                    cached.clone()
                } else {
                    let c = pubchem_cid_for_bb(&http, cache_dir, bb_ik, bb_name, bb_smiles).await?;
                    let (hv, vc, vs) = if let Some(cc) = c {
                        pubchem_vendors_for_cid(&http, cache_dir, cc).await?
                    } else {
                        (false, 0, Vec::new())
                    };
                    let tup = (c, hv, vc, vs);
                    bb_cache_by_ik.insert(bb_ik.to_string(), tup.clone());
                    tup
                };
            if bb_vend {
                verified_bb_count += 1;
            }
            bb_records.push(json!({
                "name": bb_name,
                "smiles": bb_smiles,
                "inchikey": bb_ik,
                "heavy_atoms": bb["heavy_atoms"],
                "pubchem_cid": bb_cid,
                "has_pubchem_vendors": bb_vend,
                "named_vendor_count": bb_vend_cnt,
                "vendor_sample": bb_vend_sample,
            }));
        }

        let pm = &pm_res[&fam.primary_synthesis_pmid];
        let lit_title = pm["title"].as_str().unwrap_or("").trim().to_string();
        let lit_journal = pm["source"].as_str().unwrap_or("").trim().to_string();
        let lit_year = pm["pubdate"]
            .as_str()
            .and_then(|s| s.get(0..4))
            .and_then(|y| y.parse::<i64>().ok());
        if lit_title.is_empty() {
            bail!(
                "missing PubMed esummary verification for synthesis PMID:{}",
                fam.primary_synthesis_pmid
            );
        }

        let (tier, synth_pass) = derive_attestation_tier(AttestationInputs {
            has_unassigned_stereo,
            candidate_has_vendors: cand_has_vend,
            candidate_ord_hits: cand_ord_exact.len(),
            parent_ord_hits: pmeta.ord_exact_ids.len(),
            parent_has_vendors: pmeta.has_vendors,
            lit_pmid: Some(&fam.primary_synthesis_pmid),
            rdkit_route_valid: rdkit_valid,
            rdkit_product_verified: rdkit_prod_ok,
            all_bbs_consumed,
            verified_bb_count,
            total_bb_count: bbs_arr.len(),
        });
        *tier_counts.entry(tier.to_string()).or_insert(0) += 1;

        let src_id = format!("{cid}|{pid}|PMID:{}", fam.primary_synthesis_pmid);
        let mut obj = json!({
            "candidate_id": cid,
            "inchikey": cand_ik,
            "isomeric_smiles": smi,
            "parent_id": pid,
            "parent_inchikey": pmeta.inchikey,
            "scaffold_family_id": rspec.family_id,
            "scaffold_family_name": fam.family_name,
            "candidate_pubchem_cid": cand_cid,
            "candidate_has_pubchem_vendors": cand_has_vend,
            "candidate_named_vendor_count": cand_vend_cnt,
            "candidate_vendor_sample": cand_vend_sample,
            "candidate_raw_patent_xref_count": cand_raw_pats,
            "candidate_patent_count": cand_pats.len(),
            "candidate_patent_sample": cand_pats.iter().take(8).cloned().collect::<Vec<_>>(),
            "candidate_ord_exact_hits": cand_ord_exact.len(),
            "candidate_ord_exact_ids": cand_ord_exact,
            "candidate_ord_similarity_hits_060": cand_ord_sim.len(),
            "ord_similarity_precedent_note": "Similarity >= 0.60 ORD hits are cross-checked metadata only and may represent cross-scaffold reactions; only exact product/parent ORD hits qualify for Tier 2.",
            "parent_pubchem_cid": pmeta.pubchem_cid,
            "parent_has_pubchem_vendors": pmeta.has_vendors,
            "parent_named_vendor_count": pmeta.named_vendor_count,
            "parent_vendor_sample": pmeta.vendor_sample,
            "parent_raw_patent_xref_count": pmeta.raw_patent_xref_count,
            "parent_patent_count": pmeta.patents.len(),
            "parent_patent_sample": pmeta.patents.iter().take(8).cloned().collect::<Vec<_>>(),
            "parent_ord_exact_hits": pmeta.ord_exact_ids.len(),
            "parent_ord_exact_ids": pmeta.ord_exact_ids,
            "fto_status": "not_assessed_separate_from_availability",
        });
        if let Some(map) = obj.as_object_mut() {
            map.insert("literature_synthesis_pmid".into(), json!(fam.primary_synthesis_pmid));
            map.insert("literature_synthesis_doi".into(), json!(fam.primary_synthesis_doi));
            map.insert("literature_synthesis_title".into(), json!(lit_title));
            map.insert("literature_synthesis_journal".into(), json!(lit_journal));
            map.insert("literature_synthesis_year".into(), json!(lit_year));
            map.insert("precedent_scope".into(), json!(rspec.precedent_scope));
            map.insert("estimated_step_count".into(), json!(rspec.estimated_step_count));
            map.insert("executed_step_count".into(), rval["executed_step_count"].clone());
            map.insert("route_steps".into(), json!(rspec.route_steps));
            map.insert("chiral_center_count".into(), rval["chiral_center_count"].clone());
            map.insert("unassigned_chiral_centers".into(), rval["unassigned_chiral_centers"].clone());
            map.insert("has_unassigned_stereochemistry_flag".into(), json!(has_unassigned_stereo));
            map.insert("stereochemical_resolution_note".into(), json!(rspec.stereochemical_resolution_note));
            map.insert("rdkit_sa_score".into(), rval["rdkit_sa_score"].clone());
            map.insert("rdkit_product_verified".into(), json!(rdkit_prod_ok));
            map.insert("all_building_blocks_consumed".into(), json!(all_bbs_consumed));
            map.insert("rdkit_route_valid".into(), json!(rdkit_valid));
            map.insert("building_blocks".into(), json!(bb_records));
            map.insert("total_building_blocks".into(), json!(bbs_arr.len()));
            map.insert("commercial_building_blocks_verified".into(), json!(verified_bb_count));
            map.insert("attestation_tier".into(), json!(tier));
            map.insert("gate3_synthesis_pass".into(), json!(synth_pass));
            map.insert(
                "provenance".into(),
                json!({
                    "source_db": "PubChem+ChEMBL+PubMed+ORD_v2+RDKit",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "PubChem_Public_Domain+ChEMBL_CC-BY-SA-3.0+ORD_CC-BY-SA-4.0",
                }),
            );
        }
        let row = stamp_value(
            obj,
            &src_id,
            Some("in_silico"),
            Some("synthesis_availability"),
            LICENSE_LANE_PERMISSIVE,
        )?;
        attestations.push(row);
    }

    let digest_sha = sha256_bytes(serde_json::to_string(&attestations)?.as_bytes());
    let doc = json!({
        "schema_version": "1.0",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "scope_guardrail": "Preclinical synthetic feasibility and reagent availability attestation only. Every route executes atom-balanced RDKit transforms yielding exact target SMILES; PubChem Chemical Vendors exclude PubChem/ChemIDplus; patent counts are deduplicated publication numbers separate from FTO; unassigned stereocenters are blocked.",
        "summary": {
            "total_leads": attestations.len(),
            "tier_counts": tier_counts,
            "passing_synthesis_attestation": attestations.iter().filter(|a| a["gate3_synthesis_pass"].as_bool() == Some(true)).count(),
            "blocked_unassigned_stereo_count": attestations.iter().filter(|a| a["attestation_tier"].as_str() == Some("tier_4_blocked_unassigned_stereo")).count(),
            "parent_patented_count": attestations.iter().filter(|a| a["parent_patent_count"].as_u64().unwrap_or(0) > 0).count(),
            "parent_commercial_vendor_count": attestations.iter().filter(|a| a["parent_has_pubchem_vendors"].as_bool() == Some(true)).count(),
            "literature_verified_count": attestations.iter().filter(|a| a["literature_synthesis_pmid"].is_string()).count(),
            "all_routes_rdkit_product_verified": attestations.iter().all(|a| a["rdkit_product_verified"].as_bool() == Some(true)),
            "all_routes_rdkit_valid": attestations.iter().all(|a| a["rdkit_route_valid"].as_bool() == Some(true)),
        },
        "lead_attestations": attestations,
        "deterministic_digest_sha256": digest_sha,
    });
    write_pretty_json(
        &output_dir.join("g3c_synthesis_availability_attestations.json"),
        &doc,
    )?;
    Ok((leads.len(), tier_counts))
}

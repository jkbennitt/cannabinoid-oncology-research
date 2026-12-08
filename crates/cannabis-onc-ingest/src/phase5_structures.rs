use crate::http::{IngestHttp, run_bounded_concurrent, stamp_value};
use anyhow::{Context, Result, bail};
use cannabis_onc_compute::{
    DockingBox, FoldseekHit, PocketContactResidue, PocketSelectivityColumn, Structure3D,
    compute_docking_box, detect_pocket_residues, kabsch_superpose, map_pdb_residues_to_uniprot,
    map_pocket_selectivity_columns, parse_aligned_fasta, parse_foldseek_tsv,
};
use cannabis_onc_core::LicenseLane;
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, py_round, sha256_bytes, sha256_file,
    utc_now_iso,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

#[derive(Debug, Clone, Copy)]
struct TargetProteinSpec {
    symbol: &'static str,
    uniprot: &'static str,
    name: &'static str,
}

#[derive(Debug, Clone, Copy)]
struct PdbTemplateSpec {
    pdb_id: &'static str,
    symbol: &'static str,
    uniprot: &'static str,
    state: &'static str,
    ligand_resname: &'static str,
    ligand_name: &'static str,
    primary_template: bool,
}

const TARGET_PROTEINS: &[TargetProteinSpec] = &[
    TargetProteinSpec {
        symbol: "CNR2",
        uniprot: "P34972",
        name: "Cannabinoid receptor 2 (CB2)",
    },
    TargetProteinSpec {
        symbol: "CNR1",
        uniprot: "P21554",
        name: "Cannabinoid receptor 1 (CB1)",
    },
    TargetProteinSpec {
        symbol: "GPR55",
        uniprot: "Q9Y2T6",
        name: "G protein-coupled receptor 55 (GPR55)",
    },
];

const PDB_TEMPLATES: &[PdbTemplateSpec] = &[
    PdbTemplateSpec {
        pdb_id: "6PT0",
        symbol: "CNR2",
        uniprot: "P34972",
        state: "active_agonist",
        ligand_resname: "WI5",
        ligand_name: "WIN 55,212-2",
        primary_template: true,
    },
    PdbTemplateSpec {
        pdb_id: "6KPF",
        symbol: "CNR2",
        uniprot: "P34972",
        state: "active_agonist_alt",
        ligand_resname: "E3R",
        ligand_name: "AM12033",
        primary_template: false,
    },
    PdbTemplateSpec {
        pdb_id: "5ZTY",
        symbol: "CNR2",
        uniprot: "P34972",
        state: "inactive_antagonist",
        ligand_resname: "9JU",
        ligand_name: "AM10257",
        primary_template: true,
    },
    PdbTemplateSpec {
        pdb_id: "5XRA",
        symbol: "CNR1",
        uniprot: "P21554",
        state: "active_agonist",
        ligand_resname: "8D3",
        ligand_name: "AM11542",
        primary_template: true,
    },
    PdbTemplateSpec {
        pdb_id: "6N4B",
        symbol: "CNR1",
        uniprot: "P21554",
        state: "active_agonist_alt",
        ligand_resname: "KCA",
        ligand_name: "MDMB-Fubinaca",
        primary_template: false,
    },
    PdbTemplateSpec {
        pdb_id: "5TGZ",
        symbol: "CNR1",
        uniprot: "P21554",
        state: "inactive_antagonist",
        ligand_resname: "ZDG",
        ligand_name: "AM6538",
        primary_template: true,
    },
    PdbTemplateSpec {
        pdb_id: "9GE2",
        symbol: "GPR55",
        uniprot: "Q9Y2T6",
        state: "active_agonist",
        ligand_resname: "A1IKH",
        ligand_name: "ML184",
        primary_template: true,
    },
    PdbTemplateSpec {
        pdb_id: "8ZX5",
        symbol: "GPR55",
        uniprot: "Q9Y2T6",
        state: "inactive_antagonist",
        ligand_resname: "A1D9D",
        ligand_name: "AM251",
        primary_template: true,
    },
    PdbTemplateSpec {
        pdb_id: "8ZX4",
        symbol: "GPR55",
        uniprot: "Q9Y2T6",
        state: "active_endogenous_lpi",
        ligand_resname: "A1D9E",
        ligand_name: "LPI",
        primary_template: false,
    },
];

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StructureFetchConfig {
    pub cache_dir: PathBuf,
    pub structures_out_dir: PathBuf,
    pub output_json: PathBuf,
    pub clustalo_bin: PathBuf,
    pub foldseek_bin: PathBuf,
}

fn parse_fasta_single(fasta: &str) -> Result<(String, String)> {
    let mut header = String::new();
    let mut seq = String::new();
    for line in fasta.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(h) = trimmed.strip_prefix('>') {
            if header.is_empty() {
                header = h.to_string();
            } else {
                break;
            }
        } else {
            seq.push_str(trimmed);
        }
    }
    if seq.is_empty() {
        bail!("empty FASTA sequence");
    }
    Ok((header, seq))
}

async fn resolve_rcsb_receptor_chain(
    http: &IngestHttp,
    cache_dir: &Path,
    pdb_id: &str,
    uniprot: &str,
    entity_count: usize,
) -> Result<String> {
    for eid in 1..=entity_count.max(1) {
        let url = format!("https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{eid}");
        let cache = cache_dir.join(format!("rcsb_{pdb_id}_entity_{eid}.json"));
        let Some(ent) = http.get_json_cached_allow_404(&cache, &url).await? else {
            continue;
        };
        let ids = ent["rcsb_polymer_entity_container_identifiers"]["uniprot_ids"]
            .as_array()
            .cloned()
            .unwrap_or_default();
        if ids.iter().any(|v| v.as_str() == Some(uniprot)) {
            if let Some(chains) = ent["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
                .as_array()
                && let Some(first) = chains.first().and_then(|v| v.as_str())
            {
                return Ok(first.to_string());
            }
            if let Some(chains) = ent["rcsb_polymer_entity_container_identifiers"]["asym_ids"]
                .as_array()
                && let Some(first) = chains.first().and_then(|v| v.as_str())
            {
                return Ok(first.to_string());
            }
        }
    }
    bail!("could not locate UniProt {uniprot} receptor chain in RCSB PDB {pdb_id}")
}

fn remap_pocket_to_uniprot(
    pocket: &[PocketContactResidue],
    pdb_to_uni: &HashMap<i32, usize>,
) -> Vec<PocketContactResidue> {
    let mut best: BTreeMap<i32, PocketContactResidue> = BTreeMap::new();
    for r in pocket {
        let mapped_seq = pdb_to_uni
            .get(&r.res_seq)
            .map(|&u| u as i32)
            .unwrap_or(r.res_seq);
        let entry = best.entry(mapped_seq).or_insert_with(|| PocketContactResidue {
            chain_id: r.chain_id.clone(),
            res_seq: mapped_seq,
            res_name: r.res_name.clone(),
            min_distance_angstrom: r.min_distance_angstrom,
            contact_atom_count: 0,
        });
        if r.min_distance_angstrom < entry.min_distance_angstrom {
            entry.min_distance_angstrom = r.min_distance_angstrom;
        }
        entry.contact_atom_count += r.contact_atom_count;
    }
    let mut out: Vec<_> = best.into_values().collect();
    out.sort_by(|a, b| {
        a.min_distance_angstrom
            .total_cmp(&b.min_distance_angstrom)
            .then_with(|| a.res_seq.cmp(&b.res_seq))
    });
    out
}

fn compute_pairwise_msa_identity(seq_a: &str, seq_b: &str) -> Value {
    let mut matches = 0usize;
    let mut aligned_pairs = 0usize;
    let mut len_a = 0usize;
    let mut len_b = 0usize;
    let total_cols = seq_a.len();
    for (ca, cb) in seq_a.chars().zip(seq_b.chars()) {
        if ca != '-' {
            len_a += 1;
        }
        if cb != '-' {
            len_b += 1;
        }
        if ca != '-' && cb != '-' {
            aligned_pairs += 1;
            if ca == cb {
                matches += 1;
            }
        }
    }
    let shorter = len_a.min(len_b).max(1);
    json!({
        "identical_positions": matches,
        "aligned_non_gap_columns": aligned_pairs,
        "total_alignment_columns": total_cols,
        "overlap_identity": py_round(matches as f64 / aligned_pairs.max(1) as f64, 4),
        "global_identity": py_round(matches as f64 / total_cols.max(1) as f64, 4),
        "shorter_seq_coverage_identity": py_round(matches as f64 / shorter as f64, 4),
    })
}

fn compute_ca_superposition_between(
    label: &str,
    seq_mobile: &str,
    seq_target: &str,
    rec_mobile: &Structure3D,
    rec_target: &Structure3D,
    map_mobile_pdb_to_uni: &HashMap<i32, usize>,
    map_target_pdb_to_uni: &HashMap<i32, usize>,
) -> Result<Value> {
    let mut ca_mobile_uni: HashMap<i32, [f64; 3]> = HashMap::new();
    for (seq, _rn, coord) in rec_mobile.ca_coords_by_residue("A") {
        if let Some(&u) = map_mobile_pdb_to_uni.get(&seq) {
            ca_mobile_uni.insert(u as i32, coord);
        }
    }
    let mut ca_target_uni: HashMap<i32, [f64; 3]> = HashMap::new();
    for (seq, _rn, coord) in rec_target.ca_coords_by_residue("A") {
        if let Some(&u) = map_target_pdb_to_uni.get(&seq) {
            ca_target_uni.insert(u as i32, coord);
        }
    }

    let mut pts_m = Vec::new();
    let mut pts_t = Vec::new();
    let mut pos_m = 0i32;
    let mut pos_t = 0i32;
    for (cm, ct) in seq_mobile.chars().zip(seq_target.chars()) {
        let rm = if cm != '-' {
            pos_m += 1;
            Some(pos_m)
        } else {
            None
        };
        let rt = if ct != '-' {
            pos_t += 1;
            Some(pos_t)
        } else {
            None
        };
        if let (Some(um), Some(ut)) = (rm, rt)
            && let (Some(pm), Some(pt)) = (ca_mobile_uni.get(&um), ca_target_uni.get(&ut))
        {
            pts_m.push(*pm);
            pts_t.push(*pt);
        }
    }
    let sup = kabsch_superpose(&pts_m, &pts_t)
        .with_context(|| format!("Kabsch CA superposition failed for {label}"))?;
    Ok(json!({
        "pair": label,
        "aligned_ca_pairs": pts_m.len(),
        "ca_rmsd_angstrom": py_round(sup.rmsd_angstrom, 4),
    }))
}

pub async fn run_phase5_structure_ingest(cfg: &StructureFetchConfig) -> Result<PathBuf> {
    fs::create_dir_all(&cfg.cache_dir)?;
    fs::create_dir_all(&cfg.structures_out_dir)?;
    if let Some(parent) = cfg.output_json.parent() {
        fs::create_dir_all(parent)?;
    }

    let http = IngestHttp::new(80)?;
    let now_utc = utc_now_iso();

    let mut target_records = Vec::new();
    let mut uniprot_seqs: HashMap<String, String> = HashMap::new();
    let mut af_structures: HashMap<String, (PathBuf, Structure3D, String)> = HashMap::new();
    let mut fasta_bundle = String::new();

    for spec in TARGET_PROTEINS {
        let uni_url = format!("https://rest.uniprot.org/uniprotkb/{}?format=json", spec.uniprot);
        let uni_cache = cfg.cache_dir.join(format!("uniprot_{}.json", spec.uniprot));
        let uni_json = http.get_json_cached(&uni_cache, &uni_url).await?;

        let fasta_url = format!("https://rest.uniprot.org/uniprotkb/{}?format=fasta", spec.uniprot);
        let fasta_cache = cfg.cache_dir.join(format!("uniprot_{}.fasta", spec.uniprot));
        let fasta_text = http.get_text_cached(&fasta_cache, &fasta_url).await?;
        let (_hdr, seq) = parse_fasta_single(&fasta_text)?;
        let fasta_sha = sha256_bytes(fasta_text.as_bytes());
        fasta_bundle.push_str(&format!(">{}_{}\n{}\n", spec.symbol, spec.uniprot, seq));
        uniprot_seqs.insert(spec.uniprot.to_string(), seq.clone());

        let ipr_url = format!(
            "https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/{}/?page_size=50",
            spec.uniprot
        );
        let ipr_cache = cfg.cache_dir.join(format!("interpro_{}.json", spec.uniprot));
        let ipr_json = http.get_json_cached(&ipr_cache, &ipr_url).await?;
        let mut interpro_entries = Vec::new();
        if let Some(results) = ipr_json["results"].as_array() {
            for r in results {
                let acc = r["metadata"]["accession"].as_str().unwrap_or("");
                let name = r["metadata"]["name"].as_str().unwrap_or("");
                let etype = r["metadata"]["type"].as_str().unwrap_or("");
                if !acc.is_empty() {
                    interpro_entries.push(json!({
                        "accession": acc,
                        "name": name,
                        "type": etype,
                    }));
                }
            }
        }

        let af_meta_url = format!("https://alphafold.ebi.ac.uk/api/prediction/{}", spec.uniprot);
        let af_meta_cache = cfg.cache_dir.join(format!("alphafold_meta_{}.json", spec.uniprot));
        let af_meta = http.get_json_cached(&af_meta_cache, &af_meta_url).await?;
        let af_entry = af_meta
            .as_array()
            .and_then(|arr| arr.first())
            .context("AlphaFold API returned empty prediction array")?;
        let af_cif_url = af_entry["cifUrl"]
            .as_str()
            .context("missing cifUrl in AlphaFold API response")?;
        let af_entry_id = af_entry["entryId"]
            .as_str()
            .unwrap_or("AF-UNKNOWN")
            .to_string();
        let af_model_ver = af_entry["latestVersion"].as_i64().unwrap_or(4);
        let af_cif_cache = cfg.cache_dir.join(format!("{af_entry_id}.cif"));
        let af_cif_text = http.get_text_cached(&af_cif_cache, af_cif_url).await?;
        let af_cif_sha = sha256_bytes(af_cif_text.as_bytes());
        let af_struct = Structure3D::parse_mmcif(&af_cif_text)?;
        let (af_clean_rec, _) = af_struct.extract_clean_receptor_and_ligand("A", None)?;
        let ca_list = af_clean_rec.ca_coords_by_residue("A");
        let plddt_vals: Vec<f64> = af_clean_rec
            .atoms
            .iter()
            .filter(|a| a.atom_name == "CA")
            .map(|a| a.b_factor)
            .collect();
        let mean_plddt = if plddt_vals.is_empty() {
            0.0
        } else {
            plddt_vals.iter().sum::<f64>() / plddt_vals.len() as f64
        };
        let frac_ge_70 = if plddt_vals.is_empty() {
            0.0
        } else {
            plddt_vals.iter().filter(|&&v| v >= 70.0).count() as f64 / plddt_vals.len() as f64
        };
        let frac_ge_90 = if plddt_vals.is_empty() {
            0.0
        } else {
            plddt_vals.iter().filter(|&&v| v >= 90.0).count() as f64 / plddt_vals.len() as f64
        };

        let af_out_name = format!("{af_entry_id}_receptor.pdb");
        let af_out_path = cfg.structures_out_dir.join(&af_out_name);
        fs::write(&af_out_path, af_clean_rec.to_pdb_string())?;
        let af_pdb_sha = sha256_file(&af_out_path)?;
        af_structures.insert(
            spec.uniprot.to_string(),
            (af_out_path.clone(), af_clean_rec, af_entry_id.clone()),
        );

        let mut tm_regions = Vec::new();
        if let Some(features) = uni_json["features"].as_array() {
            for feat in features {
                if feat["type"].as_str() == Some("Transmembrane") {
                    let start = feat["location"]["start"]["value"].as_i64();
                    let end = feat["location"]["end"]["value"].as_i64();
                    let desc = feat["description"].as_str().unwrap_or("");
                    if let (Some(s), Some(e)) = (start, end) {
                        tm_regions.push(json!({
                            "start": s,
                            "end": e,
                            "description": desc,
                        }));
                    }
                }
            }
        }

        let rec = stamp_value(
            json!({
                "symbol": spec.symbol,
                "uniprot_accession": spec.uniprot,
                "name": spec.name,
                "sequence_length_aa": seq.len(),
                "sequence_sha256": sha256_bytes(seq.as_bytes()),
                "uniprot_fasta_sha256": fasta_sha,
                "sequence": seq,
                "transmembrane_helices": tm_regions,
                "interpro_domains": interpro_entries,
                "alphafold_entry_id": af_entry_id,
                "alphafold_version": af_model_ver,
                "alphafold_raw_cif_sha256": af_cif_sha,
                "alphafold_clean_pdb_relpath": format!("data/curated/phase5_structures/{af_out_name}"),
                "alphafold_clean_pdb_sha256": af_pdb_sha,
                "alphafold_ca_residues": ca_list.len(),
                "alphafold_mean_plddt": py_round(mean_plddt, 2),
                "alphafold_frac_plddt_ge_70": py_round(frac_ge_70, 4),
                "alphafold_frac_plddt_ge_90": py_round(frac_ge_90, 4),
                "retrieved_utc": now_utc,
            }),
            &format!("UniProt+InterPro+AlphaFoldDB:{}", spec.uniprot),
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        target_records.push(rec);
    }

    let fasta_in_path = cfg.cache_dir.join("cb2_cb1_gpr55.fasta");
    let fasta_out_path = cfg.cache_dir.join("cb2_cb1_gpr55_msa.fasta");
    fs::write(&fasta_in_path, &fasta_bundle)?;
    let clustal_out = Command::new(&cfg.clustalo_bin)
        .args([
            "-i",
            &fasta_in_path.to_string_lossy(),
            "-o",
            &fasta_out_path.to_string_lossy(),
            "--force",
            "--outfmt=fasta",
        ])
        .output()
        .with_context(|| format!("failed to run clustalo at {}", cfg.clustalo_bin.display()))?;
    if !clustal_out.status.success() {
        bail!(
            "clustalo failed: {}",
            String::from_utf8_lossy(&clustal_out.stderr)
        );
    }
    let msa_fasta = fs::read_to_string(&fasta_out_path)?;
    let msa_seqs = parse_aligned_fasta(&msa_fasta)?;

    let msa_cb2 = msa_seqs
        .iter()
        .find(|s| s.id.contains("P34972"))
        .context("missing CB2 in MSA")?
        .sequence
        .clone();
    let msa_cb1 = msa_seqs
        .iter()
        .find(|s| s.id.contains("P21554"))
        .context("missing CB1 in MSA")?
        .sequence
        .clone();
    let msa_gpr55 = msa_seqs
        .iter()
        .find(|s| s.id.contains("Q9Y2T6"))
        .context("missing GPR55 in MSA")?
        .sequence
        .clone();

    let fetched_pdbs = run_bounded_concurrent(
        PDB_TEMPLATES.to_vec(),
        4,
        {
            let cache_dir = cfg.cache_dir.clone();
            move |tpl| {
                let cache_dir = cache_dir.clone();
                async move {
                    let h = IngestHttp::new(60)?;
                    let entry_url = format!("https://data.rcsb.org/rest/v1/core/entry/{}", tpl.pdb_id);
                    let entry_cache = cache_dir.join(format!("rcsb_entry_{}.json", tpl.pdb_id));
                    let entry_json = h.get_json_cached(&entry_cache, &entry_url).await?;

                    let entity_count = entry_json["rcsb_entry_info"]["polymer_entity_count"]
                        .as_u64()
                        .unwrap_or(4) as usize;
                    let chain_id = resolve_rcsb_receptor_chain(
                        &h,
                        &cache_dir,
                        tpl.pdb_id,
                        tpl.uniprot,
                        entity_count,
                    )
                    .await?;

                    let cif_url = format!("https://files.rcsb.org/download/{}.cif", tpl.pdb_id);
                    let cif_cache = cache_dir.join(format!("rcsb_{}.cif", tpl.pdb_id));
                    let cif_text = h.get_text_cached(&cif_cache, &cif_url).await?;

                    let chem_url = format!(
                        "https://data.rcsb.org/rest/v1/core/chemcomp/{}",
                        tpl.ligand_resname
                    );
                    let chem_cache = cache_dir.join(format!("rcsb_chem_{}.json", tpl.ligand_resname));
                    let chem_json = h.get_json_cached_allow_404(&chem_cache, &chem_url).await?;

                    Ok((tpl, entry_json, chain_id, cif_text, chem_json))
                }
            }
        },
    )
    .await?;

    let mut template_records = Vec::new();
    let mut cleaned_receptors: HashMap<String, (PathBuf, Structure3D, HashMap<i32, usize>)> =
        HashMap::new();
    let mut uni_pockets: HashMap<String, Vec<PocketContactResidue>> = HashMap::new();
    let mut docking_boxes: BTreeMap<String, DockingBox> = BTreeMap::new();

    for (tpl, entry_json, chain_id, cif_text, chem_json) in fetched_pdbs {
        let raw_cif_sha = sha256_bytes(cif_text.as_bytes());
        let parsed = Structure3D::parse_mmcif(&cif_text)
            .with_context(|| format!("failed to parse mmCIF for {}", tpl.pdb_id))?;
        let (mut clean_rec, clean_lig_opt) =
            parsed.extract_clean_receptor_and_ligand(&chain_id, Some(tpl.ligand_resname))?;
        clean_rec
            .atoms
            .retain(|a| (1..1000).contains(&a.res_seq));
        let clean_lig = clean_lig_opt.context("expected orthosteric ligand")?;

        let rec_fname = format!("{}_{}_{}_receptor.pdb", tpl.pdb_id, tpl.symbol, tpl.state);
        let lig_fname = format!("{}_{}_{}_ligand.pdb", tpl.pdb_id, tpl.symbol, tpl.state);
        let rec_path = cfg.structures_out_dir.join(&rec_fname);
        let lig_path = cfg.structures_out_dir.join(&lig_fname);
        fs::write(&rec_path, clean_rec.to_pdb_string())?;
        fs::write(&lig_path, clean_lig.to_pdb_string())?;
        let rec_sha = sha256_file(&rec_path)?;
        let lig_sha = sha256_file(&lig_path)?;

        let pdb_seq = clean_rec.extract_residue_sequence("A");
        let uni_seq = uniprot_seqs
            .get(tpl.uniprot)
            .context("missing UniProt sequence")?;
        let pdb_to_uni = map_pdb_residues_to_uniprot(&pdb_seq, uni_seq);

        let raw_pocket = detect_pocket_residues(&clean_rec.atoms, &clean_lig.atoms, 4.5);
        let uni_pocket = remap_pocket_to_uniprot(&raw_pocket, &pdb_to_uni);
        let dbox = compute_docking_box(&clean_lig.atoms, 10.0, 22.0)?;

        let box_key = format!("{}_{}", tpl.symbol, tpl.state);
        docking_boxes.insert(box_key.clone(), dbox);
        uni_pockets.insert(format!("{}_{}", tpl.pdb_id, tpl.state), uni_pocket.clone());
        cleaned_receptors.insert(
            tpl.pdb_id.to_string(),
            (rec_path.clone(), clean_rec.clone(), pdb_to_uni),
        );

        let resolution = entry_json["rcsb_entry_info"]["resolution_combined"]
            .as_array()
            .and_then(|arr| arr.first())
            .and_then(|v| v.as_f64());
        let method = entry_json["exptl"]
            .as_array()
            .and_then(|arr| arr.first())
            .and_then(|v| v["method"].as_str())
            .unwrap_or("UNKNOWN");
        let pmid = entry_json["rcsb_primary_citation"]["pdbx_database_id_PubMed"].as_i64();
        let doi = entry_json["rcsb_primary_citation"]["pdbx_database_id_DOI"].as_str();
        let title = entry_json["struct"]["title"].as_str().unwrap_or("");
        let ligand_smiles = chem_json
            .as_ref()
            .and_then(|c| c["rcsb_chem_comp_descriptor"]["smilesstereo"].as_str())
            .or_else(|| {
                chem_json
                    .as_ref()
                    .and_then(|c| c["rcsb_chem_comp_descriptor"]["smiles"].as_str())
            });
        let ligand_inchikey = chem_json
            .as_ref()
            .and_then(|c| c["rcsb_chem_comp_descriptor"]["inchikey"].as_str());

        let rec = stamp_value(
            json!({
                "pdb_id": tpl.pdb_id,
                "symbol": tpl.symbol,
                "uniprot_accession": tpl.uniprot,
                "state": tpl.state,
                "primary_template": tpl.primary_template,
                "receptor_auth_asym_id": chain_id,
                "experimental_method": method,
                "resolution_angstrom": resolution,
                "title": title,
                "primary_pmid": pmid,
                "primary_doi": doi,
                "ligand_resname": tpl.ligand_resname,
                "ligand_name": tpl.ligand_name,
                "ligand_smiles": ligand_smiles,
                "ligand_inchikey": ligand_inchikey,
                "raw_mmcif_sha256": raw_cif_sha,
                "clean_receptor_pdb_relpath": format!("data/curated/phase5_structures/{rec_fname}"),
                "clean_receptor_pdb_sha256": rec_sha,
                "clean_ligand_pdb_relpath": format!("data/curated/phase5_structures/{lig_fname}"),
                "clean_ligand_pdb_sha256": lig_sha,
                "receptor_ca_count": clean_rec.ca_coords_by_residue("A").len(),
                "ligand_heavy_atom_count": clean_lig.atoms.iter().filter(|a| a.element != "H").count(),
                "pocket_residue_count_4_5a": uni_pocket.len(),
                "pocket_residues_uniprot": uni_pocket,
                "docking_box": dbox,
                "retrieved_utc": now_utc,
            }),
            &format!("RCSB_PDB:{}", tpl.pdb_id),
            Some("experimental"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        template_records.push(rec);
    }

    let foldseek_dir = cfg.cache_dir.join("foldseek_in");
    let foldseek_tmp = cfg.cache_dir.join("foldseek_tmp");
    if foldseek_dir.exists() {
        fs::remove_dir_all(&foldseek_dir)?;
    }
    if foldseek_tmp.exists() {
        fs::remove_dir_all(&foldseek_tmp)?;
    }
    fs::create_dir_all(&foldseek_dir)?;
    fs::create_dir_all(&foldseek_tmp)?;

    for (pdb_id, (path, _, _)) in &cleaned_receptors {
        let name = path.file_name().context("missing receptor filename")?;
        fs::copy(path, foldseek_dir.join(name))?;
        let _ = pdb_id;
    }
    for (path, _, _) in af_structures.values() {
        let name = path.file_name().context("missing AF filename")?;
        fs::copy(path, foldseek_dir.join(name))?;
    }
    let foldseek_tsv_path = cfg.cache_dir.join("foldseek_all_vs_all.tsv");
    let fs_out = Command::new(&cfg.foldseek_bin)
        .args([
            "easy-search",
            &foldseek_dir.to_string_lossy(),
            &foldseek_dir.to_string_lossy(),
            &foldseek_tsv_path.to_string_lossy(),
            &foldseek_tmp.to_string_lossy(),
            "--exhaustive-search",
            "1",
            "-e",
            "1000",
            "--format-output",
            "query,target,fident,alnlen,qcov,tcov,evalue,bits,alntmscore,rmsd",
        ])
        .output()
        .with_context(|| format!("failed to run foldseek at {}", cfg.foldseek_bin.display()))?;
    if !fs_out.status.success() {
        bail!(
            "foldseek easy-search failed: {}",
            String::from_utf8_lossy(&fs_out.stderr)
        );
    }
    let foldseek_tsv = fs::read_to_string(&foldseek_tsv_path)?;
    let foldseek_hits: Vec<FoldseekHit> = parse_foldseek_tsv(&foldseek_tsv)
        .into_iter()
        .filter(|h| h.query != h.target)
        .collect();

    let cb2_act = &cleaned_receptors["6PT0"];
    let cb2_inact = &cleaned_receptors["5ZTY"];
    let cb1_act = &cleaned_receptors["5XRA"];
    let cb1_inact = &cleaned_receptors["5TGZ"];
    let gpr55_act = &cleaned_receptors["9GE2"];
    let (_, af_gpr55, _) = &af_structures["Q9Y2T6"];
    let af_gpr55_map = map_pdb_residues_to_uniprot(
        &af_gpr55.extract_residue_sequence("A"),
        &uniprot_seqs["Q9Y2T6"],
    );

    let superpositions = vec![
        compute_ca_superposition_between(
            "CB2_active_6PT0_vs_CB2_inactive_5ZTY",
            &msa_cb2,
            &msa_cb2,
            &cb2_act.1,
            &cb2_inact.1,
            &cb2_act.2,
            &cb2_inact.2,
        )?,
        compute_ca_superposition_between(
            "CB2_active_6PT0_vs_CB1_active_5XRA",
            &msa_cb2,
            &msa_cb1,
            &cb2_act.1,
            &cb1_act.1,
            &cb2_act.2,
            &cb1_act.2,
        )?,
        compute_ca_superposition_between(
            "CB2_inactive_5ZTY_vs_CB1_inactive_5TGZ",
            &msa_cb2,
            &msa_cb1,
            &cb2_inact.1,
            &cb1_inact.1,
            &cb2_inact.2,
            &cb1_inact.2,
        )?,
        compute_ca_superposition_between(
            "CB2_active_6PT0_vs_GPR55_active_9GE2",
            &msa_cb2,
            &msa_gpr55,
            &cb2_act.1,
            &gpr55_act.1,
            &cb2_act.2,
            &gpr55_act.2,
        )?,
        compute_ca_superposition_between(
            "GPR55_active_9GE2_vs_GPR55_AlphaFold",
            &msa_gpr55,
            &msa_gpr55,
            &gpr55_act.1,
            af_gpr55,
            &gpr55_act.2,
            &af_gpr55_map,
        )?,
    ];

    let cb2_act_pocket = &uni_pockets["6PT0_active_agonist"];
    let cb2_inact_pocket = &uni_pockets["5ZTY_inactive_antagonist"];
    let cb1_act_pocket = &uni_pockets["5XRA_active_agonist"];
    let gpr55_act_pocket = &uni_pockets["9GE2_active_agonist"];

    let selectivity_cols: Vec<PocketSelectivityColumn> = map_pocket_selectivity_columns(
        &msa_seqs,
        cb2_act_pocket,
        cb2_inact_pocket,
        cb1_act_pocket,
        gpr55_act_pocket,
    )?;

    let mut selectivity_rows = Vec::with_capacity(selectivity_cols.len());
    let mut cb2_selectivity_drivers = Vec::new();
    let mut conserved_cb2_cb1_residues = Vec::new();
    let mut gpr55_divergent_residues = Vec::new();

    for col in &selectivity_cols {
        let mut row_val = serde_json::to_value(col)?;
        if let Some(obj) = row_val.as_object_mut() {
            let cb2_tag = col
                .cb2_res_seq
                .map(|r| format!("{}{}", col.cb2_aa, r))
                .unwrap_or_else(|| "-".to_string());
            let cb1_tag = col
                .cb1_res_seq
                .map(|r| format!("{}{}", col.cb1_aa, r))
                .unwrap_or_else(|| "-".to_string());
            let gpr55_tag = col
                .gpr55_res_seq
                .map(|r| format!("{}{}", col.gpr55_aa, r))
                .unwrap_or_else(|| "-".to_string());
            obj.insert("cb2_label".to_string(), json!(cb2_tag));
            obj.insert("cb1_label".to_string(), json!(cb1_tag));
            obj.insert("gpr55_label".to_string(), json!(gpr55_tag));
            if col.conservation_class == "cb2_cb1_selectivity_driver"
                && (col.cb2_in_active_pocket || col.cb2_in_inactive_pocket)
            {
                cb2_selectivity_drivers.push(json!({
                    "cb2": cb2_tag,
                    "cb1": cb1_tag,
                    "gpr55": gpr55_tag,
                    "cb2_in_active_pocket": col.cb2_in_active_pocket,
                    "cb2_in_inactive_pocket": col.cb2_in_inactive_pocket,
                    "cb2_min_dist_angstrom": col.cb2_min_dist_angstrom,
                }));
            } else if matches!(
                col.conservation_class.as_str(),
                "conserved_cb2_cb1" | "conserved_all_three"
            ) && col.cb2_in_active_pocket
            {
                conserved_cb2_cb1_residues.push(cb2_tag);
            }
            if col.cb2_aa != col.gpr55_aa && col.gpr55_in_active_pocket {
                gpr55_divergent_residues.push(gpr55_tag);
            }
        }
        let stamped = stamp_value(
            row_val,
            &format!("ClustalO+PocketMap:col_{}", col.alignment_column),
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        selectivity_rows.push(stamped);
    }

    let cb2_cb1_fs = foldseek_hits
        .iter()
        .find(|h| h.query.contains("6PT0") && h.target.contains("5XRA"));
    let cb2_gpr55_fs = foldseek_hits
        .iter()
        .find(|h| h.query.contains("6PT0") && h.target.contains("9GE2"));
    let cb2_cb1_msa = compute_pairwise_msa_identity(&msa_cb2, &msa_cb1);
    let cb2_gpr55_msa = compute_pairwise_msa_identity(&msa_cb2, &msa_gpr55);

    let positive_controls_ok = cb2_cb1_fs
        .and_then(|h| h.alntmscore)
        .is_some_and(|tm| tm >= 0.70)
        && cb2_gpr55_fs
            .and_then(|h| h.alntmscore)
            .is_some_and(|tm| tm >= 0.50)
        && !cb2_selectivity_drivers.is_empty()
        && cb2_gpr55_msa["overlap_identity"]
            .as_f64()
            .is_some_and(|id| id < 0.25);

    if !positive_controls_ok {
        bail!(
            "Stage 5a positive controls failed: check Foldseek TM-scores and CB2/CB1/GPR55 pocket divergence"
        );
    }

    let cb2_act_set: BTreeSet<i32> = cb2_act_pocket.iter().map(|r| r.res_seq).collect();
    let cb2_inact_set: BTreeSet<i32> = cb2_inact_pocket.iter().map(|r| r.res_seq).collect();
    let shared_active_inactive: Vec<i32> = cb2_act_set.intersection(&cb2_inact_set).copied().collect();
    let active_only_cb2: Vec<i32> = cb2_act_set.difference(&cb2_inact_set).copied().collect();
    let inactive_only_cb2: Vec<i32> = cb2_inact_set.difference(&cb2_act_set).copied().collect();

    let mut report = json!({
        "schema_version": "1.0",
        "generated_utc": now_utc,
        "license_lane": LicenseLane::PermissiveCore,
        "evidence_tier": "in_silico",
        "scope_guardrail": "Structural pocket conservation and selectivity mapping only. In silico hypotheses; not clinical efficacy or treatment guidance.",
        "targets": target_records,
        "experimental_templates": template_records,
        "msa": {
            "tool": "Clustal Omega 1.2.4",
            "aligned_fasta": msa_fasta,
            "pairwise_identity": {
                "CB2_vs_CB1": cb2_cb1_msa,
                "CB2_vs_GPR55": cb2_gpr55_msa,
                "CB1_vs_GPR55": compute_pairwise_msa_identity(&msa_cb1, &msa_gpr55),
            }
        },
        "foldseek_structural_alignments": foldseek_hits,
        "kabsch_ca_superpositions": superpositions,
        "agonist_vs_antagonist_cb2_pocket_comparison": {
            "active_template": "6PT0",
            "inactive_template": "5ZTY",
            "shared_pocket_uniprot_positions": shared_active_inactive,
            "active_only_uniprot_positions": active_only_cb2,
            "inactive_only_uniprot_positions": inactive_only_cb2,
        },
        "pocket_selectivity_columns": selectivity_rows,
        "cb2_selectivity_driver_residues": cb2_selectivity_drivers,
        "conserved_cb2_cb1_pocket_residues": conserved_cb2_cb1_residues,
        "gpr55_divergent_pocket_residues": gpr55_divergent_residues,
        "docking_boxes": docking_boxes,
        "positive_controls": {
            "cb2_cb1_shared_7tm_fold_tm_gt_0_70": cb2_cb1_fs.and_then(|h| h.alntmscore),
            "cb2_gpr55_distant_orphan_tm_gt_0_50": cb2_gpr55_fs.and_then(|h| h.alntmscore),
            "cb2_gpr55_seq_identity_lt_0_25": cb2_gpr55_msa["overlap_identity"],
            "cb2_selectivity_driver_count": cb2_selectivity_drivers.len(),
            "all_passed": positive_controls_ok,
        },
        "deterministic_digest_sha256": ""
    });

    if let Some(obj) = report.as_object_mut() {
        obj.remove("deterministic_digest_sha256");
        let digest = canonical_row_sha256(obj);
        obj.insert("deterministic_digest_sha256".to_string(), json!(digest));
    }

    let rendered = format!("{}\n", serde_json::to_string_pretty(&report)?);
    fs::write(&cfg.output_json, rendered)
        .with_context(|| format!("failed to write {}", cfg.output_json.display()))?;
    Ok(cfg.output_json.clone())
}

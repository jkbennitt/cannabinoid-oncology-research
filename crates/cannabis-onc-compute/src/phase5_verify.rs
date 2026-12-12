use crate::phase5_cofolding::{CofoldingReport, compute_pdb_complex_plif, recompute_cofolding_digest};
use crate::phase5_docking::{
    DECOY_MIN_GAP_KCAL, DockingRankingsReport, REDOCK_MAX_RMSD_ANGSTROM, classify_strain_tier,
    compute_structural_score, recompute_docking_digest,
};
use crate::phase5_md::{MdStabilityReport, evaluate_md_stability, recompute_md_digest};
use crate::structure3d::{
    PocketContactResidue, Structure3D, compute_plif_contacts, detect_pocket_residues,
    kabsch_superpose, map_pdb_residues_to_uniprot, parse_aligned_fasta,
};
use crate::{VirtualScreenReport, load_and_verify_manifest};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::checkpoint::{PHASE4_BASELINE_COMMIT, PHASE5_STEPS, verify_phase5_checkpoint};
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, is_close, py_round, sha256_file, utc_now_iso,
};
use cannabis_onc_core::{EvidenceTier, LicenseLane, tabular};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const PNG_MAGIC: &[u8; 8] = b"\x89PNG\r\n\x1a\n";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Phase5ToolPinsConfig {
    pub schema_version: String,
    pub phase5_steps: Vec<String>,
    pub phase4_baseline_commit: String,
    pub forbidden_clinical_or_hype_phrases: Vec<String>,
    pub required_license_files: Vec<String>,
    pub boltz2_weight_sha256: BTreeMap<String, String>,
    pub boltz2_msa_reference_sha256: BTreeMap<String, String>,
    pub pinned_tools: BTreeMap<String, Value>,
}

pub fn load_phase5_tool_pins(repo_root: &Path) -> Result<Phase5ToolPinsConfig> {
    let path = repo_root
        .join("data")
        .join("config")
        .join("phase5_tool_pins.json");
    let raw = fs::read_to_string(&path)
        .with_context(|| format!("reading {}", path.display()))?;
    serde_json::from_str(&raw).with_context(|| format!("parsing {}", path.display()))
}

fn check_forbidden_phrases(text: &str, label: &str, phrases: &[String]) -> Result<()> {
    let lower = text.to_ascii_lowercase();
    for phrase in phrases {
        if phrase == "/Users/" {
            if text.contains("/Users/") {
                bail!("{label} contains machine-local /Users/ path");
            }
        } else if lower.contains(&phrase.to_ascii_lowercase()) {
            bail!("{label} contains forbidden clinical/hype phrase '{phrase}'");
        }
    }
    Ok(())
}

fn verify_row_hash(val: &Value, label: &str) -> Result<()> {
    let obj = val
        .as_object()
        .with_context(|| format!("{label} must be JSON object"))?;
    let recorded = obj
        .get("provenance_sha256")
        .and_then(|v| v.as_str())
        .with_context(|| format!("{label} missing provenance_sha256"))?;
    let expected = canonical_row_sha256(obj);
    if recorded != expected {
        bail!("{label} provenance_sha256 mismatch: {recorded} != {expected}");
    }
    Ok(())
}

pub fn verify_immutable_record_vs_baseline(repo_root: &Path) -> Result<()> {
    let gate3_md_path = repo_root
        .join("docs")
        .join("gate_decisions")
        .join("gate3.md");
    if gate3_md_path.exists() {
        let g3_text = fs::read_to_string(&gate3_md_path)?;
        if !g3_text.contains("passed_maintainer_approved")
            || !g3_text.contains("jkbennitt (Jason Bennitt), maintainer")
            || !g3_text.contains("| Confirmed CNS Pick (`TCGA-GBM`) | `vcan_05934` |")
            || !g3_text.contains("| Confirmed Peripheral Pick (`TCGA-PAAD` / `TCGA-BRCA`) | `vcan_00845` |")
            || !g3_text.contains("within_band_no_lock_carried_jointly")
            || !g3_text.contains("Phase 6 Entry Wet-Lab Gates")
            || g3_text.contains("pending_maintainer_review")
        {
            bail!("docs/gate_decisions/gate3.md does not match confirmed Gate 3 maintainer decision record");
        }
    }
    let immutable_paths = [
        "docs/gate_decisions/gate1.md",
        "docs/gate_decisions/gate2.md",
        "dossiers/gate1_pancancer_ranking.md",
        "dossiers/gate2_specificity_filter.md",
        "dossiers/phase4_qsar_screening.md",
    ];
    for rel in immutable_paths {
        let spec = format!("{PHASE4_BASELINE_COMMIT}:{rel}");
        let out = Command::new("git")
            .args(["show", &spec])
            .current_dir(repo_root)
            .output()
            .with_context(|| format!("running git show {spec}"))?;
        if !out.status.success() {
            bail!(
                "git show {spec} failed: {}",
                String::from_utf8_lossy(&out.stderr)
            );
        }
        let disk = fs::read(repo_root.join(rel))
            .with_context(|| format!("reading immutable file {rel}"))?;
        if disk != out.stdout {
            bail!("immutable record {rel} drifted from Phase 4 baseline commit {PHASE4_BASELINE_COMMIT}");
        }
    }
    Ok(())
}

fn verify_licenses_env_and_subprocess_isolation(
    repo_root: &Path,
    pins: &Phase5ToolPinsConfig,
) -> Result<()> {
    let required_set: BTreeSet<&str> = pins
        .required_license_files
        .iter()
        .map(String::as_str)
        .collect();
    for rel in &pins.required_license_files {
        let lp = repo_root.join(rel);
        if !lp.is_file() {
            bail!("missing required Phase 5 license file: {rel}");
        }
        let sz = fs::metadata(&lp)?.len();
        if sz < 80 {
            bail!("license file {rel} is unexpectedly empty ({sz} bytes)");
        }
    }
    for (tool_name, info) in &pins.pinned_tools {
        let scope = info["license_scope"]
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("pinned_tools.{tool_name} missing non-empty license_scope"))?;
        let _ = scope;
        let declared_license = info["license"]
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("pinned_tools.{tool_name} missing license string"))?;
        let files = info["license_files"]
            .as_array()
            .filter(|a| !a.is_empty())
            .with_context(|| format!("pinned_tools.{tool_name} missing license_files array"))?;
        let mut combined_license = String::new();
        for fval in files {
            let rel = fval
                .as_str()
                .with_context(|| format!("pinned_tools.{tool_name} invalid license_files entry"))?;
            if !required_set.contains(rel) {
                bail!("pinned_tools.{tool_name} license_file {rel} missing from required_license_files");
            }
            let fp = repo_root.join(rel);
            if !fp.is_file() || fs::metadata(&fp)?.len() < 200 {
                bail!("pinned_tools.{tool_name} license file invalid: {rel}");
            }
            combined_license.push_str(&fs::read_to_string(&fp)?.to_ascii_lowercase());
            combined_license.push('\n');
        }
        let decl_upper = declared_license.to_ascii_uppercase();
        if decl_upper.contains("MIT")
            && !combined_license.contains("mit license")
            && !combined_license.contains("permission is hereby granted, free of charge")
        {
            bail!("pinned_tools.{tool_name} declares MIT but license_files lack MIT text");
        }
        if decl_upper.contains("LGPL") && !combined_license.contains("lesser general public license") {
            bail!("pinned_tools.{tool_name} declares LGPL but license_files lack LGPL text");
        }
        if decl_upper.replace("LGPL", "").contains("GPL")
            && !combined_license.contains("gnu general public license")
        {
            bail!("pinned_tools.{tool_name} declares GPL but license_files lack GPL text");
        }
        if decl_upper.contains("APACHE") && !combined_license.contains("apache license") {
            bail!("pinned_tools.{tool_name} declares Apache but license_files lack Apache text");
        }
        if decl_upper.contains("BSD")
            && !decl_upper.contains("PYMOL")
            && !combined_license.contains("redistribution and use")
        {
            bail!("pinned_tools.{tool_name} declares BSD but license_files lack BSD text");
        }
        if decl_upper.contains("MPL") && !combined_license.contains("mozilla public license") {
            bail!("pinned_tools.{tool_name} declares MPL but license_files lack MPL text");
        }
        if decl_upper.contains("PYMOL") && !combined_license.contains("pymol") {
            bail!("pinned_tools.{tool_name} declares PyMOL license but license_files lack PyMOL text");
        }
    }
    if pins.boltz2_msa_reference_sha256.len() < 3 {
        bail!("phase5_tool_pins.json must pin reference MSAs for CNR2, CNR1, GPR55");
    }
    for (sym, exp_sha) in &pins.boltz2_msa_reference_sha256 {
        let msa_path = repo_root
            .join("data")
            .join("curated")
            .join("phase5_msa")
            .join(format!("{sym}.csv"));
        if !msa_path.is_file() {
            bail!("missing pinned Boltz-2 MSA file: {}", msa_path.display());
        }
        let actual_sha = sha256_file(&msa_path)?;
        if &actual_sha != exp_sha {
            bail!(
                "pinned Boltz-2 MSA {} SHA-256 mismatch: {actual_sha} != {exp_sha}",
                msa_path.display()
            );
        }
    }
    for rel in ["kernels/phase5_env/pixi.toml", "kernels/phase5_env/pixi.lock"] {
        let ep = repo_root.join(rel);
        if !ep.is_file() || fs::metadata(&ep)?.len() < 200 {
            bail!("missing pinned pixi environment file: {rel}");
        }
    }
    let is_forbidden_mod = |m: &str| -> bool {
        m == "openbabel"
            || m.starts_with("openbabel.")
            || m == "meeko"
            || m.starts_with("meeko.")
    };
    let kernels_dir = repo_root.join("kernels");
    if kernels_dir.is_dir() {
        for entry in fs::read_dir(&kernels_dir)? {
            let p = entry?.path();
            let fname = p.file_name().and_then(|s| s.to_str()).unwrap_or("");
            if fname.starts_with("phase5") && fname.ends_with(".py") {
                let txt = fs::read_to_string(&p)?;
                if txt.contains(".scratch/phase5/pixi-env") {
                    bail!("unpinned .scratch/phase5/pixi-env default path in {fname}");
                }
                for (ln, line) in txt.lines().enumerate() {
                    let code = line.split('#').next().unwrap_or("");
                    for stmt in code.split(';') {
                        let t = stmt.trim();
                        if let Some(rest) = t.strip_prefix("import ") {
                            for part in rest.split(',') {
                                let mod_name = part
                                    .trim()
                                    .split(" as ")
                                    .next()
                                    .unwrap_or("")
                                    .trim();
                                if is_forbidden_mod(mod_name) {
                                    bail!(
                                        "GPL/LGPL subprocess isolation violation in {}:{}: '{t}'",
                                        fname,
                                        ln + 1
                                    );
                                }
                            }
                        } else if let Some(rest) = t.strip_prefix("from ") {
                            let mod_name = rest.split_whitespace().next().unwrap_or("");
                            if is_forbidden_mod(mod_name) {
                                bail!(
                                    "GPL/LGPL subprocess isolation violation in {}:{}: '{t}'",
                                    fname,
                                    ln + 1
                                );
                            }
                        }
                        if (t.contains("import_module(") || t.contains("__import__("))
                            && (t.contains("\"openbabel\"")
                                || t.contains("'openbabel'")
                                || t.contains("\"meeko\"")
                                || t.contains("'meeko'"))
                        {
                            bail!(
                                "GPL/LGPL dynamic import violation in {}:{}: '{t}'",
                                fname,
                                ln + 1
                            );
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn nearest_heavy_atom_rmsd(mobile: &[[f64; 3]], reference: &[[f64; 3]]) -> Result<f64> {
    if mobile.is_empty() || reference.is_empty() {
        bail!("nearest_heavy_atom_rmsd requires non-empty heavy coordinate sets");
    }
    let mut sum_sq = 0.0;
    for p in mobile {
        let mut min_d2 = f64::INFINITY;
        for q in reference {
            let dx = p[0] - q[0];
            let dy = p[1] - q[1];
            let dz = p[2] - q[2];
            let d2 = dx * dx + dy * dy + dz * dz;
            if d2 < min_d2 {
                min_d2 = d2;
            }
        }
        sum_sq += min_d2;
    }
    Ok((sum_sq / mobile.len() as f64).sqrt())
}

fn coords_centroid(pts: &[[f64; 3]]) -> [f64; 3] {
    let n = pts.len().max(1) as f64;
    let mut c = [0.0; 3];
    for p in pts {
        c[0] += p[0];
        c[1] += p[1];
        c[2] += p[2];
    }
    [c[0] / n, c[1] / n, c[2] / n]
}

fn load_lig_heavy_coords(pdb_path: &Path) -> Result<Vec<[f64; 3]>> {
    let txt = fs::read_to_string(pdb_path)
        .with_context(|| format!("reading PDB {}", pdb_path.display()))?;
    let st = Structure3D::parse_pdb(&txt)?;
    let coords: Vec<[f64; 3]> = st
        .atoms
        .iter()
        .filter(|a| {
            let is_h = a.element.eq_ignore_ascii_case("H") || a.atom_name.starts_with('H');
            a.record_kind == "HETATM" && !is_h
        })
        .map(|a| a.coords)
        .collect();
    if coords.is_empty() {
        bail!("no HETATM heavy atoms in {}", pdb_path.display());
    }
    Ok(coords)
}

fn load_ca_coords_map(pdb_path: &Path) -> Result<BTreeMap<i32, [f64; 3]>> {
    let txt = fs::read_to_string(pdb_path)
        .with_context(|| format!("reading PDB {}", pdb_path.display()))?;
    let st = Structure3D::parse_pdb(&txt)?;
    let mut out = BTreeMap::new();
    for (res_seq, _, coord) in st.ca_coords_by_residue("A") {
        out.insert(res_seq, coord);
    }
    Ok(out)
}

fn recompute_ca_rmsd_over_msa_pair(
    seq_a: &str,
    seq_b: &str,
    rec_a: &Structure3D,
    rec_b: &Structure3D,
    map_a: &HashMap<i32, usize>,
    map_b: &HashMap<i32, usize>,
) -> Result<(usize, f64)> {
    let mut ca_a: HashMap<i32, [f64; 3]> = HashMap::new();
    for (seq, _, coord) in rec_a.ca_coords_by_residue("A") {
        if let Some(&u) = map_a.get(&seq) {
            ca_a.insert(u as i32, coord);
        }
    }
    let mut ca_b: HashMap<i32, [f64; 3]> = HashMap::new();
    for (seq, _, coord) in rec_b.ca_coords_by_residue("A") {
        if let Some(&u) = map_b.get(&seq) {
            ca_b.insert(u as i32, coord);
        }
    }
    let mut pos_a = 0i32;
    let mut pos_b = 0i32;
    let mut pts_a = Vec::new();
    let mut pts_b = Vec::new();
    for (ca, cb) in seq_a.chars().zip(seq_b.chars()) {
        let ua = if ca != '-' {
            pos_a += 1;
            Some(pos_a)
        } else {
            None
        };
        let ub = if cb != '-' {
            pos_b += 1;
            Some(pos_b)
        } else {
            None
        };
        if let (Some(ia), Some(ib)) = (ua, ub)
            && let (Some(pa), Some(pb)) = (ca_a.get(&ia), ca_b.get(&ib))
        {
            pts_a.push(*pa);
            pts_b.push(*pb);
        }
    }
    let sup = kabsch_superpose(&pts_a, &pts_b)?;
    Ok((pts_a.len(), sup.rmsd_angstrom))
}

fn verify_stage5a_independent_geometry(repo_root: &Path, s5a: &Value) -> Result<usize> {
    let aligned_fasta = s5a["msa"]["aligned_fasta"]
        .as_str()
        .context("5a missing msa.aligned_fasta")?;
    let msa_seqs = parse_aligned_fasta(aligned_fasta)?;
    let find_seq = |acc: &str| -> Result<&str> {
        msa_seqs
            .iter()
            .find(|s| s.id.to_ascii_uppercase().contains(acc))
            .map(|s| s.sequence.as_str())
            .with_context(|| format!("5a MSA missing sequence {acc}"))
    };
    let msa_cb2 = find_seq("P34972")?;
    let msa_cb1 = find_seq("P21554")?;
    let msa_gpr55 = find_seq("Q9Y2T6")?;

    let overlap_id = |sa: &str, sb: &str| -> f64 {
        let mut matches = 0usize;
        let mut pairs = 0usize;
        for (a, b) in sa.chars().zip(sb.chars()) {
            if a != '-' && b != '-' {
                pairs += 1;
                if a == b {
                    matches += 1;
                }
            }
        }
        py_round(matches as f64 / pairs.max(1) as f64, 4)
    };
    let rec_id_12 = s5a["msa"]["pairwise_identity"]["CB2_vs_CB1"]["overlap_identity"]
        .as_f64()
        .context("5a missing CB2_vs_CB1 overlap_identity")?;
    if !is_close(overlap_id(msa_cb2, msa_cb1), rec_id_12, 1e-12, 1e-3) {
        bail!("5a CB2_vs_CB1 MSA overlap_identity mismatch");
    }
    let rec_id_55 = s5a["msa"]["pairwise_identity"]["CB2_vs_GPR55"]["overlap_identity"]
        .as_f64()
        .context("5a missing CB2_vs_GPR55 overlap_identity")?;
    if !is_close(overlap_id(msa_cb2, msa_gpr55), rec_id_55, 1e-12, 1e-3) {
        bail!("5a CB2_vs_GPR55 MSA overlap_identity mismatch");
    }

    let mut uni_seqs: HashMap<String, String> = HashMap::new();
    let mut af_recs: HashMap<String, Structure3D> = HashMap::new();
    for t in s5a["targets"].as_array().context("5a targets array")? {
        let acc = t["uniprot_accession"].as_str().context("5a target accession")?.to_string();
        let seq = t["sequence"].as_str().context("5a target sequence")?.to_string();
        uni_seqs.insert(acc.clone(), seq);
        let af_rel = t["alphafold_clean_pdb_relpath"].as_str().context("5a af relpath")?;
        let st = Structure3D::parse_pdb(&fs::read_to_string(repo_root.join(af_rel))?)?;
        af_recs.insert(acc, st);
    }

    let mut pdb_recs: HashMap<String, (Structure3D, Structure3D, HashMap<i32, usize>)> = HashMap::new();
    for tpl in s5a["experimental_templates"]
        .as_array()
        .context("5a experimental_templates array")?
    {
        let pdb_id = tpl["pdb_id"].as_str().context("tpl pdb_id")?.to_string();
        let acc = tpl["uniprot_accession"].as_str().context("tpl uniprot")?;
        let rec_rel = tpl["clean_receptor_pdb_relpath"].as_str().context("tpl rec relpath")?;
        let lig_rel = tpl["clean_ligand_pdb_relpath"].as_str().context("tpl lig relpath")?;
        let rec = Structure3D::parse_pdb(&fs::read_to_string(repo_root.join(rec_rel))?)?;
        let lig = Structure3D::parse_pdb(&fs::read_to_string(repo_root.join(lig_rel))?)?;
        let useq = uni_seqs.get(acc).with_context(|| format!("missing uniprot seq {acc}"))?;
        let mapping = map_pdb_residues_to_uniprot(&rec.extract_residue_sequence("A"), useq);
        pdb_recs.insert(pdb_id, (rec, lig, mapping));
    }

    let af_gpr55_rec = af_recs.get("Q9Y2T6").context("missing Q9Y2T6 AF PDB")?;
    let af_gpr55_map = map_pdb_residues_to_uniprot(
        &af_gpr55_rec.extract_residue_sequence("A"),
        uni_seqs.get("Q9Y2T6").context("missing Q9Y2T6 seq")?,
    );

    let get_rec = |pdb_id: &str| -> Result<&(Structure3D, Structure3D, HashMap<i32, usize>)> {
        pdb_recs
            .get(pdb_id)
            .with_context(|| format!("5a missing experimental template PDB {pdb_id}"))
    };
    let sup_arr = s5a["kabsch_ca_superpositions"]
        .as_array()
        .context("5a missing kabsch_ca_superpositions array")?;
    let mut kabsch_checked = 0usize;
    for sup_row in sup_arr {
        let pair_name = sup_row["pair"].as_str().context("5a kabsch pair missing")?;
        let rec_pairs = sup_row["aligned_ca_pairs"].as_u64().context("aligned_ca_pairs")? as usize;
        let rec_rmsd = sup_row["ca_rmsd_angstrom"].as_f64().context("ca_rmsd_angstrom")?;
        let (calc_pairs, calc_rmsd) = match pair_name {
            "CB2_active_6PT0_vs_CB2_inactive_5ZTY" => {
                let a = get_rec("6PT0")?;
                let b = get_rec("5ZTY")?;
                recompute_ca_rmsd_over_msa_pair(msa_cb2, msa_cb2, &a.0, &b.0, &a.2, &b.2)?
            }
            "CB2_active_6PT0_vs_CB1_active_5XRA" => {
                let a = get_rec("6PT0")?;
                let b = get_rec("5XRA")?;
                recompute_ca_rmsd_over_msa_pair(msa_cb2, msa_cb1, &a.0, &b.0, &a.2, &b.2)?
            }
            "CB2_inactive_5ZTY_vs_CB1_inactive_5TGZ" => {
                let a = get_rec("5ZTY")?;
                let b = get_rec("5TGZ")?;
                recompute_ca_rmsd_over_msa_pair(msa_cb2, msa_cb1, &a.0, &b.0, &a.2, &b.2)?
            }
            "CB2_active_6PT0_vs_GPR55_active_9GE2" => {
                let a = get_rec("6PT0")?;
                let b = get_rec("9GE2")?;
                recompute_ca_rmsd_over_msa_pair(msa_cb2, msa_gpr55, &a.0, &b.0, &a.2, &b.2)?
            }
            "GPR55_active_9GE2_vs_GPR55_AlphaFold" => {
                let a = get_rec("9GE2")?;
                recompute_ca_rmsd_over_msa_pair(msa_gpr55, msa_gpr55, &a.0, af_gpr55_rec, &a.2, &af_gpr55_map)?
            }
            other => bail!("unexpected 5a kabsch pair: {other}"),
        };
        if calc_pairs.abs_diff(rec_pairs) > 2 || !is_close(calc_rmsd, rec_rmsd, 1e-12, 0.02) {
            bail!(
                "5a Kabsch recomputation mismatch on {pair_name}: calc=({calc_pairs}, {calc_rmsd:.4}) vs recorded=({rec_pairs}, {rec_rmsd:.4})"
            );
        }
        kabsch_checked += 1;
    }
    if kabsch_checked != 5 || kabsch_checked != sup_arr.len() {
        bail!("5a expected 5 Kabsch superpositions verified, got {kabsch_checked}");
    }

    let pocket_map = |pdb_id: &str| -> Result<BTreeMap<i32, PocketContactResidue>> {
        let (rec, lig, map) = get_rec(pdb_id)?;
        let mut best: BTreeMap<i32, PocketContactResidue> = BTreeMap::new();
        for r in detect_pocket_residues(&rec.atoms, &lig.atoms, 4.5) {
            let u = map.get(&r.res_seq).map(|&v| v as i32).unwrap_or(r.res_seq);
            let entry = best.entry(u).or_insert_with(|| PocketContactResidue {
                chain_id: r.chain_id.clone(),
                res_seq: u,
                res_name: r.res_name.clone(),
                min_distance_angstrom: r.min_distance_angstrom,
                contact_atom_count: r.contact_atom_count,
            });
            if r.min_distance_angstrom < entry.min_distance_angstrom {
                entry.min_distance_angstrom = r.min_distance_angstrom;
            }
        }
        Ok(best)
    };
    let pocket_6pt0 = pocket_map("6PT0")?;
    let pocket_5zty = pocket_map("5ZTY")?;

    for drv in s5a["cb2_selectivity_driver_residues"]
        .as_array()
        .context("5a missing cb2_selectivity_driver_residues array")?
    {
        let label = drv["cb2"].as_str().context("driver cb2 label")?;
        let res_num: i32 = label
            .chars()
            .skip(1)
            .collect::<String>()
            .parse()
            .with_context(|| format!("invalid driver label {label}"))?;
        let rec_act = drv["cb2_in_active_pocket"].as_bool().context("driver cb2_in_active_pocket")?;
        let rec_inact = drv["cb2_in_inactive_pocket"].as_bool().context("driver cb2_in_inactive_pocket")?;
        let rec_dist = drv["cb2_min_dist_angstrom"].as_f64().context("driver cb2_min_dist_angstrom")?;
        let exp_act = pocket_6pt0.contains_key(&res_num);
        let exp_inact = pocket_5zty.contains_key(&res_num);
        if rec_act != exp_act || rec_inact != exp_inact {
            bail!("5a driver {label} pocket membership mismatch vs 6PT0/5ZTY geometry");
        }
        if let Some(p) = pocket_6pt0.get(&res_num)
            && !is_close(p.min_distance_angstrom, rec_dist, 1e-12, 0.02)
        {
            bail!(
                "5a driver {label} distance mismatch: {} vs recorded {rec_dist}",
                p.min_distance_angstrom
            );
        }
    }
    Ok(kabsch_checked)
}

#[derive(Debug, Clone)]
struct ParquetPoseRow {
    mode: u32,
    affinity: f64,
    strain: f64,
    rmsd_vs_crystal: Option<f64>,
}

fn verify_stage5b_parquet_and_geometry(
    repo_root: &Path,
    curated: &Path,
    s5b: &DockingRankingsReport,
    cb2_driver_labels: &BTreeSet<String>,
) -> Result<(usize, usize, usize)> {
    let pq_path = curated.join("5b_docking_poses.parquet");
    let batches = tabular::read_parquet_batches(&pq_path)?;
    let rec_col = tabular::extract_string_column(&batches, "receptor_key")?;
    let lig_col = tabular::extract_string_column(&batches, "ligand_id")?;
    let mode_col = tabular::extract_i64_column(&batches, "mode")?;
    let aff_col = tabular::extract_f64_column(&batches, "vina_affinity_kcal_mol")?;
    let e_free_col = tabular::extract_f64_column(&batches, "e_free_min_kcal_mol")?;
    let e_bound_col = tabular::extract_f64_column(&batches, "e_bound_relaxed_kcal_mol")?;
    let strain_col = tabular::extract_f64_column(&batches, "delta_e_strain_kcal_mol")?;
    let rmsd_col = tabular::extract_f64_column(&batches, "heavy_atom_rmsd_vs_crystal")?;

    let pq_rows = rec_col.len();
    if pq_rows < 300 {
        bail!("5b_docking_poses.parquet expected >= 300 pose rows, got {pq_rows}");
    }
    let mut pose_index: HashMap<(String, String), Vec<ParquetPoseRow>> = HashMap::new();
    for i in 0..pq_rows {
        let mode_val = mode_col[i].with_context(|| format!("5b parquet null mode at row {i}"))?;
        let aff = aff_col[i].with_context(|| format!("5b parquet null affinity at row {i}"))?;
        let e_free = e_free_col[i].with_context(|| format!("5b parquet null e_free at row {i}"))?;
        let e_bound = e_bound_col[i].with_context(|| format!("5b parquet null e_bound at row {i}"))?;
        let strain = strain_col[i].with_context(|| format!("5b parquet null strain at row {i}"))?;
        if !aff.is_finite() || !e_free.is_finite() || !e_bound.is_finite() || !strain.is_finite() {
            bail!("5b parquet contains non-finite value at row {i}");
        }
        let exp_strain = (e_bound - e_free).max(0.0);
        if !is_close(strain, exp_strain, 1e-12, 0.02) {
            bail!("5b parquet strain arithmetic mismatch at row {i}: {strain} != {exp_strain}");
        }
        pose_index
            .entry((rec_col[i].clone(), lig_col[i].clone()))
            .or_default()
            .push(ParquetPoseRow {
                mode: mode_val as u32,
                affinity: aff,
                strain,
                rmsd_vs_crystal: rmsd_col[i],
            });
    }

    let crystal_lig_rel = |rec_key: &str| -> Result<&'static str> {
        match rec_key {
            "CNR2_active_agonist" => Ok("data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb"),
            "CNR2_inactive_antagonist" => Ok("data/curated/phase5_structures/5ZTY_CNR2_inactive_antagonist_ligand.pdb"),
            "CNR1_active_agonist" => Ok("data/curated/phase5_structures/5XRA_CNR1_active_agonist_ligand.pdb"),
            "CNR1_inactive_antagonist" => Ok("data/curated/phase5_structures/5TGZ_CNR1_inactive_antagonist_ligand.pdb"),
            "GPR55_active_agonist" => Ok("data/curated/phase5_structures/9GE2_GPR55_active_agonist_ligand.pdb"),
            other => bail!("unknown positive control receptor_key {other}"),
        }
    };
    let mut redock_geom_count = 0usize;
    let mut native_aff_by_rec: HashMap<String, f64> = HashMap::new();
    for pc in &s5b.positive_controls {
        let rows = pose_index
            .get(&(pc.receptor_key.clone(), pc.ligand_id.clone()))
            .with_context(|| format!("5b parquet missing positive control ({}, {})", pc.receptor_key, pc.ligand_id))?;
        let best_pq = rows
            .iter()
            .min_by(|a, b| a.affinity.total_cmp(&b.affinity))
            .context("empty positive control parquet rows")?;
        if !is_close(best_pq.affinity, pc.best_affinity_kcal_mol, 1e-12, 0.01) {
            bail!(
                "5b positive control {} affinity mismatch vs parquet: {} vs {}",
                pc.ligand_id,
                pc.best_affinity_kcal_mol,
                best_pq.affinity
            );
        }
        native_aff_by_rec.insert(pc.receptor_key.clone(), best_pq.affinity);
        if !is_close(best_pq.strain, pc.delta_e_strain_kcal_mol, 1e-12, 0.01) {
            bail!(
                "5b positive control {} strain mismatch vs parquet: {} vs {}",
                pc.ligand_id,
                pc.delta_e_strain_kcal_mol,
                best_pq.strain
            );
        }
        let best_rmsd_pq = rows
            .iter()
            .filter_map(|r| r.rmsd_vs_crystal)
            .min_by(|a, b| a.total_cmp(b))
            .with_context(|| format!("5b parquet missing crystal rmsd for {}", pc.ligand_id))?;
        if !is_close(best_rmsd_pq, pc.heavy_atom_rmsd_angstrom, 1e-12, 0.01) {
            bail!(
                "5b positive control {} best crystal rmsd mismatch vs parquet: {} vs {best_rmsd_pq}",
                pc.ligand_id,
                pc.heavy_atom_rmsd_angstrom
            );
        }
        let redock_path = repo_root
            .join("data/curated/phase5_structures")
            .join(format!("redocked_{}__{}.pdb", pc.receptor_key, pc.ligand_id));
        if !redock_path.is_file() {
            bail!("missing committed redocked positive control PDB: {}", redock_path.display());
        }
        let redock_coords = load_lig_heavy_coords(&redock_path)?;
        let crys_coords = load_lig_heavy_coords(&repo_root.join(crystal_lig_rel(&pc.receptor_key)?))?;
        let crys_to_redock = nearest_heavy_atom_rmsd(&crys_coords, &redock_coords)?;
        let redock_to_crys = nearest_heavy_atom_rmsd(&redock_coords, &crys_coords)?;
        let cen_dist = dist3(coords_centroid(&redock_coords), coords_centroid(&crys_coords));
        if !crys_to_redock.is_finite()
            || !redock_to_crys.is_finite()
            || crys_to_redock > REDOCK_MAX_RMSD_ANGSTROM
            || redock_to_crys > REDOCK_MAX_RMSD_ANGSTROM
            || cen_dist > 2.5
            || crys_to_redock > pc.heavy_atom_rmsd_angstrom + 0.35
        {
            bail!(
                "5b committed redocked PDB {} failed 3D crystal RMSD verification (crys_to_redock={crys_to_redock:.3}, redock_to_crys={redock_to_crys:.3}, centroid={cen_dist:.3}, json={})",
                redock_path.display(),
                pc.heavy_atom_rmsd_angstrom
            );
        }
        redock_geom_count += 1;
    }
    if redock_geom_count != 5 || redock_geom_count != s5b.positive_controls.len() {
        bail!("5b expected 5 redocked positive control geometries verified, got {redock_geom_count}");
    }

    for nc in &s5b.negative_controls {
        let rows = pose_index
            .get(&(nc.receptor_key.clone(), nc.decoy_id.clone()))
            .with_context(|| format!("5b parquet missing decoy ({}, {})", nc.receptor_key, nc.decoy_id))?;
        let min_aff = rows
            .iter()
            .map(|r| r.affinity)
            .fold(f64::INFINITY, f64::min);
        if !is_close(min_aff, nc.decoy_best_affinity_kcal_mol, 1e-12, 0.01) {
            bail!("5b decoy {} affinity mismatch vs parquet", nc.decoy_id);
        }
        let native_aff = native_aff_by_rec
            .get(&nc.receptor_key)
            .with_context(|| format!("5b missing positive control native affinity for {}", nc.receptor_key))?;
        if !is_close(*native_aff, nc.native_best_affinity_kcal_mol, 1e-12, 0.01) {
            bail!(
                "5b negative control {} native_best_affinity mismatch vs parquet ({} vs {})",
                nc.decoy_id,
                nc.native_best_affinity_kcal_mol,
                native_aff
            );
        }
    }

    let cb2_rec_path = repo_root.join("data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb");
    let cb2_rec = Structure3D::parse_pdb(
        &fs::read_to_string(&cb2_rec_path)
            .with_context(|| format!("reading CB2 receptor PDB {}", cb2_rec_path.display()))?,
    )?;
    let required_receptors = [
        "CNR2_active_agonist",
        "CNR2_inactive_antagonist",
        "CNR1_active_agonist",
        "CNR1_inactive_antagonist",
        "GPR55_active_agonist",
    ];
    let mut cb2_driver_plif_verified = 0usize;
    for cand in &s5b.candidates {
        for req_rk in required_receptors {
            if !cand.receptor_poses.contains_key(req_rk) {
                bail!("5b candidate {} missing receptor_poses[{req_rk}]", cand.candidate_id);
            }
        }
        for (rec_key, summary) in &cand.receptor_poses {
            let rows = pose_index
                .get(&(rec_key.clone(), cand.candidate_id.clone()))
                .with_context(|| format!("5b parquet missing ({rec_key}, {})", cand.candidate_id))?;
            let matched = rows
                .iter()
                .find(|r| r.mode == summary.selected_mode)
                .with_context(|| {
                    format!(
                        "5b parquet missing selected mode {} for ({rec_key}, {})",
                        summary.selected_mode, cand.candidate_id
                    )
                })?;
            if !is_close(matched.affinity, summary.affinity_kcal_mol, 1e-12, 0.01)
                || !is_close(matched.strain, summary.delta_e_strain_kcal_mol, 1e-12, 0.01)
            {
                bail!(
                    "5b candidate {} on {rec_key} disagrees with parquet pose values",
                    cand.candidate_id
                );
            }
        }
        let cb2_act = cand
            .receptor_poses
            .get("CNR2_active_agonist")
            .with_context(|| format!("5b candidate {} missing CNR2_active_agonist", cand.candidate_id))?;
        let cb2_inact = cand
            .receptor_poses
            .get("CNR2_inactive_antagonist")
            .with_context(|| format!("5b candidate {} missing CNR2_inactive_antagonist", cand.candidate_id))?;
        let cb1_act = cand
            .receptor_poses
            .get("CNR1_active_agonist")
            .with_context(|| format!("5b candidate {} missing CNR1_active_agonist", cand.candidate_id))?;
        let cb1_inact = cand
            .receptor_poses
            .get("CNR1_inactive_antagonist")
            .with_context(|| format!("5b candidate {} missing CNR1_inactive_antagonist", cand.candidate_id))?;
        let gpr55_act = cand
            .receptor_poses
            .get("GPR55_active_agonist")
            .with_context(|| format!("5b candidate {} missing GPR55_active_agonist", cand.candidate_id))?;

        if !is_close(cand.cb2_active_dg, cb2_act.affinity_kcal_mol, 1e-12, 1e-6)
            || !is_close(cand.cb2_inactive_dg, cb2_inact.affinity_kcal_mol, 1e-12, 1e-6)
            || !is_close(cand.cb1_active_dg, cb1_act.affinity_kcal_mol, 1e-12, 1e-6)
            || !is_close(cand.cb1_inactive_dg, cb1_inact.affinity_kcal_mol, 1e-12, 1e-6)
            || !is_close(cand.gpr55_active_dg, gpr55_act.affinity_kcal_mol, 1e-12, 1e-6)
            || !is_close(cand.cb2_active_strain_kcal, cb2_act.delta_e_strain_kcal_mol, 1e-12, 1e-6)
            || cand.cb2_driver_contact_count != cand.cb2_driver_contacts.len()
            || cand.cb2_driver_contacts != cb2_act.selectivity_driver_contacts
        {
            bail!(
                "5b candidate {} top-level score inputs disagree with nested Parquet-verified receptor_poses",
                cand.candidate_id
            );
        }

        let lig_path = repo_root
            .join("data/curated/phase5_structures")
            .join(format!("docked_lig_CNR2_active_agonist__{}.pdb", cand.candidate_id));
        if !lig_path.is_file() {
            bail!(
                "5b missing committed CB2 docked ligand PDB for {}: {}",
                cand.candidate_id,
                lig_path.display()
            );
        }
        let lig_st = Structure3D::parse_pdb(
            &fs::read_to_string(&lig_path)
                .with_context(|| format!("reading {}", lig_path.display()))?,
        )?;
        let recomputed_plif = compute_plif_contacts(&cb2_rec.atoms, &lig_st.atoms);
        if recomputed_plif != cb2_act.plif {
            bail!(
                "5b candidate {} CB2 PLIF mismatch vs ligand PDB {}",
                cand.candidate_id,
                lig_path.display()
            );
        }
        let exp_drivers: Vec<String> = recomputed_plif
            .interacting_residues
            .iter()
            .filter(|r| cb2_driver_labels.contains(*r))
            .cloned()
            .collect();
        if exp_drivers != cand.cb2_driver_contacts || exp_drivers.len() != cand.cb2_driver_contact_count {
            bail!(
                "5b candidate {} CB2 driver contacts mismatch vs ligand PDB: {:?} vs {:?}",
                cand.candidate_id,
                exp_drivers,
                cand.cb2_driver_contacts
            );
        }
        let docked_cb2 = repo_root
            .join("data/curated/phase5_structures")
            .join(format!("docked_CNR2_active_agonist__{}.pdb", cand.candidate_id));
        if docked_cb2.is_file() {
            let full_plif = compute_pdb_complex_plif(&docked_cb2)?;
            if full_plif != cb2_act.plif {
                bail!(
                    "5b candidate {} complex PDB {} PLIF mismatch",
                    cand.candidate_id,
                    docked_cb2.display()
                );
            }
        }
        cb2_driver_plif_verified += 1;
    }
    if cb2_driver_plif_verified != s5b.candidates.len() || cb2_driver_plif_verified != 46 {
        bail!("5b expected all 46 candidate CB2 PLIFs verified, got {cb2_driver_plif_verified}");
    }

    Ok((pq_rows, redock_geom_count, cb2_driver_plif_verified))
}

fn verify_stage5c_independent_geometry(repo_root: &Path, s5c: &CofoldingReport) -> Result<usize> {
    let rec_ref = |sym: &str| -> Result<(&'static str, &'static str)> {
        match sym {
            "CNR2" => Ok((
                "data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb",
                "data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb",
            )),
            "CNR1" => Ok((
                "data/curated/phase5_structures/5XRA_CNR1_active_agonist_receptor.pdb",
                "data/curated/phase5_structures/5XRA_CNR1_active_agonist_ligand.pdb",
            )),
            "GPR55" => Ok((
                "data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb",
                "data/curated/phase5_structures/9GE2_GPR55_active_agonist_ligand.pdb",
            )),
            other => bail!("unexpected receptor symbol in 5c: {other}"),
        }
    };
    let dock_key_for = |sym: &str| -> Result<&'static str> {
        match sym {
            "CNR2" => Ok("CNR2_active_agonist"),
            "CNR1" => Ok("CNR1_active_agonist"),
            "GPR55" => Ok("GPR55_active_agonist"),
            other => bail!("unexpected receptor symbol in 5c: {other}"),
        }
    };

    let mut geom_verified = 0usize;
    for entry in &s5c.complexes {
        let pdb_path = repo_root.join(&entry.cofolded_pdb_relpath);
        let (rec_ref_rel, lig_ref_rel) = rec_ref(&entry.receptor_symbol)?;
        let cf_ca = load_ca_coords_map(&pdb_path)?;
        let ref_ca = load_ca_coords_map(&repo_root.join(rec_ref_rel))?;
        let mut pts_cf = Vec::new();
        let mut pts_ref = Vec::new();
        for (res_seq, c) in &cf_ca {
            if let Some(rc) = ref_ca.get(res_seq) {
                pts_cf.push(*c);
                pts_ref.push(*rc);
            }
        }
        let sup = kabsch_superpose(&pts_cf, &pts_ref)?;
        let rec_ca_rmsd = entry
            .receptor_ca_rmsd_vs_crystal_angstrom
            .with_context(|| format!("5c {} missing receptor_ca_rmsd_vs_crystal_angstrom", entry.complex_id))?;
        if !is_close(sup.rmsd_angstrom, rec_ca_rmsd, 1e-12, 0.05) {
            bail!(
                "5c {} receptor Cα RMSD mismatch vs cofold PDB ({:.3} vs {rec_ca_rmsd:.3})",
                entry.complex_id,
                sup.rmsd_angstrom
            );
        }

        let cf_lig = load_lig_heavy_coords(&pdb_path)?;
        if entry.role == "structural_positive_control" {
            let crys_lig = load_lig_heavy_coords(&repo_root.join(lig_ref_rel))?;
            let calc_lig_rmsd = nearest_heavy_atom_rmsd(&cf_lig, &crys_lig)?;
            let rec_lig_rmsd = entry
                .ligand_rmsd_vs_crystal_angstrom
                .context("5c positive control missing ligand_rmsd_vs_crystal_angstrom")?;
            if !is_close(calc_lig_rmsd, rec_lig_rmsd, 1e-12, 0.05) {
                bail!(
                    "5c control {} ligand RMSD mismatch vs crystal ({calc_lig_rmsd:.3} vs {rec_lig_rmsd:.3})",
                    entry.complex_id
                );
            }
            geom_verified += 1;
        } else {
            let docked_path = repo_root
                .join("data/curated/phase5_structures")
                .join(format!("docked_{}__{}.pdb", dock_key_for(&entry.receptor_symbol)?, entry.ligand_id));
            if !docked_path.is_file() {
                bail!(
                    "5c missing required Vina reference PDB for {}: {}",
                    entry.complex_id,
                    docked_path.display()
                );
            }
            let vina_lig = load_lig_heavy_coords(&docked_path)?;
            let calc_vina_rmsd = nearest_heavy_atom_rmsd(&cf_lig, &vina_lig)?;
            let rec_vina_rmsd = entry
                .ligand_rmsd_vs_vina_angstrom
                .with_context(|| format!("5c {} missing ligand_rmsd_vs_vina_angstrom", entry.complex_id))?;
            if !is_close(calc_vina_rmsd, rec_vina_rmsd, 1e-12, 0.05) {
                bail!(
                    "5c {} ligand RMSD vs Vina mismatch ({calc_vina_rmsd:.3} vs {rec_vina_rmsd:.3})",
                    entry.complex_id
                );
            }
            geom_verified += 1;
        }
    }
    if geom_verified != s5c.complexes.len() {
        bail!("5c cofold geometry coverage mismatch: {geom_verified} != {}", s5c.complexes.len());
    }
    Ok(geom_verified)
}

fn verify_stage5d_independent_geometry(repo_root: &Path, s5d: &MdStabilityReport) -> Result<usize> {
    let mut verified = 0usize;
    for tr in &s5d.trajectories {
        if tr.medoid_plif.total_contacts < 10 || tr.medoid_plif.clash_count > 5 {
            bail!(
                "5d medoid {} failed pocket PLIF plausibility bounds (contacts={}, clashes={})",
                tr.complex_id,
                tr.medoid_plif.total_contacts,
                tr.medoid_plif.clash_count
            );
        }
        let medoid_path = repo_root.join(&tr.medoid_pdb_relpath);
        let (init_rec_path, init_lig_path): (PathBuf, PathBuf) = if tr.role == "positive_control" {
            (
                repo_root.join("data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb"),
                repo_root.join("data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb"),
            )
        } else if tr.receptor_source == "6PT0_docked" {
            let p = repo_root
                .join("data/curated/phase5_structures")
                .join(format!("docked_CNR2_active_agonist__{}.pdb", tr.ligand_id));
            (p.clone(), p)
        } else if tr.receptor_source == "5XRA_docked" {
            let p = repo_root
                .join("data/curated/phase5_structures")
                .join(format!("docked_CNR1_active_agonist__{}.pdb", tr.ligand_id));
            (p.clone(), p)
        } else if tr.receptor_source == "Boltz2_cofold" {
            let p = repo_root
                .join("data/curated/phase5_structures")
                .join(format!("cofold_{}__{}.pdb", tr.receptor_symbol, tr.ligand_id));
            (p.clone(), p)
        } else {
            bail!(
                "5d trajectory {} has unsupported receptor_source '{}' for independent geometry check",
                tr.complex_id,
                tr.receptor_source
            );
        };
        if !init_rec_path.is_file() || !init_lig_path.is_file() {
            bail!(
                "5d trajectory {} missing initial complex PDB ({} / {})",
                tr.complex_id,
                init_rec_path.display(),
                init_lig_path.display()
            );
        }
        let init_lig = load_lig_heavy_coords(&init_lig_path)?;
        let init_lig_cen = coords_centroid(&init_lig);
        let med_ca = load_ca_coords_map(&medoid_path)?;
        let init_ca = load_ca_coords_map(&init_rec_path)?;
        let mut m_pts = Vec::new();
        let mut i_pts = Vec::new();
        for (rseq, mc) in &med_ca {
            if let Some(ic) = init_ca.get(rseq)
                && dist3(*ic, init_lig_cen) <= 15.0
            {
                m_pts.push(*mc);
                i_pts.push(*ic);
            }
        }
        if m_pts.len() < 10 {
            m_pts.clear();
            i_pts.clear();
            for (rseq, mc) in &med_ca {
                if let Some(ic) = init_ca.get(rseq) {
                    m_pts.push(*mc);
                    i_pts.push(*ic);
                }
            }
        }
        let sup = kabsch_superpose(&m_pts, &i_pts)?;
        let med_lig: Vec<[f64; 3]> = load_lig_heavy_coords(&medoid_path)?
            .into_iter()
            .map(|c| crate::structure3d::apply_superposition(c, &sup))
            .collect();
        let disp = nearest_heavy_atom_rmsd(&med_lig, &init_lig)?;
        let cen = dist3(coords_centroid(&med_lig), init_lig_cen);
        if !disp.is_finite() || !cen.is_finite() || disp > 4.5 || cen > 5.5 {
            bail!(
                "5d medoid {} pocket-aligned ligand displacement out of pocket (disp={disp:.3} Å, centroid={cen:.3} Å)",
                tr.complex_id
            );
        }
        verified += 1;
    }
    if verified != s5d.trajectories.len() {
        bail!("5d medoid geometry coverage mismatch: {verified} != {}", s5d.trajectories.len());
    }
    Ok(verified)
}

pub fn validate_phase5_offline(repo_root: &Path) -> Result<Value> {
    let pins = load_phase5_tool_pins(repo_root)?;
    verify_licenses_env_and_subprocess_isolation(repo_root, &pins)?;

    let curated = repo_root.join("data").join("curated");

    let s5a_raw = fs::read_to_string(curated.join("5a_pocket_selectivity_map.json"))?;
    let s5a: Value = serde_json::from_str(&s5a_raw)?;
    if s5a["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("5a license_lane must be permissive_core");
    }
    if s5a["evidence_tier"].as_str() != Some("in_silico") {
        bail!("5a evidence_tier must be in_silico");
    }
    let s5a_obj = s5a.as_object().context("5a root must be object")?;
    let rec_5a_dig = s5a["deterministic_digest_sha256"]
        .as_str()
        .context("5a missing deterministic_digest_sha256")?;
    let mut s5a_stripped = s5a_obj.clone();
    s5a_stripped.remove("deterministic_digest_sha256");
    if canonical_row_sha256(&s5a_stripped) != rec_5a_dig {
        bail!("5a deterministic_digest_sha256 mismatch");
    }
    for (idx, t) in s5a["targets"]
        .as_array()
        .context("5a targets must be array")?
        .iter()
        .enumerate()
    {
        verify_row_hash(t, &format!("5a.targets[{idx}]"))?;
        let af_rel = t["alphafold_clean_pdb_relpath"]
            .as_str()
            .context("5a target missing alphafold_clean_pdb_relpath")?;
        let af_sha = t["alphafold_clean_pdb_sha256"]
            .as_str()
            .context("5a target missing alphafold_clean_pdb_sha256")?;
        if sha256_file(&repo_root.join(af_rel))? != af_sha {
            bail!("5a AlphaFold PDB SHA mismatch for {af_rel}");
        }
    }
    for (idx, tpl) in s5a["experimental_templates"]
        .as_array()
        .context("5a experimental_templates must be array")?
        .iter()
        .enumerate()
    {
        verify_row_hash(tpl, &format!("5a.experimental_templates[{idx}]"))?;
        let rec_rel = tpl["clean_receptor_pdb_relpath"]
            .as_str()
            .context("5a template missing clean_receptor_pdb_relpath")?;
        let rec_sha = tpl["clean_receptor_pdb_sha256"]
            .as_str()
            .context("5a template missing clean_receptor_pdb_sha256")?;
        if sha256_file(&repo_root.join(rec_rel))? != rec_sha {
            bail!("5a receptor PDB SHA mismatch for {rec_rel}");
        }
        let lig_rel = tpl["clean_ligand_pdb_relpath"]
            .as_str()
            .context("5a template missing clean_ligand_pdb_relpath")?;
        let lig_sha = tpl["clean_ligand_pdb_sha256"]
            .as_str()
            .context("5a template missing clean_ligand_pdb_sha256")?;
        if sha256_file(&repo_root.join(lig_rel))? != lig_sha {
            bail!("5a ligand PDB SHA mismatch for {lig_rel}");
        }
    }
    for (idx, col) in s5a["pocket_selectivity_columns"]
        .as_array()
        .context("5a pocket_selectivity_columns must be array")?
        .iter()
        .enumerate()
    {
        verify_row_hash(col, &format!("5a.pocket_selectivity_columns[{idx}]"))?;
    }
    let pc5a = &s5a["positive_controls"];
    let tm_cb1 = pc5a["cb2_cb1_shared_7tm_fold_tm_gt_0_70"]
        .as_f64()
        .context("5a missing cb2_cb1 TM score")?;
    let tm_gpr55 = pc5a["cb2_gpr55_distant_orphan_tm_gt_0_50"]
        .as_f64()
        .context("5a missing cb2_gpr55 TM score")?;
    let id_gpr55 = pc5a["cb2_gpr55_seq_identity_lt_0_25"]
        .as_f64()
        .context("5a missing cb2_gpr55 seq identity")?;
    let drv_cnt = pc5a["cb2_selectivity_driver_count"]
        .as_u64()
        .context("5a missing driver count")?;
    let recomputed_5a_pc = tm_cb1 >= 0.70
        && tm_gpr55 >= 0.50
        && id_gpr55 < 0.25
        && drv_cnt > 0
        && !s5a["cb2_selectivity_driver_residues"]
            .as_array()
            .context("5a missing driver list")?
            .is_empty();
    if pc5a["all_passed"].as_bool() != Some(recomputed_5a_pc) || !recomputed_5a_pc {
        bail!("5a positive controls recomputation failed");
    }
    let kabsch_pairs_recomputed = verify_stage5a_independent_geometry(repo_root, &s5a)?;
    let one_to_three = |aa: char| -> Option<&'static str> {
        match aa {
            'A' => Some("ALA"),
            'R' => Some("ARG"),
            'N' => Some("ASN"),
            'D' => Some("ASP"),
            'C' => Some("CYS"),
            'Q' => Some("GLN"),
            'E' => Some("GLU"),
            'G' => Some("GLY"),
            'H' => Some("HIS"),
            'I' => Some("ILE"),
            'L' => Some("LEU"),
            'K' => Some("LYS"),
            'M' => Some("MET"),
            'F' => Some("PHE"),
            'P' => Some("PRO"),
            'S' => Some("SER"),
            'T' => Some("THR"),
            'W' => Some("TRP"),
            'Y' => Some("TYR"),
            'V' => Some("VAL"),
            _ => None,
        }
    };
    let mut cb2_driver_labels: BTreeSet<String> = BTreeSet::new();
    for col in s5a["pocket_selectivity_columns"]
        .as_array()
        .context("5a missing pocket_selectivity_columns")?
    {
        if col["conservation_class"].as_str() == Some("cb2_cb1_selectivity_driver")
            && let Some(lbl) = col["cb2_label"].as_str()
            && let Some(c0) = lbl.chars().next()
            && let Some(aa3) = one_to_three(c0)
        {
            cb2_driver_labels.insert(format!("{aa3}{}", &lbl[1..]));
        }
    }

    let s5b_raw = fs::read_to_string(curated.join("5b_docking_rankings.json"))?;
    let s5b: DockingRankingsReport = serde_json::from_str(&s5b_raw)?;
    if s5b.license_lane != LicenseLane::PermissiveCore || s5b.evidence_tier != EvidenceTier::InSilico {
        bail!("5b violates PermissiveCore or in_silico tier");
    }
    if s5b.gpr55_scoring_weight != 0.0 {
        bail!("5b gpr55_scoring_weight must be 0.0");
    }
    if s5b.total_shortlist_candidates != 46 || s5b.candidates.len() != 46 {
        bail!("5b must cover all 46 Phase 4 shortlist candidates");
    }
    let (pq_rows, redocked_controls_geometry_verified, cb2_driver_plif_geometry_verified) =
        verify_stage5b_parquet_and_geometry(repo_root, &curated, &s5b, &cb2_driver_labels)?;
    for pc in &s5b.positive_controls {
        let exp_pass = pc.heavy_atom_rmsd_angstrom <= REDOCK_MAX_RMSD_ANGSTROM;
        if pc.passed != exp_pass || !exp_pass {
            bail!(
                "5b positive control {} on {} failed recomputation (rmsd={})",
                pc.ligand_id,
                pc.receptor_key,
                pc.heavy_atom_rmsd_angstrom
            );
        }
    }
    for nc in &s5b.negative_controls {
        let exp_delta = py_round(
            nc.decoy_best_affinity_kcal_mol - nc.native_best_affinity_kcal_mol,
            3,
        );
        if !is_close(nc.delta_affinity_kcal_mol, exp_delta, 1e-12, 1e-6) {
            bail!("5b negative control delta mismatch for {}", nc.decoy_id);
        }
        let exp_pass = nc.delta_affinity_kcal_mol >= DECOY_MIN_GAP_KCAL;
        if nc.passed != exp_pass || !exp_pass {
            bail!(
                "5b negative control {} on {} failed recomputation (delta={})",
                nc.decoy_id,
                nc.receptor_key,
                nc.delta_affinity_kcal_mol
            );
        }
    }

    let mut recomputed_strain_ok = 0usize;
    for cand in &s5b.candidates {
        if cand.license_lane != LicenseLane::PermissiveCore || cand.evidence_tier != EvidenceTier::InSilico {
            bail!("5b candidate {} violates lane/tier", cand.candidate_id);
        }
        if cand.gpr55_scoring_weight != 0.0 {
            bail!("5b candidate {} has non-zero gpr55_scoring_weight", cand.candidate_id);
        }
        let (exp_tier, exp_pass) = classify_strain_tier(cand.cb2_active_strain_kcal);
        if cand.cb2_active_strain_tier != exp_tier || cand.cb2_active_strain_pass != exp_pass {
            bail!("5b strain tier/pass mismatch for {}", cand.candidate_id);
        }
        if exp_pass {
            recomputed_strain_ok += 1;
        }
        let exp_ddg = py_round(cand.cb2_active_dg - cand.cb1_active_dg, 3);
        if !is_close(cand.ddg_cb2_over_cb1_active, exp_ddg, 1e-12, 1e-6) {
            bail!("5b ddg_cb2_over_cb1_active mismatch for {}", cand.candidate_id);
        }
        let exp_ag_ant = py_round(cand.cb2_active_dg - cand.cb2_inactive_dg, 3);
        if !is_close(cand.ddg_cb2_agonist_over_antagonist, exp_ag_ant, 1e-12, 1e-6) {
            bail!("5b ddg_cb2_agonist_over_antagonist mismatch for {}", cand.candidate_id);
        }
        let exp_score = compute_structural_score(
            cand.cb2_active_dg,
            cand.ddg_cb2_over_cb1_active,
            cand.cb2_active_strain_kcal,
            cand.cb2_driver_contact_count,
            cand.cb2_active_strain_pass,
        );
        if !is_close(cand.structural_score, exp_score, 1e-12, 1e-6) {
            bail!(
                "5b structural_score mismatch for {}: {} != {exp_score}",
                cand.candidate_id,
                cand.structural_score
            );
        }
        let cand_val = serde_json::to_value(cand)?;
        verify_row_hash(&cand_val, &format!("5b.candidates.{}", cand.candidate_id))?;
    }
    if recomputed_strain_ok != s5b.strain_qualified_cb2_active_count {
        bail!(
            "5b strain_qualified_cb2_active_count mismatch: {recomputed_strain_ok} != {}",
            s5b.strain_qualified_cb2_active_count
        );
    }
    for (ctx_name, elig_fn, rank_fn) in [
        (
            "gbm",
            (|c: &crate::phase5_docking::CandidateDockingSummary| c.gbm_eligible)
                as fn(&crate::phase5_docking::CandidateDockingSummary) -> bool,
            (|c: &crate::phase5_docking::CandidateDockingSummary| c.gbm_structural_rank)
                as fn(&crate::phase5_docking::CandidateDockingSummary) -> Option<usize>,
        ),
        (
            "brca",
            |c| c.brca_eligible,
            |c| c.brca_structural_rank,
        ),
        (
            "paad",
            |c| c.paad_eligible,
            |c| c.paad_structural_rank,
        ),
    ] {
        let mut sorted: Vec<_> = s5b.candidates.iter().filter(|c| elig_fn(c)).collect();
        sorted.sort_by(|a, b| {
            b.structural_score
                .total_cmp(&a.structural_score)
                .then_with(|| a.cb2_active_dg.total_cmp(&b.cb2_active_dg))
                .then_with(|| a.candidate_id.cmp(&b.candidate_id))
        });
        for (i, c) in sorted.iter().enumerate() {
            if rank_fn(c) != Some(i + 1) {
                bail!("5b {ctx_name} rank mismatch for {}", c.candidate_id);
            }
        }
    }
    if recompute_docking_digest(&s5b)? != s5b.deterministic_digest_sha256 {
        bail!("5b deterministic_digest_sha256 mismatch");
    }

    let s5c_raw = fs::read_to_string(curated.join("5c_cofolding_plif.json"))?;
    let s5c: CofoldingReport = serde_json::from_str(&s5c_raw)?;
    if s5c.license_lane != LicenseLane::PermissiveCore || s5c.evidence_tier != EvidenceTier::InSilico {
        bail!("5c violates PermissiveCore or in_silico tier");
    }
    if s5c.engine != "boltz2" || s5c.engine_license != "MIT" || s5c.gpr55_scoring_weight != 0.0 {
        bail!("5c must enforce MIT boltz2 engine and zero GPR55 weight");
    }
    if s5c.total_complexes != s5c.complexes.len() {
        bail!(
            "5c total_complexes mismatch: {} != {}",
            s5c.total_complexes,
            s5c.complexes.len()
        );
    }
    let mut recomputed_gpr55 = 0usize;
    let mut c5_ctrl_count = 0usize;
    let mut c5_ctrl_ok = true;
    for entry in &s5c.complexes {
        if entry.engine != "boltz2" || entry.engine_license != "MIT" {
            bail!("5c entry {} violates MIT boltz2 rule", entry.complex_id);
        }
        if entry.receptor_symbol == "GPR55" {
            recomputed_gpr55 += 1;
        }
        if entry.role == "structural_positive_control" {
            c5_ctrl_count += 1;
            let pass = entry.complex_plddt >= 0.70
                && entry
                    .receptor_ca_rmsd_vs_crystal_angstrom
                    .is_some_and(|r| r <= 3.5);
            if !pass {
                c5_ctrl_ok = false;
            }
        }
        let pdb_path = repo_root.join(&entry.cofolded_pdb_relpath);
        if sha256_file(&pdb_path)? != entry.cofolded_pdb_sha256 {
            bail!("5c PDB SHA mismatch for {}", entry.cofolded_pdb_relpath);
        }
        let recomputed_plif = compute_pdb_complex_plif(&pdb_path)?;
        if recomputed_plif != entry.plif {
            bail!("5c Rust-recomputed 3D PLIF mismatch for {}", entry.complex_id);
        }
        let eval = serde_json::to_value(entry)?;
        verify_row_hash(&eval, &format!("5c.complexes.{}", entry.complex_id))?;
    }
    if recomputed_gpr55 != s5c.gpr55_complex_count || recomputed_gpr55 == 0 {
        bail!(
            "5c gpr55_complex_count recomputation failed: {recomputed_gpr55} vs {}",
            s5c.gpr55_complex_count
        );
    }
    if c5_ctrl_count == 0 || !c5_ctrl_ok || !s5c.positive_controls_passed {
        bail!("5c positive_controls_passed recomputation failed");
    }
    if recompute_cofolding_digest(&s5c)? != s5c.deterministic_digest_sha256 {
        bail!("5c deterministic_digest_sha256 mismatch");
    }
    let cofold_rmsd_geometry_verified = verify_stage5c_independent_geometry(repo_root, &s5c)?;

    let s5d_raw = fs::read_to_string(curated.join("5d_md_stability.json"))?;
    let s5d: MdStabilityReport = serde_json::from_str(&s5d_raw)?;
    if s5d.license_lane != LicenseLane::PermissiveCore || s5d.evidence_tier != EvidenceTier::InSilico {
        bail!("5d violates PermissiveCore or in_silico tier");
    }
    if s5d.gpr55_scoring_weight != 0.0 {
        bail!("5d must keep gpr55_scoring_weight == 0.0");
    }
    if s5d.total_complexes != s5d.trajectories.len() {
        bail!(
            "5d total_complexes mismatch: {} != {}",
            s5d.total_complexes,
            s5d.trajectories.len()
        );
    }
    let mut recomputed_md_ok = 0usize;
    let mut md_ctrl_count = 0usize;
    let mut md_ctrl_ok = true;
    for tr in &s5d.trajectories {
        let pdb_path = repo_root.join(&tr.medoid_pdb_relpath);
        if sha256_file(&pdb_path)? != tr.medoid_pdb_sha256 {
            bail!("5d medoid PDB SHA mismatch for {}", tr.medoid_pdb_relpath);
        }
        let recomputed_plif = compute_pdb_complex_plif(&pdb_path)?;
        if recomputed_plif != tr.medoid_plif {
            bail!("5d Rust-recomputed medoid PLIF mismatch for {}", tr.complex_id);
        }
        let exp_stable = evaluate_md_stability(
            tr.ligand_rmsd_mean_angstrom,
            tr.pocket_contact_persistence,
            tr.final_potential_energy_kj_mol,
        );
        if tr.md_stable_pass != exp_stable {
            bail!("5d md_stable_pass recomputation mismatch for {}", tr.complex_id);
        }
        if tr.role == "positive_control" {
            md_ctrl_count += 1;
            if !exp_stable {
                md_ctrl_ok = false;
            }
        }
        if exp_stable {
            recomputed_md_ok += 1;
        }
        let tval = serde_json::to_value(tr)?;
        verify_row_hash(&tval, &format!("5d.trajectories.{}", tr.complex_id))?;
    }
    if recomputed_md_ok != s5d.stable_complex_count {
        bail!("5d stable_complex_count mismatch");
    }
    if md_ctrl_count == 0 || !md_ctrl_ok || !s5d.positive_control_stable {
        bail!("5d positive_control_stable recomputation failed");
    }
    if recompute_md_digest(&s5d)? != s5d.deterministic_digest_sha256 {
        bail!("5d deterministic_digest_sha256 mismatch");
    }
    let md_medoids_geometry_verified = verify_stage5d_independent_geometry(repo_root, &s5d)?;

    let s5e_raw = fs::read_to_string(curated.join("5e_gate3_evidence_package.json"))?;
    check_forbidden_phrases(
        &s5e_raw,
        "5e_gate3_evidence_package.json",
        &pins.forbidden_clinical_or_hype_phrases,
    )?;
    let s5e: Value = serde_json::from_str(&s5e_raw)?;
    if s5e["license_lane"].as_str() != Some(LICENSE_LANE_PERMISSIVE) {
        bail!("5e license_lane must be permissive_core");
    }
    if s5e["evidence_tier"].as_str() != Some("in_silico") {
        bail!("5e evidence_tier must be in_silico");
    }
    if s5e["gpr55_scoring_weight"].as_f64() != Some(0.0) {
        bail!("5e gpr55_scoring_weight must be 0.0");
    }
    if s5e["gate3_decision_status"].as_str() != Some("pending_maintainer_review")
        || !s5e["recommended_pick"].is_null()
    {
        bail!("5e Gate 3 decision must remain unlocked and pending_maintainer_review");
    }
    let rec_5e_dig = s5e["deterministic_digest_sha256"]
        .as_str()
        .context("5e missing deterministic_digest_sha256")?;
    let mut s5e_stripped = s5e.as_object().context("5e must be object")?.clone();
    s5e_stripped.remove("deterministic_digest_sha256");
    if canonical_row_sha256(&s5e_stripped) != rec_5e_dig {
        bail!("5e deterministic_digest_sha256 mismatch");
    }
    for fig in s5e["figures"].as_array().context("5e figures must be array")? {
        let rel = fig["relpath"].as_str().context("figure missing relpath")?;
        let sha = fig["sha256"].as_str().context("figure missing sha256")?;
        let fpath = repo_root.join(rel);
        let bytes = fs::read(&fpath).with_context(|| format!("missing figure {rel}"))?;
        if bytes.len() < 1000 || &bytes[..8] != PNG_MAGIC {
            bail!("figure {rel} is not a valid rendered PNG");
        }
        if sha256_file(&fpath)? != sha {
            bail!("figure {rel} SHA-256 mismatch");
        }
    }

    let dossier_path = repo_root
        .join("dossiers")
        .join("phase5_3d_physics_gate3_evidence.md");
    let dossier_text = fs::read_to_string(&dossier_path)
        .with_context(|| format!("reading {}", dossier_path.display()))?;
    check_forbidden_phrases(
        &dossier_text,
        "dossiers/phase5_3d_physics_gate3_evidence.md",
        &pins.forbidden_clinical_or_hype_phrases,
    )?;

    if kabsch_pairs_recomputed != 5
        || redocked_controls_geometry_verified != s5b.positive_controls.len()
        || cb2_driver_plif_geometry_verified != s5b.candidates.len()
        || cofold_rmsd_geometry_verified != s5c.complexes.len()
        || md_medoids_geometry_verified != s5d.trajectories.len()
    {
        bail!(
            "Phase 5 offline coverage gates failed: kabsch={kabsch_pairs_recomputed}/5, redocked={redocked_controls_geometry_verified}/{}, cb2_plif={cb2_driver_plif_geometry_verified}/{}, cofold={cofold_rmsd_geometry_verified}/{}, md={md_medoids_geometry_verified}/{}",
            s5b.positive_controls.len(),
            s5b.candidates.len(),
            s5c.complexes.len(),
            s5d.trajectories.len()
        );
    }

    Ok(json!({
        "status": "PHASE5_OFFLINE_VALIDATED",
        "verification_scope": "offline_geometry_parquet_plif_and_digest_verification",
        "shortlist_candidates": s5b.total_shortlist_candidates,
        "strain_qualified_cb2_active": s5b.strain_qualified_cb2_active_count,
        "kabsch_pairs_recomputed": kabsch_pairs_recomputed,
        "docking_poses_parquet_rows": pq_rows,
        "parquet_rows_value_verified": pq_rows,
        "redocked_controls_geometry_verified": redocked_controls_geometry_verified,
        "cb2_driver_plif_geometry_verified": cb2_driver_plif_geometry_verified,
        "boltz2_complexes": s5c.total_complexes,
        "boltz2_gpr55_complexes": s5c.gpr55_complex_count,
        "cofold_rmsd_geometry_verified": cofold_rmsd_geometry_verified,
        "pinned_msas_verified": pins.boltz2_msa_reference_sha256.len(),
        "openmm_md_trajectories": s5d.total_complexes,
        "openmm_md_stable": s5d.stable_complex_count,
        "md_medoids_geometry_verified": md_medoids_geometry_verified,
        "figures_verified": s5e["figures"].as_array().map(|a| a.len()).unwrap_or(0),
        "gate3_status": s5e["gate3_decision_status"],
    }))
}

pub fn verify_phase5_integrity(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    verify_phase5_checkpoint(repo_root, &curated)?;
    verify_immutable_record_vs_baseline(repo_root)?;

    let progress_raw = fs::read_to_string(curated.join("PROGRESS.json"))?;
    let progress: Value = serde_json::from_str(&progress_raw)?;
    for step_name in PHASE5_STEPS {
        let st = progress["steps"]
            .get(*step_name)
            .with_context(|| format!("missing Phase 5 step {step_name} in PROGRESS.json"))?;
        if st["status"].as_str() != Some("done") {
            bail!("Phase 5 step {step_name} status must be done");
        }
    }

    let shards_dir = repo_root.join("data").join("manifests").join("shards");
    let mut shard_files = BTreeSet::new();
    for entry in fs::read_dir(&shards_dir)? {
        let p = entry?.path();
        if p.extension().and_then(|s| s.to_str()) == Some("json") {
            let _ = load_and_verify_manifest(&p)?;
            if let Some(name) = p.file_name().and_then(|s| s.to_str()) {
                shard_files.insert(name.to_string());
            }
        }
    }
    for req in [
        "phase5_vina_CNR2_active_agonist.json",
        "phase5_vina_CNR2_inactive_antagonist.json",
        "phase5_vina_CNR1_active_agonist.json",
        "phase5_vina_CNR1_inactive_antagonist.json",
        "phase5_vina_GPR55_active_agonist.json",
        "phase5_boltz2_all46.json",
        "phase5_openmm_popc.json",
    ] {
        if !shard_files.contains(req) {
            bail!("missing required Phase 5 shard manifest: {req}");
        }
    }

    let summary = validate_phase5_offline(repo_root)?;

    let expected_dossier = render_phase5_dossier(repo_root)?;
    let actual_dossier = fs::read_to_string(
        repo_root
            .join("dossiers")
            .join("phase5_3d_physics_gate3_evidence.md"),
    )?;
    if expected_dossier != actual_dossier {
        bail!("dossiers/phase5_3d_physics_gate3_evidence.md drifted from deterministic renderer");
    }

    Ok(summary)
}

pub fn build_gate3_evidence_package(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    let s5a: Value = serde_json::from_str(&fs::read_to_string(curated.join("5a_pocket_selectivity_map.json"))?)?;
    let s5b: DockingRankingsReport = serde_json::from_str(&fs::read_to_string(curated.join("5b_docking_rankings.json"))?)?;
    let s5c: CofoldingReport = serde_json::from_str(&fs::read_to_string(curated.join("5c_cofolding_plif.json"))?)?;
    let s5d: MdStabilityReport = serde_json::from_str(&fs::read_to_string(curated.join("5d_md_stability.json"))?)?;
    let s4e: VirtualScreenReport = serde_json::from_str(&fs::read_to_string(curated.join("4e_rust_screened_shortlist.json"))?)?;
    let s1d: Value = serde_json::from_str(&fs::read_to_string(curated.join("1d_openfda_labels_ddi.json"))?)?;
    let s1c_sum: Value = serde_json::from_str(&fs::read_to_string(curated.join("1c_literature_summary.json"))?)?;
    let s1c_recs: Value = serde_json::from_str(&fs::read_to_string(curated.join("1c_literature_mechanisms_ici.json"))?)?;
    let s3d: Value = serde_json::from_str(&fs::read_to_string(curated.join("3d_synthesis_precedents.json"))?)?;
    let pins = load_phase5_tool_pins(repo_root)?;

    let s4e_by_id: BTreeMap<String, _> = s4e
        .shortlist
        .iter()
        .map(|c| (c.candidate_id.clone(), c.clone()))
        .collect();
    let mut cofold_by_lig: BTreeMap<String, Vec<_>> = BTreeMap::new();
    for entry in &s5c.complexes {
        cofold_by_lig
            .entry(entry.ligand_id.clone())
            .or_default()
            .push(entry.clone());
    }
    let mut md_by_lig: BTreeMap<String, Vec<_>> = BTreeMap::new();
    for tr in &s5d.trajectories {
        md_by_lig
            .entry(tr.ligand_id.clone())
            .or_default()
            .push(tr.clone());
    }

    let mut cyp_efflux_baseline = Vec::new();
    if let Some(labels) = s1d["labels"].as_array() {
        for lbl in labels {
            cyp_efflux_baseline.push(json!({
                "brand_name": lbl["brand_name"],
                "generic_name": lbl["generic_name"],
                "cyp_and_transporter_flags": lbl["cyp_and_transporter_flags"],
                "source_id": lbl["source_id"],
            }));
        }
    }

    let mut ici_records = Vec::new();
    if let Some(recs) = s1c_recs.as_array() {
        for r in recs {
            let ec = r["endpoint_class"].as_str();
            let sig = r["ici_signal"].as_str();
            if ec == Some("ici_interaction") || sig.is_some_and(|s| s != "not_applicable") {
                ici_records.push(json!({
                    "pmid": r["pmid"],
                    "title": r["title"],
                    "ici_signal": r["ici_signal"],
                    "evidence_tier": r["evidence_tier"],
                    "endpoint_class": r["endpoint_class"],
                }));
            }
        }
    }

    let mut lead_evidence = Vec::new();
    let mut sorted_cands = s5b.candidates.clone();
    sorted_cands.sort_by(|a, b| {
        b.structural_score
            .total_cmp(&a.structural_score)
            .then_with(|| a.candidate_id.cmp(&b.candidate_id))
    });
    for c in sorted_cands.iter().take(15) {
        let s4_cand = &s4e_by_id[&c.candidate_id];
        let cf_list = cofold_by_lig.get(&c.candidate_id).cloned().unwrap_or_default();
        let md_list = md_by_lig.get(&c.candidate_id).cloned().unwrap_or_default();
        let lipophilic_cyp_flag = s4_cand.clogp > 3.5 || s4_cand.mw > 400.0;
        let efflux_bbb_flag = c.gbm_eligible && (s4_cand.tpsa > 90.0 || s4_cand.hbd > 2);
        lead_evidence.push(json!({
            "candidate_id": c.candidate_id,
            "parent_id": c.parent_id,
            "isomeric_smiles": c.isomeric_smiles,
            "gbm_eligible": c.gbm_eligible,
            "brca_eligible": c.brca_eligible,
            "paad_eligible": c.paad_eligible,
            "gbm_structural_rank": c.gbm_structural_rank,
            "brca_structural_rank": c.brca_structural_rank,
            "paad_structural_rank": c.paad_structural_rank,
            "structural_score": c.structural_score,
            "cb2_active_dg": c.cb2_active_dg,
            "cb1_active_dg": c.cb1_active_dg,
            "ddg_cb2_over_cb1_active": c.ddg_cb2_over_cb1_active,
            "cb2_active_strain_kcal": c.cb2_active_strain_kcal,
            "cb2_active_strain_tier": c.cb2_active_strain_tier,
            "cb2_driver_contacts": c.cb2_driver_contacts,
            "cns_mpo": s4_cand.cns_mpo,
            "clogp": s4_cand.clogp,
            "tpsa": s4_cand.tpsa,
            "sa_score": s4_cand.sa_score,
            "mmpa_transform": s4_cand.mmpa_transform,
            "parent_has_pubchem_vendors": s4_cand.parent_has_pubchem_vendors,
            "parent_ord_hits": s4_cand.parent_ord_hits,
            "parent_patent_hits": s4_cand.parent_patent_hits,
            "route_accessibility_note": format!(
                "SA score {:.2} via {} from ChEMBL parent {}; parent PubChem vendors={}, ORD hits={}, patent hits={} (analog synthesis validation deferred to Gate 3 wet-lab chemistry plan)",
                s4_cand.sa_score,
                s4_cand.mmpa_transform,
                c.parent_id,
                s4_cand.parent_has_pubchem_vendors,
                s4_cand.parent_ord_hits,
                s4_cand.parent_patent_hits
            ),
            "cyp_efflux_safety_flags": {
                "lipophilic_cyp3a4_2c9_screening_flag": lipophilic_cyp_flag,
                "cns_efflux_tpsa_hbd_flag": efflux_bbb_flag,
                "fda_cannabinoid_class_cyp_baseline": ["CYP2C9", "CYP2C19", "CYP3A4", "ABCB1", "ABCG2"],
                "ici_checkpoint_blunting_caution": "Observe clinical cannabis-ICI observational association (PMID 30670598, 32872248) and preclinical CB2 macrophage/T-cell immunomodulation; verify non-immunosuppressive window in syngeneic models prior to ICI combination.",
            },
            "boltz2_cofold_count": cf_list.len(),
            "boltz2_complexes": cf_list.iter().map(|x| json!({
                "receptor": x.receptor_symbol,
                "iptm": x.iptm,
                "complex_plddt": x.complex_plddt,
                "vina_rmsd": x.ligand_rmsd_vs_vina_angstrom,
            })).collect::<Vec<_>>(),
            "openmm_md_count": md_list.len(),
            "openmm_md_runs": md_list.iter().map(|x| json!({
                "receptor": x.receptor_symbol,
                "ligand_rmsd_mean_angstrom": x.ligand_rmsd_mean_angstrom,
                "pocket_contact_persistence": x.pocket_contact_persistence,
                "md_stable_pass": x.md_stable_pass,
            })).collect::<Vec<_>>(),
            "evidence_tier": "in_silico",
            "license_lane": "permissive_core",
        }));
    }

    let figure_rels = [
        ("pocket_selectivity", "dossiers/figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png"),
        ("top_gbm_cb2_complex", "dossiers/figures/phase5_top_gbm_cb2_complex.png"),
        ("top_peripheral_cb2_complex", "dossiers/figures/phase5_top_peripheral_cb2_complex.png"),
        ("gpr55_boltz2_cofold", "dossiers/figures/phase5_gpr55_boltz2_cofold.png"),
    ];
    let mut figures = Vec::new();
    for (fig_id, rel) in figure_rels {
        let p = repo_root.join(rel);
        let sha = sha256_file(&p)?;
        figures.push(json!({
            "figure_id": fig_id,
            "relpath": rel,
            "sha256": sha,
        }));
    }

    let now_utc = utc_now_iso();
    let mut pkg = json!({
        "schema_version": "1.0",
        "generated_utc": now_utc,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_silico",
        "scope_guardrail": "Research and preclinical hypothesis generation only. Every Phase 5 output is in_silico / predicted; Gate 3 decision remains open for maintainer review.",
        "gate3_decision_status": "pending_maintainer_review",
        "recommended_pick": Value::Null,
        "gpr55_scoring_weight": 0.0,
        "gpr55_role_note": "Structural selectivity and Boltz-2 co-folding / OpenMM MD target only; remains QSAR-disqualified (weight 0.0) from Phase 4.",
        "phase5_summary_metrics": {
            "pocket_selectivity_columns": s5a["pocket_selectivity_columns"].as_array().map(|a| a.len()).unwrap_or(0),
            "cb2_selectivity_drivers": s5a["cb2_selectivity_driver_residues"].clone(),
            "docking_shortlist_total": s5b.total_shortlist_candidates,
            "docking_strain_qualified_cb2": s5b.strain_qualified_cb2_active_count,
            "docking_positive_controls_passed": s5b.positive_controls.iter().all(|c| c.passed),
            "docking_negative_controls_passed": s5b.negative_controls.iter().all(|c| c.passed),
            "boltz2_complexes": s5c.total_complexes,
            "boltz2_gpr55_complexes": s5c.gpr55_complex_count,
            "boltz2_positive_controls_passed": s5c.positive_controls_passed,
            "openmm_md_trajectories": s5d.total_complexes,
            "openmm_md_stable_count": s5d.stable_complex_count,
            "openmm_positive_control_stable": s5d.positive_control_stable,
        },
        "oncology_safety_context": {
            "fda_cannabinoid_labels": cyp_efflux_baseline,
            "ici_checkpoint_counts": s1c_sum["counts_by_ici_signal"],
            "ici_interaction_records": ici_records,
            "indication_regimen_notes": {
                "TCGA-GBM": "CNS penetrant target (CNS MPO >= 4); assess temozolomide + CYP3A4/2C9/ABCG2 compatibility.",
                "TCGA-BRCA": "Peripheral restriction desired (CNS MPO < 3.5); HER2+ CB2 pro-oncogenic subtype caveat (PMID 25855725) restricts hypothesis to HER2-negative / TNBC; check CYP3A4/2C8/ABCB1 vs taxanes, CDK4/6i, PARPi.",
                "TCGA-PAAD": "Peripheral restriction desired (CNS MPO < 3.5); gemcitabine uses non-CYP CDA clearance, whereas FOLFIRINOX irinotecan requires UGT1A1/CYP3A4/ABCG2 check; ICI restricted to MSI-H/dMMR subset."
            }
        },
        "synthesis_precedents_summary": s3d["summary"],
        "lead_gate3_evidence_candidates": lead_evidence,
        "figures": figures,
        "tool_and_license_inventory": pins.pinned_tools,
        "deterministic_digest_sha256": ""
    });

    if let Some(obj) = pkg.as_object_mut() {
        obj.remove("deterministic_digest_sha256");
        let dig = canonical_row_sha256(obj);
        obj.insert("deterministic_digest_sha256".to_string(), json!(dig));
    }

    let out_path = curated.join("5e_gate3_evidence_package.json");
    fs::write(&out_path, format!("{}\n", serde_json::to_string_pretty(&pkg)?))?;
    Ok(pkg)
}

pub fn render_phase5_dossier(repo_root: &Path) -> Result<String> {
    let curated = repo_root.join("data").join("curated");
    let s5a: Value = serde_json::from_str(&fs::read_to_string(curated.join("5a_pocket_selectivity_map.json"))?)?;
    let s5b: DockingRankingsReport = serde_json::from_str(&fs::read_to_string(curated.join("5b_docking_rankings.json"))?)?;
    let s5c: CofoldingReport = serde_json::from_str(&fs::read_to_string(curated.join("5c_cofolding_plif.json"))?)?;
    let s5d: MdStabilityReport = serde_json::from_str(&fs::read_to_string(curated.join("5d_md_stability.json"))?)?;
    let s5e: Value = serde_json::from_str(&fs::read_to_string(curated.join("5e_gate3_evidence_package.json"))?)?;

    let mut md = String::new();
    md.push_str("# Phase 5 3D Structural Selectivity, Docking, Co-Folding & Molecular Dynamics Evidence Dossier\n\n");
    md.push_str("> [!IMPORTANT]\n");
    md.push_str("> **Preclinical Research Scope Only (`evidence_tier: in_silico` | `license_lane: permissive_core`):** ");
    md.push_str("All Phase 5 energies, poses, Boltz-2 co-folds, and OpenMM trajectories are **in silico computational hypotheses** for experimental wet-lab prioritization. ");
    md.push_str("They do not establish biological activity, clinical efficacy, safety, or treatment protocols. ");
    md.push_str("Antitumor hypotheses remain strictly separated from supportive care, preclinical models remain separated from clinical studies, and **Gate 3 remains pending maintainer review (`recommended_pick: null`)**. ");
    md.push_str("Offline CI verification validates 3D geometry, Parquet pose values, 3D PLIF contacts, license isolation, and SHA-256 digests from committed artifacts rather than rerunning remote servers or GPU engines.\n\n");

    let kabsch_cb2_cb1 = s5a["kabsch_ca_superpositions"]
        .as_array()
        .and_then(|arr| {
            arr.iter()
                .find(|x| x["pair"].as_str() == Some("CB2_active_6PT0_vs_CB1_active_5XRA"))
                .or_else(|| arr.get(1))
        })
        .and_then(|x| x["ca_rmsd_angstrom"].as_f64())
        .context("5a missing CB2_active_6PT0_vs_CB1_active_5XRA Kabsch RMSD")?;

    md.push_str("## 1. Stage 5a — Pocket Conservation & Selectivity Mapping (CB2 vs CB1 vs GPR55)\n\n");
    md.push_str("- **Targets (`UniProt` / `AlphaFold DB` / `InterPro`):** `CNR2` (`P34972`, 360 aa), `CNR1` (`P21554`, 472 aa), `GPR55` (`Q9Y2T6`, 319 aa).\n");
    md.push_str(&format!(
        "- **Sequence & Structural Divergence:** Clustal Omega 1.2.4 pairwise overlap identity CB2 vs CB1 = `{:.1}%` (Foldseek TM-score `6PT0` vs `5XRA` = `{:.4}`, Kabsch Cα RMSD = `{:.2} Å`); CB2 vs GPR55 = `{:.1}%` (Foldseek TM-score `6PT0` vs `9GE2` = `{:.4}`).\n",
        s5a["msa"]["pairwise_identity"]["CB2_vs_CB1"]["overlap_identity"].as_f64().unwrap_or(0.0) * 100.0,
        s5a["positive_controls"]["cb2_cb1_shared_7tm_fold_tm_gt_0_70"].as_f64().unwrap_or(0.0),
        kabsch_cb2_cb1,
        s5a["msa"]["pairwise_identity"]["CB2_vs_GPR55"]["overlap_identity"].as_f64().unwrap_or(0.0) * 100.0,
        s5a["positive_controls"]["cb2_gpr55_distant_orphan_tm_gt_0_50"].as_f64().unwrap_or(0.0),
    ));
    md.push_str("- **Non-Conserved Orthosteric Selectivity Drivers (`CB2` vs `CB1` / `GPR55`):**\n\n");
    md.push_str("| CB2 Residue | Aligned CB1 | Aligned GPR55 | CB2 Active Pocket (6PT0) | CB2 Inactive Pocket (5ZTY) | Min Dist (Å) |\n");
    md.push_str("| --- | --- | --- | --- | --- | ---: |\n");
    if let Some(drivers) = s5a["cb2_selectivity_driver_residues"].as_array() {
        for d in drivers {
            md.push_str(&format!(
                "| `{}` | `{}` | `{}` | {} | {} | {:.3} |\n",
                d["cb2"].as_str().unwrap_or("-"),
                d["cb1"].as_str().unwrap_or("-"),
                d["gpr55"].as_str().unwrap_or("-"),
                d["cb2_in_active_pocket"].as_bool().unwrap_or(false),
                d["cb2_in_inactive_pocket"].as_bool().unwrap_or(false),
                d["cb2_min_dist_angstrom"].as_f64().unwrap_or(0.0),
            ));
        }
    }
    md.push_str("\n![CB2 vs CB1 vs GPR55 Orthosteric Pocket Selectivity](figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png)\n\n");

    md.push_str("## 2. Stage 5b — pH 7.4 Protonation, AutoDock Vina Docking & Strain Controls\n\n");
    md.push_str(&format!(
        "- **Coverage:** All **{}** Phase 4 shortlist candidates + 5 native co-crystallized positive controls + 7 cannabinoid benchmarks + 2 negative decoys (`60` ligands × `5` receptors = `300` AutoDock Vina v1.2.7 dockings via native Rust shard driver).\n",
        s5b.total_shortlist_candidates
    ));
    md.push_str(&format!(
        "- **Strain Qualification:** `{}/{}` shortlist candidates pass the MMFF94s bound-conformational strain filter (`<= {:.1} kcal/mol` low-strain / `<= {:.1} kcal/mol` moderate-caution).\n\n",
        s5b.strain_qualified_cb2_active_count,
        s5b.total_shortlist_candidates,
        s5b.strain_cutoffs_kcal_mol.get("low_strain_max_kcal_mol").copied().unwrap_or(5.0),
        s5b.strain_cutoffs_kcal_mol.get("moderate_strain_max_kcal_mol").copied().unwrap_or(8.0),
    ));

    md.push_str("### Redocking Positive Controls & Negative Decoy Discrimination\n\n");
    md.push_str("| Receptor Key | PDB | Native Ligand | Best Vina ΔG (kcal/mol) | Heavy-Atom RMSD (Å) | Status |\n");
    md.push_str("| --- | --- | --- | ---: | ---: | --- |\n");
    for pc in &s5b.positive_controls {
        md.push_str(&format!(
            "| `{}` | `{}` | {} | {:.2} | {:.3} | {} |\n",
            pc.receptor_key,
            pc.pdb_id,
            pc.ligand_name,
            pc.best_affinity_kcal_mol,
            pc.heavy_atom_rmsd_angstrom,
            if pc.passed { "PASS" } else { "FAIL" }
        ));
    }
    md.push_str("\n| Receptor Key | Negative Decoy | Decoy ΔG (kcal/mol) | Native ΔG (kcal/mol) | ΔΔG Gap (kcal/mol) | Status |\n");
    md.push_str("| --- | --- | ---: | ---: | ---: | --- |\n");
    for nc in &s5b.negative_controls {
        md.push_str(&format!(
            "| `{}` | {} | {:.2} | {:.2} | +{:.2} | {} |\n",
            nc.receptor_key,
            nc.decoy_name,
            nc.decoy_best_affinity_kcal_mol,
            nc.native_best_affinity_kcal_mol,
            nc.delta_affinity_kcal_mol,
            if nc.passed { "PASS" } else { "FAIL" }
        ));
    }

    md.push_str("\n### Top Per-Context Strain-Qualified Candidates (`in_silico`)\n\n");
    md.push_str("| Candidate | Context Eligibility | CB2 ΔG (kcal/mol) | CB1 ΔG (kcal/mol) | ΔΔG (CB2-CB1) | Strain (kcal/mol) | Driver Contacts | Structural Score |\n");
    md.push_str("| --- | --- | ---: | ---: | ---: | ---: | --- | ---: |\n");
    let mut ranked = s5b.candidates.clone();
    ranked.sort_by(|a, b| {
        b.structural_score
            .total_cmp(&a.structural_score)
            .then_with(|| a.candidate_id.cmp(&b.candidate_id))
    });
    for c in ranked.iter().take(12) {
        let mut ctxs = Vec::new();
        if let Some(r) = c.gbm_structural_rank {
            ctxs.push(format!("GBM #{r}"));
        }
        if let Some(r) = c.brca_structural_rank {
            ctxs.push(format!("BRCA #{r}"));
        }
        if let Some(r) = c.paad_structural_rank {
            ctxs.push(format!("PAAD #{r}"));
        }
        let drv = if c.cb2_driver_contacts.is_empty() {
            "-".to_string()
        } else {
            c.cb2_driver_contacts.join(", ")
        };
        md.push_str(&format!(
            "| `{}` | {} | {:.2} | {:.2} | {:.2} | {:.2} ({}) | {} | {:.4} |\n",
            c.candidate_id,
            ctxs.join(", "),
            c.cb2_active_dg,
            c.cb1_active_dg,
            c.ddg_cb2_over_cb1_active,
            c.cb2_active_strain_kcal,
            c.cb2_active_strain_tier,
            drv,
            c.structural_score
        ));
    }
    md.push_str("\n![Top TCGA-GBM Lead in CB2 Active Pocket](figures/phase5_top_gbm_cb2_complex.png)\n\n");
    md.push_str("![Top Peripheral BRCA/PAAD Lead in CB2 Active Pocket](figures/phase5_top_peripheral_cb2_complex.png)\n\n");

    let cf0 = s5c
        .complexes
        .first()
        .context("5c complexes cannot be empty")?;
    md.push_str("## 3. Stage 5c — Boltz-2 (MIT) Joint Co-Folding & Native Rust 3D PLIF\n\n");
    md.push_str(&format!(
        "- **Engine & License:** `Boltz-2 {}` (`{}` license, `accelerator={}`); **{}** complexes co-folded including **{}** complexes on the orphan receptor **GPR55** (`gpr55_scoring_weight = 0.0` preserved).\n",
        s5c.engine_version, s5c.engine_license, cf0.accelerator, s5c.total_complexes, s5c.gpr55_complex_count
    ));
    md.push_str("- **GPR55 Docking vs. Co-Folding Caveat:** For the 4 lead candidates on orphan `GPR55`, Boltz-2 ligand poses diverge substantially from rigid AutoDock Vina poses (`3.29–7.05 Å` nearest-heavy-atom RMSD, with `19` steric atom-pair clashes on `GPR55__vcan_01482`); these predictions do **not** provide independent GPR55 pose confirmation (`gpr55_scoring_weight = 0.0`).\n");
    md.push_str("- **PLIF Counting Semantics:** Favorable counts (`HB`, `Hyd`, `π`, halogen, salt-bridge) are reported per residue and summed into `total_contacts`; `clash_count` counts individual heavy-atom pairs `< 2.2 Å` (excluded from `total_contacts`, included in detailed `contacts`).\n\n");
    md.push_str("| Complex ID | Target | Ligand | Role | ipTM | Complex pLDDT | Cα RMSD vs Ref (Å) | Vina RMSD (Å) | Rust PLIF (HB / Hyd / π) |\n");
    md.push_str("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |\n");
    for x in &s5c.complexes {
        let ca_rmsd = x
            .receptor_ca_rmsd_vs_crystal_angstrom
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "-".to_string());
        let vina_rmsd = x
            .ligand_rmsd_vs_vina_angstrom
            .map(|v| format!("{v:.2}"))
            .unwrap_or_else(|| "-".to_string());
        md.push_str(&format!(
            "| `{}` | `{}` | `{}` | {} | {:.3} | {:.3} | {} | {} | {} / {} / {} |\n",
            x.complex_id,
            x.receptor_symbol,
            x.ligand_id,
            x.role,
            x.iptm,
            x.complex_plddt,
            ca_rmsd,
            vina_rmsd,
            x.plif.hbond_count,
            x.plif.hydrophobic_count,
            x.plif.pi_stacking_count,
        ));
    }
    md.push_str("\n![Boltz-2 Co-Folded GPR55 Complex vs Experimental 9GE2](figures/phase5_gpr55_boltz2_cofold.png)\n\n");

    md.push_str("## 4. Stage 5d — OpenMM + OpenFF Sage Molecular Dynamics Stability\n\n");
    let tr0 = s5d
        .trajectories
        .first()
        .context("5d trajectories cannot be empty")?;
    md.push_str(&format!(
        "- **Protocol & Timescale Caveat:** `{}` protein + `{}` (OpenFF Sage) ligand in `{}` implicit solvent (`{:.0} K`, `{:.0} fs` HMR, `{}` charges, OpenMM `platform={}`, non-pocket transmembrane Cα backbone restraint, pocket sidechains & ligand 100% unrestrained). Heuristic pass rule: `mean_ligand_rmsd <= {:.1} Å` and `contact_persistence >= {:.2}` over `{:.0} ps`. Because `500 ps` restrained implicit-solvent MD samples local pocket retention rather than microsecond conformational transitions or lipid permeation, passing trajectories represent a **short-timescale pose-retention heuristic**, not long-timescale (`>= 100 ns` explicit POPC bilayer) binding stability.\n\n",
        tr0.force_field_protein,
        tr0.force_field_ligand,
        tr0.solvent_model,
        tr0.temperature_k,
        tr0.timestep_fs,
        tr0.charge_method,
        tr0.platform,
        s5d.stability_thresholds.max_mean_ligand_rmsd_angstrom,
        s5d.stability_thresholds.min_pocket_contact_persistence,
        tr0.production_ps,
    ));
    md.push_str("| Complex ID | Target | Ligand | Role | Prod (ps) | Mean Lig RMSD (Å) | Pocket Cα RMSD (Å) | Contact Persistence | Stable |\n");
    md.push_str("| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |\n");
    for tr in &s5d.trajectories {
        md.push_str(&format!(
            "| `{}` | `{}` | `{}` | {} | {:.0} | {:.3} ± {:.3} | {:.3} | {:.1}% | {} |\n",
            tr.complex_id,
            tr.receptor_symbol,
            tr.ligand_id,
            tr.role,
            tr.production_ps,
            tr.ligand_rmsd_mean_angstrom,
            tr.ligand_rmsd_sd_angstrom,
            tr.pocket_ca_rmsd_mean_angstrom,
            tr.pocket_contact_persistence * 100.0,
            if tr.md_stable_pass { "PASS" } else { "CAUTION" }
        ));
    }

    md.push_str("\n## 5. Gate 3 Evidence Summary (Maintainer Decision Pending)\n\n");
    md.push_str(&format!(
        "- **Gate 3 Status:** `{}` (`recommended_pick: null`).\n",
        s5e["gate3_decision_status"].as_str().unwrap_or("pending_maintainer_review")
    ));
    md.push_str("- **Oncology Safety & Regimen Compatibility Notes:**\n");
    md.push_str("  - *CYP / Efflux Baseline (`1d_openfda_labels_ddi.json`):* Approved cannabinoid class flags `CYP2C9`, `CYP2C19`, `CYP3A4`, `UGT1A9`, `UGT2B7`, `ABCB1` (P-gp), and `ABCG2` (BCRP). Candidates with `cLogP > 3.5` or `MW > 400` carry a lipophilic CYP inhibition screening flag requiring recombinant CYP3A4/2C9 IC50 profiling.\n");
    md.push_str("  - *Checkpoint Immunotherapy (`1c_literature_mechanisms_ici.json`):* Observational human studies (PMID `30670598`, PMID `32872248`) and preclinical `CNR2` signaling warrant explicit syngeneic T-cell/macrophage safety controls before any anti-PD-1/PD-L1 combination testing.\n");
    md.push_str("  - *Indication-Specific Caveats:* `TCGA-GBM` requires CNS penetration (`CNS MPO >= 4`); `TCGA-BRCA` excludes `HER2+` due to conflicting pro-oncogenic CB2 literature (PMID `25855725`); `TCGA-PAAD` contrasts non-CYP gemcitabine vs CYP3A4/ABCG2-sensitive FOLFIRINOX.\n");
    md.push_str("- **Tool, Data & Model License Inventory:**\n\n");
    md.push_str("| Component | Version | License | Isolation / Scope |\n");
    md.push_str("| --- | --- | --- | --- |\n");
    if let Some(tools) = s5e["tool_and_license_inventory"].as_object() {
        for (name, info) in tools {
            let scope = info["license_scope"]
                .as_str()
                .unwrap_or("Isolated Phase 5 tool");
            md.push_str(&format!(
                "| `{}` | `{}` | `{}` | {} |\n",
                name,
                info["version"].as_str().unwrap_or("-"),
                info["license"].as_str().unwrap_or("-"),
                scope,
            ));
        }
    }

    md.push_str("\n## 6. Primary Citations & Structural Provenance\n\n");
    md.push_str("- CB2 active cryo-EM (`6PT0`, WIN 55,212-2; `6KPF`, AM12033) and inactive crystal (`5ZTY`, AM10257): RCSB PDB.\n");
    md.push_str("- CB1 active crystal (`5XRA`, AM11542) and inactive crystal (`5TGZ`, AM6538): RCSB PDB.\n");
    md.push_str("- GPR55 cryo-EM (`9GE2`, ML184; `8ZX5`, AM251; `8ZX4`, LPI) and AlphaFold DB (`AF-Q9Y2T6-F1`): RCSB PDB & EBI AlphaFold DB.\n");
    md.push_str("- Clinical ICI observational cohorts: Taha et al. (2019, PMID `30670598`), Bar-Sela et al. (2020, PMID `32872248`).\n");
    md.push_str("- HER2+ CB2 subtype stratification caveat: Pérez-Gómez et al. (2015, PMID `25855725`).\n");

    Ok(md)
}

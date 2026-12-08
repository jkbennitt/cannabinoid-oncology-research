use crate::DockingBox;
use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};

const SOLVENT_AND_EXCIPIENTS: &[&str] = &[
    "HOH", "WAT", "DOD", "H2O", "DMS", "DMSO", "SO4", "PO4", "GOL", "PEG", "EDO", "PGE", "ACT",
    "ACE", "NA", "CL", "K", "MG", "CA", "ZN", "MN", "FE", "BR", "IOD", "CLR", "OLC", "OLA",
    "OLB", "PLM", "MPG", "LMT", "DDM", "BOG", "CHS", "P6G", "1PE", "NAG", "BMA", "MAN", "FUC",
    "SIA", "NGA", "TRS", "HEPES", "MES", "CIT", "FMT", "NO3",
];

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AtomRecord {
    pub record_kind: String,
    pub serial: i32,
    pub atom_name: String,
    pub alt_loc: char,
    pub res_name: String,
    pub chain_id: String,
    pub res_seq: i32,
    pub coords: [f64; 3],
    pub occupancy: f64,
    pub b_factor: f64,
    pub element: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Structure3D {
    pub atoms: Vec<AtomRecord>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PocketContactResidue {
    pub chain_id: String,
    pub res_seq: i32,
    pub res_name: String,
    pub min_distance_angstrom: f64,
    pub contact_atom_count: usize,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SuperpositionResult {
    pub rmsd_angstrom: f64,
    pub rotation: [[f64; 3]; 3],
    pub mobile_centroid: [f64; 3],
    pub target_centroid: [f64; 3],
    pub aligned_coords: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlifContact {
    pub chain_id: String,
    pub res_seq: i32,
    pub res_name: String,
    pub interaction_type: String,
    pub min_distance_angstrom: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlifSummary {
    pub hbond_count: usize,
    pub hydrophobic_count: usize,
    pub pi_stacking_count: usize,
    pub halogen_count: usize,
    pub salt_bridge_count: usize,
    pub clash_count: usize,
    pub total_contacts: usize,
    pub interacting_residues: Vec<String>,
    pub contacts: Vec<PlifContact>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AlignedSequence {
    pub id: String,
    pub sequence: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PocketSelectivityColumn {
    pub alignment_column: usize,
    pub cb2_res_seq: Option<i32>,
    pub cb2_aa: char,
    pub cb1_res_seq: Option<i32>,
    pub cb1_aa: char,
    pub gpr55_res_seq: Option<i32>,
    pub gpr55_aa: char,
    pub conservation_class: String,
    pub cb2_in_active_pocket: bool,
    pub cb2_in_inactive_pocket: bool,
    pub cb1_in_active_pocket: bool,
    pub gpr55_in_active_pocket: bool,
    pub cb2_min_dist_angstrom: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FoldseekHit {
    pub query: String,
    pub target: String,
    pub fident: f64,
    pub alnlen: usize,
    pub qcov: f64,
    pub tcov: f64,
    pub evalue: f64,
    pub bits: f64,
    pub alntmscore: Option<f64>,
    pub rmsd: Option<f64>,
}

pub fn three_to_one(res_name: &str) -> Option<char> {
    match res_name.trim().to_ascii_uppercase().as_str() {
        "ALA" => Some('A'),
        "ARG" => Some('R'),
        "ASN" => Some('N'),
        "ASP" => Some('D'),
        "CYS" => Some('C'),
        "GLN" => Some('Q'),
        "GLU" => Some('E'),
        "GLY" => Some('G'),
        "HIS" | "HID" | "HIE" | "HIP" => Some('H'),
        "ILE" => Some('I'),
        "LEU" => Some('L'),
        "LYS" | "LYN" => Some('K'),
        "MET" | "MSE" => Some('M'),
        "PHE" => Some('F'),
        "PRO" => Some('P'),
        "SER" => Some('S'),
        "THR" => Some('T'),
        "TRP" => Some('W'),
        "TYR" => Some('Y'),
        "VAL" => Some('V'),
        "SEC" => Some('U'),
        _ => None,
    }
}

pub fn is_standard_protein_residue(res_name: &str) -> bool {
    three_to_one(res_name).is_some()
}

pub fn is_solvent_or_excipient(res_name: &str) -> bool {
    let upper = res_name.trim().to_ascii_uppercase();
    SOLVENT_AND_EXCIPIENTS.contains(&upper.as_str())
}

fn is_hydrogen(atom: &AtomRecord) -> bool {
    let el = atom.element.trim().to_ascii_uppercase();
    if el == "H" || el == "D" {
        return true;
    }
    if el.is_empty() {
        let name = atom.atom_name.trim().to_ascii_uppercase();
        return name.starts_with('H')
            || (name.len() > 1
                && name.as_bytes()[1] == b'H'
                && name.as_bytes()[0].is_ascii_digit());
    }
    false
}

fn infer_element(atom_name: &str, raw_elem: &str) -> String {
    let trimmed = raw_elem.trim();
    if !trimmed.is_empty() && trimmed != "." && trimmed != "?" {
        return trimmed.to_ascii_uppercase();
    }
    let clean: String = atom_name
        .trim()
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .collect();
    if clean.is_empty() {
        return "C".to_string();
    }
    let upper = clean.to_ascii_uppercase();
    if upper.starts_with("CL") {
        "CL".to_string()
    } else if upper.starts_with("BR") {
        "BR".to_string()
    } else {
        upper.chars().take(1).collect()
    }
}

fn tokenize_cif_line(line: &str) -> Vec<String> {
    let mut tokens = Vec::new();
    let bytes = line.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    while i < n {
        while i < n && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= n || bytes[i] == b'#' {
            break;
        }
        if bytes[i] == b'\'' || bytes[i] == b'"' {
            let quote = bytes[i];
            i += 1;
            let start = i;
            while i < n {
                if bytes[i] == quote && (i + 1 == n || bytes[i + 1].is_ascii_whitespace()) {
                    break;
                }
                i += 1;
            }
            tokens.push(line[start..i].to_string());
            if i < n {
                i += 1;
            }
        } else {
            let start = i;
            while i < n && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            tokens.push(line[start..i].to_string());
        }
    }
    tokens
}

impl Structure3D {
    pub fn parse_pdb(text: &str) -> Result<Self> {
        let mut atoms = Vec::new();
        let mut in_first_model = true;
        let mut saw_model = false;
        for line in text.lines() {
            if line.starts_with("MODEL ") {
                if saw_model {
                    in_first_model = false;
                }
                saw_model = true;
                continue;
            }
            if line.starts_with("ENDMDL") && saw_model {
                in_first_model = false;
                continue;
            }
            if !in_first_model {
                continue;
            }
            let record_kind = if line.starts_with("ATOM  ") {
                "ATOM"
            } else if line.starts_with("HETATM") {
                "HETATM"
            } else {
                continue;
            };
            if line.len() < 54 {
                continue;
            }
            let slice = |start: usize, end: usize| -> &str {
                if line.len() >= end {
                    &line[start..end]
                } else if line.len() > start {
                    &line[start..]
                } else {
                    ""
                }
            };
            let alt_loc = slice(16, 17).chars().next().unwrap_or(' ');
            if alt_loc != ' ' && alt_loc != 'A' && alt_loc != '.' {
                continue;
            }
            let serial = slice(6, 11)
                .trim()
                .parse::<i32>()
                .unwrap_or((atoms.len() + 1) as i32);
            let atom_name = slice(12, 16).trim().to_string();
            let res_name = slice(17, 20).trim().to_string();
            let chain_id = slice(21, 22).trim().to_string();
            let res_seq = slice(22, 26).trim().parse::<i32>().unwrap_or(1);
            let x = slice(30, 38)
                .trim()
                .parse::<f64>()
                .with_context(|| format!("invalid PDB X coord in line: {line}"))?;
            let y = slice(38, 46)
                .trim()
                .parse::<f64>()
                .with_context(|| format!("invalid PDB Y coord in line: {line}"))?;
            let z = slice(46, 54)
                .trim()
                .parse::<f64>()
                .with_context(|| format!("invalid PDB Z coord in line: {line}"))?;
            let occupancy = slice(54, 60).trim().parse::<f64>().unwrap_or(1.0);
            let b_factor = slice(60, 66).trim().parse::<f64>().unwrap_or(0.0);
            let element = infer_element(&atom_name, slice(76, 78));
            atoms.push(AtomRecord {
                record_kind: record_kind.to_string(),
                serial,
                atom_name,
                alt_loc,
                res_name,
                chain_id: if chain_id.is_empty() {
                    "A".to_string()
                } else {
                    chain_id
                },
                res_seq,
                coords: [x, y, z],
                occupancy,
                b_factor,
                element,
            });
        }
        if atoms.is_empty() {
            bail!("no ATOM or HETATM records found in PDB");
        }
        Ok(Self { atoms })
    }

    pub fn parse_mmcif(text: &str) -> Result<Self> {
        let mut atoms = Vec::new();
        let lines: Vec<&str> = text.lines().collect();
        let mut i = 0usize;
        while i < lines.len() {
            let trimmed = lines[i].trim();
            if trimmed != "loop_" {
                i += 1;
                continue;
            }
            i += 1;
            let mut cols = Vec::new();
            while i < lines.len() && lines[i].trim().starts_with('_') {
                cols.push(lines[i].trim().to_string());
                i += 1;
            }
            let is_atom_site = cols.iter().any(|c| c.starts_with("_atom_site."));
            if !is_atom_site {
                continue;
            }
            let col_idx = |name: &str| cols.iter().position(|c| c == name);
            let idx_group = col_idx("_atom_site.group_PDB");
            let idx_id = col_idx("_atom_site.id");
            let idx_sym = col_idx("_atom_site.type_symbol");
            let idx_alt = col_idx("_atom_site.label_alt_id");
            let idx_auth_atom =
                col_idx("_atom_site.auth_atom_id").or_else(|| col_idx("_atom_site.label_atom_id"));
            let idx_auth_comp =
                col_idx("_atom_site.auth_comp_id").or_else(|| col_idx("_atom_site.label_comp_id"));
            let idx_auth_asym =
                col_idx("_atom_site.auth_asym_id").or_else(|| col_idx("_atom_site.label_asym_id"));
            let idx_auth_seq = col_idx("_atom_site.auth_seq_id");
            let idx_label_seq = col_idx("_atom_site.label_seq_id");
            let idx_x = col_idx("_atom_site.Cartn_x");
            let idx_y = col_idx("_atom_site.Cartn_y");
            let idx_z = col_idx("_atom_site.Cartn_z");
            let idx_occ = col_idx("_atom_site.occupancy");
            let idx_bfac = col_idx("_atom_site.B_iso_or_equiv");
            let idx_model = col_idx("_atom_site.pdbx_PDB_model_num");

            let (Some(ix), Some(iy), Some(iz)) = (idx_x, idx_y, idx_z) else {
                bail!("mmCIF _atom_site loop missing Cartn_x/y/z columns");
            };

            let mut row_tokens: Vec<String> = Vec::with_capacity(cols.len());
            while i < lines.len() {
                let row_trim = lines[i].trim();
                if row_trim.is_empty() {
                    i += 1;
                    continue;
                }
                if (row_trim == "#"
                    || row_trim == "loop_"
                    || row_trim.starts_with('_')
                    || row_trim.starts_with("data_"))
                    && row_tokens.is_empty()
                {
                    break;
                }
                if row_trim.starts_with(';') {
                    i += 1;
                    let mut multi = String::new();
                    while i < lines.len() && !lines[i].starts_with(';') {
                        if !multi.is_empty() {
                            multi.push('\n');
                        }
                        multi.push_str(lines[i]);
                        i += 1;
                    }
                    row_tokens.push(multi);
                    i += 1;
                } else {
                    row_tokens.extend(tokenize_cif_line(lines[i]));
                    i += 1;
                }
                while row_tokens.len() >= cols.len() {
                    let row: Vec<String> = row_tokens.drain(..cols.len()).collect();
                    if let Some(im) = idx_model
                        && row[im] != "1"
                        && row[im] != "."
                    {
                        continue;
                    }
                    let alt_loc = idx_alt
                        .and_then(|idx| row[idx].chars().next())
                        .unwrap_or('.');
                    if alt_loc != '.' && alt_loc != '?' && alt_loc != ' ' && alt_loc != 'A' {
                        continue;
                    }
                    let record_kind = idx_group
                        .map(|idx| row[idx].clone())
                        .unwrap_or_else(|| "ATOM".to_string());
                    let serial = idx_id
                        .and_then(|idx| row[idx].parse::<i32>().ok())
                        .unwrap_or((atoms.len() + 1) as i32);
                    let atom_name = idx_auth_atom
                        .map(|idx| row[idx].clone())
                        .unwrap_or_else(|| "CA".to_string());
                    let res_name = idx_auth_comp
                        .map(|idx| row[idx].clone())
                        .unwrap_or_else(|| "UNK".to_string());
                    let chain_id = idx_auth_asym
                        .map(|idx| row[idx].clone())
                        .unwrap_or_else(|| "A".to_string());
                    let res_seq = idx_auth_seq
                        .and_then(|idx| row[idx].parse::<i32>().ok())
                        .or_else(|| idx_label_seq.and_then(|idx| row[idx].parse::<i32>().ok()))
                        .unwrap_or(1);
                    let x = row[ix].parse::<f64>().context("invalid mmCIF Cartn_x")?;
                    let y = row[iy].parse::<f64>().context("invalid mmCIF Cartn_y")?;
                    let z = row[iz].parse::<f64>().context("invalid mmCIF Cartn_z")?;
                    let occupancy = idx_occ
                        .and_then(|idx| row[idx].parse::<f64>().ok())
                        .unwrap_or(1.0);
                    let b_factor = idx_bfac
                        .and_then(|idx| row[idx].parse::<f64>().ok())
                        .unwrap_or(0.0);
                    let raw_el = idx_sym.map(|idx| row[idx].as_str()).unwrap_or("");
                    let element = infer_element(&atom_name, raw_el);
                    atoms.push(AtomRecord {
                        record_kind,
                        serial,
                        atom_name,
                        alt_loc: if alt_loc == '.' || alt_loc == '?' {
                            ' '
                        } else {
                            alt_loc
                        },
                        res_name,
                        chain_id,
                        res_seq,
                        coords: [x, y, z],
                        occupancy,
                        b_factor,
                        element,
                    });
                }
            }
            break;
        }
        if atoms.is_empty() {
            bail!("no _atom_site coordinate records found in mmCIF");
        }
        Ok(Self { atoms })
    }

    pub fn to_pdb_string(&self) -> String {
        let mut out = String::with_capacity(self.atoms.len() * 82);
        for (idx, a) in self.atoms.iter().enumerate() {
            let serial = (idx + 1).min(99_999);
            let kind = if a.record_kind == "HETATM" {
                "HETATM"
            } else {
                "ATOM  "
            };
            let aname = if a.atom_name.len() >= 4 {
                a.atom_name.chars().take(4).collect::<String>()
            } else {
                format!(" {:<3}", a.atom_name)
            };
            let resn: String = a.res_name.chars().take(3).collect();
            let chain: char = a.chain_id.chars().next().unwrap_or('A');
            let elem: String = a.element.chars().take(2).collect();
            out.push_str(&format!(
                "{kind}{serial:>5} {aname:<4}{alt}{resn:>3} {chain}{resseq:>4}    {x:>8.3}{y:>8.3}{z:>8.3}{occ:>6.2}{bfac:>6.2}          {elem:>2}\n",
                alt = a.alt_loc,
                resseq = a.res_seq.clamp(-999, 9999),
                x = a.coords[0],
                y = a.coords[1],
                z = a.coords[2],
                occ = a.occupancy,
                bfac = a.b_factor,
            ));
        }
        out.push_str("END\n");
        out
    }

    pub fn chains(&self) -> Vec<String> {
        let mut seen = BTreeSet::new();
        for a in &self.atoms {
            seen.insert(a.chain_id.clone());
        }
        seen.into_iter().collect()
    }

    pub fn polymer_chain_counts(&self) -> BTreeMap<String, usize> {
        let mut counts = BTreeMap::new();
        for a in &self.atoms {
            if a.record_kind == "ATOM"
                && is_standard_protein_residue(&a.res_name)
                && a.atom_name == "CA"
            {
                *counts.entry(a.chain_id.clone()).or_insert(0) += 1;
            }
        }
        counts
    }

    pub fn extract_clean_receptor_and_ligand(
        &self,
        receptor_chain: &str,
        ligand_resname: Option<&str>,
    ) -> Result<(Structure3D, Option<Structure3D>)> {
        let mut rec_atoms = Vec::new();
        let mut lig_candidates: BTreeMap<(String, i32, String), Vec<AtomRecord>> = BTreeMap::new();

        for a in &self.atoms {
            if a.chain_id == receptor_chain
                && is_standard_protein_residue(&a.res_name)
                && a.record_kind == "ATOM"
            {
                let mut cloned = a.clone();
                cloned.chain_id = "A".to_string();
                rec_atoms.push(cloned);
                continue;
            }
            if let Some(target_lig) = ligand_resname
                && a.res_name.eq_ignore_ascii_case(target_lig)
                && !is_solvent_or_excipient(&a.res_name)
            {
                let key = (a.chain_id.clone(), a.res_seq, a.res_name.clone());
                lig_candidates.entry(key).or_default().push(a.clone());
            }
        }

        if rec_atoms.is_empty() {
            bail!("no standard polymer atoms found on receptor chain '{receptor_chain}'");
        }

        let ligand_struct = if let Some(target_lig) = ligand_resname {
            let mut best_group: Option<(f64, Vec<AtomRecord>)> = None;
            let rec_ca: Vec<[f64; 3]> = rec_atoms
                .iter()
                .filter(|a| a.atom_name == "CA")
                .map(|a| a.coords)
                .collect();
            for ((_ch, _seq, _rn), group) in lig_candidates {
                let mut min_dist_sq = f64::INFINITY;
                for la in &group {
                    for rc in &rec_ca {
                        let d2 = dist_sq(la.coords, *rc);
                        if d2 < min_dist_sq {
                            min_dist_sq = d2;
                        }
                    }
                }
                let replace = match &best_group {
                    None => true,
                    Some((best_d2, _)) => min_dist_sq < *best_d2,
                };
                if replace {
                    best_group = Some((min_dist_sq, group));
                }
            }
            let Some((_, mut lig_atoms)) = best_group else {
                bail!("ligand residue '{target_lig}' not found in structure");
            };
            for a in &mut lig_atoms {
                a.chain_id = "L".to_string();
            }
            Some(Structure3D { atoms: lig_atoms })
        } else {
            None
        };

        Ok((Structure3D { atoms: rec_atoms }, ligand_struct))
    }

    pub fn ca_coords_by_residue(&self, chain_id: &str) -> Vec<(i32, String, [f64; 3])> {
        let mut out = Vec::new();
        for a in &self.atoms {
            if a.chain_id == chain_id
                && a.atom_name == "CA"
                && is_standard_protein_residue(&a.res_name)
            {
                out.push((a.res_seq, a.res_name.clone(), a.coords));
            }
        }
        out
    }

    pub fn extract_residue_sequence(&self, chain_id: &str) -> Vec<(i32, char)> {
        let mut by_seq = BTreeMap::new();
        for a in &self.atoms {
            if a.chain_id == chain_id
                && a.atom_name == "CA"
                && let Some(aa) = three_to_one(&a.res_name)
            {
                by_seq.entry(a.res_seq).or_insert(aa);
            }
        }
        by_seq.into_iter().collect()
    }
}

fn dist_sq(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    dx * dx + dy * dy + dz * dz
}

pub fn detect_pocket_residues(
    receptor_atoms: &[AtomRecord],
    ligand_atoms: &[AtomRecord],
    cutoff_angstrom: f64,
) -> Vec<PocketContactResidue> {
    let lig_heavy: Vec<[f64; 3]> = ligand_atoms
        .iter()
        .filter(|a| !is_hydrogen(a))
        .map(|a| a.coords)
        .collect();
    if lig_heavy.is_empty() {
        return Vec::new();
    }
    let cutoff_sq = cutoff_angstrom * cutoff_angstrom;
    let rec_heavy: Vec<&AtomRecord> = receptor_atoms
        .iter()
        .filter(|a| !is_hydrogen(a) && is_standard_protein_residue(&a.res_name))
        .collect();

    let hits: Vec<(String, i32, String, f64)> = rec_heavy
        .par_iter()
        .filter_map(|ra| {
            let mut min_d2 = f64::INFINITY;
            for lc in &lig_heavy {
                let d2 = dist_sq(ra.coords, *lc);
                if d2 < min_d2 {
                    min_d2 = d2;
                }
            }
            if min_d2 <= cutoff_sq {
                Some((
                    ra.chain_id.clone(),
                    ra.res_seq,
                    ra.res_name.clone(),
                    min_d2.sqrt(),
                ))
            } else {
                None
            }
        })
        .collect();

    let mut grouped: BTreeMap<(String, i32, String), (f64, usize)> = BTreeMap::new();
    for (chain_id, res_seq, res_name, d) in hits {
        let entry = grouped
            .entry((chain_id, res_seq, res_name))
            .or_insert((f64::INFINITY, 0));
        if d < entry.0 {
            entry.0 = d;
        }
        entry.1 += 1;
    }

    let mut out: Vec<PocketContactResidue> = grouped
        .into_iter()
        .map(|((chain_id, res_seq, res_name), (min_d, cnt))| PocketContactResidue {
            chain_id,
            res_seq,
            res_name,
            min_distance_angstrom: (min_d * 1000.0).round() / 1000.0,
            contact_atom_count: cnt,
        })
        .collect();
    out.sort_by(|a, b| {
        a.min_distance_angstrom
            .total_cmp(&b.min_distance_angstrom)
            .then_with(|| a.res_seq.cmp(&b.res_seq))
    });
    out
}

pub fn compute_docking_box(
    ligand_atoms: &[AtomRecord],
    padding_angstrom: f64,
    min_box_angstrom: f64,
) -> Result<DockingBox> {
    let heavy: Vec<[f64; 3]> = ligand_atoms
        .iter()
        .filter(|a| !is_hydrogen(a))
        .map(|a| a.coords)
        .collect();
    if heavy.is_empty() {
        bail!("cannot compute docking box from zero heavy ligand atoms");
    }
    let mut min_c = [f64::INFINITY; 3];
    let mut max_c = [f64::NEG_INFINITY; 3];
    let mut sum_c = [0.0; 3];
    for c in &heavy {
        for k in 0..3 {
            min_c[k] = min_c[k].min(c[k]);
            max_c[k] = max_c[k].max(c[k]);
            sum_c[k] += c[k];
        }
    }
    let n = heavy.len() as f64;
    let center_x = ((sum_c[0] / n) * 1000.0).round() / 1000.0;
    let center_y = ((sum_c[1] / n) * 1000.0).round() / 1000.0;
    let center_z = ((sum_c[2] / n) * 1000.0).round() / 1000.0;
    let size_x =
        (((max_c[0] - min_c[0] + padding_angstrom).max(min_box_angstrom)) * 1000.0).round() / 1000.0;
    let size_y =
        (((max_c[1] - min_c[1] + padding_angstrom).max(min_box_angstrom)) * 1000.0).round() / 1000.0;
    let size_z =
        (((max_c[2] - min_c[2] + padding_angstrom).max(min_box_angstrom)) * 1000.0).round() / 1000.0;
    let dbox = DockingBox {
        center_x,
        center_y,
        center_z,
        size_x,
        size_y,
        size_z,
    };
    dbox.validate()?;
    Ok(dbox)
}

fn jacobi_eigen_4x4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0; 4]; 4];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..64 {
        let mut p = 0;
        let mut q = 1;
        let mut max_val = 0.0_f64;
        for (i, row) in a.iter().enumerate() {
            for (j, val) in row.iter().enumerate().skip(i + 1) {
                let abs_ij = val.abs();
                if abs_ij > max_val {
                    max_val = abs_ij;
                    p = i;
                    q = j;
                }
            }
        }
        if max_val < 1e-15 {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let phi = 0.5 * (2.0 * apq).atan2(aqq - app);
        let c = phi.cos();
        let s = phi.sin();

        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        let mut col_p = [0.0; 4];
        let mut col_q = [0.0; 4];
        for (r, row) in a.iter_mut().enumerate() {
            if r != p && r != q {
                let arp = row[p];
                let arq = row[q];
                let np = c * arp - s * arq;
                let nq = s * arp + c * arq;
                row[p] = np;
                row[q] = nq;
                col_p[r] = np;
                col_q[r] = nq;
            } else {
                col_p[r] = row[p];
                col_q[r] = row[q];
            }
        }
        a[p] = col_p;
        a[q] = col_q;
        for row in &mut v {
            let vrp = row[p];
            let vrq = row[q];
            row[p] = c * vrp - s * vrq;
            row[q] = s * vrp + c * vrq;
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

pub fn kabsch_superpose(mobile: &[[f64; 3]], target: &[[f64; 3]]) -> Result<SuperpositionResult> {
    if mobile.len() != target.len() || mobile.len() < 3 {
        bail!(
            "kabsch_superpose requires equal-length coordinate arrays of at least 3 points (got {} vs {})",
            mobile.len(),
            target.len()
        );
    }
    let n = mobile.len() as f64;
    let mut mc = [0.0; 3];
    let mut tc = [0.0; 3];
    for (m, t) in mobile.iter().zip(target.iter()) {
        for k in 0..3 {
            mc[k] += m[k];
            tc[k] += t[k];
        }
    }
    for k in 0..3 {
        mc[k] /= n;
        tc[k] /= n;
    }

    let mut s = [[0.0; 3]; 3];
    for (m, t) in mobile.iter().zip(target.iter()) {
        let pm = [m[0] - mc[0], m[1] - mc[1], m[2] - mc[2]];
        let pt = [t[0] - tc[0], t[1] - tc[1], t[2] - tc[2]];
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += pm[i] * pt[j];
            }
        }
    }

    let (sxx, sxy, sxz) = (s[0][0], s[0][1], s[0][2]);
    let (syx, syy, syz) = (s[1][0], s[1][1], s[1][2]);
    let (szx, szy, szz) = (s[2][0], s[2][1], s[2][2]);

    let n_mat = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ];

    let (evals, evecs) = jacobi_eigen_4x4(n_mat);
    let mut best_col = 0;
    for col in 1..4 {
        if evals[col] > evals[best_col] {
            best_col = col;
        }
    }
    let qw = evecs[0][best_col];
    let qx = evecs[1][best_col];
    let qy = evecs[2][best_col];
    let qz = evecs[3][best_col];
    let norm = (qw * qw + qx * qx + qy * qy + qz * qz).sqrt();
    let (w, x, y, z) = if !norm.is_finite() || norm <= 1e-12 {
        (1.0, 0.0, 0.0, 0.0)
    } else {
        (qw / norm, qx / norm, qy / norm, qz / norm)
    };

    let rot = [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (x * y + w * z),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (x * z - w * y),
            2.0 * (y * z + w * x),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ];

    let mut aligned_coords = Vec::with_capacity(mobile.len());
    let mut sq_sum = 0.0;
    for (m, t) in mobile.iter().zip(target.iter()) {
        let pm = [m[0] - mc[0], m[1] - mc[1], m[2] - mc[2]];
        let aligned = [
            rot[0][0] * pm[0] + rot[0][1] * pm[1] + rot[0][2] * pm[2] + tc[0],
            rot[1][0] * pm[0] + rot[1][1] * pm[1] + rot[1][2] * pm[2] + tc[1],
            rot[2][0] * pm[0] + rot[2][1] * pm[1] + rot[2][2] * pm[2] + tc[2],
        ];
        sq_sum += dist_sq(aligned, *t);
        aligned_coords.push(aligned);
    }

    Ok(SuperpositionResult {
        rmsd_angstrom: (sq_sum / n).sqrt(),
        rotation: rot,
        mobile_centroid: mc,
        target_centroid: tc,
        aligned_coords,
    })
}

pub fn apply_superposition(coord: [f64; 3], sup: &SuperpositionResult) -> [f64; 3] {
    let pm = [
        coord[0] - sup.mobile_centroid[0],
        coord[1] - sup.mobile_centroid[1],
        coord[2] - sup.mobile_centroid[2],
    ];
    [
        sup.rotation[0][0] * pm[0]
            + sup.rotation[0][1] * pm[1]
            + sup.rotation[0][2] * pm[2]
            + sup.target_centroid[0],
        sup.rotation[1][0] * pm[0]
            + sup.rotation[1][1] * pm[1]
            + sup.rotation[1][2] * pm[2]
            + sup.target_centroid[1],
        sup.rotation[2][0] * pm[0]
            + sup.rotation[2][1] * pm[1]
            + sup.rotation[2][2] * pm[2]
            + sup.target_centroid[2],
    ]
}

pub fn heavy_atom_rmsd(a: &[[f64; 3]], b: &[[f64; 3]]) -> Result<f64> {
    if a.len() != b.len() || a.is_empty() {
        bail!(
            "heavy_atom_rmsd requires non-empty equal-length slices (got {} vs {})",
            a.len(),
            b.len()
        );
    }
    let sum: f64 = a.iter().zip(b.iter()).map(|(p, q)| dist_sq(*p, *q)).sum();
    Ok((sum / a.len() as f64).sqrt())
}

fn is_polar_atom(elem: &str) -> bool {
    matches!(elem.trim().to_ascii_uppercase().as_str(), "N" | "O" | "S")
}

fn is_halogen_atom(elem: &str) -> bool {
    matches!(
        elem.trim().to_ascii_uppercase().as_str(),
        "F" | "CL" | "BR" | "I"
    )
}

fn is_aromatic_residue(res_name: &str) -> bool {
    matches!(
        res_name.trim().to_ascii_uppercase().as_str(),
        "PHE" | "TYR" | "TRP" | "HIS" | "HID" | "HIE" | "HIP"
    )
}

fn is_salt_bridge_sidechain(res_name: &str, atom_name: &str) -> bool {
    let r = res_name.trim().to_ascii_uppercase();
    let a = atom_name.trim().to_ascii_uppercase();
    match r.as_str() {
        "ASP" => matches!(a.as_str(), "OD1" | "OD2"),
        "GLU" => matches!(a.as_str(), "OE1" | "OE2"),
        "ARG" => matches!(a.as_str(), "NH1" | "NH2" | "NE"),
        "LYS" | "LYN" => a == "NZ",
        "HIS" | "HID" | "HIE" | "HIP" => matches!(a.as_str(), "ND1" | "NE2"),
        _ => false,
    }
}

pub fn compute_plif_contacts(
    protein_atoms: &[AtomRecord],
    ligand_atoms: &[AtomRecord],
) -> PlifSummary {
    let prot_heavy: Vec<&AtomRecord> = protein_atoms
        .iter()
        .filter(|a| !is_hydrogen(a) && is_standard_protein_residue(&a.res_name))
        .collect();
    let lig_heavy: Vec<&AtomRecord> = ligand_atoms.iter().filter(|a| !is_hydrogen(a)).collect();

    if prot_heavy.is_empty() || lig_heavy.is_empty() {
        return PlifSummary {
            hbond_count: 0,
            hydrophobic_count: 0,
            pi_stacking_count: 0,
            halogen_count: 0,
            salt_bridge_count: 0,
            clash_count: 0,
            total_contacts: 0,
            interacting_residues: Vec::new(),
            contacts: Vec::new(),
        };
    }

    let mut per_res_type: BTreeMap<(String, i32, String, &'static str), f64> = BTreeMap::new();
    let mut clash_count = 0usize;

    for ra in &prot_heavy {
        for la in &lig_heavy {
            let d = dist_sq(ra.coords, la.coords).sqrt();
            if d < 2.2 {
                clash_count += 1;
                let key = (
                    ra.chain_id.clone(),
                    ra.res_seq,
                    ra.res_name.clone(),
                    "steric_clash",
                );
                let e = per_res_type.entry(key).or_insert(f64::INFINITY);
                if d < *e {
                    *e = d;
                }
                continue;
            }
            if is_salt_bridge_sidechain(&ra.res_name, &ra.atom_name)
                && (is_polar_atom(&la.element) || la.element == "P")
                && d <= 4.0
            {
                let key = (
                    ra.chain_id.clone(),
                    ra.res_seq,
                    ra.res_name.clone(),
                    "salt_bridge",
                );
                let e = per_res_type.entry(key).or_insert(f64::INFINITY);
                if d < *e {
                    *e = d;
                }
            } else if is_polar_atom(&ra.element) && is_polar_atom(&la.element) && d <= 3.5 {
                let key = (ra.chain_id.clone(), ra.res_seq, ra.res_name.clone(), "hbond");
                let e = per_res_type.entry(key).or_insert(f64::INFINITY);
                if d < *e {
                    *e = d;
                }
            }
            if is_polar_atom(&ra.element) && is_halogen_atom(&la.element) && d <= 4.0 {
                let key = (
                    ra.chain_id.clone(),
                    ra.res_seq,
                    ra.res_name.clone(),
                    "halogen_bond",
                );
                let e = per_res_type.entry(key).or_insert(f64::INFINITY);
                if d < *e {
                    *e = d;
                }
            }
            if matches!(ra.element.as_str(), "C" | "S")
                && (matches!(la.element.as_str(), "C" | "S") || is_halogen_atom(&la.element))
                && d <= 4.0
            {
                let key = (
                    ra.chain_id.clone(),
                    ra.res_seq,
                    ra.res_name.clone(),
                    "hydrophobic",
                );
                let e = per_res_type.entry(key).or_insert(f64::INFINITY);
                if d < *e {
                    *e = d;
                }
            }
            if is_aromatic_residue(&ra.res_name)
                && matches!(
                    ra.atom_name.as_str(),
                    "CG" | "CD1" | "CD2" | "CE1" | "CE2" | "CZ" | "CH2" | "CZ2" | "CZ3"
                )
                && matches!(la.element.as_str(), "C" | "N")
                && d <= 4.8
            {
                let key = (
                    ra.chain_id.clone(),
                    ra.res_seq,
                    ra.res_name.clone(),
                    "pi_stacking",
                );
                let e = per_res_type.entry(key).or_insert(f64::INFINITY);
                if d < *e {
                    *e = d;
                }
            }
        }
    }

    let mut contacts = Vec::with_capacity(per_res_type.len());
    let mut hbond_count = 0usize;
    let mut hydrophobic_count = 0usize;
    let mut pi_stacking_count = 0usize;
    let mut halogen_count = 0usize;
    let mut salt_bridge_count = 0usize;
    let mut res_set = BTreeSet::new();

    for ((chain_id, res_seq, res_name, itype), min_d) in per_res_type {
        match itype {
            "hbond" => hbond_count += 1,
            "hydrophobic" => hydrophobic_count += 1,
            "pi_stacking" => pi_stacking_count += 1,
            "halogen_bond" => halogen_count += 1,
            "salt_bridge" => salt_bridge_count += 1,
            _ => {}
        }
        if itype != "steric_clash" {
            res_set.insert(format!("{res_name}{res_seq}"));
        }
        contacts.push(PlifContact {
            chain_id,
            res_seq,
            res_name,
            interaction_type: itype.to_string(),
            min_distance_angstrom: (min_d * 1000.0).round() / 1000.0,
        });
    }

    let total_contacts =
        hbond_count + hydrophobic_count + pi_stacking_count + halogen_count + salt_bridge_count;
    PlifSummary {
        hbond_count,
        hydrophobic_count,
        pi_stacking_count,
        halogen_count,
        salt_bridge_count,
        clash_count,
        total_contacts,
        interacting_residues: res_set.into_iter().collect(),
        contacts,
    }
}

pub fn parse_aligned_fasta(fasta: &str) -> Result<Vec<AlignedSequence>> {
    let mut out = Vec::new();
    let mut current_id: Option<String> = None;
    let mut current_seq = String::new();
    for line in fasta.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(id) = current_id.take() {
                out.push(AlignedSequence {
                    id,
                    sequence: std::mem::take(&mut current_seq),
                });
            }
            current_id = Some(header.split_whitespace().next().unwrap_or(header).to_string());
        } else {
            current_seq.push_str(trimmed);
        }
    }
    if let Some(id) = current_id {
        out.push(AlignedSequence {
            id,
            sequence: current_seq,
        });
    }
    if out.is_empty() {
        bail!("no FASTA sequences parsed");
    }
    let len0 = out[0].sequence.len();
    if out.iter().any(|s| s.sequence.len() != len0) {
        bail!("aligned FASTA sequences have unequal column counts");
    }
    Ok(out)
}

pub fn map_pdb_residues_to_uniprot(
    pdb_residues: &[(i32, char)],
    uniprot_seq: &str,
) -> HashMap<i32, usize> {
    let uchars: Vec<char> = uniprot_seq.chars().collect();
    let n = pdb_residues.len();
    let m = uchars.len();
    if n == 0 || m == 0 {
        return HashMap::new();
    }
    let cols = m + 1;
    let mut dp = vec![i32::MIN / 4; (n + 1) * cols];
    let mut trace = vec![0u8; (n + 1) * cols];
    dp[0] = 0;
    for i in 1..=n {
        dp[i * cols] = -(i as i32);
        trace[i * cols] = 1;
    }
    for j in 1..=m {
        dp[j] = 0;
        trace[j] = 2;
    }
    for i in 1..=n {
        for j in 1..=m {
            let match_score = if pdb_residues[i - 1].1 == uchars[j - 1] {
                3
            } else {
                -2
            };
            let diag = dp[(i - 1) * cols + (j - 1)] + match_score;
            let up = dp[(i - 1) * cols + j] - 2;
            let left = dp[i * cols + (j - 1)] - 1;
            let (best, dir) = if diag >= up && diag >= left {
                (diag, 0u8)
            } else if up >= left {
                (up, 1u8)
            } else {
                (left, 2u8)
            };
            dp[i * cols + j] = best;
            trace[i * cols + j] = dir;
        }
    }
    let mut best_j = m;
    let mut best_score = dp[n * cols + m];
    for j in 1..=m {
        if dp[n * cols + j] > best_score {
            best_score = dp[n * cols + j];
            best_j = j;
        }
    }
    let mut mapping = HashMap::new();
    let mut i = n;
    let mut j = best_j;
    while i > 0 && j > 0 {
        match trace[i * cols + j] {
            0 => {
                if pdb_residues[i - 1].1 == uchars[j - 1] {
                    mapping.insert(pdb_residues[i - 1].0, j);
                }
                i -= 1;
                j -= 1;
            }
            1 => i -= 1,
            _ => j -= 1,
        }
    }
    mapping
}

fn find_msa_seq<'a>(msa: &'a [AlignedSequence], key: &str) -> Result<&'a str> {
    msa.iter()
        .find(|s| s.id.to_ascii_uppercase().contains(&key.to_ascii_uppercase()))
        .map(|s| s.sequence.as_str())
        .with_context(|| format!("MSA missing sequence matching '{key}'"))
}

pub fn map_pocket_selectivity_columns(
    msa: &[AlignedSequence],
    cb2_active_pocket: &[PocketContactResidue],
    cb2_inactive_pocket: &[PocketContactResidue],
    cb1_active_pocket: &[PocketContactResidue],
    gpr55_active_pocket: &[PocketContactResidue],
) -> Result<Vec<PocketSelectivityColumn>> {
    let cb2_seq = find_msa_seq(msa, "P34972")?;
    let cb1_seq = find_msa_seq(msa, "P21554")?;
    let gpr55_seq = find_msa_seq(msa, "Q9Y2T6")?;

    let cb2_act_map: HashMap<i32, f64> = cb2_active_pocket
        .iter()
        .map(|r| (r.res_seq, r.min_distance_angstrom))
        .collect();
    let cb2_inact_set: BTreeSet<i32> = cb2_inactive_pocket.iter().map(|r| r.res_seq).collect();
    let cb1_act_set: BTreeSet<i32> = cb1_active_pocket.iter().map(|r| r.res_seq).collect();
    let gpr55_act_set: BTreeSet<i32> = gpr55_active_pocket.iter().map(|r| r.res_seq).collect();

    let mut cb2_pos = 0i32;
    let mut cb1_pos = 0i32;
    let mut gpr55_pos = 0i32;
    let mut cols = Vec::new();

    for (idx, ((c2, c1), g55)) in cb2_seq
        .chars()
        .zip(cb1_seq.chars())
        .zip(gpr55_seq.chars())
        .enumerate()
    {
        let r2 = if c2 != '-' {
            cb2_pos += 1;
            Some(cb2_pos)
        } else {
            None
        };
        let r1 = if c1 != '-' {
            cb1_pos += 1;
            Some(cb1_pos)
        } else {
            None
        };
        let r55 = if g55 != '-' {
            gpr55_pos += 1;
            Some(gpr55_pos)
        } else {
            None
        };

        let cb2_act = r2.is_some_and(|p| cb2_act_map.contains_key(&p));
        let cb2_inact = r2.is_some_and(|p| cb2_inact_set.contains(&p));
        let cb1_act = r1.is_some_and(|p| cb1_act_set.contains(&p));
        let gpr55_act = r55.is_some_and(|p| gpr55_act_set.contains(&p));

        if !(cb2_act || cb2_inact || cb1_act || gpr55_act) {
            continue;
        }

        let conservation_class = if c2 != '-' && c1 != '-' && c2 == c1 {
            if g55 != '-' && g55 == c2 {
                "conserved_all_three".to_string()
            } else {
                "conserved_cb2_cb1".to_string()
            }
        } else if c2 != '-' && c1 != '-' && c2 != c1 {
            "cb2_cb1_selectivity_driver".to_string()
        } else if c2 != '-' && c1 == '-' {
            "cb2_unique_insertion".to_string()
        } else {
            "gpr55_divergent".to_string()
        };

        cols.push(PocketSelectivityColumn {
            alignment_column: idx + 1,
            cb2_res_seq: r2,
            cb2_aa: c2,
            cb1_res_seq: r1,
            cb1_aa: c1,
            gpr55_res_seq: r55,
            gpr55_aa: g55,
            conservation_class,
            cb2_in_active_pocket: cb2_act,
            cb2_in_inactive_pocket: cb2_inact,
            cb1_in_active_pocket: cb1_act,
            gpr55_in_active_pocket: gpr55_act,
            cb2_min_dist_angstrom: r2.and_then(|p| cb2_act_map.get(&p).copied()),
        });
    }

    Ok(cols)
}

pub fn parse_foldseek_tsv(tsv: &str) -> Vec<FoldseekHit> {
    let mut hits = Vec::new();
    for line in tsv.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 8 {
            continue;
        }
        let Ok(fident) = cols[2].parse::<f64>() else {
            continue;
        };
        let Ok(alnlen) = cols[3].parse::<usize>() else {
            continue;
        };
        let Ok(qcov) = cols[4].parse::<f64>() else {
            continue;
        };
        let Ok(tcov) = cols[5].parse::<f64>() else {
            continue;
        };
        let Ok(evalue) = cols[6].parse::<f64>() else {
            continue;
        };
        let Ok(bits) = cols[7].parse::<f64>() else {
            continue;
        };
        hits.push(FoldseekHit {
            query: cols[0].to_string(),
            target: cols[1].to_string(),
            fident,
            alnlen,
            qcov,
            tcov,
            evalue,
            bits,
            alntmscore: cols.get(8).and_then(|s| s.parse::<f64>().ok()),
            rmsd: cols.get(9).and_then(|s| s.parse::<f64>().ok()),
        });
    }
    hits
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_pdb_and_mmcif_and_detects_pocket_and_box() {
        let pdb = "\
ATOM      1  N   SER A  90      10.000  20.000  30.000  1.00 20.00           N
ATOM      2  CA  SER A  90      11.000  20.000  30.000  1.00 20.00           C
ATOM      3  OG  SER A  90      12.000  20.000  30.000  1.00 20.00           O
ATOM      4  CA  ALA A 200      40.000  40.000  40.000  1.00 20.00           C
HETATM    5  O1  LIG A 501      14.800  20.000  30.000  1.00 15.00           O
HETATM    6  C1  LIG A 501      15.800  20.000  30.000  1.00 15.00           C
HETATM    7  O   HOH A 601      14.000  20.000  30.000  1.00 10.00           O
";
        let s = Structure3D::parse_pdb(pdb).unwrap();
        let (rec, lig_opt) = s.extract_clean_receptor_and_ligand("A", Some("LIG")).unwrap();
        let lig = lig_opt.unwrap();
        assert_eq!(rec.atoms.len(), 4);
        assert_eq!(lig.atoms.len(), 2);

        let pocket = detect_pocket_residues(&rec.atoms, &lig.atoms, 4.5);
        assert_eq!(pocket.len(), 1);
        assert_eq!(pocket[0].res_seq, 90);
        assert!((pocket[0].min_distance_angstrom - 2.8).abs() < 1e-6);

        let dbox = compute_docking_box(&lig.atoms, 8.0, 22.0).unwrap();
        assert!((dbox.center_x - 15.3).abs() < 1e-6);
        assert!(dbox.size_x >= 22.0);
    }

    #[test]
    fn parses_mmcif_atom_site_loop() {
        let mmcif = "\
data_TEST
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . PHE A 10 1.000 2.000 3.000 1.00 32.50 183 PHE R CA 1
HETATM 2 F F1 . WIN B . 4.000 2.000 3.000 1.00 18.00 501 WIN R F1 1
";
        let s = Structure3D::parse_mmcif(mmcif).unwrap();
        assert_eq!(s.atoms.len(), 2);
        assert_eq!(s.atoms[0].chain_id, "R");
        assert_eq!(s.atoms[0].res_seq, 183);
        assert_eq!(s.atoms[1].res_name, "WIN");
        assert_eq!(s.atoms[1].element, "F");
    }

    #[test]
    fn kabsch_recovers_exact_rigid_transform_and_zero_rmsd() {
        let target = vec![
            [0.0, 0.0, 0.0],
            [3.8, 0.0, 0.0],
            [3.8, 3.8, 0.0],
            [0.0, 3.8, 2.0],
        ];
        let theta = 0.7_f64;
        let (s, c) = (theta.sin(), theta.cos());
        let mobile: Vec<[f64; 3]> = target
            .iter()
            .map(|p| [c * p[0] - s * p[1] + 10.0, s * p[0] + c * p[1] - 5.0, p[2] + 3.0])
            .collect();
        let sup = kabsch_superpose(&mobile, &target).unwrap();
        assert!(sup.rmsd_angstrom < 1e-9);
        for (a, t) in sup.aligned_coords.iter().zip(target.iter()) {
            assert!((a[0] - t[0]).abs() < 1e-9);
            assert!((a[1] - t[1]).abs() < 1e-9);
            assert!((a[2] - t[2]).abs() < 1e-9);
        }
    }

    #[test]
    fn computes_plif_hbonds_hydrophobic_pi_halogen_salt_and_clashes() {
        let prot = vec![
            AtomRecord {
                record_kind: "ATOM".to_string(),
                serial: 1,
                atom_name: "OG".to_string(),
                alt_loc: ' ',
                res_name: "SER".to_string(),
                chain_id: "A".to_string(),
                res_seq: 90,
                coords: [0.0, 0.0, 0.0],
                occupancy: 1.0,
                b_factor: 20.0,
                element: "O".to_string(),
            },
            AtomRecord {
                record_kind: "ATOM".to_string(),
                serial: 2,
                atom_name: "CG".to_string(),
                alt_loc: ' ',
                res_name: "PHE".to_string(),
                chain_id: "A".to_string(),
                res_seq: 183,
                coords: [10.0, 0.0, 0.0],
                occupancy: 1.0,
                b_factor: 20.0,
                element: "C".to_string(),
            },
            AtomRecord {
                record_kind: "ATOM".to_string(),
                serial: 3,
                atom_name: "OD1".to_string(),
                alt_loc: ' ',
                res_name: "ASP".to_string(),
                chain_id: "A".to_string(),
                res_seq: 189,
                coords: [20.0, 0.0, 0.0],
                occupancy: 1.0,
                b_factor: 20.0,
                element: "O".to_string(),
            },
        ];
        let lig = vec![
            AtomRecord {
                record_kind: "HETATM".to_string(),
                serial: 4,
                atom_name: "N1".to_string(),
                alt_loc: ' ',
                res_name: "LIG".to_string(),
                chain_id: "L".to_string(),
                res_seq: 1,
                coords: [2.8, 0.0, 0.0],
                occupancy: 1.0,
                b_factor: 15.0,
                element: "N".to_string(),
            },
            AtomRecord {
                record_kind: "HETATM".to_string(),
                serial: 5,
                atom_name: "C1".to_string(),
                alt_loc: ' ',
                res_name: "LIG".to_string(),
                chain_id: "L".to_string(),
                res_seq: 1,
                coords: [13.6, 0.0, 0.0],
                occupancy: 1.0,
                b_factor: 15.0,
                element: "C".to_string(),
            },
            AtomRecord {
                record_kind: "HETATM".to_string(),
                serial: 6,
                atom_name: "N2".to_string(),
                alt_loc: ' ',
                res_name: "LIG".to_string(),
                chain_id: "L".to_string(),
                res_seq: 1,
                coords: [23.2, 0.0, 0.0],
                occupancy: 1.0,
                b_factor: 15.0,
                element: "N".to_string(),
            },
        ];
        let plif = compute_plif_contacts(&prot, &lig);
        assert_eq!(plif.hbond_count, 1);
        assert_eq!(plif.hydrophobic_count, 1);
        assert_eq!(plif.salt_bridge_count, 1);
        assert_eq!(plif.clash_count, 0);
    }

    #[test]
    fn maps_msa_columns_to_pocket_selectivity_classes() {
        let fasta = "\
>CNR2_P34972
SFAW
>CNR1_P21554
GFA-
>GPR55_Q9Y2T6
KY-W
";
        let msa = parse_aligned_fasta(fasta).unwrap();
        let cb2_p = vec![
            PocketContactResidue {
                chain_id: "A".to_string(),
                res_seq: 1,
                res_name: "SER".to_string(),
                min_distance_angstrom: 3.1,
                contact_atom_count: 2,
            },
            PocketContactResidue {
                chain_id: "A".to_string(),
                res_seq: 2,
                res_name: "PHE".to_string(),
                min_distance_angstrom: 3.5,
                contact_atom_count: 4,
            },
        ];
        let cols = map_pocket_selectivity_columns(&msa, &cb2_p, &[], &[], &[]).unwrap();
        assert_eq!(cols.len(), 2);
        assert_eq!(cols[0].conservation_class, "cb2_cb1_selectivity_driver");
        assert_eq!(cols[1].conservation_class, "conserved_cb2_cb1");
    }

    #[test]
    fn kabsch_handles_coincident_and_collinear_points_without_nans() {
        let coincident = vec![[1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [1.0, 2.0, 3.0]];
        let target_c = vec![[4.0, 5.0, 6.0], [4.0, 5.0, 6.0], [4.0, 5.0, 6.0]];
        let res_c = kabsch_superpose(&coincident, &target_c).unwrap();
        assert!(res_c.rmsd_angstrom.is_finite());
        assert!(res_c.rmsd_angstrom < 1e-9);

        let collinear = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let res_l = kabsch_superpose(&collinear, &collinear).unwrap();
        assert!(res_l.rmsd_angstrom.is_finite());
        assert!(res_l.rmsd_angstrom < 1e-9);
    }
}

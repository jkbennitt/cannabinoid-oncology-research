use crate::structure3d::{PlifSummary, Structure3D, compute_plif_contacts};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{canonical_row_sha256, py_round, sha256_file};
use cannabis_onc_core::{EvidenceTier, LicenseLane};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CofoldRawRecord {
    pub complex_id: String,
    pub receptor_symbol: String,
    pub uniprot_accession: String,
    pub ligand_id: String,
    pub ligand_name: String,
    pub role: String,
    pub engine: String,
    pub engine_version: String,
    pub engine_license: String,
    pub accelerator: String,
    pub msa_mode: String,
    pub confidence_score: f64,
    pub ptm: f64,
    pub iptm: f64,
    pub ligand_iptm: Option<f64>,
    pub complex_plddt: f64,
    pub receptor_ca_rmsd_vs_crystal_angstrom: Option<f64>,
    pub ligand_rmsd_vs_vina_angstrom: Option<f64>,
    pub ligand_rmsd_vs_crystal_angstrom: Option<f64>,
    pub cofolded_pdb_relpath: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CofoldEntry {
    pub complex_id: String,
    pub receptor_symbol: String,
    pub uniprot_accession: String,
    pub ligand_id: String,
    pub ligand_name: String,
    pub role: String,
    pub engine: String,
    pub engine_version: String,
    pub engine_license: String,
    pub accelerator: String,
    pub msa_mode: String,
    pub confidence_score: f64,
    pub ptm: f64,
    pub iptm: f64,
    pub ligand_iptm: Option<f64>,
    pub complex_plddt: f64,
    pub receptor_ca_rmsd_vs_crystal_angstrom: Option<f64>,
    pub ligand_rmsd_vs_vina_angstrom: Option<f64>,
    pub ligand_rmsd_vs_crystal_angstrom: Option<f64>,
    pub cofolded_pdb_relpath: String,
    pub cofolded_pdb_sha256: String,
    pub plif: PlifSummary,
    pub cb2_driver_contacts: Vec<String>,
    pub source_id: String,
    pub evidence_tier: EvidenceTier,
    pub endpoint_class: Option<String>,
    pub license_lane: LicenseLane,
    pub provenance_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CofoldingReport {
    pub schema_version: String,
    pub generated_utc: String,
    pub license_lane: LicenseLane,
    pub evidence_tier: EvidenceTier,
    pub engine: String,
    pub engine_version: String,
    pub engine_license: String,
    pub scope_guardrail: String,
    pub gpr55_scoring_weight: f64,
    pub total_complexes: usize,
    pub gpr55_complex_count: usize,
    pub positive_controls_passed: bool,
    pub complexes: Vec<CofoldEntry>,
    pub deterministic_digest_sha256: String,
}

pub fn compute_pdb_complex_plif(pdb_path: &Path) -> Result<PlifSummary> {
    let txt = fs::read_to_string(pdb_path)
        .with_context(|| format!("reading co-folded complex {}", pdb_path.display()))?;
    let parsed = Structure3D::parse_pdb(&txt)?;
    let prot: Vec<_> = parsed
        .atoms
        .iter()
        .filter(|a| a.record_kind == "ATOM")
        .cloned()
        .collect();
    let lig: Vec<_> = parsed
        .atoms
        .iter()
        .filter(|a| a.record_kind == "HETATM")
        .cloned()
        .collect();
    if prot.is_empty() || lig.is_empty() {
        bail!("complex {} must contain both ATOM protein and HETATM ligand records", pdb_path.display());
    }
    Ok(compute_plif_contacts(&prot, &lig))
}

pub fn recompute_cofolding_digest(report: &CofoldingReport) -> Result<String> {
    let mut val = serde_json::to_value(report)?;
    if let Some(obj) = val.as_object_mut() {
        obj.remove("deterministic_digest_sha256");
        return Ok(canonical_row_sha256(obj));
    }
    bail!("CofoldingReport did not serialize as object")
}

pub fn assemble_cofolding_report(
    repo_root: &Path,
    raw_records: &[CofoldRawRecord],
    cb2_driver_labels: &BTreeSet<String>,
    generated_utc: &str,
) -> Result<CofoldingReport> {
    if raw_records.is_empty() {
        bail!("cofolding raw records cannot be empty");
    }
    let mut entries = Vec::with_capacity(raw_records.len());
    for raw in raw_records {
        if raw.engine != "boltz2" || raw.engine_license != "MIT" {
            bail!(
                "complex {} must use MIT-licensed boltz2 engine (got {} / {})",
                raw.complex_id,
                raw.engine,
                raw.engine_license
            );
        }
        let pdb_path = repo_root.join(&raw.cofolded_pdb_relpath);
        let pdb_sha = sha256_file(&pdb_path)?;
        let plif = compute_pdb_complex_plif(&pdb_path)?;
        let driver_contacts = if raw.receptor_symbol == "CNR2" {
            plif.interacting_residues
                .iter()
                .filter(|r| cb2_driver_labels.contains(*r))
                .cloned()
                .collect()
        } else {
            Vec::new()
        };
        let mut entry = CofoldEntry {
            complex_id: raw.complex_id.clone(),
            receptor_symbol: raw.receptor_symbol.clone(),
            uniprot_accession: raw.uniprot_accession.clone(),
            ligand_id: raw.ligand_id.clone(),
            ligand_name: raw.ligand_name.clone(),
            role: raw.role.clone(),
            engine: raw.engine.clone(),
            engine_version: raw.engine_version.clone(),
            engine_license: raw.engine_license.clone(),
            accelerator: raw.accelerator.clone(),
            msa_mode: raw.msa_mode.clone(),
            confidence_score: py_round(raw.confidence_score, 4),
            ptm: py_round(raw.ptm, 4),
            iptm: py_round(raw.iptm, 4),
            ligand_iptm: raw.ligand_iptm.map(|v| py_round(v, 4)),
            complex_plddt: py_round(raw.complex_plddt, 4),
            receptor_ca_rmsd_vs_crystal_angstrom: raw
                .receptor_ca_rmsd_vs_crystal_angstrom
                .map(|v| py_round(v, 3)),
            ligand_rmsd_vs_vina_angstrom: raw
                .ligand_rmsd_vs_vina_angstrom
                .map(|v| py_round(v, 3)),
            ligand_rmsd_vs_crystal_angstrom: raw
                .ligand_rmsd_vs_crystal_angstrom
                .map(|v| py_round(v, 3)),
            cofolded_pdb_relpath: raw.cofolded_pdb_relpath.clone(),
            cofolded_pdb_sha256: pdb_sha,
            plif,
            cb2_driver_contacts: driver_contacts,
            source_id: format!("Boltz2_MIT_{}:{}", raw.engine_version, raw.complex_id),
            evidence_tier: EvidenceTier::InSilico,
            endpoint_class: None,
            license_lane: LicenseLane::PermissiveCore,
            provenance_sha256: String::new(),
        };
        if let Some(obj) = serde_json::to_value(&entry)?.as_object() {
            entry.provenance_sha256 = canonical_row_sha256(obj);
        }
        entries.push(entry);
    }

    let gpr55_count = entries
        .iter()
        .filter(|e| e.receptor_symbol == "GPR55")
        .count();
    let ctrl_ok = entries
        .iter()
        .filter(|e| e.role == "structural_positive_control")
        .all(|e| {
            e.complex_plddt >= 0.70
                && e.receptor_ca_rmsd_vs_crystal_angstrom
                    .is_some_and(|r| r <= 3.5)
        });

    let first_ver = entries[0].engine_version.clone();
    let mut report = CofoldingReport {
        schema_version: "1.0".to_string(),
        generated_utc: generated_utc.to_string(),
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        engine: "boltz2".to_string(),
        engine_version: first_ver,
        engine_license: "MIT".to_string(),
        scope_guardrail: "In silico Boltz-2 (MIT) co-folding predictions only; GPR55 stays zero-weight for ranking and serves as a structural selectivity + co-folding target. Not clinical efficacy or treatment guidance.".to_string(),
        gpr55_scoring_weight: 0.0,
        total_complexes: entries.len(),
        gpr55_complex_count: gpr55_count,
        positive_controls_passed: ctrl_ok,
        complexes: entries,
        deterministic_digest_sha256: String::new(),
    };
    report.deterministic_digest_sha256 = recompute_cofolding_digest(&report)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn assembles_cofold_report_computes_plif_and_enforces_mit_engine() {
        let dir = tempfile::tempdir().unwrap();
        let pdb_rel = "cofold_test.pdb";
        let pdb_txt = "\
ATOM      1  CA  ILE A 110      10.000  20.000  30.000  1.00 85.00           C
ATOM      2  OG  SER A  90      12.000  20.000  30.000  1.00 88.00           O
HETATM    3  N1  LIG L   1      14.900  20.000  30.000  1.00 80.00           N
HETATM    4  C1  LIG L   1      13.600  20.000  30.000  1.00 80.00           C
";
        fs::write(dir.path().join(pdb_rel), pdb_txt).unwrap();
        let mut drivers = BTreeSet::new();
        drivers.insert("ILE110".to_string());

        let raw = vec![CofoldRawRecord {
            complex_id: "CTRL_GPR55_ML184".to_string(),
            receptor_symbol: "GPR55".to_string(),
            uniprot_accession: "Q9Y2T6".to_string(),
            ligand_id: "CTRL_9GE2_A1IKH".to_string(),
            ligand_name: "ML184".to_string(),
            role: "structural_positive_control".to_string(),
            engine: "boltz2".to_string(),
            engine_version: "2.2.1".to_string(),
            engine_license: "MIT".to_string(),
            accelerator: "mps".to_string(),
            msa_mode: "msa_server".to_string(),
            confidence_score: 0.85,
            ptm: 0.87,
            iptm: 0.81,
            ligand_iptm: Some(0.81),
            complex_plddt: 0.86,
            receptor_ca_rmsd_vs_crystal_angstrom: Some(1.65),
            ligand_rmsd_vs_vina_angstrom: Some(1.4),
            ligand_rmsd_vs_crystal_angstrom: Some(1.8),
            cofolded_pdb_relpath: pdb_rel.to_string(),
        }];
        let report = assemble_cofolding_report(dir.path(), &raw, &drivers, "2026-12-07T00:00:00Z").unwrap();
        assert_eq!(report.gpr55_complex_count, 1);
        assert!(report.positive_controls_passed);
        assert_eq!(report.complexes[0].plif.hbond_count, 1);
        assert_eq!(report.deterministic_digest_sha256, recompute_cofolding_digest(&report).unwrap());

        let mut bad = raw;
        bad[0].engine = "af3".to_string();
        assert!(assemble_cofolding_report(dir.path(), &bad, &drivers, "2026-12-07T00:00:00Z").is_err());
    }
}

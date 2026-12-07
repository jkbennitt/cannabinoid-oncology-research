use crate::phase5_cofolding::compute_pdb_complex_plif;
use crate::structure3d::PlifSummary;
use anyhow::{Result, bail};
use cannabis_onc_core::provenance::{canonical_row_sha256, py_round, sha256_file};
use cannabis_onc_core::{EvidenceTier, LicenseLane};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::path::Path;

pub const MD_MAX_MEAN_LIGAND_RMSD_ANGSTROM: f64 = 2.5;
pub const MD_MIN_CONTACT_PERSISTENCE: f64 = 0.50;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MdRawRecord {
    pub complex_id: String,
    pub receptor_symbol: String,
    pub receptor_source: String,
    pub ligand_id: String,
    pub ligand_name: String,
    pub role: String,
    pub engine: String,
    pub force_field_protein: String,
    pub force_field_ligand: String,
    pub charge_method: String,
    pub solvent_model: String,
    pub platform: String,
    pub temperature_k: f64,
    pub timestep_fs: f64,
    pub equilibration_ps: f64,
    pub production_ps: f64,
    pub n_frames: usize,
    pub initial_potential_energy_kj_mol: f64,
    pub final_potential_energy_kj_mol: f64,
    pub ligand_rmsd_mean_angstrom: f64,
    pub ligand_rmsd_sd_angstrom: f64,
    pub ligand_rmsd_max_angstrom: f64,
    pub ligand_rmsd_final_angstrom: f64,
    pub pocket_ca_rmsd_mean_angstrom: f64,
    pub pocket_contact_persistence: f64,
    pub persistent_contacts: Vec<String>,
    pub medoid_pdb_relpath: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MdEntry {
    pub complex_id: String,
    pub receptor_symbol: String,
    pub receptor_source: String,
    pub ligand_id: String,
    pub ligand_name: String,
    pub role: String,
    pub engine: String,
    pub force_field_protein: String,
    pub force_field_ligand: String,
    pub charge_method: String,
    pub solvent_model: String,
    pub platform: String,
    pub temperature_k: f64,
    pub timestep_fs: f64,
    pub equilibration_ps: f64,
    pub production_ps: f64,
    pub n_frames: usize,
    pub initial_potential_energy_kj_mol: f64,
    pub final_potential_energy_kj_mol: f64,
    pub ligand_rmsd_mean_angstrom: f64,
    pub ligand_rmsd_sd_angstrom: f64,
    pub ligand_rmsd_max_angstrom: f64,
    pub ligand_rmsd_final_angstrom: f64,
    pub pocket_ca_rmsd_mean_angstrom: f64,
    pub pocket_contact_persistence: f64,
    pub persistent_contacts: Vec<String>,
    pub medoid_pdb_relpath: String,
    pub medoid_pdb_sha256: String,
    pub medoid_plif: PlifSummary,
    pub cb2_driver_contacts: Vec<String>,
    pub md_stable_pass: bool,
    pub source_id: String,
    pub evidence_tier: EvidenceTier,
    pub endpoint_class: Option<String>,
    pub license_lane: LicenseLane,
    pub provenance_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MdStabilityReport {
    pub schema_version: String,
    pub generated_utc: String,
    pub license_lane: LicenseLane,
    pub evidence_tier: EvidenceTier,
    pub scope_guardrail: String,
    pub gpr55_scoring_weight: f64,
    pub stability_thresholds: MdStabilityThresholds,
    pub total_complexes: usize,
    pub stable_complex_count: usize,
    pub positive_control_stable: bool,
    pub trajectories: Vec<MdEntry>,
    pub deterministic_digest_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MdStabilityThresholds {
    pub max_mean_ligand_rmsd_angstrom: f64,
    pub min_pocket_contact_persistence: f64,
}

pub fn evaluate_md_stability(
    mean_ligand_rmsd: f64,
    contact_persistence: f64,
    final_potential_energy: f64,
) -> bool {
    mean_ligand_rmsd.is_finite()
        && final_potential_energy.is_finite()
        && mean_ligand_rmsd <= MD_MAX_MEAN_LIGAND_RMSD_ANGSTROM
        && contact_persistence >= MD_MIN_CONTACT_PERSISTENCE
}

pub fn recompute_md_digest(report: &MdStabilityReport) -> Result<String> {
    let mut val = serde_json::to_value(report)?;
    if let Some(obj) = val.as_object_mut() {
        obj.remove("deterministic_digest_sha256");
        return Ok(canonical_row_sha256(obj));
    }
    bail!("MdStabilityReport did not serialize as object")
}

pub fn assemble_md_stability_report(
    repo_root: &Path,
    raw_records: &[MdRawRecord],
    cb2_driver_labels: &BTreeSet<String>,
    generated_utc: &str,
) -> Result<MdStabilityReport> {
    if raw_records.is_empty() {
        bail!("MD raw records cannot be empty");
    }
    let mut entries = Vec::with_capacity(raw_records.len());
    for raw in raw_records {
        let pdb_path = repo_root.join(&raw.medoid_pdb_relpath);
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
        let stable = evaluate_md_stability(
            raw.ligand_rmsd_mean_angstrom,
            raw.pocket_contact_persistence,
            raw.final_potential_energy_kj_mol,
        );
        let mut entry = MdEntry {
            complex_id: raw.complex_id.clone(),
            receptor_symbol: raw.receptor_symbol.clone(),
            receptor_source: raw.receptor_source.clone(),
            ligand_id: raw.ligand_id.clone(),
            ligand_name: raw.ligand_name.clone(),
            role: raw.role.clone(),
            engine: raw.engine.clone(),
            force_field_protein: raw.force_field_protein.clone(),
            force_field_ligand: raw.force_field_ligand.clone(),
            charge_method: raw.charge_method.clone(),
            solvent_model: raw.solvent_model.clone(),
            platform: raw.platform.clone(),
            temperature_k: raw.temperature_k,
            timestep_fs: raw.timestep_fs,
            equilibration_ps: raw.equilibration_ps,
            production_ps: raw.production_ps,
            n_frames: raw.n_frames,
            initial_potential_energy_kj_mol: py_round(raw.initial_potential_energy_kj_mol, 2),
            final_potential_energy_kj_mol: py_round(raw.final_potential_energy_kj_mol, 2),
            ligand_rmsd_mean_angstrom: py_round(raw.ligand_rmsd_mean_angstrom, 3),
            ligand_rmsd_sd_angstrom: py_round(raw.ligand_rmsd_sd_angstrom, 3),
            ligand_rmsd_max_angstrom: py_round(raw.ligand_rmsd_max_angstrom, 3),
            ligand_rmsd_final_angstrom: py_round(raw.ligand_rmsd_final_angstrom, 3),
            pocket_ca_rmsd_mean_angstrom: py_round(raw.pocket_ca_rmsd_mean_angstrom, 3),
            pocket_contact_persistence: py_round(raw.pocket_contact_persistence, 4),
            persistent_contacts: raw.persistent_contacts.clone(),
            medoid_pdb_relpath: raw.medoid_pdb_relpath.clone(),
            medoid_pdb_sha256: pdb_sha,
            medoid_plif: plif,
            cb2_driver_contacts: driver_contacts,
            md_stable_pass: stable,
            source_id: format!("OpenMM_Sage_GBn2:{}", raw.complex_id),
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

    let stable_cnt = entries.iter().filter(|e| e.md_stable_pass).count();
    let ctrl_ok = entries
        .iter()
        .filter(|e| e.role == "positive_control")
        .all(|e| e.md_stable_pass);

    let mut report = MdStabilityReport {
        schema_version: "1.0".to_string(),
        generated_utc: generated_utc.to_string(),
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        scope_guardrail: "In silico OpenMM + OpenFF Sage GBn2 implicit-solvent complex dynamics only; explicit POPC bilayer shards provided for GPU follow-up. Not clinical efficacy or treatment guidance.".to_string(),
        gpr55_scoring_weight: 0.0,
        stability_thresholds: MdStabilityThresholds {
            max_mean_ligand_rmsd_angstrom: MD_MAX_MEAN_LIGAND_RMSD_ANGSTROM,
            min_pocket_contact_persistence: MD_MIN_CONTACT_PERSISTENCE,
        },
        total_complexes: entries.len(),
        stable_complex_count: stable_cnt,
        positive_control_stable: ctrl_ok,
        trajectories: entries,
        deterministic_digest_sha256: String::new(),
    };
    report.deterministic_digest_sha256 = recompute_md_digest(&report)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn evaluates_md_stability_rule_and_assembles_digest() {
        assert!(evaluate_md_stability(1.8, 0.85, -12500.0));
        assert!(!evaluate_md_stability(3.1, 0.85, -12500.0));
        assert!(!evaluate_md_stability(1.8, 0.30, -12500.0));
        assert!(!evaluate_md_stability(1.8, 0.85, f64::NAN));

        let dir = tempfile::tempdir().unwrap();
        let pdb_rel = "md_medoid_test.pdb";
        let pdb_txt = "\
ATOM      1  CA  VAL A 261      10.000  20.000  30.000  1.00 20.00           C
HETATM    2  C1  LIG L   1      13.400  20.000  30.000  1.00 15.00           C
";
        fs::write(dir.path().join(pdb_rel), pdb_txt).unwrap();
        let mut drivers = BTreeSet::new();
        drivers.insert("VAL261".to_string());

        let raw = vec![MdRawRecord {
            complex_id: "MD_CTRL_CB2".to_string(),
            receptor_symbol: "CNR2".to_string(),
            receptor_source: "6PT0".to_string(),
            ligand_id: "CTRL_6PT0_WI5".to_string(),
            ligand_name: "WIN 55,212-2".to_string(),
            role: "positive_control".to_string(),
            engine: "OpenMM 8.6.1".to_string(),
            force_field_protein: "amber14-all.xml".to_string(),
            force_field_ligand: "openff-2.2.0.offxml".to_string(),
            charge_method: "AM1-BCC".to_string(),
            solvent_model: "GBn2".to_string(),
            platform: "OpenCL".to_string(),
            temperature_k: 300.0,
            timestep_fs: 2.0,
            equilibration_ps: 50.0,
            production_ps: 500.0,
            n_frames: 100,
            initial_potential_energy_kj_mol: -11000.0,
            final_potential_energy_kj_mol: -12850.5,
            ligand_rmsd_mean_angstrom: 1.42,
            ligand_rmsd_sd_angstrom: 0.25,
            ligand_rmsd_max_angstrom: 2.05,
            ligand_rmsd_final_angstrom: 1.38,
            pocket_ca_rmsd_mean_angstrom: 1.15,
            pocket_contact_persistence: 0.92,
            persistent_contacts: vec!["VAL261".to_string()],
            medoid_pdb_relpath: pdb_rel.to_string(),
        }];
        let rep = assemble_md_stability_report(dir.path(), &raw, &drivers, "2026-12-07T00:00:00Z").unwrap();
        assert!(rep.positive_control_stable);
        assert_eq!(rep.stable_complex_count, 1);
        assert_eq!(rep.trajectories[0].cb2_driver_contacts, vec!["VAL261"]);
    }
}

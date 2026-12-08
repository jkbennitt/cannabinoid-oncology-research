use crate::VirtualScreenReport;
use crate::structure3d::{PlifSummary, Structure3D, compute_plif_contacts};
use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{canonical_row_sha256, py_round};
use cannabis_onc_core::{EvidenceTier, LicenseLane};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const LOW_STRAIN_MAX_KCAL: f64 = 5.0;
pub const MODERATE_STRAIN_MAX_KCAL: f64 = 8.0;
pub const REDOCK_MAX_RMSD_ANGSTROM: f64 = 2.5;
pub const DECOY_MIN_GAP_KCAL: f64 = 2.0;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PoseStrainRecord {
    pub receptor_key: String,
    pub ligand_id: String,
    pub mode: u32,
    pub vina_affinity_kcal_mol: f64,
    pub e_free_min_kcal_mol: f64,
    pub e_bound_relaxed_kcal_mol: f64,
    pub delta_e_strain_kcal_mol: f64,
    pub pose_pdb_relpath: Option<String>,
    pub heavy_atom_rmsd_vs_crystal: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReceptorPoseSummary {
    pub receptor_key: String,
    pub receptor_symbol: String,
    pub receptor_pdb_id: String,
    pub selected_mode: u32,
    pub affinity_kcal_mol: f64,
    pub delta_e_strain_kcal_mol: f64,
    pub strain_tier: String,
    pub strain_pass: bool,
    pub plif: PlifSummary,
    pub selectivity_driver_contacts: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CandidateDockingSummary {
    pub candidate_id: String,
    pub parent_id: String,
    pub isomeric_smiles: String,
    pub gbm_eligible: bool,
    pub brca_eligible: bool,
    pub paad_eligible: bool,
    pub phase4_gbm_rank: Option<usize>,
    pub phase4_brca_rank: Option<usize>,
    pub phase4_paad_rank: Option<usize>,
    pub pred_cnr2_pki: f64,
    pub pred_cb2_over_cb1_delta_pki: f64,
    pub cb2_active_dg: f64,
    pub cb2_inactive_dg: f64,
    pub cb1_active_dg: f64,
    pub cb1_inactive_dg: f64,
    pub gpr55_active_dg: f64,
    pub cb2_active_strain_kcal: f64,
    pub cb2_active_strain_tier: String,
    pub cb2_active_strain_pass: bool,
    pub ddg_cb2_over_cb1_active: f64,
    pub ddg_cb2_agonist_over_antagonist: f64,
    pub cb2_driver_contact_count: usize,
    pub cb2_driver_contacts: Vec<String>,
    pub gpr55_scoring_weight: f64,
    pub structural_score: f64,
    pub gbm_structural_rank: Option<usize>,
    pub brca_structural_rank: Option<usize>,
    pub paad_structural_rank: Option<usize>,
    pub receptor_poses: BTreeMap<String, ReceptorPoseSummary>,
    pub source_id: String,
    pub evidence_tier: EvidenceTier,
    pub endpoint_class: Option<String>,
    pub license_lane: LicenseLane,
    pub provenance_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DockingPositiveControl {
    pub receptor_key: String,
    pub pdb_id: String,
    pub ligand_id: String,
    pub ligand_name: String,
    pub best_affinity_kcal_mol: f64,
    pub heavy_atom_rmsd_angstrom: f64,
    pub delta_e_strain_kcal_mol: f64,
    pub passed: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DockingNegativeControl {
    pub receptor_key: String,
    pub decoy_id: String,
    pub decoy_name: String,
    pub decoy_best_affinity_kcal_mol: f64,
    pub native_best_affinity_kcal_mol: f64,
    pub delta_affinity_kcal_mol: f64,
    pub passed: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DockingRankingsReport {
    pub schema_version: String,
    pub generated_utc: String,
    pub license_lane: LicenseLane,
    pub evidence_tier: EvidenceTier,
    pub scope_guardrail: String,
    pub gpr55_scoring_weight: f64,
    pub strain_cutoffs_kcal_mol: BTreeMap<String, f64>,
    pub total_shortlist_candidates: usize,
    pub strain_qualified_cb2_active_count: usize,
    pub positive_controls: Vec<DockingPositiveControl>,
    pub negative_controls: Vec<DockingNegativeControl>,
    pub reference_benchmarks: Vec<BTreeMap<String, serde_json::Value>>,
    pub candidates: Vec<CandidateDockingSummary>,
    pub deterministic_digest_sha256: String,
}

pub fn classify_strain_tier(delta_e_strain: f64) -> (&'static str, bool) {
    if delta_e_strain <= LOW_STRAIN_MAX_KCAL {
        ("low_strain_pass", true)
    } else if delta_e_strain <= MODERATE_STRAIN_MAX_KCAL {
        ("moderate_strain_caution", true)
    } else {
        ("high_strain_reject", false)
    }
}

pub fn select_best_strain_qualified_pose(
    poses: &[PoseStrainRecord],
) -> Option<&PoseStrainRecord> {
    if poses.is_empty() {
        return None;
    }
    let low_strain = poses
        .iter()
        .filter(|p| p.delta_e_strain_kcal_mol <= LOW_STRAIN_MAX_KCAL)
        .min_by(|a, b| {
            a.vina_affinity_kcal_mol
                .total_cmp(&b.vina_affinity_kcal_mol)
                .then_with(|| a.mode.cmp(&b.mode))
        });
    if low_strain.is_some() {
        return low_strain;
    }
    let mod_strain = poses
        .iter()
        .filter(|p| p.delta_e_strain_kcal_mol <= MODERATE_STRAIN_MAX_KCAL)
        .min_by(|a, b| {
            a.vina_affinity_kcal_mol
                .total_cmp(&b.vina_affinity_kcal_mol)
                .then_with(|| a.mode.cmp(&b.mode))
        });
    if mod_strain.is_some() {
        return mod_strain;
    }
    poses.iter().min_by(|a, b| {
        a.delta_e_strain_kcal_mol
            .total_cmp(&b.delta_e_strain_kcal_mol)
            .then_with(|| a.vina_affinity_kcal_mol.total_cmp(&b.vina_affinity_kcal_mol))
    })
}

pub fn compute_structural_score(
    cb2_dg: f64,
    ddg_cb2_cb1: f64,
    cb2_strain: f64,
    driver_contact_count: usize,
    strain_pass: bool,
) -> f64 {
    let aff_term = (-cb2_dg).clamp(0.0, 15.0) / 15.0;
    let sel_term = ((-ddg_cb2_cb1) + 2.0).clamp(0.0, 5.0) / 5.0;
    let drv_term = (driver_contact_count as f64 / 6.0).clamp(0.0, 1.0);
    let strain_penalty = if !strain_pass {
        0.50
    } else if cb2_strain > LOW_STRAIN_MAX_KCAL {
        0.08
    } else {
        0.0
    };
    py_round(
        (0.45 * aff_term + 0.35 * sel_term + 0.20 * drv_term - strain_penalty).max(0.0),
        4,
    )
}

fn receptor_meta(key: &str) -> (&'static str, &'static str) {
    match key {
        "CNR2_active_agonist" => ("CNR2", "6PT0"),
        "CNR2_inactive_antagonist" => ("CNR2", "5ZTY"),
        "CNR1_active_agonist" => ("CNR1", "5XRA"),
        "CNR1_inactive_antagonist" => ("CNR1", "5TGZ"),
        "GPR55_active_agonist" => ("GPR55", "9GE2"),
        _ => ("UNKNOWN", "UNKNOWN"),
    }
}

pub fn recompute_docking_digest(report: &DockingRankingsReport) -> Result<String> {
    let mut val = serde_json::to_value(report)?;
    if let Some(obj) = val.as_object_mut() {
        obj.remove("deterministic_digest_sha256");
        return Ok(canonical_row_sha256(obj));
    }
    bail!("DockingRankingsReport did not serialize to JSON object")
}

pub struct DockingAssemblyInput<'a> {
    pub shortlist: &'a VirtualScreenReport,
    pub poses: &'a [PoseStrainRecord],
    pub receptor_structures: &'a BTreeMap<String, Structure3D>,
    pub pose_structures: &'a BTreeMap<(String, String, u32), Structure3D>,
    pub cb2_driver_labels: &'a BTreeSet<String>,
    pub controls_meta: &'a [(String, String, String, String)],
    pub decoy_ids: &'a [(String, String)],
    pub benchmark_ids: &'a [(String, String)],
    pub generated_utc: &'a str,
}

pub fn assemble_docking_rankings(input: &DockingAssemblyInput<'_>) -> Result<DockingRankingsReport> {
    let shortlist = input.shortlist;
    let poses = input.poses;
    let receptor_structures = input.receptor_structures;
    let pose_structures = input.pose_structures;
    let cb2_driver_labels = input.cb2_driver_labels;
    let controls_meta = input.controls_meta;
    let decoy_ids = input.decoy_ids;
    let benchmark_ids = input.benchmark_ids;
    let generated_utc = input.generated_utc;
    let mut by_key: BTreeMap<(String, String), Vec<PoseStrainRecord>> = BTreeMap::new();
    for p in poses {
        by_key
            .entry((p.receptor_key.clone(), p.ligand_id.clone()))
            .or_default()
            .push(p.clone());
    }

    let required_receptors = [
        "CNR2_active_agonist",
        "CNR2_inactive_antagonist",
        "CNR1_active_agonist",
        "CNR1_inactive_antagonist",
        "GPR55_active_agonist",
    ];

    let mut positive_controls = Vec::new();
    for (rec_key, pdb_id, lig_id, lig_name) in controls_meta {
        let group = by_key
            .get(&(rec_key.clone(), lig_id.clone()))
            .with_context(|| format!("missing positive control {lig_id} on {rec_key}"))?;
        let best_rmsd = group
            .iter()
            .filter_map(|p| p.heavy_atom_rmsd_vs_crystal)
            .min_by(|a, b| a.total_cmp(b))
            .with_context(|| format!("missing crystal RMSD for {lig_id} on {rec_key}"))?;
        let best_pose = group
            .iter()
            .min_by(|a, b| a.vina_affinity_kcal_mol.total_cmp(&b.vina_affinity_kcal_mol))
            .context("empty positive control poses")?;
        positive_controls.push(DockingPositiveControl {
            receptor_key: rec_key.clone(),
            pdb_id: pdb_id.clone(),
            ligand_id: lig_id.clone(),
            ligand_name: lig_name.clone(),
            best_affinity_kcal_mol: py_round(best_pose.vina_affinity_kcal_mol, 3),
            heavy_atom_rmsd_angstrom: py_round(best_rmsd, 3),
            delta_e_strain_kcal_mol: py_round(best_pose.delta_e_strain_kcal_mol, 3),
            passed: best_rmsd <= REDOCK_MAX_RMSD_ANGSTROM,
        });
    }

    let mut negative_controls = Vec::new();
    for ctrl in &positive_controls {
        for (decoy_id, decoy_name) in decoy_ids {
            if let Some(group) = by_key.get(&(ctrl.receptor_key.clone(), decoy_id.clone())) {
                let best_decoy = group
                    .iter()
                    .min_by(|a, b| a.vina_affinity_kcal_mol.total_cmp(&b.vina_affinity_kcal_mol))
                    .context("empty decoy poses")?;
                let delta = best_decoy.vina_affinity_kcal_mol - ctrl.best_affinity_kcal_mol;
                negative_controls.push(DockingNegativeControl {
                    receptor_key: ctrl.receptor_key.clone(),
                    decoy_id: decoy_id.clone(),
                    decoy_name: decoy_name.clone(),
                    decoy_best_affinity_kcal_mol: py_round(best_decoy.vina_affinity_kcal_mol, 3),
                    native_best_affinity_kcal_mol: ctrl.best_affinity_kcal_mol,
                    delta_affinity_kcal_mol: py_round(delta, 3),
                    passed: delta >= DECOY_MIN_GAP_KCAL,
                });
            }
        }
    }

    let mut reference_benchmarks = Vec::new();
    for (bench_id, bench_name) in benchmark_ids {
        let mut row = BTreeMap::new();
        row.insert("ligand_id".to_string(), serde_json::json!(bench_id));
        row.insert("ligand_name".to_string(), serde_json::json!(bench_name));
        for rec_key in required_receptors {
            if let Some(group) = by_key.get(&(rec_key.to_string(), bench_id.clone()))
                && let Some(best) = select_best_strain_qualified_pose(group)
            {
                row.insert(
                    format!("{rec_key}_dg"),
                    serde_json::json!(py_round(best.vina_affinity_kcal_mol, 3)),
                );
                row.insert(
                    format!("{rec_key}_strain"),
                    serde_json::json!(py_round(best.delta_e_strain_kcal_mol, 3)),
                );
            }
        }
        reference_benchmarks.push(row);
    }

    let mut candidates = Vec::with_capacity(shortlist.shortlist.len());
    for cand in &shortlist.shortlist {
        let mut receptor_poses = BTreeMap::new();
        for rec_key in required_receptors {
            let group = by_key
                .get(&(rec_key.to_string(), cand.candidate_id.clone()))
                .with_context(|| {
                    format!(
                        "missing docking poses for {} on {rec_key}",
                        cand.candidate_id
                    )
                })?;
            let chosen = select_best_strain_qualified_pose(group)
                .with_context(|| format!("empty pose group for {}", cand.candidate_id))?;
            let (tier, strain_pass) = classify_strain_tier(chosen.delta_e_strain_kcal_mol);
            let rec_struct = receptor_structures
                .get(rec_key)
                .with_context(|| format!("missing receptor structure {rec_key}"))?;
            let lig_struct = pose_structures
                .get(&(rec_key.to_string(), cand.candidate_id.clone(), chosen.mode))
                .with_context(|| {
                    format!(
                        "missing pose structure ({rec_key}, {}, mode {})",
                        cand.candidate_id, chosen.mode
                    )
                })?;
            let plif = compute_plif_contacts(&rec_struct.atoms, &lig_struct.atoms);
            let driver_contacts: Vec<String> = plif
                .interacting_residues
                .iter()
                .filter(|r| cb2_driver_labels.contains(*r))
                .cloned()
                .collect();
            let (rec_sym, pdb_id) = receptor_meta(rec_key);
            receptor_poses.insert(
                rec_key.to_string(),
                ReceptorPoseSummary {
                    receptor_key: rec_key.to_string(),
                    receptor_symbol: rec_sym.to_string(),
                    receptor_pdb_id: pdb_id.to_string(),
                    selected_mode: chosen.mode,
                    affinity_kcal_mol: py_round(chosen.vina_affinity_kcal_mol, 3),
                    delta_e_strain_kcal_mol: py_round(chosen.delta_e_strain_kcal_mol, 3),
                    strain_tier: tier.to_string(),
                    strain_pass,
                    plif,
                    selectivity_driver_contacts: driver_contacts,
                },
            );
        }

        let cb2_act = &receptor_poses["CNR2_active_agonist"];
        let cb2_inact = &receptor_poses["CNR2_inactive_antagonist"];
        let cb1_act = &receptor_poses["CNR1_active_agonist"];
        let cb1_inact = &receptor_poses["CNR1_inactive_antagonist"];
        let gpr55_act = &receptor_poses["GPR55_active_agonist"];

        let ddg_cb2_cb1 = py_round(cb2_act.affinity_kcal_mol - cb1_act.affinity_kcal_mol, 3);
        let ddg_ag_ant = py_round(cb2_act.affinity_kcal_mol - cb2_inact.affinity_kcal_mol, 3);
        let s_score = compute_structural_score(
            cb2_act.affinity_kcal_mol,
            ddg_cb2_cb1,
            cb2_act.delta_e_strain_kcal_mol,
            cb2_act.selectivity_driver_contacts.len(),
            cb2_act.strain_pass,
        );

        let mut summary = CandidateDockingSummary {
            candidate_id: cand.candidate_id.clone(),
            parent_id: cand.parent_id.clone(),
            isomeric_smiles: cand.isomeric_smiles.clone(),
            gbm_eligible: cand.gbm_context.eligible,
            brca_eligible: cand.brca_context.eligible,
            paad_eligible: cand.paad_context.eligible,
            phase4_gbm_rank: cand.gbm_context.rank,
            phase4_brca_rank: cand.brca_context.rank,
            phase4_paad_rank: cand.paad_context.rank,
            pred_cnr2_pki: cand.pred_cnr2_pki,
            pred_cb2_over_cb1_delta_pki: cand.pred_cb2_over_cb1_delta_pki,
            cb2_active_dg: cb2_act.affinity_kcal_mol,
            cb2_inactive_dg: cb2_inact.affinity_kcal_mol,
            cb1_active_dg: cb1_act.affinity_kcal_mol,
            cb1_inactive_dg: cb1_inact.affinity_kcal_mol,
            gpr55_active_dg: gpr55_act.affinity_kcal_mol,
            cb2_active_strain_kcal: cb2_act.delta_e_strain_kcal_mol,
            cb2_active_strain_tier: cb2_act.strain_tier.clone(),
            cb2_active_strain_pass: cb2_act.strain_pass,
            ddg_cb2_over_cb1_active: ddg_cb2_cb1,
            ddg_cb2_agonist_over_antagonist: ddg_ag_ant,
            cb2_driver_contact_count: cb2_act.selectivity_driver_contacts.len(),
            cb2_driver_contacts: cb2_act.selectivity_driver_contacts.clone(),
            gpr55_scoring_weight: 0.0,
            structural_score: s_score,
            gbm_structural_rank: None,
            brca_structural_rank: None,
            paad_structural_rank: None,
            receptor_poses,
            source_id: format!("Phase5_Vina_1.2.7+MMFF94s:{}", cand.candidate_id),
            evidence_tier: EvidenceTier::InSilico,
            endpoint_class: None,
            license_lane: LicenseLane::PermissiveCore,
            provenance_sha256: String::new(),
        };
        if let Some(obj) = serde_json::to_value(&summary)?.as_object() {
            summary.provenance_sha256 = canonical_row_sha256(obj);
        }
        candidates.push(summary);
    }

    let assign_ranks = |cands: &mut [CandidateDockingSummary], ctx: &str| {
        let mut eligible_idx: Vec<usize> = cands
            .iter()
            .enumerate()
            .filter(|(_, c)| match ctx {
                "gbm" => c.gbm_eligible,
                "brca" => c.brca_eligible,
                _ => c.paad_eligible,
            })
            .map(|(i, _)| i)
            .collect();
        eligible_idx.sort_by(|&a, &b| {
            cands[b]
                .structural_score
                .total_cmp(&cands[a].structural_score)
                .then_with(|| cands[a].cb2_active_dg.total_cmp(&cands[b].cb2_active_dg))
                .then_with(|| cands[a].candidate_id.cmp(&cands[b].candidate_id))
        });
        for (rank_idx, &cand_idx) in eligible_idx.iter().enumerate() {
            let rank = Some(rank_idx + 1);
            match ctx {
                "gbm" => cands[cand_idx].gbm_structural_rank = rank,
                "brca" => cands[cand_idx].brca_structural_rank = rank,
                _ => cands[cand_idx].paad_structural_rank = rank,
            }
        }
    };
    assign_ranks(&mut candidates, "gbm");
    assign_ranks(&mut candidates, "brca");
    assign_ranks(&mut candidates, "paad");

    for cand in &mut candidates {
        if let Some(obj) = serde_json::to_value(&*cand)?.as_object() {
            cand.provenance_sha256 = canonical_row_sha256(obj);
        }
    }

    let strain_qualified_cb2_active_count = candidates
        .iter()
        .filter(|c| c.cb2_active_strain_pass)
        .count();

    let mut cutoffs = BTreeMap::new();
    cutoffs.insert("low_strain_max_kcal_mol".to_string(), LOW_STRAIN_MAX_KCAL);
    cutoffs.insert(
        "moderate_strain_max_kcal_mol".to_string(),
        MODERATE_STRAIN_MAX_KCAL,
    );

    let mut report = DockingRankingsReport {
        schema_version: "1.0".to_string(),
        generated_utc: generated_utc.to_string(),
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        scope_guardrail: "In silico AutoDock Vina v1.2.7 + MMFF94s strain predictions only; GPR55 stays zero-weight for ranking. Not clinical efficacy or treatment guidance.".to_string(),
        gpr55_scoring_weight: 0.0,
        strain_cutoffs_kcal_mol: cutoffs,
        total_shortlist_candidates: candidates.len(),
        strain_qualified_cb2_active_count,
        positive_controls,
        negative_controls,
        reference_benchmarks,
        candidates,
        deterministic_digest_sha256: String::new(),
    };
    report.deterministic_digest_sha256 = recompute_docking_digest(&report)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strain_tier_boundaries_and_pose_selection_hold() {
        assert_eq!(classify_strain_tier(2.5), ("low_strain_pass", true));
        assert_eq!(classify_strain_tier(5.0), ("low_strain_pass", true));
        assert_eq!(classify_strain_tier(6.5), ("moderate_strain_caution", true));
        assert_eq!(classify_strain_tier(8.0), ("moderate_strain_caution", true));
        assert_eq!(classify_strain_tier(8.1), ("high_strain_reject", false));

        let poses = vec![
            PoseStrainRecord {
                receptor_key: "CNR2_active_agonist".to_string(),
                ligand_id: "cand_1".to_string(),
                mode: 1,
                vina_affinity_kcal_mol: -11.5,
                e_free_min_kcal_mol: 10.0,
                e_bound_relaxed_kcal_mol: 22.0,
                delta_e_strain_kcal_mol: 12.0,
                pose_pdb_relpath: None,
                heavy_atom_rmsd_vs_crystal: None,
            },
            PoseStrainRecord {
                receptor_key: "CNR2_active_agonist".to_string(),
                ligand_id: "cand_1".to_string(),
                mode: 2,
                vina_affinity_kcal_mol: -10.2,
                e_free_min_kcal_mol: 10.0,
                e_bound_relaxed_kcal_mol: 13.4,
                delta_e_strain_kcal_mol: 3.4,
                pose_pdb_relpath: None,
                heavy_atom_rmsd_vs_crystal: None,
            },
        ];
        let picked = select_best_strain_qualified_pose(&poses).unwrap();
        assert_eq!(picked.mode, 2);
        assert!((picked.vina_affinity_kcal_mol - (-10.2)).abs() < 1e-9);
    }

    #[test]
    fn structural_score_penalizes_high_strain_and_rewards_cb2_selectivity() {
        let good = compute_structural_score(-10.5, -1.8, 2.5, 4, true);
        let non_selective = compute_structural_score(-10.5, 0.5, 2.5, 4, true);
        let strained = compute_structural_score(-10.5, -1.8, 12.0, 4, false);
        assert!(good > non_selective);
        assert!(good > strained);
    }
}

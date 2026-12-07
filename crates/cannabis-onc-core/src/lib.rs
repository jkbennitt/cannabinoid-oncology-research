pub mod checkpoint;
pub mod gate1;
pub mod gate2;
pub mod merkle_cache;
pub mod no_comments;
pub mod phase4;
pub mod provenance;
pub mod tabular;

use serde::{Deserialize, Serialize};
use std::marker::PhantomData;
use thiserror::Error;

pub const MAX_TARGET_BINDING_NM: f64 = 1_000.0;
pub const MAX_CELLULAR_IC50_NM: f64 = 5_000.0;
pub const MIN_NORMAL_CELL_SELECTIVITY_INDEX: f64 = 3.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PermissiveCore;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NonCommercialExploratory;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LicenseLane {
    PermissiveCore,
    NonCommercialExploratory,
}

#[derive(Debug, Error)]
pub enum CoreError {
    #[error("missing required provenance source identifier")]
    MissingProvenanceSource,
    #[error("non-commercial record cannot be added to a permissive core dataset")]
    LicenseLaneViolation,
    #[error("virtual screening predictions must carry evidence_tier = in_silico")]
    InvalidPredictionEvidenceTier,
    #[error("candidate has {0} PAINS structural alerts and cannot enter permissive shortlist")]
    PainsAlertViolation(u32),
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Provenance {
    pub source_db: String,
    pub source_id: String,
    pub retrieved_utc: String,
    pub license_lane: LicenseLane,
    #[serde(default)]
    pub upstream_license: String,
    #[serde(default)]
    pub notes: Option<String>,
}

impl Provenance {
    pub fn validate(&self) -> Result<(), CoreError> {
        if self.source_db.trim().is_empty() || self.source_id.trim().is_empty() {
            return Err(CoreError::MissingProvenanceSource);
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CompoundTier {
    NeutralPhytocannabinoid,
    AcidicPrecursorOrMetabolite,
    TerpeneOrCannflavin,
    Cb2SelectiveAnalogue,
    ReferenceAntagonist,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Compound {
    pub id: String,
    pub name: String,
    pub tier: CompoundTier,
    pub isomeric_smiles: String,
    pub inchikey: String,
    pub pubchem_cid: Option<u64>,
    pub chembl_id: Option<String>,
    pub clogp: Option<f64>,
    pub cns_mpo: Option<f64>,
    pub pains_alerts: u32,
    pub provenance: Provenance,
}

pub const CORE_TARGET_PANEL: &[(&str, &str)] = &[
    ("CNR1", "Cannabinoid receptor 1 (CB1)"),
    ("CNR2", "Cannabinoid receptor 2 (CB2)"),
    ("GPR55", "G protein-coupled receptor 55"),
    ("GPR18", "G protein-coupled receptor 18"),
    ("GPR119", "G protein-coupled receptor 119"),
    ("TRPV1", "Transient receptor potential vanilloid 1"),
    ("TRPV2", "Transient receptor potential vanilloid 2"),
    ("TRPA1", "Transient receptor potential ankyrin 1"),
    ("TRPM8", "Transient receptor potential melastatin 8"),
    ("PPARG", "Peroxisome proliferator-activated receptor gamma"),
    ("FAAH", "Fatty acid amide hydrolase"),
    ("MGLL", "Monoglyceride lipase"),
    ("ABCB1", "P-glycoprotein multidrug efflux transporter"),
    ("ABCG2", "Breast cancer resistance protein (BCRP)"),
    ("CYP2C9", "Cytochrome P450 2C9"),
    ("CYP2C19", "Cytochrome P450 2C19"),
    ("CYP3A4", "Cytochrome P450 3A4"),
];

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BioactivityNm {
    pub compound_id: String,
    pub target_symbol: String,
    pub assay_type: String,
    pub value_nm: f64,
    pub antagonist_or_ko_verified: bool,
    pub normal_cell_selectivity_index: Option<f64>,
    pub pains_alerts: u32,
    pub provenance: Provenance,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GateVerdict {
    Pass,
    Reject { reason: String },
}

fn is_direct_target_assay(assay_type: &str) -> bool {
    matches!(assay_type, "Ki" | "Kd" | "EC50_receptor" | "IC50_enzyme")
}

pub fn evaluate_gate2(measurement: &BioactivityNm) -> GateVerdict {
    if measurement.pains_alerts > 0 {
        return GateVerdict::Reject {
            reason: format!("PAINS structural alerts present ({})", measurement.pains_alerts),
        };
    }

    if is_direct_target_assay(&measurement.assay_type) {
        if measurement.value_nm <= MAX_TARGET_BINDING_NM {
            return GateVerdict::Pass;
        }
        return GateVerdict::Reject {
            reason: format!(
                "Target potency {:.1} nM exceeds {:.1} nM Gate 2 cutoff",
                measurement.value_nm, MAX_TARGET_BINDING_NM
            ),
        };
    }

    if measurement.value_nm > MAX_CELLULAR_IC50_NM {
        return GateVerdict::Reject {
            reason: format!(
                "Cellular IC50 {:.1} nM exceeds {:.1} nM lipophilic artifact cutoff",
                measurement.value_nm, MAX_CELLULAR_IC50_NM
            ),
        };
    }

    if !measurement.antagonist_or_ko_verified {
        return GateVerdict::Reject {
            reason: "Cellular hit lacks receptor-antagonist or CRISPR-KO specificity rescue"
                .to_string(),
        };
    }

    match measurement.normal_cell_selectivity_index {
        Some(si) if si > MIN_NORMAL_CELL_SELECTIVITY_INDEX => GateVerdict::Pass,
        Some(si) => GateVerdict::Reject {
            reason: format!(
                "Normal-cell selectivity index {si:.2} does not exceed {:.1}",
                MIN_NORMAL_CELL_SELECTIVITY_INDEX
            ),
        },
        None => GateVerdict::Reject {
            reason: "Missing matched non-malignant control selectivity index".to_string(),
        },
    }
}

#[derive(Debug, Clone)]
pub struct CuratedDataset<Lane> {
    records: Vec<Compound>,
    _lane: PhantomData<Lane>,
}

impl CuratedDataset<PermissiveCore> {
    pub fn new_permissive() -> Self {
        Self {
            records: Vec::new(),
            _lane: PhantomData,
        }
    }

    pub fn push(&mut self, compound: Compound) -> Result<(), CoreError> {
        compound.provenance.validate()?;
        if compound.provenance.license_lane != LicenseLane::PermissiveCore {
            return Err(CoreError::LicenseLaneViolation);
        }
        self.records.push(compound);
        Ok(())
    }

    pub fn records(&self) -> &[Compound] {
        &self.records
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceTier {
    InVitro,
    InVivo,
    InSilico,
    Clinical,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Phase5Context {
    #[serde(rename = "TCGA-GBM")]
    GbmCns,
    #[serde(rename = "TCGA-BRCA")]
    BrcaPeripheral,
    #[serde(rename = "TCGA-PAAD")]
    PaadPeripheral,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ContextScore {
    pub context: Phase5Context,
    pub eligible: bool,
    pub composite_score: f64,
    pub rank: Option<usize>,
    pub eligibility_flags: Vec<String>,
    pub context_caveats: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VirtualScreeningCandidate {
    pub candidate_id: String,
    pub inchikey: String,
    pub isomeric_smiles: String,
    pub murcko_scaffold_smiles: String,
    pub is_virtual_analogue: bool,
    pub generation_mode: String,
    pub parent_id: String,
    pub parent_name: String,
    pub parent_has_pubchem_vendors: bool,
    pub parent_ord_hits: u32,
    pub parent_patent_hits: u32,
    pub mmpa_transform_id: String,
    pub mmpa_transform: String,
    pub mmpa_n_pairs: u32,
    pub mmpa_mean_delta_selectivity: f64,
    pub pred_cnr2_pki: f64,
    pub pred_cnr2_ki_nm: f64,
    pub pred_cnr1_pki: f64,
    pub pred_cnr1_ki_nm: f64,
    pub pred_cb2_over_cb1_delta_pki_unrounded: f64,
    pub pred_cb2_over_cb1_delta_pki: f64,
    pub pred_cb2_over_cb1_selectivity_tier: String,
    pub pred_gpr55_pactivity: Option<f64>,
    pub pred_trpv1_pactivity: f64,
    pub gpr55_in_ad: bool,
    pub in_applicability_domain: bool,
    pub cnr2_max_tanimoto: f64,
    pub cnr1_max_tanimoto: f64,
    pub mw: f64,
    pub clogp: f64,
    pub tpsa: f64,
    pub hbd: u32,
    pub hba: u32,
    pub rotb: u32,
    pub cns_mpo: f64,
    pub sa_score: f64,
    pub pains_alerts: u32,
    pub brenk_alerts: u32,
    pub ph74_formal_charge: i32,
    pub ph74_ionization_class: String,
    pub morgan_tanimoto_max: f64,
    pub morgan_best_query_id: String,
    pub pharmacophore_tanimoto_max: f64,
    pub pharmacophore_best_query_id: String,
    pub gbm_context: ContextScore,
    pub brca_context: ContextScore,
    pub paad_context: ContextScore,
    pub source_id: String,
    pub evidence_tier: EvidenceTier,
    pub endpoint_class: Option<String>,
    pub license_lane: LicenseLane,
    #[serde(default)]
    pub provenance_sha256: String,
    pub provenance: Provenance,
}

#[derive(Debug, Clone)]
pub struct PredictedDataset<Lane> {
    records: Vec<VirtualScreeningCandidate>,
    _lane: PhantomData<Lane>,
}

impl PredictedDataset<PermissiveCore> {
    pub fn new_permissive() -> Self {
        Self {
            records: Vec::new(),
            _lane: PhantomData,
        }
    }

    pub fn push(&mut self, candidate: VirtualScreeningCandidate) -> Result<(), CoreError> {
        candidate.provenance.validate()?;
        if candidate.license_lane != LicenseLane::PermissiveCore
            || candidate.provenance.license_lane != LicenseLane::PermissiveCore
        {
            return Err(CoreError::LicenseLaneViolation);
        }
        if candidate.evidence_tier != EvidenceTier::InSilico {
            return Err(CoreError::InvalidPredictionEvidenceTier);
        }
        if candidate.pains_alerts > 0 {
            return Err(CoreError::PainsAlertViolation(candidate.pains_alerts));
        }
        self.records.push(candidate);
        Ok(())
    }

    pub fn records(&self) -> &[VirtualScreeningCandidate] {
        &self.records
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_prov(lane: LicenseLane) -> Provenance {
        Provenance {
            source_db: "ChEMBL".to_string(),
            source_id: "CHEMBL123".to_string(),
            retrieved_utc: "2026-12-04T00:00:00Z".to_string(),
            license_lane: lane,
            upstream_license: "CC-BY-SA-3.0".to_string(),
            notes: None,
        }
    }

    #[test]
    fn permissive_dataset_rejects_noncommercial_records() {
        let mut ds = CuratedDataset::new_permissive();
        let bad = Compound {
            id: "test-1".to_string(),
            name: "Test".to_string(),
            tier: CompoundTier::Cb2SelectiveAnalogue,
            isomeric_smiles: "CCCCC".to_string(),
            inchikey: "OFBQJSOFQDEBGM-UHFFFAOYSA-N".to_string(),
            pubchem_cid: None,
            chembl_id: None,
            clogp: Some(3.2),
            cns_mpo: Some(4.5),
            pains_alerts: 0,
            provenance: sample_prov(LicenseLane::NonCommercialExploratory),
        };
        assert!(matches!(ds.push(bad), Err(CoreError::LicenseLaneViolation)));
    }

    #[test]
    fn gate2_filters_lipophilic_detergent_artifacts() {
        let artifact = BioactivityNm {
            compound_id: "THC".to_string(),
            target_symbol: "GBM_CELL".to_string(),
            assay_type: "IC50_cell".to_string(),
            value_nm: 25_000.0,
            antagonist_or_ko_verified: false,
            normal_cell_selectivity_index: None,
            pains_alerts: 0,
            provenance: sample_prov(LicenseLane::PermissiveCore),
        };
        assert!(matches!(evaluate_gate2(&artifact), GateVerdict::Reject { .. }));

        let specific_cb2 = BioactivityNm {
            compound_id: "JWH-133".to_string(),
            target_symbol: "CNR2".to_string(),
            assay_type: "Ki".to_string(),
            value_nm: 3.4,
            antagonist_or_ko_verified: true,
            normal_cell_selectivity_index: Some(8.5),
            pains_alerts: 0,
            provenance: sample_prov(LicenseLane::PermissiveCore),
        };
        assert_eq!(evaluate_gate2(&specific_cb2), GateVerdict::Pass);
    }

    #[test]
    fn gate2_enforces_direct_target_boundaries_and_rejects_unrescued_receptor_ic50() {
        let ec50_pass = BioactivityNm {
            compound_id: "cbd".to_string(),
            target_symbol: "CNR2".to_string(),
            assay_type: "EC50_receptor".to_string(),
            value_nm: 1_000.0,
            antagonist_or_ko_verified: false,
            normal_cell_selectivity_index: None,
            pains_alerts: 0,
            provenance: sample_prov(LicenseLane::PermissiveCore),
        };
        assert_eq!(evaluate_gate2(&ec50_pass), GateVerdict::Pass);

        let ec50_fail = BioactivityNm {
            value_nm: 1_000.1,
            ..ec50_pass.clone()
        };
        assert!(matches!(evaluate_gate2(&ec50_fail), GateVerdict::Reject { .. }));

        let enzyme_pass = BioactivityNm {
            target_symbol: "FAAH".to_string(),
            assay_type: "IC50_enzyme".to_string(),
            ..ec50_pass.clone()
        };
        assert_eq!(evaluate_gate2(&enzyme_pass), GateVerdict::Pass);

        let unrescued_ic50_receptor = BioactivityNm {
            target_symbol: "GPR55".to_string(),
            assay_type: "IC50_receptor".to_string(),
            value_nm: 445.0,
            ..ec50_pass
        };
        assert!(matches!(
            evaluate_gate2(&unrescued_ic50_receptor),
            GateVerdict::Reject { .. }
        ));
    }

    #[test]
    fn gate2_rejects_pains_even_with_picomolar_ki() {
        let pains_hit = BioactivityNm {
            compound_id: "rhodanine-hit".to_string(),
            target_symbol: "CNR2".to_string(),
            assay_type: "Ki".to_string(),
            value_nm: 0.5,
            antagonist_or_ko_verified: true,
            normal_cell_selectivity_index: Some(25.0),
            pains_alerts: 1,
            provenance: sample_prov(LicenseLane::PermissiveCore),
        };
        assert!(matches!(evaluate_gate2(&pains_hit), GateVerdict::Reject { .. }));
    }

    #[test]
    fn gate2_enforces_cellular_rescue_and_selectivity_index_strictly() {
        let cell_si_boundary_reject = BioactivityNm {
            compound_id: "probe".to_string(),
            target_symbol: "TCGA-PAAD".to_string(),
            assay_type: "IC50_cell".to_string(),
            value_nm: 5_000.0,
            antagonist_or_ko_verified: true,
            normal_cell_selectivity_index: Some(3.0),
            pains_alerts: 0,
            provenance: sample_prov(LicenseLane::PermissiveCore),
        };
        assert!(matches!(
            evaluate_gate2(&cell_si_boundary_reject),
            GateVerdict::Reject { .. }
        ));

        let cell_pass = BioactivityNm {
            normal_cell_selectivity_index: Some(3.01),
            ..cell_si_boundary_reject.clone()
        };
        assert_eq!(evaluate_gate2(&cell_pass), GateVerdict::Pass);

        let cell_over_5um = BioactivityNm {
            value_nm: 5_000.1,
            normal_cell_selectivity_index: Some(10.0),
            ..cell_si_boundary_reject
        };
        assert!(matches!(
            evaluate_gate2(&cell_over_5um),
            GateVerdict::Reject { .. }
        ));
    }

    fn sample_virtual_candidate(
        lane: LicenseLane,
        tier: EvidenceTier,
        pains: u32,
    ) -> VirtualScreeningCandidate {
        let ctx = |context: Phase5Context| ContextScore {
            context,
            eligible: true,
            composite_score: 0.85,
            rank: Some(1),
            eligibility_flags: vec!["in_ad".to_string()],
            context_caveats: vec!["in_silico_prediction".to_string()],
        };
        VirtualScreeningCandidate {
            candidate_id: "vcan_00001".to_string(),
            inchikey: "LJHKGTZIZBZIPG-UHFFFAOYSA-N".to_string(),
            isomeric_smiles: "CCCCCc1ccccc1".to_string(),
            murcko_scaffold_smiles: "c1ccccc1".to_string(),
            is_virtual_analogue: true,
            generation_mode: "exact_mmpa_transform".to_string(),
            parent_id: "jwh_133".to_string(),
            parent_name: "JWH-133".to_string(),
            parent_has_pubchem_vendors: true,
            parent_ord_hits: 0,
            parent_patent_hits: 10,
            mmpa_transform_id: "mmpa_0001".to_string(),
            mmpa_transform: "C[*:1] >> CC[*:1]".to_string(),
            mmpa_n_pairs: 5,
            mmpa_mean_delta_selectivity: 1.2,
            pred_cnr2_pki: 8.5,
            pred_cnr2_ki_nm: 3.16,
            pred_cnr1_pki: 6.0,
            pred_cnr1_ki_nm: 1000.0,
            pred_cb2_over_cb1_delta_pki_unrounded: 2.5,
            pred_cb2_over_cb1_delta_pki: 2.5,
            pred_cb2_over_cb1_selectivity_tier: "predicted_selectivity_ge_3x_heldout_rmse".to_string(),
            pred_gpr55_pactivity: None,
            pred_trpv1_pactivity: 5.2,
            gpr55_in_ad: false,
            in_applicability_domain: true,
            cnr2_max_tanimoto: 0.72,
            cnr1_max_tanimoto: 0.68,
            mw: 350.0,
            clogp: 3.4,
            tpsa: 52.0,
            hbd: 1,
            hba: 3,
            rotb: 4,
            cns_mpo: 4.5,
            sa_score: 2.5,
            pains_alerts: pains,
            brenk_alerts: 0,
            ph74_formal_charge: 0,
            ph74_ionization_class: "neutral".to_string(),
            morgan_tanimoto_max: 0.81,
            morgan_best_query_id: "jwh_133".to_string(),
            pharmacophore_tanimoto_max: 0.77,
            pharmacophore_best_query_id: "jwh_133".to_string(),
            gbm_context: ctx(Phase5Context::GbmCns),
            brca_context: ctx(Phase5Context::BrcaPeripheral),
            paad_context: ctx(Phase5Context::PaadPeripheral),
            source_id: "jwh_133+mmpa_0001".to_string(),
            evidence_tier: tier,
            endpoint_class: None,
            license_lane: lane,
            provenance_sha256: String::new(),
            provenance: sample_prov(lane),
        }
    }

    #[test]
    fn predicted_dataset_enforces_permissive_lane_in_silico_tier_and_zero_pains() {
        let mut ds = PredictedDataset::new_permissive();
        let non_comm = sample_virtual_candidate(
            LicenseLane::NonCommercialExploratory,
            EvidenceTier::InSilico,
            0,
        );
        assert!(matches!(ds.push(non_comm), Err(CoreError::LicenseLaneViolation)));

        let in_vitro = sample_virtual_candidate(
            LicenseLane::PermissiveCore,
            EvidenceTier::InVitro,
            0,
        );
        assert!(matches!(
            ds.push(in_vitro),
            Err(CoreError::InvalidPredictionEvidenceTier)
        ));

        let pains_bad = sample_virtual_candidate(
            LicenseLane::PermissiveCore,
            EvidenceTier::InSilico,
            1,
        );
        assert!(matches!(ds.push(pains_bad), Err(CoreError::PainsAlertViolation(1))));

        let valid = sample_virtual_candidate(
            LicenseLane::PermissiveCore,
            EvidenceTier::InSilico,
            0,
        );
        ds.push(valid).unwrap();
        assert_eq!(ds.records().len(), 1);
    }
}

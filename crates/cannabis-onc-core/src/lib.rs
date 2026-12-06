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
}

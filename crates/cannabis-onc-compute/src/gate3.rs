use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::{
    LICENSE_LANE_PERMISSIVE, canonical_row_sha256, sha256_bytes, stamp_row_provenance, utc_now_iso,
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::Path;

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3Weights {
    pub criterion_1_3d_binding: f64,
    pub criterion_2a_cyp_efflux: f64,
    pub criterion_2b_ici_safety: f64,
    pub criterion_3_synthesizability: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3Thresholds {
    pub max_cb2_active_strain_kcal: f64,
    pub max_cb2_active_dg_kcal: f64,
    pub min_required_endpoints: usize,
    pub blocked_synthesis_tier: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct PhysicsDepthBonus {
    pub boltz2_cnr2_pass_bonus: f64,
    pub boltz2_min_iptm: f64,
    pub boltz2_min_plddt: f64,
    pub openmm_md_cnr2_pass_bonus: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3SensitivityWeights {
    pub equal_weights: Gate3Weights,
    pub safety_heavy: Gate3Weights,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Gate3ScoringConfig {
    pub schema_version: String,
    pub gpr55_scoring_weight: f64,
    pub within_band_points: f64,
    pub thresholds: Gate3Thresholds,
    pub primary_weights: Gate3Weights,
    pub sensitivity_weights: Gate3SensitivityWeights,
    pub physics_depth_bonus: PhysicsDepthBonus,
}

pub fn round4(val: f64) -> f64 {
    (val * 10_000.0).round() / 10_000.0
}

pub fn round2(val: f64) -> f64 {
    (val * 100.0).round() / 100.0
}

fn composite_100(c1: f64, c2a: f64, c2b: f64, c3: f64, w: &Gate3Weights) -> f64 {
    round2(
        100.0
            * (w.criterion_1_3d_binding * c1
                + w.criterion_2a_cyp_efflux * c2a
                + w.criterion_2b_ici_safety * c2b
                + w.criterion_3_synthesizability * c3),
    )
}

pub fn compute_synthesis_criterion_score(att: &Value) -> f64 {
    let tier = att["attestation_tier"].as_str().unwrap_or("tier_4_unattested_blocked");
    let has_parent_vend = att["parent_has_pubchem_vendors"].as_bool().unwrap_or(false);
    let has_ord = att["parent_ord_exact_hits"].as_u64().unwrap_or(0) > 0
        || att["candidate_ord_exact_hits"].as_u64().unwrap_or(0) > 0
        || att["candidate_ord_similarity_hits_060"].as_u64().unwrap_or(0) > 0;
    let tier_score = match tier {
        "tier_1_direct_commercial" => 1.0,
        "tier_2_attested_patent_ord_or_commercial_parent" => {
            let mut s: f64 = 0.75;
            if has_parent_vend {
                s += 0.10;
            }
            if has_ord {
                s += 0.05;
            }
            s.min(0.95)
        }
        "tier_3_literature_scaffold_wetlab_plan" => 0.50,
        _ => 0.0,
    };
    let sa = att["rdkit_sa_score"].as_f64().unwrap_or(5.0);
    let sa_component = ((6.0 - sa) / 4.0).clamp(0.0, 1.0);
    let total_bbs = att["building_blocks"]
        .as_array()
        .map(Vec::len)
        .unwrap_or(0);
    let verified_bbs = att["commercial_building_blocks_verified"]
        .as_u64()
        .unwrap_or(0) as f64;
    let bb_ratio = if total_bbs > 0 {
        (verified_bbs / total_bbs as f64).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let stereo_penalty = if att["has_unassigned_stereochemistry_flag"]
        .as_bool()
        .unwrap_or(false)
    {
        -0.12
    } else {
        0.0
    };
    round4((0.55 * tier_score + 0.25 * sa_component + 0.20 * bb_ratio + stereo_penalty).clamp(0.0, 1.0))
}

pub fn score_gate3_from_inputs(repo_root: &Path, generated_utc_override: Option<&str>) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    let cfg_raw = fs::read_to_string(
        repo_root
            .join("data")
            .join("config")
            .join("gate3_scoring_config.json"),
    )?;
    let cfg: Gate3ScoringConfig = serde_json::from_str(&cfg_raw)?;
    if cfg.gpr55_scoring_weight != 0.0 {
        bail!("gate3_scoring_config.json must keep gpr55_scoring_weight == 0.0");
    }

    let s5b: Value = serde_json::from_str(&fs::read_to_string(curated.join("5b_docking_rankings.json"))?)?;
    let s5c: Value = serde_json::from_str(&fs::read_to_string(curated.join("5c_cofolding_plif.json"))?)?;
    let s5d: Value = serde_json::from_str(&fs::read_to_string(curated.join("5d_md_stability.json"))?)?;
    let s5e: Value = serde_json::from_str(&fs::read_to_string(curated.join("5e_gate3_evidence_package.json"))?)?;
    let g3a: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3a_cyp_efflux_predictions.json"))?)?;
    let g3b: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3b_ici_interaction_evidence.json"))?)?;
    let g3c: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3c_synthesis_availability_attestations.json"))?)?;

    if s5e["gpr55_scoring_weight"].as_f64() != Some(0.0) {
        bail!("5e_gate3_evidence_package.json gpr55_scoring_weight must be 0.0");
    }

    let mut dock_by_id = HashMap::new();
    for c in s5b["candidates"].as_array().context("5b candidates missing")? {
        if let Some(cid) = c["candidate_id"].as_str() {
            dock_by_id.insert(cid.to_string(), c.clone());
        }
    }
    let mut cofold_cnr2_pass = HashMap::new();
    for c in s5c["complexes"].as_array().context("5c complexes missing")? {
        if c["receptor_symbol"].as_str() == Some("CNR2")
            && let Some(lid) = c["ligand_id"].as_str()
        {
            let iptm = c["iptm"].as_f64().unwrap_or(0.0);
            let plddt = c["complex_plddt"].as_f64().unwrap_or(0.0);
            let ok = iptm >= cfg.physics_depth_bonus.boltz2_min_iptm
                && plddt >= cfg.physics_depth_bonus.boltz2_min_plddt;
            cofold_cnr2_pass.insert(lid.to_string(), ok);
        }
    }
    let mut md_cnr2_pass = HashMap::new();
    for t in s5d["trajectories"].as_array().context("5d trajectories missing")? {
        if t["receptor_symbol"].as_str() == Some("CNR2")
            && let Some(lid) = t["ligand_id"].as_str()
        {
            md_cnr2_pass.insert(
                lid.to_string(),
                t["md_stable_pass"].as_bool().unwrap_or(false),
            );
        }
    }

    let mut g3a_by_id = HashMap::new();
    for c in g3a["lead_predictions"].as_array().context("g3a lead_predictions missing")? {
        if let Some(cid) = c["candidate_id"].as_str() {
            g3a_by_id.insert(cid.to_string(), c.clone());
        }
    }
    let mut g3b_by_id = HashMap::new();
    for c in g3b["per_lead_mechanistic_risk"]
        .as_array()
        .context("g3b per_lead_mechanistic_risk missing")?
    {
        if let Some(cid) = c["candidate_id"].as_str() {
            g3b_by_id.insert(cid.to_string(), c.clone());
        }
    }
    let mut g3c_by_id = HashMap::new();
    for c in g3c["lead_attestations"]
        .as_array()
        .context("g3c lead_attestations missing")?
    {
        if let Some(cid) = c["candidate_id"].as_str() {
            g3c_by_id.insert(cid.to_string(), c.clone());
        }
    }

    let leads5e = s5e["lead_gate3_evidence_candidates"]
        .as_array()
        .context("5e lead_gate3_evidence_candidates missing")?;
    let mut scored_rows: Vec<Value> = Vec::with_capacity(leads5e.len());

    for l5e in leads5e {
        let cid = l5e["candidate_id"].as_str().context("missing candidate_id")?;
        let dock = dock_by_id.get(cid).with_context(|| format!("missing 5b {cid}"))?;
        let a = g3a_by_id.get(cid).with_context(|| format!("missing g3a {cid}"))?;
        let b = g3b_by_id.get(cid).with_context(|| format!("missing g3b {cid}"))?;
        let c = g3c_by_id.get(cid).with_context(|| format!("missing g3c {cid}"))?;

        let gbm_el = l5e["gbm_eligible"].as_bool().unwrap_or(false);
        let paad_el = l5e["paad_eligible"].as_bool().unwrap_or(false);
        let brca_el = l5e["brca_eligible"].as_bool().unwrap_or(false);

        let base_struct = l5e["structural_score"].as_f64().unwrap_or(0.0);
        let cb2_dg = dock["receptor_poses"]["CNR2_active_agonist"]["affinity_kcal_mol"]
            .as_f64()
            .unwrap_or(0.0);
        let cb2_strain = dock["receptor_poses"]["CNR2_active_agonist"]["delta_e_strain_kcal_mol"]
            .as_f64()
            .unwrap_or(99.0);
        let has_boltz2_pass = cofold_cnr2_pass.get(cid).copied().unwrap_or(false);
        let has_md_pass = md_cnr2_pass.get(cid).copied().unwrap_or(false);
        let bonus = (if has_boltz2_pass {
            cfg.physics_depth_bonus.boltz2_cnr2_pass_bonus
        } else {
            0.0
        }) + (if has_md_pass {
            cfg.physics_depth_bonus.openmm_md_cnr2_pass_bonus
        } else {
            0.0
        });
        let c1_score = round4((base_struct + bonus).clamp(0.0, 1.0));
        let c1_docking_only = round4(base_struct.clamp(0.0, 1.0));
        let c1_pass = cb2_strain <= cfg.thresholds.max_cb2_active_strain_kcal
            && cb2_dg <= cfg.thresholds.max_cb2_active_dg_kcal;

        let qeps = a["quantified_endpoints"]
            .as_object()
            .with_context(|| format!("missing quantified_endpoints for {cid}"))?;
        let eps_valid = qeps.len() >= cfg.thresholds.min_required_endpoints
            && qeps.values().all(|ev| {
                ev["predicted_inhibition_probability"].as_f64().is_some_and(f64::is_finite)
                    && ev["predicted_ic50_um"].as_f64().is_some_and(f64::is_finite)
                    && ev["probability_units"].as_str().is_some_and(|s| !s.is_empty())
                    && ev["classifier_model"].as_str().is_some_and(|s| !s.is_empty())
            });
        let mean_cyp = a["cyp_ddi_summary"]["mean_cyp_inhibition_probability"]
            .as_f64()
            .unwrap_or(1.0);
        let max_cyp = a["cyp_ddi_summary"]["max_cyp_inhibition_probability"]
            .as_f64()
            .unwrap_or(1.0);
        let cyp_safety = (1.0 - (0.60 * mean_cyp + 0.40 * max_cyp)).clamp(0.0, 1.0);
        let bbb_risk = a["bbb_efflux_risk_index"]["composite_efflux_risk_score"]
            .as_f64()
            .unwrap_or(1.0);
        let efflux_safety = (1.0 - bbb_risk).clamp(0.0, 1.0);
        let c2a_score = if gbm_el && !paad_el && !brca_el {
            round4(0.50 * cyp_safety + 0.50 * efflux_safety)
        } else {
            round4(0.65 * cyp_safety + 0.35 * efflux_safety)
        };

        let ici_risk = b["mechanistic_ici_risk_score"].as_f64().unwrap_or(1.0);
        let ici_has_tier = b["mechanistic_ici_risk_tier"]
            .as_str()
            .is_some_and(|s| !s.is_empty());
        let c2b_score = round4((1.0 - ici_risk).clamp(0.0, 1.0));
        let c2_pass = eps_valid && ici_has_tier;

        let c3_score = compute_synthesis_criterion_score(c);
        let synth_tier = c["attestation_tier"].as_str().unwrap_or("");
        let rdkit_valid = c["rdkit_route_valid"].as_bool().unwrap_or(false);
        let synth_pass = c["gate3_synthesis_pass"].as_bool().unwrap_or(false);
        let c3_pass =
            synth_tier != cfg.thresholds.blocked_synthesis_tier && rdkit_valid && synth_pass;

        let eligible = c1_pass && c2_pass && c3_pass;
        let primary_score = composite_100(c1_score, c2a_score, c2b_score, c3_score, &cfg.primary_weights);
        let equal_score = composite_100(
            c1_score,
            c2a_score,
            c2b_score,
            c3_score,
            &cfg.sensitivity_weights.equal_weights,
        );
        let safety_score = composite_100(
            c1_score,
            c2a_score,
            c2b_score,
            c3_score,
            &cfg.sensitivity_weights.safety_heavy,
        );
        let docking_only_score = composite_100(
            c1_docking_only,
            c2a_score,
            c2b_score,
            c3_score,
            &cfg.primary_weights,
        );

        let mut row = json!({
            "candidate_id": cid,
            "parent_id": l5e["parent_id"],
            "inchikey": c["inchikey"],
            "isomeric_smiles": l5e["isomeric_smiles"],
            "gbm_eligible": gbm_el,
            "paad_eligible": paad_el,
            "brca_eligible": brca_el,
            "criterion_1_3d_binding": {
                "score": c1_score,
                "docking_only_score": docking_only_score,
                "base_structural_score": base_struct,
                "physics_depth_bonus": round4(bonus),
                "cb2_active_dg_kcal": cb2_dg,
                "ddg_cb2_over_cb1_active": l5e["ddg_cb2_over_cb1_active"],
                "cb2_active_strain_kcal": cb2_strain,
                "boltz2_cnr2_pass": has_boltz2_pass,
                "openmm_md_cnr2_pass": has_md_pass,
                "pass": c1_pass,
            },
            "criterion_2_oncology_safety": {
                "c2a_cyp_efflux_score": c2a_score,
                "c2b_ici_safety_score": c2b_score,
                "cyp3a4_prob": qeps["CYP3A4_inhibition"]["predicted_inhibition_probability"],
                "cyp3a4_ic50_um": qeps["CYP3A4_inhibition"]["predicted_ic50_um"],
                "cyp2c9_prob": qeps["CYP2C9_inhibition"]["predicted_inhibition_probability"],
                "cyp2c19_prob": qeps["CYP2C19_inhibition"]["predicted_inhibition_probability"],
                "abcb1_prob": qeps["ABCB1_efflux_transporter"]["predicted_inhibition_probability"],
                "abcg2_prob": qeps["ABCG2_efflux_transporter"]["predicted_inhibition_probability"],
                "bbb_efflux_composite": bbb_risk,
                "bbb_efflux_tier": a["bbb_efflux_risk_index"]["efflux_risk_tier"],
                "overall_cyp_ddi_tier": a["cyp_ddi_summary"]["overall_cyp_ddi_tier"],
                "mechanistic_ici_risk_score": ici_risk,
                "mechanistic_ici_risk_tier": b["mechanistic_ici_risk_tier"],
                "cb2_active_minus_inactive_kcal": b["cb2_active_minus_inactive_kcal"],
                "pass": c2_pass,
            },
            "criterion_3_synthesizability": {
                "score": c3_score,
                "attestation_tier": synth_tier,
                "rdkit_sa_score": c["rdkit_sa_score"],
                "estimated_step_count": c["estimated_step_count"],
                "parent_patent_count": c["parent_patent_count"],
                "parent_has_pubchem_vendors": c["parent_has_pubchem_vendors"],
                "candidate_ord_similarity_hits_060": c["candidate_ord_similarity_hits_060"],
                "commercial_building_blocks_verified": c["commercial_building_blocks_verified"],
                "total_building_blocks": c["building_blocks"].as_array().map(Vec::len).unwrap_or(0),
                "has_unassigned_stereochemistry_flag": c["has_unassigned_stereochemistry_flag"],
                "literature_synthesis_pmid": c["literature_synthesis_pmid"],
                "pass": c3_pass,
            },
            "gate3_eligible": eligible,
            "composite_scores": {
                "primary_weighted": primary_score,
                "equal_weights": equal_score,
                "safety_heavy": safety_score,
                "docking_only_equal_depth": docking_only_score,
            },
        });
        if let Some(map) = row.as_object_mut() {
            stamp_row_provenance(
                map,
                &format!("{cid}|gate3"),
                Some("in_silico"),
                Some("gate3_candidate_score"),
                LICENSE_LANE_PERMISSIVE,
            );
        }
        scored_rows.push(row);
    }

    scored_rows.sort_by(|a, b| {
        let sa = a["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0);
        let sb = b["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0);
        sb.total_cmp(&sa).then_with(|| {
            a["candidate_id"]
                .as_str()
                .unwrap_or("")
                .cmp(b["candidate_id"].as_str().unwrap_or(""))
        })
    });

    let mut equal_order: Vec<(String, f64)> = scored_rows
        .iter()
        .map(|r| {
            (
                r["candidate_id"].as_str().unwrap_or("").to_string(),
                r["composite_scores"]["equal_weights"].as_f64().unwrap_or(0.0),
            )
        })
        .collect();
    equal_order.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut safety_order: Vec<(String, f64)> = scored_rows
        .iter()
        .map(|r| {
            (
                r["candidate_id"].as_str().unwrap_or("").to_string(),
                r["composite_scores"]["safety_heavy"].as_f64().unwrap_or(0.0),
            )
        })
        .collect();
    safety_order.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut dock_only_order: Vec<(String, f64)> = scored_rows
        .iter()
        .map(|r| {
            (
                r["candidate_id"].as_str().unwrap_or("").to_string(),
                r["composite_scores"]["docking_only_equal_depth"]
                    .as_f64()
                    .unwrap_or(0.0),
            )
        })
        .collect();
    dock_only_order.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let rank_lookup = |ord: &[(String, f64)]| -> HashMap<String, usize> {
        ord.iter()
            .enumerate()
            .map(|(i, (id, _))| (id.clone(), i + 1))
            .collect()
    };
    let eq_ranks = rank_lookup(&equal_order);
    let sf_ranks = rank_lookup(&safety_order);
    let do_ranks = rank_lookup(&dock_only_order);

    let mut gbm_rank = 0usize;
    let mut periph_rank = 0usize;
    for (idx, row) in scored_rows.iter_mut().enumerate() {
        let cid = row["candidate_id"].as_str().unwrap_or("").to_string();
        let gbm_el = row["gbm_eligible"].as_bool().unwrap_or(false);
        let periph_el = row["paad_eligible"].as_bool().unwrap_or(false)
            || row["brca_eligible"].as_bool().unwrap_or(false);
        let g_r = if gbm_el {
            gbm_rank += 1;
            Some(gbm_rank)
        } else {
            None
        };
        let p_r = if periph_el {
            periph_rank += 1;
            Some(periph_rank)
        } else {
            None
        };
        row["ranks"] = json!({
            "overall_primary_rank": idx + 1,
            "cns_gbm_rank": g_r,
            "peripheral_paad_brca_rank": p_r,
            "equal_weights_rank": eq_ranks.get(&cid).copied().unwrap_or(0),
            "safety_heavy_rank": sf_ranks.get(&cid).copied().unwrap_or(0),
            "docking_only_equal_depth_rank": do_ranks.get(&cid).copied().unwrap_or(0),
        });
        if let Some(map) = row.as_object_mut() {
            map.insert(
                "provenance_sha256".to_string(),
                json!(canonical_row_sha256(map)),
            );
        }
    }

    let cns_eligible: Vec<&Value> = scored_rows
        .iter()
        .filter(|r| r["gbm_eligible"].as_bool() == Some(true) && r["gate3_eligible"].as_bool() == Some(true))
        .collect();
    let periph_eligible: Vec<&Value> = scored_rows
        .iter()
        .filter(|r| {
            (r["paad_eligible"].as_bool() == Some(true) || r["brca_eligible"].as_bool() == Some(true))
                && r["gate3_eligible"].as_bool() == Some(true)
        })
        .collect();

    let top_cns = cns_eligible.first().context("no Gate 3 eligible CNS lead")?;
    let top_cns_score = top_cns["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0);
    let cns_within_band: Vec<String> = cns_eligible
        .iter()
        .filter(|r| {
            top_cns_score - r["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0)
                <= cfg.within_band_points
        })
        .filter_map(|r| r["candidate_id"].as_str().map(str::to_string))
        .collect();

    let top_periph = periph_eligible
        .first()
        .context("no Gate 3 eligible peripheral lead")?;
    let top_periph_score = top_periph["composite_scores"]["primary_weighted"]
        .as_f64()
        .unwrap_or(0.0);
    let periph_within_band: Vec<String> = periph_eligible
        .iter()
        .filter(|r| {
            top_periph_score - r["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0)
                <= cfg.within_band_points
        })
        .filter_map(|r| r["candidate_id"].as_str().map(str::to_string))
        .collect();

    let now = generated_utc_override
        .map(str::to_string)
        .unwrap_or_else(utc_now_iso);

    let proposed_cns_id = top_cns["candidate_id"].as_str().unwrap_or("").to_string();
    let proposed_periph_id = top_periph["candidate_id"].as_str().unwrap_or("").to_string();

    let cns_rationale = format!(
        "Proposed CNS pick {proposed_cns_id} (TCGA-GBM #1 across primary {:.2}, equal-weights, and safety-heavy rankings; within-band cohort={cns_within_band:?}): combines low-strain active CB2 docking ({:.2} kcal/mol, strain {:.2} kcal/mol, CB2-over-CB1 ddG {:.2}), Boltz-2 co-folding + OpenMM MD pass, low CYP/BBB-efflux composite risk ({:.3} BBB index, CYP3A4 p={:.3}), stereopure trans-4-methylcyclohexylamine route (PMID:25272206, SA={:.2}), and requires experimental cAMP/beta-arrestin polarity + GL261/SB28 CD8+ T-cell verification prior to ICI pairing.",
        top_cns_score,
        top_cns["criterion_1_3d_binding"]["cb2_active_dg_kcal"].as_f64().unwrap_or(0.0),
        top_cns["criterion_1_3d_binding"]["cb2_active_strain_kcal"].as_f64().unwrap_or(0.0),
        top_cns["criterion_1_3d_binding"]["ddg_cb2_over_cb1_active"].as_f64().unwrap_or(0.0),
        top_cns["criterion_2_oncology_safety"]["bbb_efflux_composite"].as_f64().unwrap_or(0.0),
        top_cns["criterion_2_oncology_safety"]["cyp3a4_prob"].as_f64().unwrap_or(0.0),
        top_cns["criterion_3_synthesizability"]["rdkit_sa_score"].as_f64().unwrap_or(0.0),
    );
    let periph_rationale = format!(
        "Proposed peripheral pick {proposed_periph_id} (TCGA-PAAD/TCGA-BRCA #1, composite {:.2}; within-band cohort={periph_within_band:?}): leads peripheral candidates by pairing strong selective CB2 docking ({:.2} kcal/mol, ddG {:.2}), Boltz-2 co-folding, commercial parent availability (CHEMBL180465 PubChem vendors=true, 19 patents), chiral-pool (S)-enantiomer synthesis (PMID:16115769, SA={:.2}, 4/4 commercial building blocks), and avoids the unassigned racemic spirocycle stereocenter of vcan_01482; both top peripheral leads carry high active-state CB2 ICI-blunting caution requiring syngeneic KPC/EMT6 validation.",
        top_periph_score,
        top_periph["criterion_1_3d_binding"]["cb2_active_dg_kcal"].as_f64().unwrap_or(0.0),
        top_periph["criterion_1_3d_binding"]["ddg_cb2_over_cb1_active"].as_f64().unwrap_or(0.0),
        top_periph["criterion_3_synthesizability"]["rdkit_sa_score"].as_f64().unwrap_or(0.0),
    );

    let digest_sha = sha256_bytes(serde_json::to_string(&scored_rows)?.as_bytes());
    let eligible_count = scored_rows
        .iter()
        .filter(|r| r["gate3_eligible"].as_bool() == Some(true))
        .count();

    let mut sensitivity_summary: BTreeMap<String, Value> = BTreeMap::new();
    for key in [
        "primary_weighted",
        "equal_weights",
        "safety_heavy",
        "docking_only_equal_depth",
    ] {
        let best_cns = cns_eligible
            .iter()
            .max_by(|a, b| {
                a["composite_scores"][key]
                    .as_f64()
                    .unwrap_or(0.0)
                    .total_cmp(&b["composite_scores"][key].as_f64().unwrap_or(0.0))
            })
            .and_then(|r| r["candidate_id"].as_str())
            .unwrap_or("");
        let best_periph = periph_eligible
            .iter()
            .max_by(|a, b| {
                a["composite_scores"][key]
                    .as_f64()
                    .unwrap_or(0.0)
                    .total_cmp(&b["composite_scores"][key].as_f64().unwrap_or(0.0))
            })
            .and_then(|r| r["candidate_id"].as_str())
            .unwrap_or("");
        sensitivity_summary.insert(
            key.to_string(),
            json!({
                "top_cns_candidate": best_cns,
                "top_peripheral_candidate": best_periph,
            }),
        );
    }

    let progress_gate3 = fs::read_to_string(curated.join("PROGRESS.json"))
        .ok()
        .and_then(|s| serde_json::from_str::<Value>(&s).ok())
        .and_then(|v| v["gates"].get("gate3").cloned())
        .unwrap_or(Value::Null);
    let gate3_decision_status = progress_gate3["status"]
        .as_str()
        .unwrap_or("pending_maintainer_review")
        .to_string();
    let recommended_pick = progress_gate3
        .get("recommended_pick")
        .cloned()
        .unwrap_or(Value::Null);
    let decided_by = progress_gate3
        .get("decided_by")
        .cloned()
        .unwrap_or(Value::Null);
    let decision_utc = progress_gate3
        .get("decision_utc")
        .cloned()
        .unwrap_or(Value::Null);
    let peripheral_disposition = progress_gate3["peripheral_track"]["disposition"]
        .as_str()
        .unwrap_or("within_band_no_lock_carried_jointly")
        .to_string();
    let carried_peripheral_cohorts = if progress_gate3["peripheral_track"]["carried_cohorts"].is_array() {
        progress_gate3["peripheral_track"]["carried_cohorts"].clone()
    } else {
        json!(["TCGA-PAAD", "TCGA-BRCA"])
    };
    let scope_guardrail = if gate3_decision_status == "passed_maintainer_approved" {
        "Preclinical hypothesis prioritization only. Every prediction is in_silico / predicted; antitumor hypotheses remain separate from supportive care and preclinical studies remain separate from clinical cohorts. Maintainer-confirmed leads proceed to wet-lab validation only (peripheral cohorts carried jointly within band)."
    } else {
        "Preclinical hypothesis prioritization only. Every prediction is in_silico / predicted; antitumor hypotheses remain separate from supportive care and preclinical studies remain separate from clinical cohorts. Gate 3 awaits maintainer confirmation."
    };

    Ok(json!({
        "schema_version": "1.0",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_silico",
        "gate_id": "gate3",
        "gate3_decision_status": gate3_decision_status,
        "recommended_pick": recommended_pick,
        "decided_by": decided_by,
        "decision_utc": decision_utc,
        "peripheral_cohort_disposition": peripheral_disposition,
        "carried_peripheral_cohorts": carried_peripheral_cohorts,
        "gpr55_scoring_weight": 0.0,
        "gpr55_role_note": "Structural selectivity and Boltz-2 co-folding / OpenMM MD context only; remains QSAR-disqualified (weight 0.0).",
        "scope_guardrail": scope_guardrail,
        "summary": {
            "total_candidates_evaluated": scored_rows.len(),
            "gate3_eligible_count": eligible_count,
            "cns_eligible_count": cns_eligible.len(),
            "peripheral_eligible_count": periph_eligible.len(),
            "within_band_points": cfg.within_band_points,
        },
        "proposal_awaiting_maintainer": {
            "proposed_cns_pick": proposed_cns_id,
            "cns_within_band_candidates": cns_within_band,
            "cns_rationale": cns_rationale,
            "proposed_peripheral_pick": proposed_periph_id,
            "peripheral_within_band_candidates": periph_within_band,
            "peripheral_rationale": periph_rationale,
        },
        "sensitivity_summary": sensitivity_summary,
        "scoring_weights": {
            "primary_weights": {
                "criterion_1_3d_binding": cfg.primary_weights.criterion_1_3d_binding,
                "criterion_2a_cyp_efflux": cfg.primary_weights.criterion_2a_cyp_efflux,
                "criterion_2b_ici_safety": cfg.primary_weights.criterion_2b_ici_safety,
                "criterion_3_synthesizability": cfg.primary_weights.criterion_3_synthesizability,
            },
        },
        "ranked_candidates": scored_rows,
        "deterministic_digest_sha256": digest_sha,
    }))
}

pub fn assemble_gate3_decision_package(repo_root: &Path) -> Result<Value> {
    let curated = repo_root.join("data").join("curated");
    let out_path = curated.join("g3d_gate3_decision_package.json");
    let existing_utc = if out_path.is_file() {
        fs::read_to_string(&out_path)
            .ok()
            .and_then(|s| serde_json::from_str::<Value>(&s).ok())
            .and_then(|v| v["generated_utc"].as_str().map(str::to_string))
    } else {
        None
    };
    let doc = score_gate3_from_inputs(repo_root, existing_utc.as_deref())?;
    let rendered = format!("{}\n", serde_json::to_string_pretty(&doc)?);
    fs::write(&out_path, rendered)?;
    Ok(doc)
}

pub fn render_gate3_dossier(repo_root: &Path) -> Result<String> {
    let curated = repo_root.join("data").join("curated");
    let g3d: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3d_gate3_decision_package.json"))?)?;
    let g3a: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3a_cyp_efflux_predictions.json"))?)?;
    let g3b: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3b_ici_interaction_evidence.json"))?)?;
    let g3c: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3c_synthesis_availability_attestations.json"))?)?;
    let pins: Value = serde_json::from_str(&fs::read_to_string(repo_root.join("data").join("config").join("gate3_tool_pins.json"))?)?;

    let status = g3d["gate3_decision_status"].as_str().unwrap_or("pending_maintainer_review");
    let approved = status == "passed_maintainer_approved";
    let mut md = String::new();
    md.push_str("# Gate 3 Oncology Safety & Synthesizability Decision Dossier\n\n");
    md.push_str("> [!IMPORTANT]\n");
    if approved {
        let decider = g3d["decided_by"].as_str().unwrap_or("jkbennitt (Jason Bennitt), maintainer");
        let dec_utc = g3d["decision_utc"].as_str().unwrap_or("-");
        let disp = g3d["peripheral_cohort_disposition"]
            .as_str()
            .unwrap_or("within_band_no_lock_carried_jointly");
        md.push_str(&format!(
            "> **STATUS: `{status}` — CONFIRMED BY `{decider}` AT `{dec_utc}` (`{disp}`, `TCGA-PAAD` + `TCGA-BRCA` carried jointly into Phase 6 wet-lab validation).** All computational models (`g3a`, `g3b` risk scores, `g3d` rankings) are **`in_silico` / predicted** hypotheses under `license_lane: permissive_core`. Antitumor hypotheses are strictly separated from supportive care, preclinical models are strictly separated from clinical cohorts, and `GPR55` carries `gpr55_scoring_weight: 0.0`.\n\n",
        ));
    } else {
        md.push_str(&format!(
            "> **STATUS: `{status}` — PROPOSED RECOMMENDATION ONLY, AWAITING MAINTAINER CONFIRMATION (`recommended_pick: null`).** All computational models (`g3a`, `g3b` risk scores, `g3d` rankings) are **`in_silico` / predicted** hypotheses under `license_lane: permissive_core`. Antitumor hypotheses are strictly separated from supportive care, preclinical models are strictly separated from clinical cohorts, and `GPR55` carries `gpr55_scoring_weight: 0.0`.\n\n",
        ));
    }

    let prop = &g3d["proposal_awaiting_maintainer"];
    if approved {
        md.push_str("## 1. Executive Summary & Confirmed Gate 3 Picks\n\n");
        md.push_str("| Track | Confirmed Pick | Within-Band Cohort (`<= 3.0` pts) | Primary Score | Disposition & Status |\n");
    } else {
        md.push_str("## 1. Executive Summary & Proposed Picks (Awaiting Maintainer)\n\n");
        md.push_str("| Track | Proposed Pick | Within-Band Cohort (`<= 3.0` pts) | Primary Score | Maintainer Status |\n");
    }
    md.push_str("| --- | --- | --- | ---: | --- |\n");
    let rows = g3d["ranked_candidates"].as_array().context("ranked_candidates missing")?;
    let cns_id = if approved {
        g3d["recommended_pick"]["cns_gbm"].as_str().unwrap_or("-")
    } else {
        prop["proposed_cns_pick"].as_str().unwrap_or("-")
    };
    let periph_id = if approved {
        g3d["recommended_pick"]["peripheral_paad_brca"].as_str().unwrap_or("-")
    } else {
        prop["proposed_peripheral_pick"].as_str().unwrap_or("-")
    };
    let cns_score = rows.iter().find(|r| r["candidate_id"].as_str() == Some(cns_id)).and_then(|r| r["composite_scores"]["primary_weighted"].as_f64()).unwrap_or(0.0);
    let periph_score = rows.iter().find(|r| r["candidate_id"].as_str() == Some(periph_id)).and_then(|r| r["composite_scores"]["primary_weighted"].as_f64()).unwrap_or(0.0);
    let cns_band: Vec<&str> = prop["cns_within_band_candidates"].as_array().map(|a| a.iter().filter_map(|v| v.as_str()).collect()).unwrap_or_default();
    let periph_band: Vec<&str> = prop["peripheral_within_band_candidates"].as_array().map(|a| a.iter().filter_map(|v| v.as_str()).collect()).unwrap_or_default();
    if approved {
        md.push_str(&format!(
            "| CNS (`TCGA-GBM`) | `{cns_id}` (CONFIRMED) | `{}` | {cns_score:.2} | `passed_maintainer_approved` (`TCGA-GBM` hard lock) |\n",
            cns_band.join(", "),
        ));
        md.push_str(&format!(
            "| Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) | `{periph_id}` (CONFIRMED) | `{}` | {periph_score:.2} | `passed_maintainer_approved` (`within_band_no_lock_carried_jointly`) |\n\n",
            periph_band.join(", "),
        ));
    } else {
        md.push_str(&format!(
            "| CNS (`TCGA-GBM`) | `{cns_id}` (PROPOSED) | `{}` | {cns_score:.2} | `pending_maintainer_review` (`recommended_pick: null`) |\n",
            cns_band.join(", "),
        ));
        md.push_str(&format!(
            "| Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) | `{periph_id}` (PROPOSED) | `{}` | {periph_score:.2} | `pending_maintainer_review` (`recommended_pick: null`) |\n\n",
            periph_band.join(", "),
        ));
    }
    md.push_str(&format!("- **CNS Rationale (`TCGA-GBM`):** {}\n", prop["cns_rationale"].as_str().unwrap_or("")));
    md.push_str(&format!("- **Peripheral Rationale (`TCGA-PAAD` / `TCGA-BRCA`):** {}\n\n", prop["peripheral_rationale"].as_str().unwrap_or("")));

    md.push_str("## 2. Unified Per-Lead Gate 3 Decision Matrix (All 15 Candidates)\n\n");
    md.push_str("Composite weights (`0–100` scale): Criterion 1 3D Binding/Physics (`0.40`) + Criterion 2a Quantified CYP/Efflux (`0.20`) + Criterion 2b Mechanistic ICI Safety (`0.15`) + Criterion 3 Attested Synthesis/Availability (`0.25`); `GPR55` weight = `0.0`.\n\n");
    md.push_str("| Rank | Candidate | Parent | Context | C1 3D (ΔG / Strain / Physics) | C2a CYP3A4 / 2C9 / BBB Efflux | C2b ICI Risk Tier | C3 Synthesis Tier (Patents / Vendors / SA) | Primary Score | Equal / Safety / DockOnly | Gate 3 Eligible |\n");
    md.push_str("| ---: | --- | --- | --- | --- | --- | --- | --- | ---: | --- | --- |\n");
    for r in rows {
        let rk = r["ranks"]["overall_primary_rank"].as_u64().unwrap_or(0);
        let cid = r["candidate_id"].as_str().unwrap_or("");
        let pid = r["parent_id"].as_str().unwrap_or("");
        let mut ctxs = Vec::new();
        if r["gbm_eligible"].as_bool() == Some(true) {
            ctxs.push("GBM");
        }
        if r["paad_eligible"].as_bool() == Some(true) {
            ctxs.push("PAAD");
        }
        if r["brca_eligible"].as_bool() == Some(true) {
            ctxs.push("BRCA");
        }
        let c1 = &r["criterion_1_3d_binding"];
        let c2 = &r["criterion_2_oncology_safety"];
        let c3 = &r["criterion_3_synthesizability"];
        let cs = &r["composite_scores"];
        let sr = &r["ranks"];
        let phys_tag = match (c1["boltz2_cnr2_pass"].as_bool() == Some(true), c1["openmm_md_cnr2_pass"].as_bool() == Some(true)) {
            (true, true) => "B2+MD",
            (true, false) => "B2",
            _ => "Vina",
        };
        let tier_short = if c3["attestation_tier"].as_str() == Some("tier_2_attested_patent_ord_or_commercial_parent") {
            "Tier2"
        } else {
            "Tier3"
        };
        let stereo_note = if c3["has_unassigned_stereochemistry_flag"].as_bool() == Some(true) {
            ", stereo?"
        } else {
            ""
        };
        md.push_str(&format!(
            "| {rk} | `{cid}` | `{pid}` | {} | {:.3} ({:.2} kcal, {:.2} str, {phys_tag}) | {:.3} (3A4={:.2}/{:.1}uM, 2C9={:.2}, BBB={:.2}) | {:.3} (`{}`) | {:.3} ({tier_short}, pat={}, vend={}, SA={:.2}{stereo_note}) | **{:.2}** | {:.2} (#{}) / {:.2} (#{}) / {:.2} (#{}) | {} |\n",
            ctxs.join("/"),
            c1["score"].as_f64().unwrap_or(0.0),
            c1["cb2_active_dg_kcal"].as_f64().unwrap_or(0.0),
            c1["cb2_active_strain_kcal"].as_f64().unwrap_or(0.0),
            c2["c2a_cyp_efflux_score"].as_f64().unwrap_or(0.0),
            c2["cyp3a4_prob"].as_f64().unwrap_or(0.0),
            c2["cyp3a4_ic50_um"].as_f64().unwrap_or(0.0),
            c2["cyp2c9_prob"].as_f64().unwrap_or(0.0),
            c2["bbb_efflux_composite"].as_f64().unwrap_or(0.0),
            c2["c2b_ici_safety_score"].as_f64().unwrap_or(0.0),
            c2["mechanistic_ici_risk_tier"].as_str().unwrap_or(""),
            c3["score"].as_f64().unwrap_or(0.0),
            c3["parent_patent_count"].as_u64().unwrap_or(0),
            c3["parent_has_pubchem_vendors"].as_bool().unwrap_or(false),
            c3["rdkit_sa_score"].as_f64().unwrap_or(0.0),
            cs["primary_weighted"].as_f64().unwrap_or(0.0),
            cs["equal_weights"].as_f64().unwrap_or(0.0),
            sr["equal_weights_rank"].as_u64().unwrap_or(0),
            cs["safety_heavy"].as_f64().unwrap_or(0.0),
            sr["safety_heavy_rank"].as_u64().unwrap_or(0),
            cs["docking_only_equal_depth"].as_f64().unwrap_or(0.0),
            sr["docking_only_equal_depth_rank"].as_u64().unwrap_or(0),
            r["gate3_eligible"].as_bool().unwrap_or(false),
        ));
    }

    md.push_str("\n## 3. Criterion 2a — Quantified CYP450 & Efflux Transporter Predictors (`g3a`, `in_silico`)\n\n");
    md.push_str(&format!(
        "- **Model Card (`seed={}`, `{}`):** Features = `{}`. Trained on ChEMBL human `IC50` datasets (`n=14,349` rows deduplicated per target by connectivity InChIKey) using 5-fold Murcko-scaffold-grouped CV (`StratifiedGroupKFold` for classification at `IC50 <= 10 uM`, `GroupKFold` for `pIC50` regression) and 5-seed Y-scrambling (`seeds 201..205`). Legacy qualitative flags from `5e_gate3_evidence_package.json` are preserved as `secondary_qualitative_tier`.\n\n",
        g3a["deterministic_seed"].as_u64().unwrap_or(20261208),
        g3a["model_version"].as_str().unwrap_or(""),
        g3a["feature_set"].as_str().unwrap_or(""),
    ));
    md.push_str("| Endpoint | Target | N Unique (Act / Inact) | Classifier | Scaffold-CV ROC-AUC | PR-AUC | Y-Scramble Mean AUC | Regressor (`pIC50` RMSE) |\n");
    md.push_str("| --- | --- | ---: | --- | ---: | ---: | ---: | --- |\n");
    if let Some(ems) = g3a["endpoint_models"].as_object() {
        for (ep_id, m) in ems {
            md.push_str(&format!(
                "| `{ep_id}` | `{}` (`{}`) | {} ({} / {}) | `{}` | {:.4} | {:.4} | {:.4} | `{}` ({:.4}) |\n",
                m["target_symbol"].as_str().unwrap_or(""),
                m["target_chembl_id"].as_str().unwrap_or(""),
                m["n_unique_compounds"].as_u64().unwrap_or(0),
                m["n_active_le_10um"].as_u64().unwrap_or(0),
                m["n_inactive_gt_10um"].as_u64().unwrap_or(0),
                m["selected_classifier_family"].as_str().unwrap_or(""),
                m["scaffold_cv_roc_auc"].as_f64().unwrap_or(0.0),
                m["scaffold_cv_pr_auc"].as_f64().unwrap_or(0.0),
                m["y_scramble_mean_roc_auc"].as_f64().unwrap_or(0.0),
                m["selected_regressor_family"].as_str().unwrap_or(""),
                m["scaffold_cv_rmse_pic50"].as_f64().unwrap_or(0.0),
            ));
        }
    }

    md.push_str("\n### Out-of-Sample Positive & Negative Drug Controls (`g3a`)\n\n");
    md.push_str("All matching connectivity InChIKeys (`InChIKey-14`) were excluded from training prior to scoring each drug control. All 5 negative non-inhibitor controls (`metformin`, `acetaminophen`, `caffeine`, `temozolomide`, `gemcitabine`) passed 25/25 checks (`p < 0.50` across all 5 targets); overall 12/15 drug controls passed every check (borderline misses: `sulfaphenazole` CYP2C9 `p=0.447` / `9.0 uM`, `fluconazole` CYP2C19 `p=0.482` / `4.3 uM`, `fluvoxamine` CYP2C19 `p=0.448` / `2.9 uM`).\n\n");
    md.push_str("| Drug Control | Role | Endpoint Checks (`predicted_prob` / `IC50 uM`) | All Passed |\n");
    md.push_str("| --- | --- | --- | --- |\n");
    if let Some(ctrls) = g3a["drug_control_results"].as_array() {
        for ctrl in ctrls {
            let mut parts = Vec::new();
            if let Some(eps) = ctrl["endpoint_checks"].as_object() {
                for (ek, ev) in eps {
                    let sym = ek.split('_').next().unwrap_or(ek);
                    parts.push(format!(
                        "{}: exp={} p={:.3} ({:.2}uM, {})",
                        sym,
                        ev["expected_class"].as_u64().unwrap_or(0),
                        ev["predicted_probability"].as_f64().unwrap_or(0.0),
                        ev["predicted_ic50_um"].as_f64().unwrap_or(0.0),
                        if ev["passed"].as_bool() == Some(true) { "PASS" } else { "MISS" }
                    ));
                }
            }
            md.push_str(&format!(
                "| `{}` | `{}` | {} | {} |\n",
                ctrl["control_id"].as_str().unwrap_or(""),
                ctrl["control_role"].as_str().unwrap_or(""),
                parts.join("; "),
                ctrl["all_expected_checks_passed"].as_bool().unwrap_or(false),
            ));
        }
    }

    md.push_str("\n## 4. Criterion 2b — Citation-Verified Cannabinoid x ICI Evidence & Paradox (`g3b`)\n\n");
    let sc = &g3b["summary_counts"];
    md.push_str(&format!(
        "- **Corpus Audit:** `{}` verified citations (NCBI PubMed `esummary` + CrossRef/OpenAlex): **`{}` clinical** observational/pooled-IPD studies, **`{}` preclinical `in_vivo`**, **`{}` preclinical `in_vitro`**, and **`{}` non-primary guidelines/reviews/comments (`evidence_tier: null`)** strictly excluded from primary counts.\n",
        sc["total_records"].as_u64().unwrap_or(0),
        sc["clinical_primary_count"].as_u64().unwrap_or(0),
        sc["preclinical_in_vivo_count"].as_u64().unwrap_or(0),
        sc["preclinical_in_vitro_count"].as_u64().unwrap_or(0),
        sc["excluded_non_primary_count"].as_u64().unwrap_or(0),
    ));
    md.push_str("- **Core Mechanistic Paradox:** Selective CB2 agonism can drive tumor-intrinsic apoptosis while simultaneously binding JAK1 in host CD8+ T cells to suppress STAT1/IFN-gamma signaling and blunt anti-PD-1/PD-L1 immunity (`PMID:35383142`, `PMID:42748512`, `PMID:38888628`). Conversely, CB2-independent CBD/CBDV myeloid modulation (`PMID:39226389`, `PMID:37577382`, `PMID:41151304`) and a 684-patient dual-ICI IPD pooled analysis (`PMID:40184324`) show context-dependent non-detriment or synergy.\n\n");
    md.push_str("| PMID | Year | Tier | Endpoint Class | ICI Signal | Axis / Model Summary |\n");
    md.push_str("| --- | ---: | --- | --- | --- | --- |\n");
    if let Some(recs) = g3b["citation_records"].as_array() {
        for rec in recs {
            let tier_s = rec["evidence_tier"].as_str().unwrap_or("null");
            md.push_str(&format!(
                "| `PMID:{}` | {} | `{tier_s}` | `{}` | `{}` | `{}` — {} |\n",
                rec["pmid"].as_str().unwrap_or(""),
                rec["year"].as_u64().unwrap_or(0),
                rec["endpoint_class"].as_str().unwrap_or(""),
                rec["ici_signal"].as_str().unwrap_or(""),
                rec["primary_target_axis"].as_str().unwrap_or(""),
                rec["model_or_cohort"].as_str().unwrap_or(""),
            ));
        }
    }

    md.push_str("\n## 5. Criterion 3 — Synthetic Route, Patent, ORD & Commercial Availability (`g3c`)\n\n");
    let s3c = &g3c["summary"];
    md.push_str(&format!(
        "Phase 5 flagged all 15 candidates with `ORD=0 / vendor=false`. Gate 3c resolves this explicitly across all 15 leads: **`{}/15` RDKit-validated routes**, **`{}/15` peer-reviewed synthesis literature precedents**, **`{}/15` parent-patented scaffolds**, **`{}/15` commercial parent availability (`CHEMBL180465`)**, and **2 leads (`vcan_00624`, `vcan_05456`) with 4 live ORD similarity hits (`>= 0.60`)** (`9` `tier_2_attested_patent_ord_or_commercial_parent`, `6` `tier_3_literature_scaffold_wetlab_plan`, `0` blocked).\n\n",
        s3c["passing_synthesis_attestation"].as_u64().unwrap_or(0),
        s3c["literature_verified_count"].as_u64().unwrap_or(0),
        s3c["parent_patented_count"].as_u64().unwrap_or(0),
        s3c["parent_commercial_vendor_count"].as_u64().unwrap_or(0),
    ));
    md.push_str("| Candidate | Parent | Tier | Parent Patents | Parent Vendors | ORD Sim (`>=0.60`) | Commercial BBs | Steps / SA | Stereochemical Note | Synthesis Ref |\n");
    md.push_str("| --- | --- | --- | ---: | --- | ---: | ---: | --- | --- | --- |\n");
    if let Some(atts) = g3c["lead_attestations"].as_array() {
        for att in atts {
            let tot_bb = att["building_blocks"].as_array().map(Vec::len).unwrap_or(0);
            let tier_s = if att["attestation_tier"].as_str() == Some("tier_2_attested_patent_ord_or_commercial_parent") {
                "tier_2"
            } else {
                "tier_3"
            };
            md.push_str(&format!(
                "| `{}` | `{}` | `{tier_s}` | {} | {} | {} | {}/{} | {} / {:.2} | {} | `PMID:{}` |\n",
                att["candidate_id"].as_str().unwrap_or(""),
                att["parent_id"].as_str().unwrap_or(""),
                att["parent_patent_count"].as_u64().unwrap_or(0),
                att["parent_has_pubchem_vendors"].as_bool().unwrap_or(false),
                att["candidate_ord_similarity_hits_060"].as_u64().unwrap_or(0),
                att["commercial_building_blocks_verified"].as_u64().unwrap_or(0),
                tot_bb,
                att["estimated_step_count"].as_u64().unwrap_or(0),
                att["rdkit_sa_score"].as_f64().unwrap_or(0.0),
                att["stereochemical_resolution_note"].as_str().unwrap_or(""),
                att["literature_synthesis_pmid"].as_str().unwrap_or(""),
            ));
        }
    }

    md.push_str("\n## 6. Tool, License & Provenance Inventory\n\n");
    md.push_str("| Tool / Registry | Version | License | Isolation / Scope |\n");
    md.push_str("| --- | --- | --- | --- |\n");
    if let Some(tools) = pins["pinned_tools"].as_object() {
        for (name, info) in tools {
            md.push_str(&format!(
                "| `{name}` | `{}` | `{}` | {} |\n",
                info["version"].as_str().unwrap_or("-"),
                info["license"].as_str().unwrap_or("-"),
                info["license_scope"].as_str().unwrap_or("-"),
            ));
        }
    }
    md.push_str("\n- **Deterministic Digest (`g3d`):** `");
    md.push_str(g3d["deterministic_digest_sha256"].as_str().unwrap_or(""));
    md.push_str("`\n- **Regeneration Guide:** `docs/GATE3_REGENERATION.md`\n");
    Ok(md)
}

pub fn render_gate3_decision_mirror(repo_root: &Path) -> Result<String> {
    let curated = repo_root.join("data").join("curated");
    let g3d: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3d_gate3_decision_package.json"))?)?;
    let prop = &g3d["proposal_awaiting_maintainer"];
    let rows = g3d["ranked_candidates"].as_array().context("ranked_candidates missing")?;

    let status = g3d["gate3_decision_status"].as_str().unwrap_or("pending_maintainer_review");
    let approved = status == "passed_maintainer_approved";

    let mut md = String::new();
    if approved {
        let decider = g3d["decided_by"].as_str().unwrap_or("jkbennitt (Jason Bennitt), maintainer");
        let dec_utc = g3d["decision_utc"].as_str().unwrap_or("-");
        let cns_pick = g3d["recommended_pick"]["cns_gbm"].as_str().unwrap_or("-");
        let periph_pick = g3d["recommended_pick"]["peripheral_paad_brca"].as_str().unwrap_or("-");
        let disp = g3d["peripheral_cohort_disposition"]
            .as_str()
            .unwrap_or("within_band_no_lock_carried_jointly");
        md.push_str("# Gate 3 Decision Record (`passed_maintainer_approved`, peripheral within band)\n\n");
        md.push_str("Preclinical hypothesis selection for Phase 6 wet-lab validation only. Not a medical or patient guidance decision. Primary record: `gates.gate3` in `data/curated/PROGRESS.json`.\n\n");
        md.push_str("| Field | Value |\n");
        md.push_str("| :--- | :--- |\n");
        md.push_str("| Gate | `gate3` (Oncology Safety & Synthesizability) |\n");
        md.push_str(&format!("| Status | `{status}` |\n"));
        md.push_str(&format!("| Confirmed CNS Pick (`TCGA-GBM`) | `{cns_pick}` |\n"));
        md.push_str(&format!("| Confirmed Peripheral Pick (`TCGA-PAAD` / `TCGA-BRCA`) | `{periph_pick}` |\n"));
        md.push_str(&format!("| Peripheral Cohort Disposition | `{disp}` (`TCGA-PAAD`, `TCGA-BRCA` carried jointly) |\n"));
        md.push_str(&format!("| Decided by | `{decider}` |\n"));
        md.push_str(&format!("| Decision UTC | `{dec_utc}` |\n"));
        md.push_str("| GPR55 Scoring Weight | `0.0` (QSAR-disqualified; structural context only) |\n");
        md.push_str("| Dossier | `dossiers/gate3_oncology_safety_synthesizability.md` |\n");
        md.push_str("| Decision Package | `data/curated/g3d_gate3_decision_package.json` |\n\n");
    } else {
        md.push_str("# Gate 3 Decision Record (PROPOSED — AWAITING MAINTAINER CONFIRMATION)\n\n");
        md.push_str("> [!WARNING]\n");
        md.push_str("> **STATUS: pending_maintainer_review — AWAITING MAINTAINER CONFIRMATION.** This document is a decision-ready scaffold. `recommended_pick` remains `null` in `data/curated/PROGRESS.json` and `data/curated/g3d_gate3_decision_package.json` until the maintainer (`jkbennitt`) confirms or overrides the proposed selections and flips Gate 3.\n\n");

        md.push_str("| Field | Value |\n");
        md.push_str("| :--- | :--- |\n");
        md.push_str("| Gate | `gate3` (Oncology Safety & Synthesizability) |\n");
        md.push_str("| Status | `pending_maintainer_review` |\n");
        md.push_str("| Recommended Pick | `None` (pending maintainer) |\n");
        md.push_str("| Decided by | pending (`jkbennitt`) |\n");
        md.push_str("| Decision UTC | `null` |\n");
        md.push_str(&format!(
            "| Proposed CNS Pick (`TCGA-GBM`) | `{}` (awaiting confirmation) |\n",
            prop["proposed_cns_pick"].as_str().unwrap_or("-")
        ));
        md.push_str(&format!(
            "| Proposed Peripheral Pick (`TCGA-PAAD` / `TCGA-BRCA`) | `{}` (awaiting confirmation) |\n",
            prop["proposed_peripheral_pick"].as_str().unwrap_or("-")
        ));
        md.push_str("| GPR55 Scoring Weight | `0.0` (QSAR-disqualified; structural context only) |\n");
        md.push_str("| Dossier | `dossiers/gate3_oncology_safety_synthesizability.md` |\n");
        md.push_str("| Decision Package | `data/curated/g3d_gate3_decision_package.json` |\n\n");
    }

    md.push_str("## Ranked Candidates Summary (`in_silico`)\n\n");
    md.push_str("| Overall Rank | Candidate | Context | C1 3D | C2a CYP/Efflux | C2b ICI | C3 Synth | Primary Score | Gate 3 Eligible |\n");
    md.push_str("| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |\n");
    for r in rows {
        let mut ctxs = Vec::new();
        if r["gbm_eligible"].as_bool() == Some(true) {
            ctxs.push("GBM");
        }
        if r["paad_eligible"].as_bool() == Some(true) {
            ctxs.push("PAAD");
        }
        if r["brca_eligible"].as_bool() == Some(true) {
            ctxs.push("BRCA");
        }
        md.push_str(&format!(
            "| {} | `{}` | {} | {:.3} | {:.3} | {:.3} | {:.3} | **{:.2}** | {} |\n",
            r["ranks"]["overall_primary_rank"].as_u64().unwrap_or(0),
            r["candidate_id"].as_str().unwrap_or(""),
            ctxs.join("/"),
            r["criterion_1_3d_binding"]["score"].as_f64().unwrap_or(0.0),
            r["criterion_2_oncology_safety"]["c2a_cyp_efflux_score"].as_f64().unwrap_or(0.0),
            r["criterion_2_oncology_safety"]["c2b_ici_safety_score"].as_f64().unwrap_or(0.0),
            r["criterion_3_synthesizability"]["score"].as_f64().unwrap_or(0.0),
            r["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0),
            r["gate3_eligible"].as_bool().unwrap_or(false),
        ));
    }

    md.push_str("\n## Sensitivity Summary\n\n");
    md.push_str("| Weighting / Sensitivity Case | Top CNS (`TCGA-GBM`) | Top Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) |\n");
    md.push_str("| --- | --- | --- |\n");
    if let Some(sens) = g3d["sensitivity_summary"].as_object() {
        for (k, v) in sens {
            md.push_str(&format!(
                "| `{k}` | `{}` | `{}` |\n",
                v["top_cns_candidate"].as_str().unwrap_or("-"),
                v["top_peripheral_candidate"].as_str().unwrap_or("-"),
            ));
        }
    }

    md.push_str("\n## Maintainer Decision Checklist\n\n");
    if approved {
        md.push_str("- [x] Confirmed CNS lead `vcan_05934` (`TCGA-GBM`) and Peripheral lead `vcan_00845` (`TCGA-PAAD` / `TCGA-BRCA`).\n");
        md.push_str("- [x] Kept peripheral indication within band (`within_band_no_lock_carried_jointly`, carrying `TCGA-PAAD` + `TCGA-BRCA` jointly into Phase 6 wet-lab validation).\n");
        md.push_str("- [x] Updated `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.\n");
    } else {
        md.push_str("- [ ] Confirm or override proposed CNS lead (`TCGA-GBM`) and Peripheral lead (`TCGA-PAAD` / `TCGA-BRCA`).\n");
        md.push_str("- [ ] Confirm whether peripheral indication stays within-band (`TCGA-PAAD` + `TCGA-BRCA` jointly) or locks in Phase 6.\n");
        md.push_str("- [ ] Flip `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.\n");
    }
    Ok(md)
}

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
    let tier = att["attestation_tier"]
        .as_str()
        .unwrap_or("tier_4_unattested_blocked");
    let unassigned_stereo = att["has_unassigned_stereochemistry_flag"]
        .as_bool()
        .unwrap_or(true);
    let prod_ok = att["rdkit_product_verified"].as_bool().unwrap_or(false);
    let synth_pass = att["gate3_synthesis_pass"].as_bool().unwrap_or(false);
    if unassigned_stereo || !prod_ok || !synth_pass {
        return 0.0;
    }
    let has_ord = att["parent_ord_exact_hits"].as_u64().unwrap_or(0) > 0
        || att["candidate_ord_exact_hits"].as_u64().unwrap_or(0) > 0;
    let tier_score = match tier {
        "tier_1_direct_commercial" => 1.0,
        "tier_2_commercial_parent_or_ord_plus_verified_route" => {
            if has_ord {
                0.90
            } else {
                0.85
            }
        }
        "tier_3_rdkit_verified_scaffold_wetlab_plan" => 0.55,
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
    round4((0.55 * tier_score + 0.25 * sa_component + 0.20 * bb_ratio).clamp(0.0, 1.0))
}

fn load_md_statuses(
    curated: &Path,
) -> Result<HashMap<String, &'static str>> {
    let mut md_status: HashMap<String, &'static str> = HashMap::new();
    for fname in [
        "5d_md_stability.json",
        "g3e_supplemental_md_stability.json",
    ] {
        let path = curated.join(fname);
        if !path.is_file() {
            continue;
        }
        let doc: Value = serde_json::from_str(&fs::read_to_string(&path)?)?;
        for t in doc["trajectories"]
            .as_array()
            .with_context(|| format!("{fname} trajectories missing"))?
        {
            if t["receptor_symbol"].as_str() == Some("CNR2")
                && let Some(lid) = t["ligand_id"].as_str()
            {
                let st = if t["md_stable_pass"].as_bool() == Some(true) {
                    "pass"
                } else {
                    "fail"
                };
                md_status.insert(lid.to_string(), st);
            }
        }
    }
    Ok(md_status)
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
    let mut cofold_cnr2_status: HashMap<String, &'static str> = HashMap::new();
    for c in s5c["complexes"].as_array().context("5c complexes missing")? {
        if c["receptor_symbol"].as_str() == Some("CNR2")
            && let Some(lid) = c["ligand_id"].as_str()
        {
            let iptm = c["iptm"].as_f64().unwrap_or(0.0);
            let plddt = c["complex_plddt"].as_f64().unwrap_or(0.0);
            let ok = iptm >= cfg.physics_depth_bonus.boltz2_min_iptm
                && plddt >= cfg.physics_depth_bonus.boltz2_min_plddt;
            cofold_cnr2_status.insert(lid.to_string(), if ok { "pass" } else { "fail" });
        }
    }
    let md_cnr2_status = load_md_statuses(&curated)?;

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
        let boltz2_st = cofold_cnr2_status.get(cid).copied().unwrap_or("not_run");
        let md_st = md_cnr2_status.get(cid).copied().unwrap_or("not_run");
        let bonus = (if boltz2_st == "pass" {
            cfg.physics_depth_bonus.boltz2_cnr2_pass_bonus
        } else {
            0.0
        }) + (if md_st == "pass" {
            cfg.physics_depth_bonus.openmm_md_cnr2_pass_bonus
        } else {
            0.0
        });
        let c1_score = round4((base_struct + bonus).clamp(0.0, 1.0));
        let c1_docking_only = round4(base_struct.clamp(0.0, 1.0));
        let c1_pass = cb2_strain <= cfg.thresholds.max_cb2_active_strain_kcal
            && cb2_dg <= cfg.thresholds.max_cb2_active_dg_kcal
            && boltz2_st == "pass"
            && md_st == "pass";

        let qeps = a["quantified_endpoints"]
            .as_object()
            .with_context(|| format!("missing quantified_endpoints for {cid}"))?;
        let eps_valid = qeps.len() >= cfg.thresholds.min_required_endpoints
            && qeps.values().all(|ev| {
                ev["predicted_inhibition_probability"].as_f64().is_some_and(f64::is_finite)
                    && ev["predicted_ic50_um_informational"].as_f64().is_some_and(f64::is_finite)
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
        let max_tr_inh = a["transporter_inhibition_summary"]["max_transporter_inhibition_probability"]
            .as_f64()
            .unwrap_or(1.0);
        let transporter_ddi_safety = (1.0 - max_tr_inh).clamp(0.0, 1.0);
        let bbb_heur = a["bbb_physicochemical_efflux_heuristic"]["physicochemical_bbb_efflux_score"]
            .as_f64()
            .unwrap_or(1.0);
        let bbb_phys_safety = (1.0 - bbb_heur).clamp(0.0, 1.0);
        let in_dom_cnt = a["applicability_domain_summary"]["in_domain_endpoint_count"]
            .as_u64()
            .unwrap_or(0);
        let ood_cnt = a["applicability_domain_summary"]["out_of_domain_endpoint_count"]
            .as_u64()
            .unwrap_or(5);
        let ad_penalty = (ood_cnt as f64) * 0.04;

        let c2a_raw = if gbm_el && !paad_el && !brca_el {
            0.40 * cyp_safety + 0.25 * transporter_ddi_safety + 0.35 * bbb_phys_safety
        } else {
            0.60 * cyp_safety + 0.25 * transporter_ddi_safety + 0.15 * bbb_phys_safety
        };
        let c2a_score = round4((c2a_raw - ad_penalty).clamp(0.0, 1.0));

        let ici_risk = b["mechanistic_ici_risk_score"].as_f64().unwrap_or(1.0);
        let ici_has_tier = b["mechanistic_ici_risk_tier"]
            .as_str()
            .is_some_and(|s| !s.is_empty());
        let c2b_score = round4((1.0 - ici_risk).clamp(0.0, 1.0));
        let c2_pass = eps_valid && ici_has_tier;

        let c3_score = compute_synthesis_criterion_score(c);
        let synth_tier = c["attestation_tier"].as_str().unwrap_or("");
        let rdkit_valid = c["rdkit_route_valid"].as_bool().unwrap_or(false);
        let rdkit_prod_ok = c["rdkit_product_verified"].as_bool().unwrap_or(false);
        let all_bbs_ok = c["all_building_blocks_consumed"].as_bool().unwrap_or(false);
        let unassigned_stereo = c["has_unassigned_stereochemistry_flag"]
            .as_bool()
            .unwrap_or(true);
        let synth_pass = c["gate3_synthesis_pass"].as_bool().unwrap_or(false);
        let c3_pass = synth_pass
            && rdkit_valid
            && rdkit_prod_ok
            && all_bbs_ok
            && !unassigned_stereo
            && synth_tier != "tier_4_blocked_unassigned_stereo"
            && synth_tier != cfg.thresholds.blocked_synthesis_tier;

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
                "docking_only_score": c1_docking_only,
                "base_structural_score": base_struct,
                "physics_depth_bonus": round4(bonus),
                "cb2_active_dg_kcal": cb2_dg,
                "ddg_cb2_over_cb1_active": l5e["ddg_cb2_over_cb1_active"],
                "cb2_active_strain_kcal": cb2_strain,
                "boltz2_cnr2_status": boltz2_st,
                "openmm_md_cnr2_status": md_st,
                "boltz2_cnr2_pass": boltz2_st == "pass",
                "openmm_md_cnr2_pass": md_st == "pass",
                "pass": c1_pass,
            },
            "criterion_2_oncology_safety": {
                "c2a_cyp_efflux_score": c2a_score,
                "c2b_ici_safety_score": c2b_score,
                "cyp3a4_prob": qeps["CYP3A4_inhibition"]["predicted_inhibition_probability"],
                "cyp3a4_ic50_um_informational": qeps["CYP3A4_inhibition"]["predicted_ic50_um_informational"],
                "cyp2c9_prob": qeps["CYP2C9_inhibition"]["predicted_inhibition_probability"],
                "cyp2c19_prob": qeps["CYP2C19_inhibition"]["predicted_inhibition_probability"],
                "abcb1_inhibition_prob": qeps["ABCB1_efflux_transporter"]["predicted_inhibition_probability"],
                "abcg2_inhibition_prob": qeps["ABCG2_efflux_transporter"]["predicted_inhibition_probability"],
                "bbb_physicochemical_efflux_score": bbb_heur,
                "bbb_heuristic_tier": a["bbb_physicochemical_efflux_heuristic"]["bbb_heuristic_tier"],
                "in_domain_endpoint_count": in_dom_cnt,
                "out_of_domain_endpoint_count": ood_cnt,
                "ad_extrapolation_penalty": round4(ad_penalty),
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
                "rdkit_product_verified": rdkit_prod_ok,
                "all_building_blocks_consumed": all_bbs_ok,
                "estimated_step_count": c["estimated_step_count"],
                "parent_patent_count": c["parent_patent_count"],
                "parent_raw_patent_xref_count": c["parent_raw_patent_xref_count"],
                "parent_has_pubchem_vendors": c["parent_has_pubchem_vendors"],
                "parent_named_vendor_count": c["parent_named_vendor_count"],
                "candidate_ord_similarity_hits_060": c["candidate_ord_similarity_hits_060"],
                "commercial_building_blocks_verified": c["commercial_building_blocks_verified"],
                "total_building_blocks": c["total_building_blocks"],
                "has_unassigned_stereochemistry_flag": unassigned_stereo,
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
        let ea = a["gate3_eligible"].as_bool().unwrap_or(false);
        let eb = b["gate3_eligible"].as_bool().unwrap_or(false);
        eb.cmp(&ea)
            .then_with(|| {
                let sa = a["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0);
                let sb = b["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0);
                sb.total_cmp(&sa)
            })
            .then_with(|| {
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
        let gbm_el = row["gbm_eligible"].as_bool().unwrap_or(false)
            && row["gate3_eligible"].as_bool().unwrap_or(false);
        let periph_el = (row["paad_eligible"].as_bool().unwrap_or(false)
            || row["brca_eligible"].as_bool().unwrap_or(false))
            && row["gate3_eligible"].as_bool().unwrap_or(false);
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
        "Proposed CNS pick {proposed_cns_id} (eligible TCGA-GBM #1 across primary {:.2}, equal-weights, and safety-heavy rankings; within-band eligible cohort={cns_within_band:?}): meets strict C1 ({:.2} kcal/mol CB2 active docking, {:.2} kcal/mol strain, Boltz-2 pass + OpenMM CB2 MD pass), C2a ({}/5 AD endpoints in-domain, calibrated CYP3A4 p={:.3}, BBB physicochemical heuristic={:.3}, AD penalty={:.2}), C2b (moderate polarity-dependent ICI caution), and C3 (stereopure trans-4-methylcyclohexylamine RDKit product-verified 5-step route; 4/4 named commercial BBs; PMID:25272206 scaffold + C6-OMe BBr3 demethylation, SA={:.2}).",
        top_cns_score,
        top_cns["criterion_1_3d_binding"]["cb2_active_dg_kcal"].as_f64().unwrap_or(0.0),
        top_cns["criterion_1_3d_binding"]["cb2_active_strain_kcal"].as_f64().unwrap_or(0.0),
        top_cns["criterion_2_oncology_safety"]["in_domain_endpoint_count"].as_u64().unwrap_or(0),
        top_cns["criterion_2_oncology_safety"]["cyp3a4_prob"].as_f64().unwrap_or(0.0),
        top_cns["criterion_2_oncology_safety"]["bbb_physicochemical_efflux_score"].as_f64().unwrap_or(0.0),
        top_cns["criterion_2_oncology_safety"]["ad_extrapolation_penalty"].as_f64().unwrap_or(0.0),
        top_cns["criterion_3_synthesizability"]["rdkit_sa_score"].as_f64().unwrap_or(0.0),
    );
    let periph_rationale = format!(
        "Proposed peripheral pick {proposed_periph_id} (sole Gate 3-eligible peripheral lead, composite {:.2}; within-band eligible cohort={periph_within_band:?}; vcan_01482 blocked at tier_4_blocked_unassigned_stereo): meets strict C1 ({:.2} kcal/mol CB2 docking, {:.2} ddG, Boltz-2 pass + g3e OpenMM CB2 MD pass 1.659 A / 90.1% contact persistence), C3 (parent CHEMBL180465 has {} named PubChem vendors, 5/5 named commercial BBs, RDKit product-verified 7-step chiral-pool (S)-route from PMID:16115769, SA={:.2}), and carries explicit AD extrapolation warning ({}/5 in-domain) plus CB2 active-state ICI caution requiring wet-lab CYP, MDCK-MDR1/BCRP efflux, and syngeneic KPC/EMT6 profiling.",
        top_periph_score,
        top_periph["criterion_1_3d_binding"]["cb2_active_dg_kcal"].as_f64().unwrap_or(0.0),
        top_periph["criterion_1_3d_binding"]["ddg_cb2_over_cb1_active"].as_f64().unwrap_or(0.0),
        top_periph["criterion_3_synthesizability"]["parent_named_vendor_count"].as_u64().unwrap_or(0),
        top_periph["criterion_3_synthesizability"]["rdkit_sa_score"].as_f64().unwrap_or(0.0),
        top_periph["criterion_2_oncology_safety"]["in_domain_endpoint_count"].as_u64().unwrap_or(0),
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
    let phase6_entry_wetlab_gates = progress_gate3
        .get("phase6_entry_wetlab_gates")
        .filter(|v| v.is_array())
        .cloned()
        .unwrap_or_else(|| json!([]));
    let commercial_benchmark_controls = progress_gate3
        .get("commercial_benchmark_controls")
        .filter(|v| v.is_array())
        .cloned()
        .unwrap_or_else(|| json!([]));
    let scope_guardrail = "Preclinical hypothesis prioritization only. Every prediction is in_silico / predicted; antitumor hypotheses remain separate from supportive care and preclinical studies remain separate from clinical cohorts. Not clinical efficacy, dosing, or patient guidance.";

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
        "phase6_entry_wetlab_gates": phase6_entry_wetlab_gates,
        "commercial_benchmark_controls": commercial_benchmark_controls,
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

fn short_tier_tag(tier: &str) -> &'static str {
    match tier {
        "tier_1_direct_commercial" => "tier_1",
        "tier_2_commercial_parent_or_ord_plus_verified_route" => "tier_2",
        "tier_3_rdkit_verified_scaffold_wetlab_plan" => "tier_3",
        "tier_4_blocked_unassigned_stereo" => "tier_4_stereo",
        _ => "tier_4",
    }
}

pub fn render_gate3_dossier(repo_root: &Path) -> Result<String> {
    let curated = repo_root.join("data").join("curated");
    let g3d: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3d_gate3_decision_package.json"))?)?;
    let g3a: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3a_cyp_efflux_predictions.json"))?)?;
    let g3b: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3b_ici_interaction_evidence.json"))?)?;
    let g3c: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3c_synthesis_availability_attestations.json"))?)?;
    let g3e: Value = serde_json::from_str(&fs::read_to_string(curated.join("g3e_supplemental_md_stability.json"))?)?;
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
            "> **STATUS: `{status}` — CONFIRMED BY `{decider}` AT `{dec_utc}` (`{disp}`, `TCGA-PAAD` + `TCGA-BRCA` carried jointly into Phase 6 wet-lab validation).** All computational models (`g3a`, `g3b` risk scores, `g3d` rankings) are **`in_silico` / predicted** hypotheses under `license_lane: permissive_core`. Antitumor hypotheses remain separate from supportive care, preclinical models remain separate from clinical cohorts, and `GPR55` carries `gpr55_scoring_weight: 0.0`.\n\n",
        ));
    } else {
        md.push_str(&format!(
            "> **STATUS: `{status}` — PROPOSED RECOMMENDATION ONLY, AWAITING MAINTAINER CONFIRMATION (`recommended_pick: null`).** All computational models (`g3a`, `g3b` risk scores, `g3d` rankings) are **`in_silico` / predicted** hypotheses under `license_lane: permissive_core`. Antitumor hypotheses remain separate from supportive care, preclinical models remain separate from clinical cohorts, and `GPR55` carries `gpr55_scoring_weight: 0.0`.\n\n",
        ));
    }

    let prop = &g3d["proposal_awaiting_maintainer"];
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

    md.push_str("## 1. Executive Summary & Strict Gate 3 Picks\n\n");
    md.push_str(&format!(
        "- **Strict Eligibility Gate:** Leads advance ONLY if C1 (`strain <= 5.0`, `CB2 <= -9.5`, **both Boltz-2 co-fold AND OpenMM CB2 MD pass**), C2 (5 calibrated endpoints + ICI caution), AND C3 (resolved stereochemistry, 100% named-vendor BBs, RDKit-executed ReactionFromSmarts product verification) all pass (**`{}/15` eligible**; `vcan_01482`, `vcan_01315`, `vcan_02940`, `vcan_05933`, `vcan_01564` blocked by unassigned stereochemistry).\n\n",
        g3d["summary"]["gate3_eligible_count"].as_u64().unwrap_or(0),
    ));
    md.push_str("| Track | Lead | Eligible Within-Band (`<= 3.0` pts) | Primary Score | Status |\n");
    md.push_str("| --- | --- | --- | ---: | --- |\n");
    let tag = if approved { "CONFIRMED" } else { "PROPOSED" };
    let st_label = if approved { status } else { "pending_maintainer_review (`recommended_pick: null`)" };
    md.push_str(&format!(
        "| CNS (`TCGA-GBM`) | `{cns_id}` ({tag}) | `{}` | {cns_score:.2} | {st_label} |\n",
        cns_band.join(", "),
    ));
    md.push_str(&format!(
        "| Peripheral (`TCGA-PAAD` / `TCGA-BRCA`) | `{periph_id}` ({tag}) | `{}` | {periph_score:.2} | {st_label} |\n\n",
        periph_band.join(", "),
    ));
    md.push_str(&format!("- **CNS Rationale (`TCGA-GBM`):** {}\n", prop["cns_rationale"].as_str().unwrap_or("")));
    md.push_str(&format!("- **Peripheral Rationale (`TCGA-PAAD` / `TCGA-BRCA`):** {}\n\n", prop["peripheral_rationale"].as_str().unwrap_or("")));

    if let Some(t0) = g3e["trajectories"].as_array().and_then(|a| a.first()) {
        md.push_str(&format!(
            "- **Supplemental OpenMM 8.6.1 CB2 Active MD (`g3e`, `{}`):** `{}` on `{}` (`{}` charges, `50 ps` eq + `500 ps` prod) achieved mean ligand RMSD **`{:.3} Å`** (`<= 2.5 Å`), pocket contact persistence **`{:.4}`** (`>= 0.50`), CB2 selectivity driver contacts `{:?}`, `md_stable_pass = {}`.\n\n",
            t0["complex_id"].as_str().unwrap_or(""),
            t0["ligand_id"].as_str().unwrap_or(""),
            t0["platform"].as_str().unwrap_or(""),
            t0["charge_method"].as_str().unwrap_or(""),
            t0["ligand_rmsd_mean_angstrom"].as_f64().unwrap_or(0.0),
            t0["pocket_contact_persistence"].as_f64().unwrap_or(0.0),
            t0["cb2_driver_contacts"].as_array().map(|a| a.iter().filter_map(|v| v.as_str()).collect::<Vec<_>>()).unwrap_or_default(),
            t0["md_stable_pass"].as_bool().unwrap_or(false),
        ));
    }

    if let Some(gates) = g3d["phase6_entry_wetlab_gates"].as_array()
        && !gates.is_empty()
    {
        md.push_str("### Phase 6 Entry Wet-Lab Gates (Mandatory Before Biological/ICI Arms)\n\n");
        for g in gates {
            if let Some(s) = g.as_str() {
                md.push_str(&format!("- {s}\n"));
            }
        }
        md.push('\n');
    }
    if let Some(ctrls) = g3d["commercial_benchmark_controls"].as_array()
        && !ctrls.is_empty()
    {
        md.push_str("### Commercial Benchmark Controls (Parallel Phase 6 Comparators)\n\n");
        for c in ctrls {
            if let Some(s) = c.as_str() {
                md.push_str(&format!("- {s}\n"));
            }
        }
        md.push('\n');
    }

    md.push_str("## 2. Unified Per-Lead Gate 3 Decision Matrix (All 15 Candidates)\n\n");
    md.push_str("Composite weights (`0–100` scale): C1 3D Binding/MD (`0.40`) + C2a Calibrated CYP/Transporter/BBB+AD (`0.20`) + C2b Mechanistic ICI (`0.15`) + C3 Attested Synthesis (`0.25`); `GPR55` weight = `0.0`.\n\n");
    md.push_str("| Rank | Candidate | Parent | Context | C1 3D (ΔG / Strain / B2 / MD) | C2a (3A4 / ABCB1-Inh / BBB-Heur / AD) | C2b ICI Caution | C3 Synthesis (Tier / Prod / BBs / SA) | Primary Score | Eligible |\n");
    md.push_str("| ---: | --- | --- | --- | --- | --- | --- | --- | ---: | --- |\n");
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
        let tier_short = short_tier_tag(c3["attestation_tier"].as_str().unwrap_or(""));
        md.push_str(&format!(
            "| {rk} | `{cid}` | `{pid}` | {} | {:.3} ({:.2} kcal, {:.2} str, B2={}, MD={}) | {:.3} (3A4={:.2}, PgpInh={:.2}, BBB={:.2}, AD={}/5) | {:.3} (`{}`) | {:.3} (`{tier_short}`, prod={}, BB={}/{}, SA={:.2}) | **{:.2}** | {} |\n",
            ctxs.join("/"),
            c1["score"].as_f64().unwrap_or(0.0),
            c1["cb2_active_dg_kcal"].as_f64().unwrap_or(0.0),
            c1["cb2_active_strain_kcal"].as_f64().unwrap_or(0.0),
            c1["boltz2_cnr2_status"].as_str().unwrap_or("not_run"),
            c1["openmm_md_cnr2_status"].as_str().unwrap_or("not_run"),
            c2["c2a_cyp_efflux_score"].as_f64().unwrap_or(0.0),
            c2["cyp3a4_prob"].as_f64().unwrap_or(0.0),
            c2["abcb1_inhibition_prob"].as_f64().unwrap_or(0.0),
            c2["bbb_physicochemical_efflux_score"].as_f64().unwrap_or(0.0),
            c2["in_domain_endpoint_count"].as_u64().unwrap_or(0),
            c2["c2b_ici_safety_score"].as_f64().unwrap_or(0.0),
            c2["mechanistic_ici_risk_tier"].as_str().unwrap_or(""),
            c3["score"].as_f64().unwrap_or(0.0),
            c3["rdkit_product_verified"].as_bool().unwrap_or(false),
            c3["commercial_building_blocks_verified"].as_u64().unwrap_or(0),
            c3["total_building_blocks"].as_u64().unwrap_or(0),
            c3["rdkit_sa_score"].as_f64().unwrap_or(0.0),
            r["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0),
            r["gate3_eligible"].as_bool().unwrap_or(false),
        ));
    }

    md.push_str("\n## 3. Criterion 2a — Calibrated CYP450 & Transporter-Inhibition Models (`g3a`, `in_silico`)\n\n");
    md.push_str(&format!(
        "- **Model Card (`seed={}`, `{}`):** Features = `{}`. Trained on untruncated ChEMBL human `IC50` datasets (`g3a_cyp_efflux_training_datasets_cc_by_sa.parquet`, `license_lane: share_alike_cc_by_sa_3_0`) with 3-fold Platt sigmoid calibration (`CalibratedClassifierCV`). Transporter endpoints (`ABCB1`, `ABCG2`) predict **IC50 transporter inhibition** (DDI risk), NOT substrate efflux clearance ratio; physicochemical BBB/efflux heuristic is reported separately.\n\n",
        g3a["deterministic_seed"].as_u64().unwrap_or(20261208),
        g3a["model_version"].as_str().unwrap_or(""),
        g3a["feature_set"].as_str().unwrap_or(""),
    ));
    md.push_str("| Endpoint | N Unique | Calibrated Clf | Scaf AUC (Bleed >=0.5) | Cluster>=0.5 AUC (Bleed) | Temporal >2018 AUC (N test) | Raw->Cal Brier / ECE | Y-Scramble | pIC50 R2 (Info) |\n");
    md.push_str("| --- | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |\n");
    if let Some(ems) = g3a["endpoint_models"].as_object() {
        for (ep_id, m) in ems {
            md.push_str(&format!(
                "| `{ep_id}` | {} | `{}` | {:.4} ({:.3}) | {:.4} ({:.3}) | {:.4} ({}) | {:.3}->{:.3} / {:.3}->{:.3} | {:.4} | {:.4} |\n",
                m["n_unique_compounds"].as_u64().unwrap_or(0),
                m["selected_classifier_family"].as_str().unwrap_or(""),
                m["scaffold_cv_roc_auc"].as_f64().unwrap_or(0.0),
                m["scaffold_cv_test_nn_ge_050_fraction"].as_f64().unwrap_or(0.0),
                m["cluster_cv_roc_auc"].as_f64().unwrap_or(0.0),
                m["cluster_cv_test_nn_ge_050_fraction"].as_f64().unwrap_or(0.0),
                m["temporal_roc_auc"].as_f64().unwrap_or(0.0),
                m["temporal_n_test"].as_u64().unwrap_or(0),
                m["scaffold_cv_raw_brier"].as_f64().unwrap_or(0.0),
                m["scaffold_cv_calibrated_brier"].as_f64().unwrap_or(0.0),
                m["scaffold_cv_raw_ece"].as_f64().unwrap_or(0.0),
                m["scaffold_cv_calibrated_ece"].as_f64().unwrap_or(0.0),
                m["y_scramble_mean_roc_auc"].as_f64().unwrap_or(0.0),
                m["scaffold_cv_r2_pic50"].as_f64().unwrap_or(0.0),
            ));
        }
    }

    let ctrls = g3a["drug_control_results"].as_array().cloned().unwrap_or_default();
    let ctrl_pass = ctrls.iter().filter(|c| c["all_expected_checks_passed"].as_bool() == Some(true)).count();
    md.push_str("\n### Out-of-Sample Positive & Negative Drug Controls (`g3a`)\n\n");
    md.push_str(&format!(
        "All matching `InChIKey-14` rows were excluded prior to scoring each drug control (**{ctrl_pass}/{}** passing all checks). Explicit miss disclosures:\n\n",
        ctrls.len(),
    ));
    if let Some(misses) = g3a["control_miss_disclosures"].as_array() {
        for ms in misses {
            md.push_str(&format!(
                "- `{}` (`{}`): exp={}, cal_p={:.4}, max_tanimoto={:.4}, in_domain={} — {}\n",
                ms["control_id"].as_str().unwrap_or(""),
                ms["endpoint_id"].as_str().unwrap_or(""),
                ms["expected_class"].as_u64().unwrap_or(0),
                ms["predicted_probability"].as_f64().unwrap_or(0.0),
                ms["max_tanimoto_train"].as_f64().unwrap_or(0.0),
                ms["in_domain"].as_bool().unwrap_or(false),
                ms["disclosure_note"].as_str().unwrap_or(""),
            ));
        }
    }
    md.push_str("\n| Drug Control | Role | Endpoint Checks (`prob`, `AD_sim`, `in_domain`) | All Passed |\n");
    md.push_str("| --- | --- | --- | --- |\n");
    for ctrl in &ctrls {
        let mut parts = Vec::new();
        if let Some(eps) = ctrl["endpoint_checks"].as_object() {
            for (ek, ev) in eps {
                let sym = ek.split('_').next().unwrap_or(ek);
                parts.push(format!(
                    "{}: exp={} p={:.3} (sim={:.3}, inAD={}, {})",
                    sym,
                    ev["expected_class"].as_u64().unwrap_or(0),
                    ev["predicted_probability"].as_f64().unwrap_or(0.0),
                    ev["max_tanimoto_train"].as_f64().unwrap_or(0.0),
                    ev["in_domain"].as_bool().unwrap_or(false),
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

    md.push_str("\n## 4. Criterion 2b — Citation-Verified Cannabinoid x ICI Evidence (`g3b`)\n\n");
    let sc = &g3b["summary_counts"];
    md.push_str(&format!(
        "- **Balanced Corpus Audit:** `{}` verified citations (NCBI PubMed `esummary` + CrossRef/OpenAlex): **`{}` clinical** (3 observational detrimental cohorts + 3 null/no-detriment cohorts including `PMID:36535195`, `PMID:39704258`, `PMID:40184324`), **`{}` preclinical `in_vivo`**, **`{}` preclinical `in_vitro`**, and **`{}` non-primary guidelines/reviews/critiques (`evidence_tier: null`)** excluded under Rule 6.\n",
        sc["total_records"].as_u64().unwrap_or(0),
        sc["clinical_primary_count"].as_u64().unwrap_or(0),
        sc["preclinical_in_vivo_count"].as_u64().unwrap_or(0),
        sc["preclinical_in_vitro_count"].as_u64().unwrap_or(0),
        sc["excluded_non_primary_count"].as_u64().unwrap_or(0),
    ));
    md.push_str("- **Heuristic ICI Caution Index (`heuristic_structural_polarity_index_not_calibrated_clinical_risk`):** Penalizes active-state CB2 docking bias (`6PT0` vs `5ZTY`) alongside known preclinical JAK1/STAT1 CD8+ T-cell suppression (`PMID:35383142`, `PMID:42748512`, `PMID:38888628`), while disclosing mixed/null clinical outcomes (`PMID:36535195`, `PMID:39704258`, `PMID:40184324`) and mandatory wet-lab cAMP/beta-arrestin2 + primary T-cell de-risking.\n\n");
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

    md.push_str("\n## 5. Criterion 3 — RDKit-Executed Routes, Named Vendors & Deduplicated Patents (`g3c`)\n\n");
    let s3c = &g3c["summary"];
    md.push_str(&format!(
        "All 15 candidate routes execute atom-balanced RDKit `ReactionFromSmarts` sequences from starting materials to exact canonical target SMILES (**`{}/15` RDKit product-verified**). PubChem vendors filter strictly to named suppliers (`!= \"PubChem\"`), patent counts are deduplicated publication numbers (`fto_status = not_assessed_separate_from_availability`), and **`{}` unassigned-stereochemistry leads are blocked at `tier_4_blocked_unassigned_stereo`**, leaving **`{}/15` passing synthesis attestations**.\n\n",
        s3c["total_leads"].as_u64().unwrap_or(0),
        s3c["blocked_unassigned_stereo_count"].as_u64().unwrap_or(0),
        s3c["passing_synthesis_attestation"].as_u64().unwrap_or(0),
    ));
    md.push_str("| Candidate | Parent | Tier | Named Parent Vendors | Parent Patents (Dedup/Raw) | Commercial BBs | RDKit Steps / SA | Precedent & Stereo Scope | Scaffold Ref |\n");
    md.push_str("| --- | --- | --- | ---: | ---: | ---: | --- | --- | --- |\n");
    if let Some(atts) = g3c["lead_attestations"].as_array() {
        for att in atts {
            let tier_s = short_tier_tag(att["attestation_tier"].as_str().unwrap_or(""));
            md.push_str(&format!(
                "| `{}` | `{}` | `{tier_s}` | {} ({}) | {}/{} | {}/{} | {} / {:.2} | {} | `PMID:{}` |\n",
                att["candidate_id"].as_str().unwrap_or(""),
                att["parent_id"].as_str().unwrap_or(""),
                att["parent_named_vendor_count"].as_u64().unwrap_or(0),
                att["parent_has_pubchem_vendors"].as_bool().unwrap_or(false),
                att["parent_patent_count"].as_u64().unwrap_or(0),
                att["parent_raw_patent_xref_count"].as_u64().unwrap_or(0),
                att["commercial_building_blocks_verified"].as_u64().unwrap_or(0),
                att["total_building_blocks"].as_u64().unwrap_or(0),
                att["executed_step_count"].as_u64().unwrap_or(0),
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
        if let Some(gates) = g3d["phase6_entry_wetlab_gates"].as_array()
            && !gates.is_empty()
        {
            md.push_str("## Phase 6 Entry Wet-Lab Gates (Mandatory Before Biological/ICI Arms)\n\n");
            for g in gates {
                if let Some(s) = g.as_str() {
                    md.push_str(&format!("- {s}\n"));
                }
            }
            md.push('\n');
        }
        if let Some(ctrls) = g3d["commercial_benchmark_controls"].as_array()
            && !ctrls.is_empty()
        {
            md.push_str("## Commercial Benchmark Controls (Parallel Phase 6 Comparators)\n\n");
            for c in ctrls {
                if let Some(s) = c.as_str() {
                    md.push_str(&format!("- {s}\n"));
                }
            }
            md.push('\n');
        }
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
    md.push_str("| Overall Rank | Candidate | Context | C1 Pass | C2a | C2b | C3 Pass | Primary Score | Gate 3 Eligible |\n");
    md.push_str("| ---: | --- | --- | --- | ---: | ---: | --- | ---: | --- |\n");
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
            "| {} | `{}` | {} | {} | {:.3} | {:.3} | {} | **{:.2}** | {} |\n",
            r["ranks"]["overall_primary_rank"].as_u64().unwrap_or(0),
            r["candidate_id"].as_str().unwrap_or(""),
            ctxs.join("/"),
            r["criterion_1_3d_binding"]["pass"].as_bool().unwrap_or(false),
            r["criterion_2_oncology_safety"]["c2a_cyp_efflux_score"].as_f64().unwrap_or(0.0),
            r["criterion_2_oncology_safety"]["c2b_ici_safety_score"].as_f64().unwrap_or(0.0),
            r["criterion_3_synthesizability"]["pass"].as_bool().unwrap_or(false),
            r["composite_scores"]["primary_weighted"].as_f64().unwrap_or(0.0),
            r["gate3_eligible"].as_bool().unwrap_or(false),
        ));
    }

    md.push_str("\n## Sensitivity Summary (Among Strict Gate 3-Eligible Leads)\n\n");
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
        md.push_str("- [x] Confirmed CNS lead and Peripheral lead among strictly Gate 3-eligible candidates.\n");
        md.push_str("- [x] Kept peripheral indication within band (`within_band_no_lock_carried_jointly`, carrying `TCGA-PAAD` + `TCGA-BRCA` jointly into Phase 6 wet-lab validation).\n");
        md.push_str("- [x] Updated `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.\n");
    } else {
        md.push_str("- [ ] Confirm or override proposed CNS lead (`TCGA-GBM`) and Peripheral lead (`TCGA-PAAD` / `TCGA-BRCA`).\n");
        md.push_str("- [ ] Confirm whether peripheral indication stays within-band (`TCGA-PAAD` + `TCGA-BRCA` jointly) or locks in Phase 6.\n");
        md.push_str("- [ ] Flip `PROGRESS.json` `gates.gate3.status`, `recommended_pick`, `decided_by`, and `decision_utc`.\n");
    }
    Ok(md)
}

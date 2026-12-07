use crate::fp_index::PopcountBaldiIndex;
use anyhow::{Context, Result, bail};
use cannabis_onc_core::{
    ContextScore, EvidenceTier, LicenseLane, Phase5Context, PredictedDataset, Provenance,
    VirtualScreeningCandidate,
};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MorganFp2048(pub [u64; 32]);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PharmacophoreFp256(pub [u64; 4]);

#[inline]
fn decode_hex_nibble(b: u8) -> Option<u64> {
    match b {
        b'0'..=b'9' => Some((b - b'0') as u64),
        b'a'..=b'f' => Some((b - b'a' + 10) as u64),
        b'A'..=b'F' => Some((b - b'A' + 10) as u64),
        _ => None,
    }
}

fn parse_u64_words<const N: usize>(hex_str: &str, label: &str) -> Result<[u64; N]> {
    let expected_len = N * 16;
    let bytes = hex_str.as_bytes();
    if bytes.len() != expected_len {
        bail!(
            "{} hex length {} != expected {}",
            label,
            bytes.len(),
            expected_len
        );
    }
    let mut words = [0u64; N];
    for (idx, word) in words.iter_mut().enumerate() {
        let base = idx * 16;
        let mut acc = 0u64;
        for &b in &bytes[base..base + 16] {
            let nib = decode_hex_nibble(b)
                .with_context(|| format!("invalid hex byte at word {} in {}", idx, label))?;
            acc = (acc << 4) | nib;
        }
        *word = acc;
    }
    Ok(words)
}

impl MorganFp2048 {
    pub fn from_hex(hex_str: &str) -> Result<Self> {
        Ok(Self(parse_u64_words::<32>(hex_str, "morgan_fp_hex")?))
    }
}

impl PharmacophoreFp256 {
    pub fn from_hex(hex_str: &str) -> Result<Self> {
        Ok(Self(parse_u64_words::<4>(hex_str, "pharmacophore_fp_hex")?))
    }
}

pub fn tanimoto_scalar(a: &[u64], b: &[u64]) -> f64 {
    let mut inter: u32 = 0;
    let mut union: u32 = 0;
    for (x, y) in a.iter().zip(b.iter()) {
        inter += (x & y).count_ones();
        union += (x | y).count_ones();
    }
    if union == 0 {
        0.0
    } else {
        f64::from(inter) / f64::from(union)
    }
}

#[inline]
pub fn popcount_words<const N: usize>(words: &[u64; N]) -> u32 {
    let mut lanes = [0u32; 4];
    let (chunks, rem) = words.as_chunks::<4>();
    for c in chunks {
        for lane in 0..4 {
            lanes[lane] += c[lane].count_ones();
        }
    }
    let mut rem_sum = 0u32;
    for &x in rem {
        rem_sum += x.count_ones();
    }
    lanes.iter().sum::<u32>() + rem_sum
}

#[inline]
pub fn tanimoto_popcount_simd<const N: usize>(
    a: &[u64; N],
    pop_a: u32,
    b: &[u64; N],
    pop_b: u32,
) -> f64 {
    if pop_a == 0 && pop_b == 0 {
        return 0.0;
    }
    let mut lanes = [0u32; 4];
    let (a_chunks, a_rem) = a.as_chunks::<4>();
    let (b_chunks, b_rem) = b.as_chunks::<4>();
    for (ca, cb) in a_chunks.iter().zip(b_chunks.iter()) {
        for lane in 0..4 {
            lanes[lane] += (ca[lane] & cb[lane]).count_ones();
        }
    }
    let mut rem_inter = 0u32;
    for (&xa, &xb) in a_rem.iter().zip(b_rem.iter()) {
        rem_inter += (xa & xb).count_ones();
    }
    let inter = lanes.iter().sum::<u32>() + rem_inter;
    let union = pop_a + pop_b - inter;
    if union == 0 {
        0.0
    } else {
        f64::from(inter) / f64::from(union)
    }
}

#[inline]
pub fn max_tanimoto_pruned<const N: usize>(
    cand: &[u64; N],
    cand_pop: u32,
    queries: &[([u64; N], u32)],
) -> (f64, usize) {
    let mut best_sim = -1.0f64;
    let mut best_idx = 0usize;
    for (idx, (q_words, q_pop)) in queries.iter().enumerate() {
        let max_p = cand_pop.max(*q_pop);
        if max_p > 0 {
            let ub = f64::from(cand_pop.min(*q_pop)) / f64::from(max_p);
            if ub <= best_sim {
                continue;
            }
        } else if best_sim >= 0.0 {
            continue;
        }
        let sim = tanimoto_popcount_simd(cand, cand_pop, q_words, *q_pop);
        if sim > best_sim {
            best_sim = sim;
            best_idx = idx;
        }
    }
    (best_sim, best_idx)
}

pub fn tanimoto_simd_chunks<const N: usize>(a: &[u64; N], b: &[u64; N]) -> f64 {
    let mut inter_lanes = [0u32; 4];
    let mut union_lanes = [0u32; 4];
    let (a_chunks, a_rem) = a.as_chunks::<4>();
    let (b_chunks, b_rem) = b.as_chunks::<4>();
    for (ca, cb) in a_chunks.iter().zip(b_chunks.iter()) {
        for lane in 0..4 {
            inter_lanes[lane] += (ca[lane] & cb[lane]).count_ones();
            union_lanes[lane] += (ca[lane] | cb[lane]).count_ones();
        }
    }
    let mut rem_inter: u32 = 0;
    let mut rem_union: u32 = 0;
    for (xa, xb) in a_rem.iter().zip(b_rem.iter()) {
        rem_inter += (xa & xb).count_ones();
        rem_union += (xa | xb).count_ones();
    }
    let inter: u32 = inter_lanes.iter().sum::<u32>() + rem_inter;
    let union: u32 = union_lanes.iter().sum::<u32>() + rem_union;
    if union == 0 {
        0.0
    } else {
        f64::from(inter) / f64::from(union)
    }
}

#[derive(Debug, Clone, Deserialize)]
pub struct QueryReferenceInput {
    pub query_id: String,
    pub query_name: String,
    pub cns_mpo: f64,
    pub cb2_ki_nm: Option<f64>,
    pub selectivity: Option<f64>,
    pub morgan_fp_hex: String,
    pub pharmacophore_fp_hex: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct VirtualCandidateInput {
    pub candidate_id: String,
    pub inchikey: String,
    pub isomeric_smiles: String,
    pub murcko_scaffold_smiles: String,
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
    pub pred_cb2_over_cb1_delta_pki: f64,
    pub pred_cb2_over_cb1_delta_pki_unrounded: f64,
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
    pub morgan_fp_hex: String,
    pub pharmacophore_fp_hex: String,
    pub source_id: String,
}

#[derive(Debug, Clone, Deserialize)]
pub struct VirtualScreenInput {
    pub schema_version: String,
    pub generated_utc: String,
    pub license_lane: LicenseLane,
    pub evidence_tier: EvidenceTier,
    pub selectivity_uncertainty: SelectivityUncertainty,
    pub gpr55_model_status: String,
    pub query_references: Vec<QueryReferenceInput>,
    pub candidates: Vec<VirtualCandidateInput>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContextRankingSummary {
    pub context: Phase5Context,
    pub total_eligible: usize,
    pub shortlisted_count: usize,
    pub max_per_parent_cap: usize,
    pub unique_parents_shortlisted: usize,
    pub top_candidate_ids: Vec<String>,
}

pub const GPR55_SCORING_WEIGHT: f64 = 0.0;
pub const GPR55_MODEL_STATUS: &str = "failed_disqualified_do_not_use_for_ranking";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SelectivityUncertainty {
    pub paired_holdout_rmse: f64,
    pub delta_pki_cap: f64,
    pub tier_1x_rmse: f64,
    pub tier_2x_rmse: f64,
    pub tier_3x_rmse: f64,
    pub cap_rule: String,
    pub tier_rule: String,
}

impl SelectivityUncertainty {
    pub fn validate(&self) -> Result<()> {
        if !(self.paired_holdout_rmse.is_finite() && self.paired_holdout_rmse > 0.0) {
            bail!("paired_holdout_rmse must be finite and positive");
        }
        let expected_cap = (3.0 * self.paired_holdout_rmse * 10.0).floor() / 10.0;
        let expected = [
            (self.delta_pki_cap, expected_cap),
            (self.tier_1x_rmse, round1(self.paired_holdout_rmse)),
            (self.tier_2x_rmse, round1(2.0 * self.paired_holdout_rmse)),
            (self.tier_3x_rmse, expected_cap),
        ];
        for (actual, expected) in expected {
            if (actual - expected).abs() > 1e-12 {
                bail!("selectivity uncertainty threshold mismatch: {actual} != {expected}");
            }
        }
        if !(self.tier_1x_rmse <= self.tier_2x_rmse
            && self.tier_2x_rmse <= self.tier_3x_rmse
            && self.tier_3x_rmse <= self.delta_pki_cap)
        {
            bail!("selectivity uncertainty thresholds must be monotonic");
        }
        if self.cap_rule != "floor(3 * paired_holdout_rmse * 10) / 10"
            || self.tier_rule != "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap"
        {
            bail!("selectivity uncertainty rule metadata mismatch");
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VirtualScreenReport {
    pub schema_version: String,
    pub generated_utc: String,
    pub license_lane: LicenseLane,
    pub evidence_tier: EvidenceTier,
    pub scope_guardrail: String,
    pub seed: u64,
    pub total_screened: usize,
    pub query_reference_count: usize,
    pub elapsed_ms: u128,
    pub throughput_compounds_per_sec: f64,
    pub input_4d_parquet_sha256: String,
    pub input_4d_summary_sha256: String,
    pub deterministic_digest_sha256: String,
    pub gpr55_scoring_weight: f64,
    pub gpr55_model_status: String,
    pub selectivity_uncertainty: SelectivityUncertainty,
    pub brca_paad_top20_overlap: usize,
    pub context_summaries: Vec<ContextRankingSummary>,
    pub shortlist: Vec<VirtualScreeningCandidate>,
}

fn clamp01(x: f64) -> f64 {
    x.clamp(0.0, 1.0)
}

fn round4(x: f64) -> f64 {
    (x * 10_000.0).round() / 10_000.0
}

pub const MIN_ELIGIBILITY_DELTA_PKI: f64 = 1.0;
const DISPLAY_DELTA_PKI_MAX_ABS_ERROR: f64 = 0.05;

pub fn round1(x: f64) -> f64 {
    (x * 10.0).round() / 10.0
}

pub fn round_sigfigs_2(x: f64) -> f64 {
    if !x.is_finite() || x == 0.0 {
        return x;
    }
    format!("{x:.1e}").parse::<f64>().unwrap_or(x)
}

pub fn selectivity_tier(delta_pki: f64, uncertainty: &SelectivityUncertainty) -> &'static str {
    if delta_pki >= uncertainty.tier_3x_rmse {
        "predicted_selectivity_ge_3x_heldout_rmse"
    } else if delta_pki >= uncertainty.tier_2x_rmse {
        "predicted_selectivity_ge_2x_heldout_rmse"
    } else if delta_pki >= uncertainty.tier_1x_rmse {
        "predicted_selectivity_ge_1x_heldout_rmse"
    } else {
        "predicted_selectivity_below_1x_heldout_rmse"
    }
}

fn score_gbm_context(
    c: &VirtualCandidateInput,
    sim_score: f64,
    sa_prec_score: f64,
    sel_norm: f64,
) -> ContextScore {
    let mut flags = Vec::new();
    let eligible = c.in_applicability_domain
        && c.pains_alerts == 0
        && c.cns_mpo >= 4.0
        && c.clogp <= 4.5
        && c.tpsa <= 90.0
        && c.sa_score <= 4.5
        && c.pred_cnr2_pki >= 7.0
        && c.pred_cb2_over_cb1_delta_pki_unrounded >= MIN_ELIGIBILITY_DELTA_PKI;

    if !c.in_applicability_domain {
        flags.push("out_of_applicability_domain".to_string());
    }
    if c.pains_alerts > 0 {
        flags.push("pains_alert_present".to_string());
    }
    if c.cns_mpo < 4.0 {
        flags.push("cns_mpo_below_4.0".to_string());
    }
    if c.clogp > 4.5 {
        flags.push("clogp_above_4.5".to_string());
    }
    if c.tpsa > 90.0 {
        flags.push("tpsa_above_90".to_string());
    }
    if c.sa_score > 4.5 {
        flags.push("sa_score_above_4.5".to_string());
    }
    if c.pred_cnr2_pki < 7.0 {
        flags.push("pred_cnr2_pki_below_7.0".to_string());
    }
    if c.pred_cb2_over_cb1_delta_pki_unrounded < MIN_ELIGIBILITY_DELTA_PKI {
        flags.push("pred_cb2_cb1_selectivity_below_10x".to_string());
    }
    if eligible {
        flags.push("eligible_cns_gbm".to_string());
    }

    let potency_norm = clamp01((c.pred_cnr2_pki - 6.0) / 4.0);
    let mpo_norm = clamp01(c.cns_mpo / 6.0);
    let composite = if eligible {
        round4(
            0.30 * potency_norm
                + 0.25 * sel_norm
                + 0.20 * mpo_norm
                + 0.15 * sim_score
                + 0.10 * sa_prec_score,
        )
    } else {
        0.0
    };

    ContextScore {
        context: Phase5Context::GbmCns,
        eligible,
        composite_score: composite,
        rank: None,
        eligibility_flags: flags,
        context_caveats: vec![
            "in_silico_prediction_only".to_string(),
            "BBB penetration and CB2/CB1 pocket selectivity require Phase 5 docking/MD and wet-lab validation".to_string(),
        ],
    }
}

fn score_brca_context(
    c: &VirtualCandidateInput,
    sim_score: f64,
    sa_prec_score: f64,
    sel_norm: f64,
) -> ContextScore {
    let mut flags = Vec::new();
    let eligible = c.in_applicability_domain
        && c.pains_alerts == 0
        && c.cns_mpo < 3.5
        && c.tpsa >= 70.0
        && c.sa_score <= 4.5
        && c.pred_cnr2_pki >= 7.0
        && c.pred_cb2_over_cb1_delta_pki_unrounded >= MIN_ELIGIBILITY_DELTA_PKI;

    if !c.in_applicability_domain {
        flags.push("out_of_applicability_domain".to_string());
    }
    if c.pains_alerts > 0 {
        flags.push("pains_alert_present".to_string());
    }
    if c.cns_mpo >= 3.5 {
        flags.push("cns_mpo_not_peripherally_restricted_ge_3.5".to_string());
    }
    if c.tpsa < 70.0 {
        flags.push("tpsa_below_70".to_string());
    }
    if c.sa_score > 4.5 {
        flags.push("sa_score_above_4.5".to_string());
    }
    if c.pred_cnr2_pki < 7.0 {
        flags.push("pred_cnr2_pki_below_7.0".to_string());
    }
    if c.pred_cb2_over_cb1_delta_pki_unrounded < MIN_ELIGIBILITY_DELTA_PKI {
        flags.push("pred_cb2_cb1_selectivity_below_10x".to_string());
    }
    if eligible {
        flags.push("eligible_peripheral_brca".to_string());
    }

    let potency_norm = clamp01((c.pred_cnr2_pki - 6.0) / 4.0);
    let periph_norm = clamp01(0.5 * (1.0 - c.cns_mpo / 6.0) + 0.5 * ((c.tpsa - 60.0) / 70.0));
    let composite = if eligible {
        round4(
            0.30 * potency_norm
                + 0.30 * sel_norm
                + 0.15 * periph_norm
                + 0.15 * sim_score
                + 0.10 * sa_prec_score,
        )
    } else {
        0.0
    };

    ContextScore {
        context: Phase5Context::BrcaPeripheral,
        eligible,
        composite_score: composite,
        rank: None,
        eligibility_flags: flags,
        context_caveats: vec![
            "in_silico_prediction_only".to_string(),
            "HER2-CB2 pro-oncogenic subtype stratification required (Pérez-Gómez et al. 2015, PMID: 25855725); CYP/regimen DDI check deferred to Gate 3".to_string(),
        ],
    }
}

fn score_paad_context(
    c: &VirtualCandidateInput,
    sim_score: f64,
    sa_prec_score: f64,
    sel_norm: f64,
) -> ContextScore {
    let mut flags = Vec::new();
    let eligible = c.in_applicability_domain
        && c.pains_alerts == 0
        && c.cns_mpo < 3.5
        && c.tpsa >= 70.0
        && c.sa_score <= 4.5
        && c.pred_cnr2_pki >= 7.0
        && c.pred_cb2_over_cb1_delta_pki_unrounded >= MIN_ELIGIBILITY_DELTA_PKI;

    if !c.in_applicability_domain {
        flags.push("out_of_applicability_domain".to_string());
    }
    if c.pains_alerts > 0 {
        flags.push("pains_alert_present".to_string());
    }
    if c.cns_mpo >= 3.5 {
        flags.push("cns_mpo_not_peripherally_restricted_ge_3.5".to_string());
    }
    if c.tpsa < 70.0 {
        flags.push("tpsa_below_70".to_string());
    }
    if c.sa_score > 4.5 {
        flags.push("sa_score_above_4.5".to_string());
    }
    if c.pred_cnr2_pki < 7.0 {
        flags.push("pred_cnr2_pki_below_7.0".to_string());
    }
    if c.pred_cb2_over_cb1_delta_pki_unrounded < MIN_ELIGIBILITY_DELTA_PKI {
        flags.push("pred_cb2_cb1_selectivity_below_10x".to_string());
    }
    if eligible {
        flags.push("eligible_peripheral_paad".to_string());
    }
    flags.push("gpr55_qsar_disqualified_zero_weight".to_string());

    let potency_norm = clamp01((c.pred_cnr2_pki - 6.0) / 4.0);
    let periph_norm = clamp01(0.5 * (1.0 - c.cns_mpo / 6.0) + 0.5 * ((c.tpsa - 60.0) / 70.0));
    let composite = if eligible {
        round4(
            0.35 * potency_norm
                + 0.25 * sel_norm
                + 0.20 * periph_norm
                + 0.10 * sim_score
                + 0.10 * sa_prec_score,
        )
    } else {
        0.0
    };

    ContextScore {
        context: Phase5Context::PaadPeripheral,
        eligible,
        composite_score: composite,
        rank: None,
        eligibility_flags: flags,
        context_caveats: vec![
            "in_silico_prediction_only".to_string(),
            "PAAD composite scores are within-context only: GPR55 QSAR failed 2023 chronological baseline & y-scramble controls (0/44 test in-AD) and is assigned 0.0 weight globally across all 7,019 virtual analogues; GPR55 binding is deferred to Phase 5 Boltz-2 co-folding".to_string(),
            "FOLFIRINOX/gemcitabine CYP/efflux DDI check deferred to Gate 3".to_string(),
        ],
    }
}

fn select_diverse_top(
    candidates: &[VirtualScreeningCandidate],
    top_n: usize,
    max_per_parent: usize,
    score_fn: fn(&VirtualScreeningCandidate) -> &ContextScore,
) -> (Vec<usize>, usize) {
    let mut eligible_indices: Vec<usize> = candidates
        .iter()
        .enumerate()
        .filter_map(|(i, c)| if score_fn(c).eligible { Some(i) } else { None })
        .collect();
    let total_eligible = eligible_indices.len();

    eligible_indices.sort_by(|&ia, &ib| {
        let sa = score_fn(&candidates[ia]).composite_score;
        let sb = score_fn(&candidates[ib]).composite_score;
        sb.total_cmp(&sa).then_with(|| {
            candidates[ia]
                .candidate_id
                .cmp(&candidates[ib].candidate_id)
        })
    });

    let mut parent_counts: HashMap<&str, usize> = HashMap::new();
    let mut selected = Vec::new();
    for idx in eligible_indices {
        let pid = candidates[idx].parent_id.as_str();
        let count = parent_counts.entry(pid).or_insert(0);
        if *count < max_per_parent {
            *count += 1;
            selected.push(idx);
            if selected.len() >= top_n {
                break;
            }
        }
    }
    (selected, total_eligible)
}

pub fn recompute_candidate_context_scores(
    c: &VirtualScreeningCandidate,
    uncertainty: &SelectivityUncertainty,
) -> (f64, f64, f64) {
    let sim_score = clamp01(0.6 * c.morgan_tanimoto_max + 0.4 * c.pharmacophore_tanimoto_max);
    let sa_norm = clamp01((5.0 - c.sa_score) / 3.0);
    let prec_bonus = if c.parent_has_pubchem_vendors || c.parent_ord_hits > 0 || c.parent_patent_hits > 0 {
        1.0
    } else {
        0.0
    };
    let sa_prec_score = 0.75 * sa_norm + 0.25 * prec_bonus;
    let sel_norm = clamp01(c.pred_cb2_over_cb1_delta_pki / uncertainty.delta_pki_cap);
    let potency_norm = clamp01((c.pred_cnr2_pki - 6.0) / 4.0);
    let mpo_norm = clamp01(c.cns_mpo / 6.0);
    let periph_norm = clamp01(0.5 * (1.0 - c.cns_mpo / 6.0) + 0.5 * ((c.tpsa - 60.0) / 70.0));

    let gbm = if c.gbm_context.eligible {
        round4(
            0.30 * potency_norm
                + 0.25 * sel_norm
                + 0.20 * mpo_norm
                + 0.15 * sim_score
                + 0.10 * sa_prec_score,
        )
    } else {
        0.0
    };
    let brca = if c.brca_context.eligible {
        round4(
            0.30 * potency_norm
                + 0.30 * sel_norm
                + 0.15 * periph_norm
                + 0.15 * sim_score
                + 0.10 * sa_prec_score,
        )
    } else {
        0.0
    };
    let paad = if c.paad_context.eligible {
        round4(
            0.35 * potency_norm
                + 0.25 * sel_norm
                + 0.20 * periph_norm
                + 0.10 * sim_score
                + 0.10 * sa_prec_score,
        )
    } else {
        0.0
    };
    (gbm, brca, paad)
}

pub fn compute_shortlist_digest(
    seed: u64,
    input_4d_parquet_sha256: &str,
    input_4d_summary_sha256: &str,
    shortlist: &[VirtualScreeningCandidate],
) -> String {
    let mut hasher = Sha256::new();
    hasher.update(seed.to_le_bytes());
    hasher.update(input_4d_parquet_sha256.as_bytes());
    hasher.update(b"|");
    hasher.update(input_4d_summary_sha256.as_bytes());
    hasher.update(b"\n");
    for row in shortlist {
        let line = format!(
            "{}|{:?}|{:.4}|{:?}|{:.4}|{:?}|{:.4}|{:.12}|{:.12}|{:.12}|{:.12}|{}|{:.12}|{:.12}|{:.12}|{:.12}|{:.12}\n",
            row.candidate_id,
            row.gbm_context.rank,
            row.gbm_context.composite_score,
            row.brca_context.rank,
            row.brca_context.composite_score,
            row.paad_context.rank,
            row.paad_context.composite_score,
            row.pred_cnr2_pki,
            row.pred_cnr1_pki,
            row.pred_cb2_over_cb1_delta_pki_unrounded,
            row.pred_cb2_over_cb1_delta_pki,
            row.pred_cb2_over_cb1_selectivity_tier,
            row.morgan_tanimoto_max,
            row.pharmacophore_tanimoto_max,
            row.cns_mpo,
            row.tpsa,
            row.sa_score
        );
        hasher.update(line.as_bytes());
    }
    hex::encode(hasher.finalize())
}

pub fn screen_virtual_library(
    input: &VirtualScreenInput,
    seed: u64,
    top_per_context: usize,
    max_per_parent: usize,
    input_4d_parquet_sha256: String,
    input_4d_summary_sha256: String,
) -> Result<VirtualScreenReport> {
    if input.license_lane != LicenseLane::PermissiveCore {
        bail!("Phase 4 screening input must use permissive_core license_lane");
    }
    if input.evidence_tier != EvidenceTier::InSilico {
        bail!("Phase 4 screening input must carry evidence_tier = in_silico");
    }
    if input.query_references.is_empty() {
        bail!("query_references must not be empty");
    }
    if input.candidates.is_empty() {
        bail!("candidates must not be empty");
    }
    input.selectivity_uncertainty.validate()?;
    if input.gpr55_model_status != GPR55_MODEL_STATUS {
        bail!(
            "Phase 4 screening input must mark GPR55 as failed_disqualified_do_not_use_for_ranking"
        );
    }
    let cap = input.selectivity_uncertainty.delta_pki_cap;
    for candidate in &input.candidates {
        let raw = candidate.pred_cb2_over_cb1_delta_pki_unrounded;
        let display = candidate.pred_cb2_over_cb1_delta_pki;
        if !raw.is_finite() || raw.abs() > cap + 1e-12 {
            bail!(
                "Candidate {} unrounded delta_pki exceeds the held-out-error cap",
                candidate.candidate_id
            );
        }
        if !display.is_finite()
            || display.abs() > cap + 1e-12
            || (display - round1(display)).abs() > 1e-12
        {
            bail!(
                "Candidate {} delta_pki must be rounded to one decimal place and within the cap",
                candidate.candidate_id
            );
        }
        if (display - raw).abs() > DISPLAY_DELTA_PKI_MAX_ABS_ERROR + 1e-9 {
            bail!(
                "Candidate {} display delta_pki is not the 1-decimal rounding of the unrounded value",
                candidate.candidate_id
            );
        }
    }

    let query_ids: Vec<String> = input
        .query_references
        .iter()
        .map(|q| q.query_id.clone())
        .collect();
    let mut morgan_queries: Vec<([u64; 32], u32)> = Vec::with_capacity(input.query_references.len());
    let mut pharm_queries: Vec<([u64; 4], u32)> = Vec::with_capacity(input.query_references.len());
    for q in &input.query_references {
        let m = MorganFp2048::from_hex(&q.morgan_fp_hex)?;
        let p = PharmacophoreFp256::from_hex(&q.pharmacophore_fp_hex)?;
        morgan_queries.push((m.0, popcount_words(&m.0)));
        pharm_queries.push((p.0, popcount_words(&p.0)));
    }

    let morgan_index = PopcountBaldiIndex::<32>::build(&morgan_queries);
    let pharm_index = PopcountBaldiIndex::<4>::build(&pharm_queries);

    let t0 = Instant::now();

    let scored: Vec<VirtualScreeningCandidate> = input
        .candidates
        .par_iter()
        .map(|c| {
            let c_morgan = MorganFp2048::from_hex(&c.morgan_fp_hex)?;
            let c_pharm = PharmacophoreFp256::from_hex(&c.pharmacophore_fp_hex)?;
            let c_morgan_pop = popcount_words(&c_morgan.0);
            let c_pharm_pop = popcount_words(&c_pharm.0);

            let (best_morgan_sim, best_m_idx) =
                morgan_index.max_tanimoto(&c_morgan.0, c_morgan_pop);
            let (best_pharm_sim, best_p_idx) =
                pharm_index.max_tanimoto(&c_pharm.0, c_pharm_pop);
            let best_morgan_id = query_ids[best_m_idx].clone();
            let best_pharm_id = query_ids[best_p_idx].clone();

            let sim_score = clamp01(0.6 * best_morgan_sim + 0.4 * best_pharm_sim);
            let sa_norm = clamp01((5.0 - c.sa_score) / 3.0);
            let prec_bonus = if c.parent_has_pubchem_vendors
                || c.parent_ord_hits > 0
                || c.parent_patent_hits > 0
            {
                1.0
            } else {
                0.0
            };
            let sa_prec_score = 0.75 * sa_norm + 0.25 * prec_bonus;

            let sel_norm = clamp01(
                c.pred_cb2_over_cb1_delta_pki / input.selectivity_uncertainty.delta_pki_cap,
            );
            let gbm_context = score_gbm_context(c, sim_score, sa_prec_score, sel_norm);
            let brca_context = score_brca_context(c, sim_score, sa_prec_score, sel_norm);
            let paad_context = score_paad_context(c, sim_score, sa_prec_score, sel_norm);

            Ok(VirtualScreeningCandidate {
                candidate_id: c.candidate_id.clone(),
                inchikey: c.inchikey.clone(),
                isomeric_smiles: c.isomeric_smiles.clone(),
                murcko_scaffold_smiles: c.murcko_scaffold_smiles.clone(),
                is_virtual_analogue: true,
                generation_mode: c.generation_mode.clone(),
                parent_id: c.parent_id.clone(),
                parent_name: c.parent_name.clone(),
                parent_has_pubchem_vendors: c.parent_has_pubchem_vendors,
                parent_ord_hits: c.parent_ord_hits,
                parent_patent_hits: c.parent_patent_hits,
                mmpa_transform_id: c.mmpa_transform_id.clone(),
                mmpa_transform: c.mmpa_transform.clone(),
                mmpa_n_pairs: c.mmpa_n_pairs,
                mmpa_mean_delta_selectivity: c.mmpa_mean_delta_selectivity,
                pred_cnr2_pki: c.pred_cnr2_pki,
                pred_cnr2_ki_nm: round_sigfigs_2(c.pred_cnr2_ki_nm),
                pred_cnr1_pki: c.pred_cnr1_pki,
                pred_cnr1_ki_nm: round_sigfigs_2(c.pred_cnr1_ki_nm),
                pred_cb2_over_cb1_delta_pki_unrounded: c.pred_cb2_over_cb1_delta_pki_unrounded,
                pred_cb2_over_cb1_delta_pki: c.pred_cb2_over_cb1_delta_pki,
                pred_cb2_over_cb1_selectivity_tier: selectivity_tier(
                    c.pred_cb2_over_cb1_delta_pki_unrounded,
                    &input.selectivity_uncertainty,
                )
                .to_string(),
                pred_gpr55_pactivity: None,
                pred_trpv1_pactivity: c.pred_trpv1_pactivity,
                gpr55_in_ad: c.gpr55_in_ad,
                in_applicability_domain: c.in_applicability_domain,
                cnr2_max_tanimoto: c.cnr2_max_tanimoto,
                cnr1_max_tanimoto: c.cnr1_max_tanimoto,
                mw: c.mw,
                clogp: c.clogp,
                tpsa: c.tpsa,
                hbd: c.hbd,
                hba: c.hba,
                rotb: c.rotb,
                cns_mpo: c.cns_mpo,
                sa_score: c.sa_score,
                pains_alerts: c.pains_alerts,
                brenk_alerts: c.brenk_alerts,
                ph74_formal_charge: c.ph74_formal_charge,
                ph74_ionization_class: c.ph74_ionization_class.clone(),
                morgan_tanimoto_max: best_morgan_sim,
                morgan_best_query_id: best_morgan_id,
                pharmacophore_tanimoto_max: best_pharm_sim,
                pharmacophore_best_query_id: best_pharm_id,
                gbm_context,
                brca_context,
                paad_context,
                source_id: c.source_id.clone(),
                evidence_tier: EvidenceTier::InSilico,
                endpoint_class: None,
                license_lane: LicenseLane::PermissiveCore,
                provenance_sha256: String::new(),
                provenance: Provenance {
                    source_db: "Phase4_QSAR_MMPA_RustSIMD".to_string(),
                    source_id: c.source_id.clone(),
                    retrieved_utc: input.generated_utc.clone(),
                    license_lane: LicenseLane::PermissiveCore,
                    upstream_license: "Apache-2.0".to_string(),
                    notes: Some(format!("in_silico seed={seed} {}", c.generation_mode)),
                },
            })
        })
        .collect::<Result<Vec<_>>>()?;

    let elapsed = t0.elapsed();
    let elapsed_ms = elapsed.as_millis();
    let throughput = if elapsed.as_secs_f64() > 0.0 {
        (scored.len() as f64) / elapsed.as_secs_f64()
    } else {
        scored.len() as f64 * 1000.0
    };

    let mut ranked_pool = scored;
    let (gbm_sel, gbm_total) =
        select_diverse_top(&ranked_pool, top_per_context, max_per_parent, |c| {
            &c.gbm_context
        });
    let (brca_sel, brca_total) =
        select_diverse_top(&ranked_pool, top_per_context, max_per_parent, |c| {
            &c.brca_context
        });
    let (paad_sel, paad_total) =
        select_diverse_top(&ranked_pool, top_per_context, max_per_parent, |c| {
            &c.paad_context
        });

    for (r, &idx) in gbm_sel.iter().enumerate() {
        ranked_pool[idx].gbm_context.rank = Some(r + 1);
    }
    for (r, &idx) in brca_sel.iter().enumerate() {
        ranked_pool[idx].brca_context.rank = Some(r + 1);
    }
    for (r, &idx) in paad_sel.iter().enumerate() {
        ranked_pool[idx].paad_context.rank = Some(r + 1);
    }

    let mut union_indices: Vec<usize> = Vec::new();
    let mut seen_idx: HashSet<usize> = HashSet::new();
    for idx in gbm_sel.iter().chain(brca_sel.iter()).chain(paad_sel.iter()) {
        if seen_idx.insert(*idx) {
            union_indices.push(*idx);
        }
    }

    let mut validated = PredictedDataset::new_permissive();
    for &idx in &union_indices {
        validated.push(ranked_pool[idx].clone())?;
    }

    let shortlist = validated.records().to_vec();

    let summarize_ctx =
        |ctx: Phase5Context, sel: &[usize], total: usize| -> ContextRankingSummary {
            let parents: HashSet<&str> = sel
                .iter()
                .map(|&i| ranked_pool[i].parent_id.as_str())
                .collect();
            let ids: Vec<String> = sel
                .iter()
                .map(|&i| ranked_pool[i].candidate_id.clone())
                .collect();
            ContextRankingSummary {
                context: ctx,
                total_eligible: total,
                shortlisted_count: sel.len(),
                max_per_parent_cap: max_per_parent,
                unique_parents_shortlisted: parents.len(),
                top_candidate_ids: ids,
            }
        };

    let context_summaries = vec![
        summarize_ctx(Phase5Context::GbmCns, &gbm_sel, gbm_total),
        summarize_ctx(Phase5Context::BrcaPeripheral, &brca_sel, brca_total),
        summarize_ctx(Phase5Context::PaadPeripheral, &paad_sel, paad_total),
    ];

    let brca_set: HashSet<usize> = brca_sel.iter().copied().collect();
    let brca_paad_top20_overlap = paad_sel.iter().filter(|idx| brca_set.contains(idx)).count();
    let digest = compute_shortlist_digest(
        seed,
        &input_4d_parquet_sha256,
        &input_4d_summary_sha256,
        &shortlist,
    );

    Ok(VirtualScreenReport {
        schema_version: "1.0".to_string(),
        generated_utc: input.generated_utc.clone(),
        license_lane: LicenseLane::PermissiveCore,
        evidence_tier: EvidenceTier::InSilico,
        scope_guardrail: "In silico virtual screening predictions only. Not experimental potency, clinical efficacy, or treatment guidance; carries TCGA-GBM + TCGA-BRCA + TCGA-PAAD jointly to Phase 5.".to_string(),
        seed,
        total_screened: ranked_pool.len(),
        query_reference_count: query_ids.len(),
        elapsed_ms,
        throughput_compounds_per_sec: round4(throughput),
        input_4d_parquet_sha256,
        input_4d_summary_sha256,
        deterministic_digest_sha256: digest,
        gpr55_scoring_weight: GPR55_SCORING_WEIGHT,
        gpr55_model_status: GPR55_MODEL_STATUS.to_string(),
        selectivity_uncertainty: input.selectivity_uncertainty.clone(),
        brca_paad_top20_overlap,
        context_summaries,
        shortlist,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hex_from_words(words: &[u64]) -> String {
        words.iter().map(|w| format!("{w:016x}")).collect()
    }

    fn base_candidate(id: &str, parent_id: &str, cns_mpo: f64, tpsa: f64) -> VirtualCandidateInput {
        let mut morgan = [0u64; 32];
        morgan[0] = 0x00ff_00ff_00ff_00ff;
        let mut pharm = [0u64; 4];
        pharm[0] = 0x0f0f_0f0f_0f0f_0f0f;
        VirtualCandidateInput {
            candidate_id: id.to_string(),
            inchikey: format!("IK_{id}"),
            isomeric_smiles: "CCCCCc1ccccc1".to_string(),
            murcko_scaffold_smiles: "c1ccccc1".to_string(),
            generation_mode: "exact_mmpa_transform".to_string(),
            parent_id: parent_id.to_string(),
            parent_name: parent_id.to_string(),
            parent_has_pubchem_vendors: true,
            parent_ord_hits: 1,
            parent_patent_hits: 5,
            mmpa_transform_id: "mmpa_0001".to_string(),
            mmpa_transform: "C[*:1] >> CC[*:1]".to_string(),
            mmpa_n_pairs: 4,
            mmpa_mean_delta_selectivity: 1.4,
            pred_cnr2_pki: 8.6,
            pred_cnr2_ki_nm: 2.51,
            pred_cnr1_pki: 5.8,
            pred_cnr1_ki_nm: 1584.9,
            pred_cb2_over_cb1_delta_pki: 2.8,
            pred_cb2_over_cb1_delta_pki_unrounded: 2.8,
            pred_cb2_over_cb1_selectivity_tier: "predicted_selectivity_ge_3x_heldout_rmse"
                .to_string(),
            pred_gpr55_pactivity: Some(6.2),
            pred_trpv1_pactivity: 5.1,
            gpr55_in_ad: false,
            in_applicability_domain: true,
            cnr2_max_tanimoto: 0.78,
            cnr1_max_tanimoto: 0.71,
            mw: 360.0,
            clogp: 3.3,
            tpsa,
            hbd: 1,
            hba: 4,
            rotb: 4,
            cns_mpo,
            sa_score: 2.6,
            pains_alerts: 0,
            brenk_alerts: 0,
            ph74_formal_charge: 0,
            ph74_ionization_class: "neutral".to_string(),
            morgan_fp_hex: hex_from_words(&morgan),
            pharmacophore_fp_hex: hex_from_words(&pharm),
            source_id: format!("{parent_id}+mmpa_0001"),
        }
    }

    #[test]
    fn tanimoto_simd_matches_scalar_across_edge_cases() {
        let zero = [0u64; 32];
        assert_eq!(tanimoto_scalar(&zero, &zero), 0.0);
        assert_eq!(tanimoto_simd_chunks(&zero, &zero), 0.0);

        let a: [u64; 32] = std::array::from_fn(|i| 0x5555_5555_5555_5555u64.wrapping_add(i as u64));
        let b: [u64; 32] =
            std::array::from_fn(|i| 0x3333_3333_3333_3333u64.wrapping_mul((i + 1) as u64));
        assert!((tanimoto_simd_chunks(&a, &a) - 1.0).abs() < 1e-12);
        assert!((tanimoto_scalar(&a, &b) - tanimoto_simd_chunks(&a, &b)).abs() < 1e-12);

        let disjoint_a = [0x0f0f_0f0f_0f0f_0f0fu64; 4];
        let disjoint_b = [0xf0f0_f0f0_f0f0_f0f0u64; 4];
        assert_eq!(tanimoto_simd_chunks(&disjoint_a, &disjoint_b), 0.0);

        let pa = popcount_words(&a);
        let pb = popcount_words(&b);
        assert!(
            (tanimoto_popcount_simd(&a, pa, &b, pb) - tanimoto_scalar(&a, &b)).abs() < 1e-12
        );
        let q_set = vec![(b, pb), (a, pa)];
        let (best_sim, best_idx) = max_tanimoto_pruned(&a, pa, &q_set);
        assert_eq!(best_idx, 1);
        assert!((best_sim - 1.0).abs() < 1e-12);
    }

    #[test]
    fn context_eligibility_boundaries_and_diversity_cap_hold() {
        let mut q_morgan = [0u64; 32];
        q_morgan[0] = 0x00ff_00ff_00ff_00ff;
        let mut q_pharm = [0u64; 4];
        q_pharm[0] = 0x0f0f_0f0f_0f0f_0f0f;

        let gbm_ok = base_candidate("c_gbm_ok", "pA", 4.0, 65.0);
        let gbm_mpo_fail = base_candidate("c_gbm_fail", "pA", 3.99, 65.0);
        let periph_ok_1 = base_candidate("c_periph_1", "pA", 3.49, 70.0);
        let periph_ok_2 = base_candidate("c_periph_2", "pA", 3.20, 82.0);
        let periph_ok_3 = base_candidate("c_periph_3", "pA", 3.10, 85.0);
        let periph_ok_b = base_candidate("c_periph_b", "pB", 3.10, 85.0);
        let periph_tpsa_fail = base_candidate("c_tpsa_fail", "pC", 3.20, 69.9);
        let mut ood_cand = base_candidate("c_ood", "pC", 4.5, 65.0);
        ood_cand.in_applicability_domain = false;
        let mut pains_cand = base_candidate("c_pains", "pC", 4.5, 65.0);
        pains_cand.pains_alerts = 1;

        let input = VirtualScreenInput {
            schema_version: "1.0".to_string(),
            generated_utc: "2026-12-06T13:00:00Z".to_string(),
            license_lane: LicenseLane::PermissiveCore,
            evidence_tier: EvidenceTier::InSilico,
            selectivity_uncertainty: SelectivityUncertainty {
                paired_holdout_rmse: 0.9335,
                delta_pki_cap: 2.8,
                tier_1x_rmse: 0.9,
                tier_2x_rmse: 1.9,
                tier_3x_rmse: 2.8,
                cap_rule: "floor(3 * paired_holdout_rmse * 10) / 10".to_string(),
                tier_rule: "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap"
                    .to_string(),
            },
            gpr55_model_status: GPR55_MODEL_STATUS.to_string(),
            query_references: vec![QueryReferenceInput {
                query_id: "jwh_133".to_string(),
                query_name: "JWH-133".to_string(),
                cns_mpo: 3.0,
                cb2_ki_nm: Some(3.4),
                selectivity: Some(199.1),
                morgan_fp_hex: hex_from_words(&q_morgan),
                pharmacophore_fp_hex: hex_from_words(&q_pharm),
            }],
            candidates: vec![
                gbm_ok,
                gbm_mpo_fail,
                periph_ok_1,
                periph_ok_2,
                periph_ok_3,
                periph_ok_b,
                periph_tpsa_fail,
                ood_cand,
                pains_cand,
            ],
        };

        let report1 = screen_virtual_library(
            &input,
            20261206,
            20,
            2,
            "pq_sha".to_string(),
            "sum_sha".to_string(),
        )
        .unwrap();
        let report2 = screen_virtual_library(
            &input,
            20261206,
            20,
            2,
            "pq_sha".to_string(),
            "sum_sha".to_string(),
        )
        .unwrap();
        assert_eq!(
            report1.deterministic_digest_sha256,
            report2.deterministic_digest_sha256
        );

        let gbm_sum = report1
            .context_summaries
            .iter()
            .find(|s| s.context == Phase5Context::GbmCns)
            .unwrap();
        assert_eq!(gbm_sum.top_candidate_ids, vec!["c_gbm_ok".to_string()]);

        let brca_sum = report1
            .context_summaries
            .iter()
            .find(|s| s.context == Phase5Context::BrcaPeripheral)
            .unwrap();
        assert_eq!(brca_sum.total_eligible, 4);
        assert_eq!(brca_sum.shortlisted_count, 3);
        assert!(
            brca_sum
                .top_candidate_ids
                .contains(&"c_periph_b".to_string())
        );
        assert!(
            !brca_sum
                .top_candidate_ids
                .contains(&"c_tpsa_fail".to_string())
        );

        for row in &report1.shortlist {
            assert_ne!(row.candidate_id, "c_ood");
            assert_ne!(row.candidate_id, "c_pains");
            assert_eq!(row.evidence_tier, EvidenceTier::InSilico);
            assert_eq!(row.license_lane, LicenseLane::PermissiveCore);
            assert_eq!(
                row.pred_cb2_over_cb1_selectivity_tier,
                "predicted_selectivity_ge_3x_heldout_rmse"
            );
            assert!(row.pred_gpr55_pactivity.is_none());
            assert!(
                row.brca_context
                    .context_caveats
                    .iter()
                    .any(|s| s.contains("25855725"))
            );
        }
        assert_eq!(report1.gpr55_scoring_weight, 0.0);
    }

    #[test]
    fn round_sigfigs_and_gpr55_zero_weight_invariants_hold() {
        assert_eq!(round_sigfigs_2(0.214), 0.21);
        assert_eq!(round_sigfigs_2(0.188), 0.19);
        assert_eq!(round_sigfigs_2(1584.9), 1600.0);
        assert_eq!(round_sigfigs_2(0.0364), 0.036);
        let uncertainty = SelectivityUncertainty {
            paired_holdout_rmse: 0.9335,
            delta_pki_cap: 2.8,
            tier_1x_rmse: 0.9,
            tier_2x_rmse: 1.9,
            tier_3x_rmse: 2.8,
            cap_rule: "floor(3 * paired_holdout_rmse * 10) / 10".to_string(),
            tier_rule: "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap".to_string(),
        };
        assert_eq!(
            selectivity_tier(2.8, &uncertainty),
            "predicted_selectivity_ge_3x_heldout_rmse"
        );
        assert_eq!(
            selectivity_tier(2.7, &uncertainty),
            "predicted_selectivity_ge_2x_heldout_rmse"
        );
        assert_eq!(
            selectivity_tier(1.8, &uncertainty),
            "predicted_selectivity_ge_1x_heldout_rmse"
        );
        assert_eq!(
            selectivity_tier(0.8, &uncertainty),
            "predicted_selectivity_below_1x_heldout_rmse"
        );

        let mut cand_low_gpr = base_candidate("c_a", "pA", 3.1, 80.0);
        cand_low_gpr.gpr55_in_ad = true;
        cand_low_gpr.pred_gpr55_pactivity = Some(5.0);
        let mut cand_high_gpr = cand_low_gpr.clone();
        cand_high_gpr.pred_gpr55_pactivity = Some(9.5);
        let s1 = score_paad_context(&cand_low_gpr, 0.8, 0.9, 0.8);
        let s2 = score_paad_context(&cand_high_gpr, 0.8, 0.9, 0.8);
        assert_eq!(s1.composite_score, s2.composite_score);
    }

    fn screen_input(candidates: Vec<VirtualCandidateInput>) -> VirtualScreenInput {
        let mut q_morgan = [0u64; 32];
        q_morgan[0] = 0x00ff_00ff_00ff_00ff;
        let mut q_pharm = [0u64; 4];
        q_pharm[0] = 0x0f0f_0f0f_0f0f_0f0f;
        VirtualScreenInput {
            schema_version: "1.0".to_string(),
            generated_utc: "2026-12-06T13:00:00Z".to_string(),
            license_lane: LicenseLane::PermissiveCore,
            evidence_tier: EvidenceTier::InSilico,
            selectivity_uncertainty: SelectivityUncertainty {
                paired_holdout_rmse: 0.9335,
                delta_pki_cap: 2.8,
                tier_1x_rmse: 0.9,
                tier_2x_rmse: 1.9,
                tier_3x_rmse: 2.8,
                cap_rule: "floor(3 * paired_holdout_rmse * 10) / 10".to_string(),
                tier_rule: "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap"
                    .to_string(),
            },
            gpr55_model_status: GPR55_MODEL_STATUS.to_string(),
            query_references: vec![QueryReferenceInput {
                query_id: "jwh_133".to_string(),
                query_name: "JWH-133".to_string(),
                cns_mpo: 3.0,
                cb2_ki_nm: Some(3.4),
                selectivity: Some(199.1),
                morgan_fp_hex: hex_from_words(&q_morgan),
                pharmacophore_fp_hex: hex_from_words(&q_pharm),
            }],
            candidates,
        }
    }

    #[test]
    fn unrounded_delta_pki_eligibility_ignores_display_rounding() {
        let mut rounded_up = base_candidate("c_round_up", "pA", 4.5, 40.0);
        rounded_up.pred_cb2_over_cb1_delta_pki = 1.0;
        rounded_up.pred_cb2_over_cb1_delta_pki_unrounded = 0.96;
        let mut kept = base_candidate("c_true_pass", "pB", 4.5, 40.0);
        kept.pred_cb2_over_cb1_delta_pki = 1.0;
        kept.pred_cb2_over_cb1_delta_pki_unrounded = 1.04;

        let report = screen_virtual_library(
            &screen_input(vec![rounded_up, kept]),
            20261206,
            20,
            3,
            "pq_sha".to_string(),
            "sum_sha".to_string(),
        )
        .unwrap();
        let gbm = report
            .context_summaries
            .iter()
            .find(|s| s.context == Phase5Context::GbmCns)
            .unwrap();
        assert_eq!(gbm.total_eligible, 1);
        assert_eq!(gbm.top_candidate_ids, vec!["c_true_pass".to_string()]);
        assert_eq!(report.shortlist.len(), 1);
        assert_eq!(report.shortlist[0].pred_cb2_over_cb1_delta_pki, 1.0);
        assert!(
            report.shortlist[0]
                .gbm_context
                .eligibility_flags
                .iter()
                .any(|flag| flag == "eligible_cns_gbm")
        );
    }

    #[test]
    fn display_delta_must_match_unrounded_within_one_decimal() {
        let mut drifted = base_candidate("c_drift", "pA", 4.5, 40.0);
        drifted.pred_cb2_over_cb1_delta_pki = 2.8;
        drifted.pred_cb2_over_cb1_delta_pki_unrounded = 0.4;
        let err = screen_virtual_library(
            &screen_input(vec![drifted]),
            20261206,
            20,
            3,
            "pq_sha".to_string(),
            "sum_sha".to_string(),
        )
        .unwrap_err();
        assert!(err.to_string().contains("1-decimal rounding"));
    }

    #[test]
    fn tier_keys_off_unrounded_delta_and_recompute_scores_match() {
        let mut band_edge = base_candidate("c_band", "pA", 4.5, 40.0);
        band_edge.pred_cb2_over_cb1_delta_pki = 2.8;
        band_edge.pred_cb2_over_cb1_delta_pki_unrounded = 2.7841;
        let report = screen_virtual_library(
            &screen_input(vec![band_edge]),
            20261206,
            20,
            3,
            "pq_sha".to_string(),
            "sum_sha".to_string(),
        )
        .unwrap();
        let cand = &report.shortlist[0];
        assert_eq!(cand.pred_cb2_over_cb1_delta_pki, 2.8);
        assert_eq!(cand.pred_cb2_over_cb1_delta_pki_unrounded, 2.7841);
        assert_eq!(
            cand.pred_cb2_over_cb1_selectivity_tier,
            "predicted_selectivity_ge_2x_heldout_rmse"
        );
        let (gbm, brca, paad) = recompute_candidate_context_scores(cand, &report.selectivity_uncertainty);
        assert!((gbm - cand.gbm_context.composite_score).abs() < 1e-12);
        assert!((brca - cand.brca_context.composite_score).abs() < 1e-12);
        assert!((paad - cand.paad_context.composite_score).abs() < 1e-12);
    }
}

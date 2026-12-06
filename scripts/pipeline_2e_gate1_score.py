#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any, NamedTuple

from common_provenance import (
    CURATED_DIR,
    LICENSE_LANE_PERMISSIVE,
    stamp_row_provenance,
    utc_now_iso,
)

DISPLAY_TOTAL_PLACES = 1
DISPLAY_SUBSCORE_PLACES = 3
DISPLAY_MARGIN_PLACES = 3
DISPLAY_BREAK_EVEN_PLACES = 4
PERIPHERAL_PAIR = ("TCGA-BRCA", "TCGA-PAAD")
PERIPHERAL_STATUS_PROVISIONAL = "provisional_no_hard_lock"
SEPARATION_WITHIN_SENSITIVITY_BAND = "within_sensitivity_band"
SEPARATION_OUTSIDE_SENSITIVITY_BAND = "outside_sensitivity_band"
FERRO_2018_PMID = "30061636"
PERTURBATION_RESCUE = "receptor_rescue_or_ko"
PERTURBATION_CONCORDANT = "concordant_target_validation"
SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD = "ferro_2018_rescue_bonus_withheld"
REQUIRED_SENSITIVITY_CASES = (
    "including_preprints",
    "direct_opentargets_only",
    "including_preprints_and_direct_opentargets",
    "opentargets_weight_break_even",
    SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
)
SCORE_DISPLAY_POLICY = (
    "JSON stores full-precision floating-point scores. "
    f"Human-readable tables round totals with display_rounded(..., {DISPLAY_TOTAL_PLACES}), "
    f"subscores with display_rounded(..., {DISPLAY_SUBSCORE_PLACES}), "
    f"Breast-minus-PDAC margins with display_rounded(..., {DISPLAY_MARGIN_PLACES}), "
    f"and OT-weight break-even values with display_rounded(..., {DISPLAY_BREAK_EVEN_PLACES}). "
    "Ranks use full-precision scores."
)

ACTIONABLE_GENES = ("CNR1", "CNR2", "GPR55", "GPR18", "TRPV1", "TRPV2", "PPARG", "FAAH", "MGLL")

COHORT_SPECS: list[tuple[str, str, str, str]] = [
    ("TCGA-GBM", "glioblastoma", "cns", "glioblastoma_or_cns"),
    ("TCGA-LGG", "astrocytoma", "cns", "glioblastoma_or_cns"),
    ("TCGA-BRCA", "breast carcinoma", "peripheral", "breast_cancer"),
    ("TCGA-PAAD", "pancreatic ductal adenocarcinoma", "peripheral", "pancreatic_cancer"),
    ("TCGA-DLBC", "diffuse large B-cell lymphoma", "hematologic_immune", "hematologic_malignancy"),
    ("TCGA-LAML", "acute myeloid leukemia", "hematologic_immune", "hematologic_malignancy"),
    ("TCGA-COAD", "colorectal carcinoma", "peripheral", "colorectal_cancer"),
    ("TCGA-PRAD", "prostate carcinoma", "peripheral", "prostate_cancer"),
    ("TCGA-BLCA", "urothelial carcinoma", "peripheral", "urothelial_bladder"),
    ("TCGA-LUAD", "non-small cell lung carcinoma", "peripheral", "lung_cancer"),
    ("TCGA-SKCM", "melanoma", "peripheral", "melanoma"),
    ("TCGA-KIRC", "clear cell renal cell carcinoma", "peripheral", "renal_cell_carcinoma"),
    ("TCGA-LIHC", "hepatocellular carcinoma", "peripheral", "hepatocellular_carcinoma"),
    ("TCGA-HNSC", "head and neck squamous cell carcinoma", "peripheral", "head_and_neck"),
    ("TCGA-OV", "ovarian carcinoma", "peripheral", "ovarian_gynecologic"),
]

REGIMEN_COMPATIBILITY_RUBRIC: dict[str, dict[str, Any]] = {
    "TCGA-GBM": {
        "cyp_transporter_penalty": 0.10,
        "ici_1l_overlap_penalty": 0.00,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Standard temozolomide undergoes spontaneous non-enzymatic hydrolysis (no nabiximols-TMZ PK interaction in PMID:33623076; FAERS CBD+TMZ=19); no FDA-approved 1L PD-1/PD-L1 SOC.",
    },
    "TCGA-LGG": {
        "cyp_transporter_penalty": 0.15,
        "ici_1l_overlap_penalty": 0.00,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Temozolomide/PCV regimens have low CYP2C9/2C19/3A4 clearance overlap; vorasidenib (CYP1A2) requires monitoring; no 1L ICI SOC.",
    },
    "TCGA-BRCA": {
        "cyp_transporter_penalty": 0.25,
        "ici_1l_overlap_penalty": 0.15,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "SOC includes CYP2C8/3A4/P-gp/CYP2D6 substrates (paclitaxel FAERS CBD=53/THC=67, tamoxifen CBD=48, everolimus CBD=72, CDK4/6i); pembrolizumab is FDA-approved 1L SOC in PD-L1+ TNBC subset only.",
    },
    "TCGA-PAAD": {
        "cyp_transporter_penalty": 0.30,
        "ici_1l_overlap_penalty": 0.05,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "SOC includes nab-paclitaxel (CYP2C8/CYP3A4/P-gp; used in NCT02423239) and irinotecan in FOLFIRINOX (CYP3A4/UGT1A1/ABCG2); gemcitabine monotherapy is non-CYP (CDA). PD-1 ICI is restricted to MSI-H/dMMR subset.",
    },
    "TCGA-DLBC": {
        "cyp_transporter_penalty": 0.25,
        "ici_1l_overlap_penalty": 0.10,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "R-CHOP includes CYP3A4/P-gp substrates (vincristine, doxorubicin, cyclophosphamide); preclinical CAR-T impairment reported with CBD (PMID:37878339).",
    },
    "TCGA-LAML": {
        "cyp_transporter_penalty": 0.35,
        "ici_1l_overlap_penalty": 0.00,
        "hepatic_baseline_penalty": 0.05,
        "rationale": "Venetoclax and FLT3 inhibitors are strong CYP3A4/P-gp substrates with narrow therapeutic windows; no 1L PD-1 ICI SOC.",
    },
    "TCGA-COAD": {
        "cyp_transporter_penalty": 0.25,
        "ici_1l_overlap_penalty": 0.10,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "FOLFIRI includes irinotecan (CYP3A4/UGT1A1/ABCG2); high tumor ABCB1 (479.2 RSEM); pembrolizumab is 1L SOC in MSI-H/dMMR subset.",
    },
    "TCGA-PRAD": {
        "cyp_transporter_penalty": 0.30,
        "ici_1l_overlap_penalty": 0.00,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Androgen receptor pathway inhibitors (enzalutamide, apalutamide, abiraterone) and docetaxel involve CYP2C8/CYP2C9/CYP3A4; no 1L PD-1 ICI SOC.",
    },
    "TCGA-BLCA": {
        "cyp_transporter_penalty": 0.20,
        "ici_1l_overlap_penalty": 0.30,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Enfortumab vedotin + pembrolizumab and nivolumab/avelumab maintenance place PD-1/PD-L1 ICIs in 1L metastatic urothelial SOC; MMAE payload is a CYP3A4/P-gp substrate.",
    },
    "TCGA-LUAD": {
        "cyp_transporter_penalty": 0.20,
        "ici_1l_overlap_penalty": 0.45,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "PD-1/PD-L1 ICIs are broad 1L SOC in NSCLC and represented directly in observational cannabis-ICI cohorts (PMID:30670598, PMID:32872248); EGFR/ALK TKIs are CYP3A4 substrates.",
    },
    "TCGA-SKCM": {
        "cyp_transporter_penalty": 0.15,
        "ici_1l_overlap_penalty": 0.50,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Anti-PD-1 (+/- anti-CTLA-4/LAG-3) is universal 1L metastatic melanoma SOC and represented directly in cannabis-ICI cohorts (PMID:30670598, PMID:32872248); BRAF/MEK inhibitors involve CYP2C8/3A4.",
    },
    "TCGA-KIRC": {
        "cyp_transporter_penalty": 0.25,
        "ici_1l_overlap_penalty": 0.45,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "PD-1 ICI combinations (nivolumab/ipilimumab, pembrolizumab/axitinib, nivolumab/cabozantinib) are 1L ccRCC SOC and represented in PMID:30670598; VEGFR TKIs are CYP3A4 substrates.",
    },
    "TCGA-LIHC": {
        "cyp_transporter_penalty": 0.25,
        "ici_1l_overlap_penalty": 0.35,
        "hepatic_baseline_penalty": 0.20,
        "rationale": "Atezolizumab+bevacizumab / tremelimumab+durvalumab are 1L HCC SOC; baseline cirrhosis compounds Epidiolex SPL Section 5.1 transaminase elevation risk; high CYP3A4/ABCB1.",
    },
    "TCGA-HNSC": {
        "cyp_transporter_penalty": 0.15,
        "ici_1l_overlap_penalty": 0.35,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Pembrolizumab (+/- platinum/5-FU) is FDA-approved 1L SOC for recurrent/metastatic HNSCC (KEYNOTE-048); taxanes in induction regimens involve CYP2C8/3A4.",
    },
    "TCGA-OV": {
        "cyp_transporter_penalty": 0.30,
        "ici_1l_overlap_penalty": 0.00,
        "hepatic_baseline_penalty": 0.00,
        "rationale": "Paclitaxel (CYP2C8/3A4/P-gp) and PARP inhibitors (olaparib/rucaparib CYP3A4/P-gp) carry moderate-to-high DDI exposure; no 1L PD-1 ICI SOC.",
    },
}


def display_rounded(value: float, places: int) -> str:
    return f"{value:.{places}f}"


class LiteratureCounts(NamedTuple):
    records: int
    rescue: int
    concordant: int


def compute_regimen_safety_score(proj: str) -> float:
    r = REGIMEN_COMPATIBILITY_RUBRIC[proj]
    score = 1.0 - r["cyp_transporter_penalty"] - r["ici_1l_overlap_penalty"] - r["hepatic_baseline_penalty"]
    return round(max(0.0, min(1.0, score)), 3)


def literature_metrics(records: list[dict[str, Any]], proj: str, bucket: str, include_field: str) -> LiteratureCounts:
    eligible = [r for r in records if r.get(include_field)]
    if proj == "TCGA-LGG":
        selected = [
            r for r in eligible
            if bucket in (r.get("tumor_attributions") or [])
            and ("low-grade" in r["title"].lower() or "astrocytoma" in r["title"].lower())
        ]
    else:
        selected = [r for r in eligible if bucket in (r.get("tumor_attributions") or [])]
    return LiteratureCounts(
        records=len(selected),
        rescue=sum(1 for r in selected if r.get("mechanistic_perturbation_class") == PERTURBATION_RESCUE),
        concordant=sum(1 for r in selected if r.get("mechanistic_perturbation_class") == PERTURBATION_CONCORDANT),
    )


def peripheral_leader(brca_score: float, paad_score: float) -> str:
    if brca_score > paad_score:
        return "TCGA-BRCA"
    if paad_score > brca_score:
        return "TCGA-PAAD"
    return "tie"


def score_row(
    row: dict[str, Any],
    *,
    lit_field: str,
    rescue_field: str,
    max_studies: int,
    max_lit_weighted: float,
    ot_field: str,
    max_ot: float,
) -> dict[str, Any]:
    s_clin = math.log1p(row["antitumor_distinct_studies_count"]) / math.log1p(max_studies) if max_studies > 0 else 0.0
    s_lit = (
        math.log1p(row[lit_field] + 2 * row[rescue_field]) / math.log1p(max_lit_weighted)
        if max_lit_weighted > 0
        else 0.0
    )
    s_ot = row[ot_field] / max_ot if max_ot > 0 else 0.0
    s_somatic = min(
        1.0,
        0.55 * (row["tcga_actionable_mean_log2"] / 8.0)
        + 0.25 * (row["tcga_targets_med_ge10"] / 9.0)
        + 0.20 * (row["tcga_immune3_mean_log2"] / 8.0),
    )
    s_safety = compute_regimen_safety_score(row["gdc_project"])
    raw4 = 100.0 * (0.25 * s_clin + 0.25 * s_lit + 0.20 * s_ot + 0.30 * s_somatic)
    raw5 = 100.0 * (0.20 * s_clin + 0.20 * s_lit + 0.15 * s_ot + 0.25 * s_somatic + 0.20 * s_safety)
    return {
        "subscores": {
            "antitumor_intent_trial_activity": s_clin,
            "peer_reviewed_experimental_literature": s_lit,
            "opentargets_official_with_indirect": s_ot,
            "bulk_tcga_rna_expression": s_somatic,
            "regimen_ddi_compatibility": s_safety,
        },
        "raw4": raw4,
        "raw5": raw5,
    }


def scenario_snapshot(
    rows: list[dict[str, Any]],
    *,
    lit_field: str,
    rescue_field: str,
    max_studies: int,
    max_lit_weighted: float,
    ot_field: str,
    max_ot: float,
) -> dict[str, Any]:
    scored = []
    for row in rows:
        result = score_row(
            row,
            lit_field=lit_field,
            rescue_field=rescue_field,
            max_studies=max_studies,
            max_lit_weighted=max_lit_weighted,
            ot_field=ot_field,
            max_ot=max_ot,
        )
        scored.append({"gdc_project": row["gdc_project"], "raw4": result["raw4"], "raw5": result["raw5"]})
    by4 = sorted(scored, key=lambda x: x["raw4"], reverse=True)
    by5 = sorted(scored, key=lambda x: x["raw5"], reverse=True)
    tracked = {
        row["gdc_project"]: {
            "score_4comp_no_safety": row["raw4"],
            "score_5comp_with_safety": row["raw5"],
            "rank_4comp_no_safety": next(i for i, x in enumerate(by4, 1) if x["gdc_project"] == row["gdc_project"]),
            "rank_5comp_with_safety": next(i for i, x in enumerate(by5, 1) if x["gdc_project"] == row["gdc_project"]),
        }
        for row in scored
        if row["gdc_project"] in {"TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"}
    }
    brca = next(x for x in scored if x["gdc_project"] == "TCGA-BRCA")
    paad = next(x for x in scored if x["gdc_project"] == "TCGA-PAAD")
    return {
        "tracked_scores": tracked,
        "breast_minus_pdac_4comp": brca["raw4"] - paad["raw4"],
        "breast_minus_pdac_5comp": brca["raw5"] - paad["raw5"],
        "peripheral_leader_4comp": peripheral_leader(brca["raw4"], paad["raw4"]),
        "peripheral_leader_5comp": peripheral_leader(brca["raw5"], paad["raw5"]),
        "top5_4comp": [{"gdc_project": x["gdc_project"], "score": x["raw4"]} for x in by4[:5]],
        "top5_5comp": [{"gdc_project": x["gdc_project"], "score": x["raw5"]} for x in by5[:5]],
    }


def assert_mechanistic_perturbation_classes(records: list[dict[str, Any]]) -> None:
    ferro = [row for row in records if row.get("pmid") == FERRO_2018_PMID]
    if len(ferro) != 1 or ferro[0].get("mechanistic_perturbation_class") != PERTURBATION_CONCORDANT:
        raise AssertionError("PMID 30061636 must be concordant target validation")
    if ferro[0].get("receptor_rescue_or_ko_verified"):
        raise AssertionError("PMID 30061636 must not receive the rescue/KO bonus")
    rescue_pmids = sorted(
        {row.get("pmid") for row in records if row.get("mechanistic_perturbation_class") == PERTURBATION_RESCUE}
    )
    if rescue_pmids != ["36880938"]:
        raise AssertionError(f"Rescue/KO records must be only PMID 36880938, found {rescue_pmids}")
    for row in records:
        klass = row.get("mechanistic_perturbation_class")
        if row.get("receptor_rescue_or_ko_verified") != (klass == PERTURBATION_RESCUE):
            raise AssertionError(f"{row.get('record_id')} rescue flag does not match perturbation class")
        if row.get("concordant_target_validation") != (klass == PERTURBATION_CONCORDANT):
            raise AssertionError(f"{row.get('record_id')} concordant flag does not match perturbation class")


def separation_from_leaders(leaders: set[str]) -> str:
    if len(leaders) > 1 and leaders <= set(PERIPHERAL_PAIR):
        return SEPARATION_WITHIN_SENSITIVITY_BAND
    return SEPARATION_OUTSIDE_SENSITIVITY_BAND


def peripheral_leaders_in_record(doc: dict[str, Any]) -> set[str]:
    rankings = {row["gdc_project"]: row for row in doc["rankings"]}
    brca = rankings["TCGA-BRCA"]
    paad = rankings["TCGA-PAAD"]
    leaders = {
        peripheral_leader(brca["gate1_score_4comp_no_safety"], paad["gate1_score_4comp_no_safety"]),
        peripheral_leader(brca["gate1_score_5comp_with_safety"], paad["gate1_score_5comp_with_safety"]),
    }
    cases = doc["sensitivity_cases"]
    for key in (
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    ):
        leaders.add(cases[key]["peripheral_leader_4comp"])
        leaders.add(cases[key]["peripheral_leader_5comp"])
    leaders.discard("tie")
    return leaders


def build_ranking_document(out: Path, generated_utc: str) -> dict[str, Any]:
    t1a = json.loads((out / "1a_tumor_tissue_ontologies.json").read_text(encoding="utf-8"))
    t1b = json.loads((out / "1b_clinical_trials.json").read_text(encoding="utf-8"))
    t1c = json.loads((out / "1c_literature_mechanisms_ici.json").read_text(encoding="utf-8"))
    assert_mechanistic_perturbation_classes(t1c)
    t2a = json.loads((out / "2a_opentargets_pancancer.json").read_text(encoding="utf-8"))
    t2d = json.loads((out / "2d_somatic_tcga_cbioportal.json").read_text(encoding="utf-8"))

    mondo_by_tumor = {r["query_term"]: r["mondo_id"] for r in t1a["tumors"]}
    ot_by_tumor = {r["tumor_name"]: r for r in t2a["pan_cancer_tumor_matrix"]}

    tcga_by_proj: dict[str, dict[str, Any]] = {}
    for row in t2d["tcga_cohort_signals"]:
        tcga_by_proj.setdefault(row["gdc_project"], {})[row["symbol"]] = row

    antitumor_study_groups_by_proj: dict[str, set[str]] = {}
    antitumor_ncts_by_proj: dict[str, set[str]] = {}
    supportive_ncts_by_proj: dict[str, set[str]] = {}
    for tr in t1b:
        for proj in tr.get("attributed_cohorts") or []:
            if tr["endpoint_class"] == "antitumor":
                antitumor_study_groups_by_proj.setdefault(proj, set()).add(tr["study_group_id"])
                antitumor_ncts_by_proj.setdefault(proj, set()).add(tr["nct_id"])
            elif tr["endpoint_class"] == "supportive_care":
                supportive_ncts_by_proj.setdefault(proj, set()).add(tr["nct_id"])

    primary_lit_records = t1c
    preprint_sensitivity_records = t1c

    raw_rows: list[dict[str, Any]] = []
    for proj, tumor_name, comp, bucket in COHORT_SPECS:
        m = tcga_by_proj[proj]
        n_samples = m["CNR2"]["mrna_sample_count"]

        distinct_studies = sorted(antitumor_study_groups_by_proj.get(proj, set()))
        antitumor_ncts = sorted(antitumor_ncts_by_proj.get(proj, set()))
        supportive_ncts = sorted(supportive_ncts_by_proj.get(proj, set()))

        primary_lit = literature_metrics(primary_lit_records, proj, bucket, "include_in_primary_score")
        preprint_lit = literature_metrics(
            preprint_sensitivity_records, proj, bucket, "include_in_preprint_sensitivity"
        )

        ot_row = ot_by_tumor[tumor_name]
        ot_sum = float(ot_row["sum_official_therapeutic_ot_score"])
        ot_n = int(ot_row["therapeutic_targets_associated"])
        direct_ot_sum = float(ot_row["direct_sum_official_therapeutic_ot_score"])
        direct_ot_n = int(ot_row["direct_therapeutic_targets_associated"])

        mean_log2 = sum(m[g]["mean_log2_rsem_plus1"] for g in ACTIONABLE_GENES) / len(ACTIONABLE_GENES)
        n_expr_ge10 = sum(1 for g in ACTIONABLE_GENES if m[g]["median_rsem"] >= 10.0)
        cb2_gpr55_log2 = (
            m["CNR2"]["mean_log2_rsem_plus1"]
            + m["GPR55"]["mean_log2_rsem_plus1"]
            + m["TRPV2"]["mean_log2_rsem_plus1"]
        ) / 3.0

        raw_rows.append(
            {
                "gdc_project": proj,
                "tumor_name": tumor_name,
                "mondo_id": mondo_by_tumor[tumor_name],
                "compartment": comp,
                "tcga_n": n_samples,
                "antitumor_distinct_studies_count": len(distinct_studies),
                "antitumor_study_group_ids": distinct_studies,
                "antitumor_trial_ncts": antitumor_ncts,
                "supportive_care_trials_count_excluded_from_score": len(supportive_ncts),
                "experimental_antitumor_lit_count": primary_lit.records,
                "verified_receptor_rescue_ko_count": primary_lit.rescue,
                "concordant_target_validation_count": primary_lit.concordant,
                "experimental_antitumor_lit_count_with_preprints": preprint_lit.records,
                "verified_receptor_rescue_ko_count_with_preprints": preprint_lit.rescue,
                "concordant_target_validation_count_with_preprints": preprint_lit.concordant,
                "opentargets_official_therap_sum": round(ot_sum, 4),
                "opentargets_therap_n": ot_n,
                "opentargets_datatype_sums": ot_row["therapeutic_datatype_sums"],
                "opentargets_direct_official_therap_sum": round(direct_ot_sum, 4),
                "opentargets_direct_therap_n": direct_ot_n,
                "opentargets_direct_datatype_sums": ot_row["direct_therapeutic_datatype_sums"],
                "tcga_cnr1_med_rsem": m["CNR1"]["median_rsem"],
                "tcga_cnr2_med_rsem": m["CNR2"]["median_rsem"],
                "tcga_cnr2_p90_rsem": m["CNR2"]["p90_rsem"],
                "tcga_gpr55_med_rsem": m["GPR55"]["median_rsem"],
                "tcga_trpv2_med_rsem": m["TRPV2"]["median_rsem"],
                "tcga_pparg_med_rsem": m["PPARG"]["median_rsem"],
                "tcga_faah_med_rsem": m["FAAH"]["median_rsem"],
                "tcga_mgll_med_rsem": m["MGLL"]["median_rsem"],
                "tcga_abcb1_med_rsem": m["ABCB1"]["median_rsem"],
                "tcga_abcg2_med_rsem": m["ABCG2"]["median_rsem"],
                "tcga_actionable_mean_log2": round(mean_log2, 3),
                "tcga_targets_med_ge10": n_expr_ge10,
                "tcga_immune3_mean_log2": round(cb2_gpr55_log2, 3),
                "regimen_compatibility_rubric": REGIMEN_COMPATIBILITY_RUBRIC[proj],
            }
        )

    max_studies = max(r["antitumor_distinct_studies_count"] for r in raw_rows)
    max_lit_weighted = max(r["experimental_antitumor_lit_count"] + 2 * r["verified_receptor_rescue_ko_count"] for r in raw_rows)
    max_lit_weighted_with_preprints = max(
        r["experimental_antitumor_lit_count_with_preprints"] + 2 * r["verified_receptor_rescue_ko_count_with_preprints"]
        for r in raw_rows
    )
    max_ot = max(r["opentargets_official_therap_sum"] for r in raw_rows)
    max_direct_ot = max(r["opentargets_direct_official_therap_sum"] for r in raw_rows)

    ranked: list[dict[str, Any]] = []
    for r in raw_rows:
        result = score_row(
            r,
            lit_field="experimental_antitumor_lit_count",
            rescue_field="verified_receptor_rescue_ko_count",
            max_studies=max_studies,
            max_lit_weighted=max_lit_weighted,
            ot_field="opentargets_official_therap_sum",
            max_ot=max_ot,
        )
        r["subscores"] = result["subscores"]
        r["gate1_score_4comp_no_safety"] = result["raw4"]
        r["gate1_score_5comp_with_safety"] = result["raw5"]
        r["_sort_score_4comp"] = result["raw4"]
        r["_sort_score_5comp"] = result["raw5"]
        ranked.append(r)

    ranked.sort(key=lambda x: x["_sort_score_4comp"], reverse=True)
    for idx, r in enumerate(ranked, 1):
        r["rank_4comp_no_safety"] = idx

    by_5 = sorted(ranked, key=lambda x: x["_sort_score_5comp"], reverse=True)
    rank5_map = {r["gdc_project"]: idx for idx, r in enumerate(by_5, 1)}
    for r in ranked:
        r["rank_5comp_with_safety"] = rank5_map[r["gdc_project"]]
        del r["_sort_score_4comp"]
        del r["_sort_score_5comp"]

    stamped_ranked = [
        stamp_row_provenance(r, f"{r['gdc_project']}|{r['mondo_id']}", "in_silico", "antitumor", LICENSE_LANE_PERMISSIVE)
        for r in ranked
    ]

    preprint_snapshot = scenario_snapshot(
        raw_rows,
        lit_field="experimental_antitumor_lit_count_with_preprints",
        rescue_field="verified_receptor_rescue_ko_count_with_preprints",
        max_studies=max_studies,
        max_lit_weighted=max_lit_weighted_with_preprints,
        ot_field="opentargets_official_therap_sum",
        max_ot=max_ot,
    )
    direct_snapshot = scenario_snapshot(
        raw_rows,
        lit_field="experimental_antitumor_lit_count",
        rescue_field="verified_receptor_rescue_ko_count",
        max_studies=max_studies,
        max_lit_weighted=max_lit_weighted,
        ot_field="opentargets_direct_official_therap_sum",
        max_ot=max_direct_ot,
    )
    combined_snapshot = scenario_snapshot(
        raw_rows,
        lit_field="experimental_antitumor_lit_count_with_preprints",
        rescue_field="verified_receptor_rescue_ko_count_with_preprints",
        max_studies=max_studies,
        max_lit_weighted=max_lit_weighted_with_preprints,
        ot_field="opentargets_direct_official_therap_sum",
        max_ot=max_direct_ot,
    )
    primary_snapshot = scenario_snapshot(
        raw_rows,
        lit_field="experimental_antitumor_lit_count",
        rescue_field="verified_receptor_rescue_ko_count",
        max_studies=max_studies,
        max_lit_weighted=max_lit_weighted,
        ot_field="opentargets_official_therap_sum",
        max_ot=max_ot,
    )
    ferro_case = {
        "pmid": FERRO_2018_PMID,
        "classification": PERTURBATION_CONCORDANT,
        "rescue_bonus_applied": False,
        "applied_in_primary_score": True,
        "definition": (
            "GPR55 knockout or antagonism together with CBD and gemcitabine is concordant target validation, "
            "not a knockout that reverses a cannabinoid effect, and it does not receive the rescue/KO bonus. "
            "The scores in this case are the primary scores."
        ),
        **primary_snapshot,
    }

    brca_raw = next(r for r in raw_rows if r["gdc_project"] == "TCGA-BRCA")
    paad_raw = next(r for r in raw_rows if r["gdc_project"] == "TCGA-PAAD")
    brca_components = score_row(
        brca_raw,
        lit_field="experimental_antitumor_lit_count",
        rescue_field="verified_receptor_rescue_ko_count",
        max_studies=max_studies,
        max_lit_weighted=max_lit_weighted,
        ot_field="opentargets_official_therap_sum",
        max_ot=max_ot,
    )["subscores"]
    paad_components = score_row(
        paad_raw,
        lit_field="experimental_antitumor_lit_count",
        rescue_field="verified_receptor_rescue_ko_count",
        max_studies=max_studies,
        max_lit_weighted=max_lit_weighted,
        ot_field="opentargets_official_therap_sum",
        max_ot=max_ot,
    )["subscores"]

    def ot_break_even(scheme: int) -> dict[str, Any]:
        if scheme == 4:
            non_ot = (
                0.25 * (brca_components["antitumor_intent_trial_activity"] - paad_components["antitumor_intent_trial_activity"])
                + 0.25 * (brca_components["peer_reviewed_experimental_literature"] - paad_components["peer_reviewed_experimental_literature"])
                + 0.30 * (brca_components["bulk_tcga_rna_expression"] - paad_components["bulk_tcga_rna_expression"])
            )
            non_ot_weight = 0.80
            current_weight = 0.20
        else:
            non_ot = (
                0.20 * (brca_components["antitumor_intent_trial_activity"] - paad_components["antitumor_intent_trial_activity"])
                + 0.20 * (brca_components["peer_reviewed_experimental_literature"] - paad_components["peer_reviewed_experimental_literature"])
                + 0.25 * (brca_components["bulk_tcga_rna_expression"] - paad_components["bulk_tcga_rna_expression"])
                + 0.20 * (brca_components["regimen_ddi_compatibility"] - paad_components["regimen_ddi_compatibility"])
            )
            non_ot_weight = 0.85
            current_weight = 0.15
        normalized_non_ot = non_ot / non_ot_weight
        ot_delta = brca_components["opentargets_official_with_indirect"] - paad_components["opentargets_official_with_indirect"]
        threshold = -normalized_non_ot / (ot_delta - normalized_non_ot)
        return {
            "current_ot_weight": current_weight,
            "break_even_ot_weight": threshold,
            "leader_below_break_even": "TCGA-PAAD" if normalized_non_ot < 0 else "TCGA-BRCA",
            "leader_above_break_even": "TCGA-BRCA" if ot_delta > normalized_non_ot else "TCGA-PAAD",
        }

    peripheral_ranked = [r for r in ranked if r["compartment"] == "peripheral"]
    working_pick = peripheral_ranked[0]
    alternate = peripheral_ranked[1]
    scenario_leaders = {
        primary_snapshot["peripheral_leader_4comp"],
        primary_snapshot["peripheral_leader_5comp"],
        preprint_snapshot["peripheral_leader_4comp"],
        preprint_snapshot["peripheral_leader_5comp"],
        direct_snapshot["peripheral_leader_4comp"],
        direct_snapshot["peripheral_leader_5comp"],
        combined_snapshot["peripheral_leader_4comp"],
        combined_snapshot["peripheral_leader_5comp"],
        ferro_case["peripheral_leader_4comp"],
        ferro_case["peripheral_leader_5comp"],
    }
    scenario_leaders.discard("tie")
    separation = separation_from_leaders(scenario_leaders)
    if separation == SEPARATION_WITHIN_SENSITIVITY_BAND:
        peripheral_reason = (
            "The Breast/PDAC pair does not keep one leader across the primary 4-component score, "
            "the 5-component score, and the prespecified sensitivity cases, so the separation stays inside the sensitivity band."
        )
    else:
        peripheral_reason = "Prespecified sensitivities keep a single peripheral leader."
    gate1_decision = {
        "cns_lock": {"gdc_project": "TCGA-GBM", "status": "locked"},
        "peripheral": {
            "status": PERIPHERAL_STATUS_PROVISIONAL,
            "separation": separation,
            "leader_4comp": primary_snapshot["peripheral_leader_4comp"],
            "leader_5comp": primary_snapshot["peripheral_leader_5comp"],
            "working_pick": working_pick["gdc_project"],
            "alternate": alternate["gdc_project"],
            "basis": "4-component order is the primary sort. It is not a hard peripheral lock.",
            "reason": peripheral_reason,
        },
        "gate2_requirement": "Run both peripheral candidates through the same prespecified Phase 3 / Gate 2 comparison before a hard peripheral lock.",
        "sensitivity_leaders": {
            "including_preprints": {
                "leader_4comp": preprint_snapshot["peripheral_leader_4comp"],
                "leader_5comp": preprint_snapshot["peripheral_leader_5comp"],
            },
            "direct_opentargets_only": {
                "leader_4comp": direct_snapshot["peripheral_leader_4comp"],
                "leader_5comp": direct_snapshot["peripheral_leader_5comp"],
            },
            "including_preprints_and_direct_opentargets": {
                "leader_4comp": combined_snapshot["peripheral_leader_4comp"],
                "leader_5comp": combined_snapshot["peripheral_leader_5comp"],
            },
            SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD: {
                "leader_4comp": ferro_case["peripheral_leader_4comp"],
                "leader_5comp": ferro_case["peripheral_leader_5comp"],
            },
        },
    }

    doc = {
        "schema_version": "3.1",
        "generated_utc": generated_utc,
        "score_display_policy": SCORE_DISPLAY_POLICY,
        "primary_scoring_policy": (
            "Peer-reviewed, direct-cannabinoid, antitumor-endpoint records only. Preprints are retained in a separate sensitivity case. "
            "Multi-tumor papers credit every explicitly studied cohort. Out-of-scope, indirect-only, supportive-care, and ICI-interaction records are excluded."
        ),
        "normalization_denominators": {
            "max_distinct_antitumor_studies": max_studies,
            "max_weighted_experimental_lit": max_lit_weighted,
            "max_weighted_experimental_lit_with_preprints": max_lit_weighted_with_preprints,
            "max_official_opentargets_therap_sum": round(max_ot, 4),
            "max_direct_opentargets_therap_sum": round(max_direct_ot, 4),
        },
        "scoring_weights_primary_4comp_no_safety": {
            "antitumor_intent_trial_activity": 0.25,
            "peer_reviewed_experimental_literature": 0.25,
            "opentargets_official_with_indirect": 0.20,
            "bulk_tcga_rna_expression": 0.30,
        },
        "scoring_weights_sensitivity_5comp_with_safety": {
            "antitumor_intent_trial_activity": 0.20,
            "peer_reviewed_experimental_literature": 0.20,
            "opentargets_official_with_indirect": 0.15,
            "bulk_tcga_rna_expression": 0.25,
            "regimen_ddi_compatibility": 0.20,
        },
        "supportive_care_separation_note": (
            "Antitumor-intent clinical studies and experimental antitumor literature are scored separately from supportive-care evidence. "
            "Supportive-care trials (weight 0.00) are tracked in supportive_care_trials_count_excluded_from_score. "
            "ICI-interaction records use endpoint_class=ici_interaction and are not counted as antitumor efficacy."
        ),
        "opentargets_usage_note": (
            "The 12-target sum is a repository-defined gene-set statistic, not an Open Targets disease score. "
            "Default disease-side associations include ontology-descendant evidence; direct enableIndirect:false scores are reported as a sensitivity case. "
            "The former TNBC add-on was removed because the parent breast carcinoma association can already include TNBC descendant evidence."
        ),
        "sensitivity_cases": {
            "including_preprints": preprint_snapshot,
            "direct_opentargets_only": direct_snapshot,
            "including_preprints_and_direct_opentargets": combined_snapshot,
            SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD: ferro_case,
            "opentargets_weight_break_even": {
                "peripheral_pair": ["TCGA-BRCA", "TCGA-PAAD"],
                "four_component": ot_break_even(4),
                "five_component": ot_break_even(5),
            },
        },
        "gate1_decision": gate1_decision,
        "rankings": stamped_ranked,
    }
    return doc


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute reproducible Gate 1 rankings (objective 4-component primary + 5-component safety sensitivity).")
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()
    doc = build_ranking_document(args.output_dir, utc_now_iso())
    (args.output_dir / "2e_gate1_ranking_table.json").write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    ferro = doc["sensitivity_cases"][SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD]
    print(
        "2e complete: full-precision Gate 1 rankings; "
        f"ferro rescue bonus withheld leaders {ferro['peripheral_leader_4comp']} / {ferro['peripheral_leader_5comp']}"
    )
    for row in doc["rankings"]:
        print(
            f"  4c#{row['rank_4comp_no_safety']:2d} ({display_rounded(row['gate1_score_4comp_no_safety'], DISPLAY_TOTAL_PLACES):>5}) | "
            f"5c#{row['rank_5comp_with_safety']:2d} ({display_rounded(row['gate1_score_5comp_with_safety'], DISPLAY_TOTAL_PLACES):>5}) | "
            f"{row['gdc_project']:9s} | CT={row['antitumor_distinct_studies_count']} | "
            f"Lit={row['experimental_antitumor_lit_count']:2d}({row['verified_receptor_rescue_ko_count']}) | "
            f"full4={row['gate1_score_4comp_no_safety']!r} full5={row['gate1_score_5comp_with_safety']!r}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

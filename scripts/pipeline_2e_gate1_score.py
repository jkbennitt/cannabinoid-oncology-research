#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    LICENSE_LANE_PERMISSIVE,
    stamp_row_provenance,
    utc_now_iso,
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


def compute_regimen_safety_score(proj: str) -> float:
    r = REGIMEN_COMPATIBILITY_RUBRIC[proj]
    score = 1.0 - r["cyp_transporter_penalty"] - r["ici_1l_overlap_penalty"] - r["hepatic_baseline_penalty"]
    return round(max(0.0, min(1.0, score)), 3)


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute reproducible Gate 1 rankings (objective 4-component primary + 5-component safety sensitivity).")
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()

    out = args.output_dir
    now = utc_now_iso()

    t1a = json.loads((out / "1a_tumor_tissue_ontologies.json").read_text(encoding="utf-8"))
    t1b = json.loads((out / "1b_clinical_trials.json").read_text(encoding="utf-8"))
    t1c = json.loads((out / "1c_literature_mechanisms_ici.json").read_text(encoding="utf-8"))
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

    exp_antitumor_lit = [
        r for r in t1c
        if not r.get("is_review_or_editorial")
        and r.get("evidence_tier") in ("in_vitro", "in_vivo", "clinical")
        and r.get("endpoint_class") == "antitumor"
    ]

    raw_rows: list[dict[str, Any]] = []
    for proj, tumor_name, comp, bucket in COHORT_SPECS:
        m = tcga_by_proj[proj]
        n_samples = m["CNR2"]["mrna_sample_count"]

        distinct_studies = sorted(antitumor_study_groups_by_proj.get(proj, set()))
        antitumor_ncts = sorted(antitumor_ncts_by_proj.get(proj, set()))
        supportive_ncts = sorted(supportive_ncts_by_proj.get(proj, set()))

        if proj == "TCGA-LGG":
            lit_recs = [
                r for r in exp_antitumor_lit
                if r["primary_tumor"] == "glioblastoma_or_cns"
                and ("low-grade" in r["title"].lower() or "astrocytoma" in r["title"].lower())
            ]
        else:
            lit_recs = [r for r in exp_antitumor_lit if r["primary_tumor"] == bucket]

        lit_count = len(lit_recs)
        lit_rescue = sum(1 for r in lit_recs if r.get("receptor_rescue_or_ko_verified"))

        ot_row = ot_by_tumor[tumor_name]
        ot_sum = float(ot_row["sum_official_therapeutic_ot_score"])
        ot_n = int(ot_row["therapeutic_targets_associated"])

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
                "experimental_antitumor_lit_count": lit_count,
                "verified_receptor_rescue_ko_count": lit_rescue,
                "opentargets_official_therap_sum": round(ot_sum, 4),
                "opentargets_therap_n": ot_n,
                "opentargets_datatype_sums": ot_row["therapeutic_datatype_sums"],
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
    max_ot = max(r["opentargets_official_therap_sum"] for r in raw_rows)

    ranked: list[dict[str, Any]] = []
    for r in raw_rows:
        s_clin = math.log1p(r["antitumor_distinct_studies_count"]) / math.log1p(max_studies) if max_studies > 0 else 0.0
        s_lit = (
            math.log1p(r["experimental_antitumor_lit_count"] + 2 * r["verified_receptor_rescue_ko_count"])
            / math.log1p(max_lit_weighted)
            if max_lit_weighted > 0
            else 0.0
        )
        s_ot = r["opentargets_official_therap_sum"] / max_ot if max_ot > 0 else 0.0
        s_somatic = min(
            1.0,
            0.55 * (r["tcga_actionable_mean_log2"] / 8.0)
            + 0.25 * (r["tcga_targets_med_ge10"] / 9.0)
            + 0.20 * (r["tcga_immune3_mean_log2"] / 8.0),
        )
        s_safety = compute_regimen_safety_score(r["gdc_project"])

        score_4comp = round(100.0 * (0.25 * s_clin + 0.25 * s_lit + 0.20 * s_ot + 0.30 * s_somatic), 2)
        score_5comp = round(100.0 * (0.20 * s_clin + 0.20 * s_lit + 0.15 * s_ot + 0.25 * s_somatic + 0.20 * s_safety), 2)

        r["subscores"] = {
            "clinical_antitumor": round(s_clin, 3),
            "experimental_literature": round(s_lit, 3),
            "opentargets_official": round(s_ot, 3),
            "somatic_tcga": round(s_somatic, 3),
            "regimen_ddi_compatibility": round(s_safety, 3),
        }
        r["gate1_score_4comp_no_safety"] = score_4comp
        r["gate1_score_5comp_with_safety"] = score_5comp
        ranked.append(r)

    ranked.sort(key=lambda x: x["gate1_score_4comp_no_safety"], reverse=True)
    for idx, r in enumerate(ranked, 1):
        r["rank_4comp_no_safety"] = idx

    by_5 = sorted(ranked, key=lambda x: x["gate1_score_5comp_with_safety"], reverse=True)
    rank5_map = {r["gdc_project"]: idx for idx, r in enumerate(by_5, 1)}
    for r in ranked:
        r["rank_5comp_with_safety"] = rank5_map[r["gdc_project"]]

    stamped_ranked = [
        stamp_row_provenance(r, f"{r['gdc_project']}|{r['mondo_id']}", "in_silico", "antitumor", LICENSE_LANE_PERMISSIVE)
        for r in ranked
    ]

    tnbc_ot = ot_by_tumor["triple-negative breast cancer"]
    brca_row = next(r for r in stamped_ranked if r["gdc_project"] == "TCGA-BRCA")
    brca_tnbc_ot_sum = round(brca_row["opentargets_official_therap_sum"] + 0.5 * tnbc_ot["sum_official_therapeutic_ot_score"], 4)
    brca_tnbc_s_ot = min(1.0, brca_tnbc_ot_sum / max_ot)
    brca_sub = brca_row["subscores"]
    brca_tnbc_4comp = round(
        100.0 * (0.25 * brca_sub["clinical_antitumor"] + 0.25 * brca_sub["experimental_literature"] + 0.20 * brca_tnbc_s_ot + 0.30 * brca_sub["somatic_tcga"]),
        2,
    )
    brca_tnbc_5comp = round(
        100.0
        * (
            0.20 * brca_sub["clinical_antitumor"]
            + 0.20 * brca_sub["experimental_literature"]
            + 0.15 * brca_tnbc_s_ot
            + 0.25 * brca_sub["somatic_tcga"]
            + 0.20 * brca_sub["regimen_ddi_compatibility"]
        ),
        2,
    )

    doc = {
        "schema_version": "2.0",
        "generated_utc": now,
        "normalization_denominators": {
            "max_distinct_antitumor_studies": max_studies,
            "max_weighted_experimental_lit": max_lit_weighted,
            "max_official_opentargets_therap_sum": round(max_ot, 4),
        },
        "scoring_weights_primary_4comp_no_safety": {
            "clinical_antitumor": 0.25,
            "experimental_literature": 0.25,
            "opentargets_official": 0.20,
            "somatic_tcga": 0.30,
        },
        "scoring_weights_sensitivity_5comp_with_safety": {
            "clinical_antitumor": 0.20,
            "experimental_literature": 0.20,
            "opentargets_official": 0.15,
            "somatic_tcga": 0.25,
            "regimen_ddi_compatibility": 0.20,
        },
        "supportive_care_separation_note": (
            "Antitumor-intent clinical studies and experimental antitumor literature are scored separately from supportive-care evidence. "
            "Supportive-care trials (weight 0.00) are tracked in supportive_care_trials_count_excluded_from_score; reviews/editorials and supportive-care papers are excluded from experimental_antitumor_lit_count."
        ),
        "sensitivity_cases": {
            "breast_with_tnbc_mondo_0005494_addon": {
                "note": "Reported separately for transparency; NOT included in primary TCGA-BRCA score.",
                "tnbc_official_ot_sum": tnbc_ot["sum_official_therapeutic_ot_score"],
                "brca_plus_half_tnbc_ot_sum": brca_tnbc_ot_sum,
                "score_4comp_no_safety": brca_tnbc_4comp,
                "score_5comp_with_safety": brca_tnbc_5comp,
            }
        },
        "rankings": stamped_ranked,
    }

    (out / "2e_gate1_ranking_table.json").write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    print("2e complete: Gate 1 rankings (4-comp objective + 5-comp safety sensitivity):")
    for r in stamped_ranked:
        print(
            f"  4c#{r['rank_4comp_no_safety']:2d} ({r['gate1_score_4comp_no_safety']:5.2f}) | "
            f"5c#{r['rank_5comp_with_safety']:2d} ({r['gate1_score_5comp_with_safety']:5.2f}) | "
            f"{r['gdc_project']:9s} | CT={r['antitumor_distinct_studies_count']} | "
            f"Lit={r['experimental_antitumor_lit_count']:2d}({r['verified_receptor_rescue_ko_count']}) | "
            f"OT={r['opentargets_official_therap_sum']:.4f} | Log2={r['tcga_actionable_mean_log2']:.3f} | "
            f"Safe={r['subscores']['regimen_ddi_compatibility']:.2f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

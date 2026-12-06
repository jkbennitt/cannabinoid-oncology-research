#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    LICENSE_LANE_PERMISSIVE,
    stamp_row_provenance,
    utc_now_iso,
)

MAX_TARGET_BINDING_NM = 1000.0
MAX_CELLULAR_IC50_NM = 5000.0
MIN_NORMAL_CELL_SELECTIVITY_INDEX = 3.0
DIRECT_TARGET_ASSAYS = frozenset({"Ki", "Kd", "EC50_receptor", "IC50_enzyme"})
REFERENCE_PROBE_IDS = frozenset({"sr141716a", "sr144528", "am630"})
LIPOPHILIC_ARTIFACT_THRESHOLD_NM = 10000.0
SENSITIVITY_BAND_5COMP_POINTS = 2.0


def evaluate_gate2_row(
    *,
    assay_type: str,
    value_nm: float,
    antagonist_or_ko_verified: bool,
    normal_cell_selectivity_index: float | None,
    pains_alerts: int,
) -> tuple[str, str]:
    if pains_alerts > 0:
        return "reject", f"PAINS structural alerts present ({pains_alerts})"
    if assay_type in DIRECT_TARGET_ASSAYS:
        if value_nm <= MAX_TARGET_BINDING_NM:
            return "pass", f"Direct human target potency {value_nm:.2f} nM <= {MAX_TARGET_BINDING_NM:.0f} nM and PAINS-clean"
        return "reject", f"Target potency {value_nm:.1f} nM exceeds {MAX_TARGET_BINDING_NM:.1f} nM Gate 2 cutoff"
    if value_nm > MAX_CELLULAR_IC50_NM:
        return "reject", f"Cellular IC50 {value_nm:.1f} nM exceeds {MAX_CELLULAR_IC50_NM:.1f} nM lipophilic artifact cutoff"
    if not antagonist_or_ko_verified:
        return "reject", "Cellular hit lacks receptor-antagonist or CRISPR-KO specificity rescue"
    if normal_cell_selectivity_index is None:
        return "reject", "Missing matched non-malignant control selectivity index"
    if normal_cell_selectivity_index <= MIN_NORMAL_CELL_SELECTIVITY_INDEX:
        return (
            "reject",
            f"Normal-cell selectivity index {normal_cell_selectivity_index:.2f} does not exceed {MIN_NORMAL_CELL_SELECTIVITY_INDEX:.1f}",
        )
    return "pass", f"Cellular IC50 {value_nm:.1f} nM <= 5000 nM with rescue and SI {normal_cell_selectivity_index:.2f} > 3.0"


def classify_track(comp_id: str, best_target: str | None, sel: float | None, cns_mpo: float) -> str:
    if comp_id in REFERENCE_PROBE_IDS:
        return "reference_antagonist_probe"
    if sel is not None and sel >= 10.0 and best_target == "CNR2":
        return "peripheral_cb2_selective_and_cns_microenv"
    if best_target == "CNR2" and sel is None:
        return "peripheral_cb2_selective"
    if best_target in ("GPR55", "TRPM8", "TRPA1", "TRPV1", "CNR1") and cns_mpo >= 3.3:
        return "dual_cns_and_peripheral_target"
    return "peripheral_or_tool_probe"


def summarize_cohort_pathway_evidence(
    cohort: str,
    pathway_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    rows = [r for r in pathway_rows if r["tumor_cohort"] == cohort]
    countable_rows = [
        r
        for r in rows
        if r.get("include_in_antitumor_pathway_counts", False)
        and r.get("endpoint_class") == "antitumor"
        and r.get("antitumor_efficacy_evidence", False)
    ]
    in_vivo_rows = [r for r in countable_rows if r["evidence_tier"] == "in_vivo"]
    in_vivo_rescue_lib = [
        r for r in in_vivo_rows if r["in_vivo_rescue_verified"] and r["library_compound_matched"]
    ]
    in_vitro_rescue = [
        r for r in countable_rows if r["evidence_tier"] == "in_vitro" and r["in_vitro_rescue_verified"]
    ]
    axes = sorted(
        {
            r["target_axis"]
            for r in countable_rows
            if r["mechanism_direction"] != "receptor_crosstalk_caveat"
        }
    )
    entries = [
        {
            "record_id": r["record_id"],
            "source_id": r["provenance"]["source_id"],
            "year": r["year"],
            "target_axis": r["target_axis"],
            "mechanism_direction": r["mechanism_direction"],
            "evidence_tier": r["evidence_tier"],
            "endpoint_class": r["endpoint_class"],
            "library_compound_matched": r["library_compound_matched"],
            "in_vitro_rescue_verified": r["in_vitro_rescue_verified"],
            "in_vivo_rescue_verified": r["in_vivo_rescue_verified"],
            "include_in_antitumor_pathway_counts": r["include_in_antitumor_pathway_counts"],
            "model_summary": r["model_summary"],
        }
        for r in rows
    ]
    return {
        "count_interpretation": "curated_rows_only_not_systematic_review",
        "curated_pathway_rows_count": len(rows),
        "antitumor_pathway_studies_count": len(countable_rows),
        "excluded_from_antitumor_pathway_counts": [
            r["provenance"]["source_id"] for r in rows if r not in countable_rows
        ],
        "in_vivo_antagonist_rescue_library_count": len(in_vivo_rescue_lib),
        "in_vivo_antagonist_rescue_library_refs": [r["provenance"]["source_id"] for r in in_vivo_rescue_lib],
        "in_vivo_pathway_studies_count": len(in_vivo_rows),
        "in_vitro_rescue_studies_count": len(in_vitro_rescue),
        "target_axes_evidenced": axes,
        "pathway_evidence_entries": entries,
    }


def _metric_leader(
    paad_value: float,
    brca_value: float,
    paad_name: str = "TCGA-PAAD",
    brca_name: str = "TCGA-BRCA",
) -> str | None:
    if paad_value > brca_value:
        return paad_name
    if brca_value > paad_value:
        return brca_name
    return None


def _format_metric_comparison(
    label: str,
    paad_value: float,
    brca_value: float,
    places: int,
) -> str:
    if paad_value > brca_value:
        return f"TCGA-PAAD leads {label} ({paad_value:.{places}f} vs {brca_value:.{places}f})"
    if brca_value > paad_value:
        return f"TCGA-BRCA leads {label} ({brca_value:.{places}f} vs {paad_value:.{places}f})"
    return f"{label} is tied ({paad_value:.{places}f} vs {brca_value:.{places}f})"


def _format_rescue_comparison(
    paad_count: int,
    brca_count: int,
    paad_refs: list[str],
    brca_refs: list[str],
) -> str:
    paad_ref_text = ", ".join(paad_refs) if paad_refs else "none"
    brca_ref_text = ", ".join(brca_refs) if brca_refs else "none"
    refs = f"; TCGA-PAAD refs: {paad_ref_text}; TCGA-BRCA refs: {brca_ref_text}"
    if paad_count > brca_count:
        return f"TCGA-PAAD leads in-vivo antagonist-rescued library studies ({paad_count} vs {brca_count}{refs})"
    if brca_count > paad_count:
        return f"TCGA-BRCA leads in-vivo antagonist-rescued library studies ({brca_count} vs {paad_count}{refs})"
    return f"in-vivo antagonist-rescued library studies are tied ({paad_count} vs {brca_count}{refs})"


def derive_peripheral_decision(
    paad_metrics: dict[str, Any],
    brca_metrics: dict[str, Any],
) -> dict[str, Any]:
    paad_4c = float(paad_metrics["gate1_4comp_no_safety"])
    brca_4c = float(brca_metrics["gate1_4comp_no_safety"])
    paad_5c = float(paad_metrics["gate1_5comp_with_safety"])
    brca_5c = float(brca_metrics["gate1_5comp_with_safety"])
    paad_ddi = float(paad_metrics["regimen_ddi_compatibility"])
    brca_ddi = float(brca_metrics["regimen_ddi_compatibility"])
    paad_rna = float(paad_metrics["bulk_tcga_rna_subscore"])
    brca_rna = float(brca_metrics["bulk_tcga_rna_subscore"])
    paad_rescue = int(paad_metrics["in_vivo_antagonist_rescue_library_count"])
    brca_rescue = int(brca_metrics["in_vivo_antagonist_rescue_library_count"])
    paad_refs = list(paad_metrics.get("in_vivo_antagonist_rescue_library_refs", []))
    brca_refs = list(brca_metrics.get("in_vivo_antagonist_rescue_library_refs", []))

    diff_5c = paad_5c - brca_5c
    paad_strictly_dominant = (
        ((paad_4c > brca_4c and paad_5c > brca_5c) or diff_5c > SENSITIVITY_BAND_5COMP_POINTS)
        and paad_ddi >= brca_ddi
        and paad_rescue >= brca_rescue
    )
    brca_strictly_dominant = (
        ((brca_4c > paad_4c and brca_5c > paad_5c) or (-diff_5c) > SENSITIVITY_BAND_5COMP_POINTS)
        and brca_ddi >= paad_ddi
        and brca_rescue >= paad_rescue
    )

    ddi_leader = _metric_leader(paad_ddi, brca_ddi)
    g1_4c_leader = _metric_leader(paad_4c, brca_4c)
    g1_5c_leader = _metric_leader(paad_5c, brca_5c)
    rna_leader = _metric_leader(paad_rna, brca_rna)
    rescue_leader = _metric_leader(float(paad_rescue), float(brca_rescue))

    if paad_strictly_dominant:
        disposition = "recommended_pending_maintainer_approval"
        recommended_pick: str | None = "TCGA-PAAD"
        alternate: str | None = "TCGA-BRCA"
    elif brca_strictly_dominant:
        disposition = "recommended_pending_maintainer_approval"
        recommended_pick = "TCGA-BRCA"
        alternate = "TCGA-PAAD"
    else:
        disposition = "within_band_pending_maintainer_approval"
        recommended_pick = None
        alternate = None

    if recommended_pick is None:
        opening = (
            f"TCGA-PAAD and TCGA-BRCA remain within the Gate 1/Gate 2 sensitivity band "
            f"(PAAD-minus-BRCA 5-component gap {diff_5c:+.2f} pts; no hard pick forced)"
        )
    else:
        opening = f"{recommended_pick} is the rule-derived recommendation pending maintainer approval"

    comparisons = "; ".join(
        [
            _format_metric_comparison(
                "Gate 1 5-component safety-adjusted score", paad_5c, brca_5c, 2
            ),
            _format_metric_comparison(
                "Gate 1 4-component score", paad_4c, brca_4c, 2
            ),
            _format_metric_comparison(
                "regimen DDI/ICI compatibility", paad_ddi, brca_ddi, 2
            ),
            _format_metric_comparison(
                "bulk TCGA target RNA subscore", paad_rna, brca_rna, 4
            ),
            _format_rescue_comparison(paad_rescue, brca_rescue, paad_refs, brca_refs),
        ]
    )
    rationale = (
        f"{opening}. {comparisons}. "
        f"Regimen context: PDAC gemcitabine monotherapy uses non-CYP CDA clearance and 1L ICI is restricted "
        f"to the MSI-H/dMMR subset; BRCA includes paclitaxel/tamoxifen/everolimus CYP/P-gp overlap and "
        f"PD-L1+ TNBC pembrolizumab exposure. "
        f"Bulk-RNA detail: CNR2 p90 {paad_metrics['tcga_cnr2_p90_rsem']:.2f} vs "
        f"{brca_metrics['tcga_cnr2_p90_rsem']:.2f}, GPR55 {paad_metrics['tcga_gpr55_med_rsem']:.2f} vs "
        f"{brca_metrics['tcga_gpr55_med_rsem']:.2f}, TRPV2 {paad_metrics['tcga_trpv2_med_rsem']:.2f} vs "
        f"{brca_metrics['tcga_trpv2_med_rsem']:.2f} (PAAD vs BRCA). "
        f"Ferro 2018 PMID:30061636 GPR55 loss-of-function runs opposite to CB2 agonism, and "
        f"Carracedo 2006 / Karelia 2024 rescues are in vitro. "
        f"Pathway/axis and total in-vivo study counts are curation-coverage metadata, not a balanced "
        f"systematic review, and are not used as comparative evidence. "
        f"Within BRCA, PMID:25855725 HER2-CB2 crosstalk is scoped strictly to the HER2+ subtype, "
        f"where Caffarel 2010 (PMID:20649976) also reports THC/JWH-133 agonist inhibition in MMTV-neu."
    )

    return {
        "disposition": disposition,
        "recommended_pick": recommended_pick,
        "alternate": alternate,
        "ddi_ici_differentiator_leader": ddi_leader,
        "gate1_4comp_and_invivo_rescue_leader": g1_4c_leader,
        "gate1_4comp_leader": g1_4c_leader,
        "gate1_5comp_leader": g1_5c_leader,
        "bulk_rna_leader": rna_leader,
        "in_vivo_rescue_leader": rescue_leader,
        "sensitivity_band_5comp_points": SENSITIVITY_BAND_5COMP_POINTS,
        "recommendation_rationale": rationale,
    }

def build_peripheral_comparison(
    ranking_doc: dict[str, Any],
    bio_doc: dict[str, Any],
    named_decisions: list[dict[str, Any]],
) -> dict[str, Any]:
    by_proj = {r["gdc_project"]: r for r in ranking_doc["rankings"]}
    brca = by_proj["TCGA-BRCA"]
    paad = by_proj["TCGA-PAAD"]
    pathway_rows = bio_doc["preclinical_pathway_evidence"]
    advancing_named = [r for r in named_decisions if r["verdict"] == "advance"]
    adv_cb2 = [r for r in advancing_named if r["cb2_median_nm"] is not None and r["cb2_median_nm"] <= 1000.0]
    adv_gpr55 = [r for r in advancing_named if (r["pharmacodynamic_targets"].get("GPR55") or {}).get("median_nm", 1e9) <= 1000.0]

    paad_pathway = summarize_cohort_pathway_evidence("TCGA-PAAD", pathway_rows)
    brca_pathway = summarize_cohort_pathway_evidence("TCGA-BRCA", pathway_rows)

    paad_metrics = {
        "gate1_4comp_no_safety": paad["gate1_score_4comp_no_safety"],
        "gate1_5comp_with_safety": paad["gate1_score_5comp_with_safety"],
        "regimen_ddi_compatibility": paad["subscores"]["regimen_ddi_compatibility"],
        "bulk_tcga_rna_subscore": paad["subscores"]["bulk_tcga_rna_expression"],
        "tcga_cnr2_p90_rsem": paad["tcga_cnr2_p90_rsem"],
        "tcga_gpr55_med_rsem": paad["tcga_gpr55_med_rsem"],
        "tcga_trpv2_med_rsem": paad["tcga_trpv2_med_rsem"],
        "tcga_pparg_med_rsem": paad["tcga_pparg_med_rsem"],
        "gate2_advancing_cb2_ligands": len(adv_cb2),
        "gate2_advancing_gpr55_ligands": len(adv_gpr55),
        **paad_pathway,
        "oncology_regimen_notes": (
            "Gemcitabine monotherapy undergoes non-CYP CDA clearance; PD-1 ICI restricted to MSI-H/dMMR subset "
            "(primary DDI/ICI differentiator over TNBC); CYP3A4/ABCG2 caveat applies if combined with FOLFIRINOX irinotecan."
        ),
    }
    brca_metrics = {
        "gate1_4comp_no_safety": brca["gate1_score_4comp_no_safety"],
        "gate1_5comp_with_safety": brca["gate1_score_5comp_with_safety"],
        "regimen_ddi_compatibility": brca["subscores"]["regimen_ddi_compatibility"],
        "bulk_tcga_rna_subscore": brca["subscores"]["bulk_tcga_rna_expression"],
        "tcga_cnr2_p90_rsem": brca["tcga_cnr2_p90_rsem"],
        "tcga_gpr55_med_rsem": brca["tcga_gpr55_med_rsem"],
        "tcga_trpv2_med_rsem": brca["tcga_trpv2_med_rsem"],
        "tcga_pparg_med_rsem": brca["tcga_pparg_med_rsem"],
        "gate2_advancing_cb2_ligands": len(adv_cb2),
        "gate2_advancing_gpr55_ligands": len(adv_gpr55),
        **brca_pathway,
        "oncology_regimen_and_target_caveats": (
            "HER2+ subtype caveat only: PMID:25855725 reports endogenous HER2-CB2 pro-oncogenic crosstalk and heteromers in HER2+ BRCA "
            "(contrast with Caffarel 2010 PMID:20649976 showing THC/JWH-133 agonist inhibition in the same MMTV-neu model; does not apply cohort-wide to TNBC/ER+). "
            "Regimen caveat: higher 1L PD-L1+ TNBC pembrolizumab ICI blunting overlap (PMID:35383142, PMID:30670598, PMID:32872248) and paclitaxel/tamoxifen/everolimus CYP/P-gp DDI."
        ),
    }

    derived = derive_peripheral_decision(paad_metrics, brca_metrics)
    return {
        "disposition": derived["disposition"],
        "candidates": ["TCGA-BRCA", "TCGA-PAAD"],
        "recommended_pick": derived["recommended_pick"],
        "alternate": derived["alternate"],
        "ddi_ici_differentiator_leader": derived["ddi_ici_differentiator_leader"],
        "gate1_4comp_and_invivo_rescue_leader": derived["gate1_4comp_and_invivo_rescue_leader"],
        "gate1_4comp_leader": derived["gate1_4comp_leader"],
        "gate1_5comp_leader": derived["gate1_5comp_leader"],
        "bulk_rna_leader": derived["bulk_rna_leader"],
        "in_vivo_rescue_leader": derived["in_vivo_rescue_leader"],
        "sensitivity_band_5comp_points": derived["sensitivity_band_5comp_points"],
        "cns_locked_indication": "TCGA-GBM",
        "quantitative_comparison": {
            "TCGA-PAAD": paad_metrics,
            "TCGA-BRCA": brca_metrics,
        },
        "recommendation_rationale": derived["recommendation_rationale"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Execute Gate 2 specificity/artifact filter across Phase 3 compounds and series.")
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()

    now = utc_now_iso()
    lib_doc = json.loads((args.output_dir / "3a_compound_library.json").read_text(encoding="utf-8"))
    bio_doc = json.loads((args.output_dir / "3b_bioactivity_curated.json").read_text(encoding="utf-8"))
    series_doc = json.loads((args.output_dir / "3b_chembl_congeneric_series.json").read_text(encoding="utf-8"))
    admet_doc = json.loads((args.output_dir / "3c_admet_physchem.json").read_text(encoding="utf-8"))
    ranking_doc = json.loads((args.output_dir / "2e_gate1_ranking_table.json").read_text(encoding="utf-8"))

    admet_by_id = {a["id"]: a for a in admet_doc["named_compounds_admet"]}
    summary_by_id = {s["compound_id"]: s for s in bio_doc["compound_target_summaries"]}

    row_verdicts: dict[str, str] = {}
    passing_pd_compounds: dict[str, list[dict[str, Any]]] = {}
    for row in bio_doc["named_target_measurements"]:
        if row["target_category"] != "pharmacodynamic" or not row["exact_measurement"]:
            continue
        pains = admet_by_id[row["compound_id"]]["pains_alerts"]
        verdict, _ = evaluate_gate2_row(
            assay_type=row["assay_type"],
            value_nm=float(row["value_nm"]),
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=None,
            pains_alerts=pains,
        )
        row_verdicts[row["record_id"]] = verdict
        if verdict == "pass":
            passing_pd_compounds.setdefault(row["compound_id"], []).append(row)

    cellular_verdicts: list[dict[str, Any]] = []
    passing_cellular_compounds: dict[str, list[dict[str, Any]]] = {}
    for row in bio_doc["cellular_oncology_measurements"]:
        pains = admet_by_id[row["compound_id"]]["pains_alerts"]
        verdict, reason = evaluate_gate2_row(
            assay_type=row["assay_type"],
            value_nm=float(row["value_nm"]),
            antagonist_or_ko_verified=bool(row["antagonist_or_ko_verified"]),
            normal_cell_selectivity_index=row["normal_cell_selectivity_index"],
            pains_alerts=pains,
        )
        row_verdicts[row["record_id"]] = verdict
        if verdict == "pass":
            passing_cellular_compounds.setdefault(row["compound_id"], []).append(row)
        c_out = {
            "record_id": row["record_id"],
            "compound_id": row["compound_id"],
            "compound_name": row["compound_name"],
            "tumor_cohort": row["tumor_cohort"],
            "cell_line": row["cell_line"],
            "assay_type": row["assay_type"],
            "value_nm": row["value_nm"],
            "antagonist_or_ko_verified": row["antagonist_or_ko_verified"],
            "normal_cell_selectivity_index": row["normal_cell_selectivity_index"],
            "verdict": verdict,
            "is_lipophilic_artifact_band": row["assay_type"] == "IC50_cell" and row["value_nm"] > LIPOPHILIC_ARTIFACT_THRESHOLD_NM,
            "reason": reason,
            "source_id": row["provenance"]["source_id"],
        }
        stamp_row_provenance(c_out, row["provenance"]["source_id"], row["evidence_tier"], row["endpoint_class"], LICENSE_LANE_PERMISSIVE)
        cellular_verdicts.append(c_out)

    named_decisions: list[dict[str, Any]] = []
    for comp in lib_doc["compounds"]:
        cid = comp["id"]
        admet = admet_by_id[cid]
        summ = summary_by_id[cid]
        best_target = summ["best_human_pd_target"]
        best_nm = summ["best_human_pd_nm"]
        pains = admet["pains_alerts"]
        has_pd_pass = cid in passing_pd_compounds
        has_cell_pass = cid in passing_cellular_compounds

        if pains > 0:
            verdict = "discard"
            rationale = f"PAINS structural alerts present ({pains})"
            track = "discarded"
        elif (has_pd_pass and best_target is not None and best_nm is not None and best_nm <= MAX_TARGET_BINDING_NM) or has_cell_pass:
            if cid in REFERENCE_PROBE_IDS:
                verdict = "advance_reference_probe"
                rationale = f"Reference antagonist/inverse agonist {best_target} strict direct potency {best_nm:.2f} nM <= 1000 nM, PAINS-clean"
            elif has_pd_pass:
                verdict = "advance"
                rationale = f"Human {best_target} strict direct potency median {best_nm:.2f} nM <= 1000 nM, PAINS-clean"
            else:
                verdict = "advance"
                rationale = "Cellular IC50 <= 5000 nM with antagonist/KO rescue and normal-cell SI > 3, PAINS-clean"
            track = classify_track(cid, best_target, summ["cb2_over_cb1_selectivity"], admet["cns_mpo"])
        else:
            verdict = "discard"
            non_panel = summ["pharmacodynamic_targets"]
            if cid == "thca_a":
                rationale = (
                    "No strict direct-affinity (Ki/Kd/EC50_receptor/IC50_enzyme) 17-panel target <= 1000 nM "
                    "(functional IC50_receptor entries excluded from direct-target pass; CHEMBL4422692 CB1/CB2 flagged per PMID:28861508)"
                )
            elif non_panel:
                first_k, first_v = next(iter(non_panel.items()))
                rationale = f"No human 17-panel strict direct target <= 1000 nM (best curated target: {first_k} {first_v['median_nm']:.1f} nM > 1000 nM)"
            else:
                rationale = "No curated human 17-panel strict direct target <= 1000 nM and no rescued cellular IC50 <= 5000 nM (SI > 3)"
            track = "discarded"

        adme_flags = [
            f"{sym} ({info['median_nm']:.1f} nM)"
            for sym, info in sorted(summ["adme_ddi_targets"].items())
        ]
        dec_row = {
            "compound_id": cid,
            "name": comp["name"],
            "tier": comp["tier"],
            "inchikey": comp["inchikey"],
            "pubchem_cid": comp["pubchem_cid"],
            "chembl_id": comp["chembl_id"],
            "verdict": verdict,
            "track": track,
            "rationale": rationale,
            "best_human_pd_target": best_target,
            "best_human_pd_nm": best_nm,
            "cb2_median_nm": summ["cb2_median_nm"],
            "cb1_median_nm": summ["cb1_median_nm"],
            "cb2_over_cb1_selectivity": summ["cb2_over_cb1_selectivity"],
            "cns_mpo": admet["cns_mpo"],
            "gbm_cns_mpo_pass": admet["gbm_cns_mpo_pass"],
            "clogp": admet["clogp"],
            "ph74_formal_charge": admet["ph74_formal_charge"],
            "ph74_ionization_class": admet["ph74_ionization_class"],
            "pains_alerts": pains,
            "brenk_alerts": admet["brenk_alerts"],
            "sa_score": admet["sa_score"],
            "primary_cas": admet["primary_cas"],
            "has_pubchem_chemical_vendors": admet["has_pubchem_chemical_vendors"],
            "adme_ddi_flags": adme_flags,
            "pharmacodynamic_targets": summ["pharmacodynamic_targets"],
        }
        stamp_row_provenance(dec_row, comp["provenance"]["source_id"], "in_vitro", "antitumor" if verdict != "discard" else None, LICENSE_LANE_PERMISSIVE)
        named_decisions.append(dec_row)

    series_decisions: list[dict[str, Any]] = []
    for s in admet_doc["top_cb2_series_admet"]:
        verdict_raw, reason = evaluate_gate2_row(
            assay_type="Ki",
            value_nm=float(s["cnr2_ki_nm"]),
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=None,
            pains_alerts=int(s["pains_alerts"]),
        )
        verdict = "advance" if verdict_raw == "pass" else "discard"
        s_row = {
            "molecule_chembl_id": s["molecule_chembl_id"],
            "inchikey": s["inchikey"],
            "murcko_scaffold_smiles": s["murcko_scaffold_smiles"],
            "cnr2_ki_nm": s["cnr2_ki_nm"],
            "cnr1_ki_nm": s["cnr1_ki_nm"],
            "cb2_over_cb1_selectivity": s["cb2_over_cb1_selectivity"],
            "cns_mpo": s["cns_mpo"],
            "gbm_cns_mpo_pass": s["gbm_cns_mpo_pass"],
            "clogp": s["clogp"],
            "pains_alerts": s["pains_alerts"],
            "pains_alert_names": s["pains_alert_names"],
            "sa_score": s["sa_score"],
            "verdict": verdict,
            "rationale": reason,
        }
        stamp_row_provenance(s_row, f"{s['molecule_chembl_id']}|CNR2_KI", "in_vitro", None, LICENSE_LANE_PERMISSIVE)
        series_decisions.append(s_row)

    peripheral_comparison = build_peripheral_comparison(ranking_doc, bio_doc, named_decisions)

    cellular_rescue_si_rows = [
        row
        for row in bio_doc["cellular_oncology_measurements"]
        if row["antagonist_or_ko_verified"]
        and row["normal_cell_selectivity_index"] is not None
        and float(row["normal_cell_selectivity_index"]) > MIN_NORMAL_CELL_SELECTIVITY_INDEX
    ]
    cellular_branch_evidence = {
        "curated_cell_line_ic50_records": len(cellular_verdicts),
        "records_with_antagonist_or_ko_rescue": sum(
            1 for row in bio_doc["cellular_oncology_measurements"] if row["antagonist_or_ko_verified"]
        ),
        "records_with_rescue_and_si_gt_3": len(cellular_rescue_si_rows),
        "records_passing_cellular_branch": sum(1 for row in cellular_verdicts if row["verdict"] == "pass"),
        "branch_b_exercised": bool(cellular_rescue_si_rows),
        "advanceable_shortlist_basis": (
            "receptor_potency_and_cellular"
            if any(row["verdict"] == "pass" for row in cellular_verdicts)
            else "receptor_potency_only"
        ),
    }

    adv_leads = [r for r in named_decisions if r["verdict"] == "advance"]
    adv_probes = [r for r in named_decisions if r["verdict"] == "advance_reference_probe"]
    disc_named = [r for r in named_decisions if r["verdict"] == "discard"]
    adv_series = [r for r in series_decisions if r["verdict"] == "advance"]
    disc_series = [r for r in series_decisions if r["verdict"] == "discard"]

    doc = {
        "schema_version": "1.3",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "thresholds": {
            "max_target_binding_nm": MAX_TARGET_BINDING_NM,
            "max_cellular_ic50_nm": MAX_CELLULAR_IC50_NM,
            "min_normal_cell_selectivity_index": MIN_NORMAL_CELL_SELECTIVITY_INDEX,
            "max_pains_alerts": 0,
            "lipophilic_artifact_band_nm": LIPOPHILIC_ARTIFACT_THRESHOLD_NM,
        },
        "summary": {
            "named_total": len(named_decisions),
            "named_advance_leads": len(adv_leads),
            "named_advance_reference_probes": len(adv_probes),
            "named_discard": len(disc_named),
            "cellular_records_total": len(cellular_verdicts),
            "cellular_records_pass": sum(1 for c in cellular_verdicts if c["verdict"] == "pass"),
            "cellular_records_reject": sum(1 for c in cellular_verdicts if c["verdict"] == "reject"),
            "top50_cb2_series_advance": len(adv_series),
            "top50_cb2_series_discard_pains": len(disc_series),
            "top50_cb2_series_advance_cns_mpo_ge_4": sum(1 for s in adv_series if s["gbm_cns_mpo_pass"]),
            "congeneric_series_total_paired_cb2_cb1": series_doc["paired_cb2_cb1_compound_count"],
            "congeneric_series_cb2_selective_scaffolds": len(series_doc["top_cb2_selective_scaffolds"]),
        },
        "cellular_rescue_si_evidence": cellular_branch_evidence,
        "peripheral_indication_comparison": peripheral_comparison,
        "named_compound_decisions": named_decisions,
        "cellular_artifact_and_rescue_decisions": cellular_verdicts,
        "top_cb2_series_decisions": series_decisions,
        "row_verdicts": row_verdicts,
    }
    (args.output_dir / "3f_gate2_filter_results.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(f"STEP_3F_OK summary={doc['summary']}")
    print(
        f"PERIPHERAL_DERIVED disposition={peripheral_comparison['disposition']} "
        f"recommended_pick={peripheral_comparison['recommended_pick']} "
        f"ddi_leader={peripheral_comparison['ddi_ici_differentiator_leader']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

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
DIRECT_TARGET_ASSAYS = {"Ki", "Kd", "EC50_receptor", "IC50_receptor", "IC50_enzyme"}
REFERENCE_PROBE_IDS = {"sr141716a", "sr144528", "am630"}
LIPOPHILIC_ARTIFACT_THRESHOLD_NM = 10000.0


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


def build_peripheral_comparison(
    ranking_doc: dict[str, Any],
    cellular_verdicts: list[dict[str, Any]],
    named_decisions: list[dict[str, Any]],
) -> dict[str, Any]:
    by_proj = {r["gdc_project"]: r for r in ranking_doc["rankings"]}
    brca = by_proj["TCGA-BRCA"]
    paad = by_proj["TCGA-PAAD"]
    advancing_named = [r for r in named_decisions if r["verdict"] == "advance"]
    adv_cb2 = [r for r in advancing_named if r["cb2_median_nm"] is not None and r["cb2_median_nm"] <= 1000.0]
    adv_gpr55 = [r for r in advancing_named if (r["pharmacodynamic_targets"].get("GPR55") or {}).get("median_nm", 1e9) <= 1000.0]

    return {
        "disposition": "recommended_pending_maintainer_approval",
        "candidates": ["TCGA-BRCA", "TCGA-PAAD"],
        "recommended_pick": "TCGA-PAAD",
        "alternate": "TCGA-BRCA",
        "cns_locked_indication": "TCGA-GBM",
        "quantitative_comparison": {
            "TCGA-PAAD": {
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
                "in_vivo_rescue_anchors": [
                    "PMID:16818650 (Carracedo 2006: CB2 SR144528 & p8/ATF4/TRB3 siRNA rescue in MiaPaCa2/Panc1)",
                    "PMID:30061636 (Ferro 2018: Gpr55 KO phenocopies CBD + gemcitabine survival tripling in KPC PDAC)",
                    "PMID:36880938 (2024: SR144528 abolishes Panc-1 apoptosis)",
                ],
                "discarded_cellular_artifacts_count": sum(
                    1 for c in cellular_verdicts if c["tumor_cohort"] == "TCGA-PAAD" and c["verdict"] == "reject"
                ),
                "oncology_regimen_notes": "Gemcitabine monotherapy undergoes non-CYP CDA clearance; PD-1 ICI restricted to MSI-H/dMMR subset (lower 1L ICI blunting conflict than TNBC).",
            },
            "TCGA-BRCA": {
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
                "in_vivo_rescue_anchors": [
                    "PMID:19887554 (Qamri 2009: JWH-133 MDA-MB-231/468/PyMT reversed by SR144528)",
                ],
                "discarded_cellular_artifacts_count": sum(
                    1 for c in cellular_verdicts if c["tumor_cohort"] == "TCGA-BRCA" and c["verdict"] == "reject"
                ),
                "oncology_regimen_and_target_caveats": "PMID:25855725 reports HER2-CB2 heteromers promote pro-oncogenic signaling in HER2+ BRCA; higher 1L PD-L1+ TNBC pembrolizumab ICI blunting risk (PMID:35383142, PMID:30670598, PMID:32872248); paclitaxel/tamoxifen/everolimus CYP2C8/2D6/3A4/P-gp DDI.",
            },
        },
        "recommendation_rationale": (
            "Recommend TCGA-PAAD (PDAC) over TCGA-BRCA as the hard peripheral indication pending maintainer approval: "
            "PDAC leads Gate 1 5-component safety-adjusted score (65.0 vs 64.8), exhibits 3.01x higher 90th-percentile CNR2 (39.11 vs 12.97 RSEM), "
            "1.67x higher GPR55 (13.58 vs 8.13), 2.46x higher TRPV2 (493.23 vs 200.18), and 5.11x higher PPARG (607.06 vs 118.76), "
            "pairs dual Gate-2-verified rescue axes (CB2 + GPR55) with non-CYP gemcitabine synergy, and avoids both HER2-CB2 pro-oncogenic heteromer ambiguity (PMID:25855725) "
            "and 1L PD-L1+ TNBC checkpoint-immunotherapy blunting conflict."
        ),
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

    lib_by_id = {c["id"]: c for c in lib_doc["compounds"]}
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

        if pains > 0:
            verdict = "discard"
            rationale = f"PAINS structural alerts present ({pains})"
            track = "discarded"
        elif best_target is not None and best_nm is not None and best_nm <= MAX_TARGET_BINDING_NM:
            if cid in REFERENCE_PROBE_IDS:
                verdict = "advance_reference_probe"
                rationale = f"Reference antagonist/inverse agonist {best_target} potency {best_nm:.2f} nM <= 1000 nM, PAINS-clean"
            else:
                verdict = "advance"
                rationale = f"Human {best_target} median potency {best_nm:.2f} nM <= 1000 nM, PAINS-clean"
            if cid == "thca_a":
                rationale += " (note: PPARG/TRPM8 pass; CB1/CB2 nM values excluded per PMID:28861508 decarboxylation caveat)"
            track = classify_track(cid, best_target, summ["cb2_over_cb1_selectivity"], admet["cns_mpo"])
        else:
            verdict = "discard"
            non_panel = summ["pharmacodynamic_targets"]
            if non_panel:
                first_k, first_v = next(iter(non_panel.items()))
                rationale = f"No human 17-panel target <= 1000 nM (best non-panel: {first_k} {first_v['median_nm']:.1f} nM > 1000 nM)"
            else:
                rationale = "No curated human 17-panel target binding/potency <= 1000 nM and no rescued cellular IC50 <= 5000 nM (SI > 3)"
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

    peripheral_comparison = build_peripheral_comparison(ranking_doc, cellular_verdicts, named_decisions)

    adv_leads = [r for r in named_decisions if r["verdict"] == "advance"]
    adv_probes = [r for r in named_decisions if r["verdict"] == "advance_reference_probe"]
    disc_named = [r for r in named_decisions if r["verdict"] == "discard"]
    adv_series = [r for r in series_decisions if r["verdict"] == "advance"]
    disc_series = [r for r in series_decisions if r["verdict"] == "discard"]

    doc = {
        "schema_version": "1.1",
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
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

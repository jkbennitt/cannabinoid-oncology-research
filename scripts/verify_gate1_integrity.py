#!/usr/bin/env python3
from __future__ import annotations

import json
import sys
from pathlib import Path

from common_provenance import (
    CURATED_DIR,
    LICENSE_LANE_PERMISSIVE,
    LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
    REPO_ROOT,
    canonical_row_sha256,
)

REQUIRED_FIELDS = {"source_id", "evidence_tier", "endpoint_class", "license_lane", "provenance_sha256"}
VALID_TIERS = {None, "in_vitro", "in_vivo", "in_silico", "clinical"}
VALID_ENDPOINTS = {None, "antitumor", "supportive_care", "ici_interaction"}


def verify_row_list(name: str, rows: list[dict], expected_lane: str) -> None:
    for idx, row in enumerate(rows):
        missing = REQUIRED_FIELDS - set(row.keys())
        if missing:
            raise AssertionError(f"{name}[{idx}] missing fields: {missing}")
        if not row["source_id"]:
            raise AssertionError(f"{name}[{idx}] empty source_id")
        if row["evidence_tier"] not in VALID_TIERS:
            raise AssertionError(f"{name}[{idx}] invalid evidence_tier: {row['evidence_tier']}")
        if row["endpoint_class"] not in VALID_ENDPOINTS:
            raise AssertionError(f"{name}[{idx}] invalid endpoint_class: {row['endpoint_class']}")
        if row["license_lane"] != expected_lane:
            raise AssertionError(f"{name}[{idx}] lane {row['license_lane']} != {expected_lane}")
        expected_hash = canonical_row_sha256(row)
        if row["provenance_sha256"] != expected_hash:
            raise AssertionError(f"{name}[{idx}] row content hash mismatch")


def find_table_row(lines: list[str], token_a: str, token_b: str) -> str:
    matches = [ln for ln in lines if token_a in ln and token_b in ln]
    if not matches:
        raise AssertionError(f"Missing table row containing {token_a} and {token_b}")
    return matches[-1]


def main() -> int:
    out = CURATED_DIR
    d1a_t = json.loads((out / "1a_target_panel_standardized.json").read_text(encoding="utf-8"))
    d1a_o = json.loads((out / "1a_tumor_tissue_ontologies.json").read_text(encoding="utf-8"))
    d1b = json.loads((out / "1b_clinical_trials.json").read_text(encoding="utf-8"))
    d1c = json.loads((out / "1c_literature_mechanisms_ici.json").read_text(encoding="utf-8"))
    d1d_l = json.loads((out / "1d_openfda_labels_ddi.json").read_text(encoding="utf-8"))
    d1d_f = json.loads((out / "1d_openfda_faers_signals.json").read_text(encoding="utf-8"))
    d1e = json.loads((out / "1e_citation_audit_summary.json").read_text(encoding="utf-8"))
    d2a = json.loads((out / "2a_opentargets_pancancer.json").read_text(encoding="utf-8"))
    d2b_g = json.loads((out / "2b_gtex_expression.json").read_text(encoding="utf-8"))
    d2b_h = json.loads((out / "2b_hpa_cc_by_sa.json").read_text(encoding="utf-8"))
    d2c = json.loads((out / "2c_pathways_ppi_go.json").read_text(encoding="utf-8"))
    d2d = json.loads((out / "2d_somatic_tcga_cbioportal.json").read_text(encoding="utf-8"))
    d2e = json.loads((out / "2e_gate1_ranking_table.json").read_text(encoding="utf-8"))

    if (out / "2b_gtex_hpa_expression.json").exists():
        raise AssertionError("Legacy mixed 2b_gtex_hpa_expression.json must not exist; HPA is CC-BY-SA 3.0")

    verify_row_list("1a_targets", d1a_t["targets"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("1a_tumors", d1a_o["tumors"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("1a_tissues", d1a_o["tissues_and_cells"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("1b_trials", d1b, LICENSE_LANE_PERMISSIVE)
    verify_row_list("1c_lit", d1c, LICENSE_LANE_PERMISSIVE)
    verify_row_list("1d_labels", d1d_l["labels"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("1d_faers_drugs", d1d_f["drug_summaries"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("1d_faers_probes", d1d_f["oncology_and_control_co_exposure_probes"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("1e_refs", d1e["references"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2a_targets", d2a["targets"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2a_matrix", d2a["pan_cancer_tumor_matrix"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2b_gtex", d2b_g["expression_profiles"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2b_hpa", d2b_h["expression_profiles"], LICENSE_LANE_SHARE_ALIKE_CC_BY_SA)
    verify_row_list("2c_react_all", d2c["reactome_all17_fdr05"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2c_react_ther", d2c["reactome_therapeutic12_fdr05"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2c_quickgo", d2c["quickgo_experimental_annotations"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2d_tcga", d2d["tcga_cohort_signals"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2d_ccle", d2d["ccle_cell_line_signals"], LICENSE_LANE_PERMISSIVE)
    verify_row_list("2e_rankings", d2e["rankings"], LICENSE_LANE_PERMISSIVE)

    for row in d2a["pan_cancer_tumor_matrix"]:
        if "direct_sum_official_therapeutic_ot_score" not in row or "direct_official_scores_by_gene" not in row:
            raise AssertionError(f"2a direct-association sensitivity missing for {row['tumor_name']}")
    if "breast_with_tnbc_mondo_0005494_addon" in d2e.get("sensitivity_cases", {}):
        raise AssertionError("TNBC add-on must be removed because ontology descendants are already included")
    if d2e["gate1_decision"]["peripheral"]["status"] != "provisional_no_hard_lock":
        raise AssertionError("Peripheral hard lock must remain deferred")
    if d2e["gate1_decision"]["peripheral"]["working_pick"] != "TCGA-PAAD":
        raise AssertionError("Corrected primary ranking should have PDAC as provisional peripheral working pick")

    for rec in d1c:
        if "abstract_excerpt" in rec:
            raise AssertionError(f"Copyrightable abstract_excerpt present on {rec['record_id']}")
        if rec.get("is_review_or_editorial") and rec["evidence_tier"] is not None:
            raise AssertionError(f"Review/editorial {rec['record_id']} has experimental tier {rec['evidence_tier']}")
        required_review_fields = {
            "peer_review_status",
            "study_design",
            "scope_status",
            "evidence_direction",
            "tumor_attributions",
            "include_in_primary_score",
            "include_in_preprint_sensitivity",
        }
        missing_review_fields = required_review_fields - set(rec)
        if missing_review_fields:
            raise AssertionError(f"1c {rec['record_id']} missing review fields: {missing_review_fields}")
        if rec["include_in_primary_score"] and rec["peer_review_status"] != "peer_reviewed":
            raise AssertionError(f"Non-peer-reviewed record in primary score: {rec['record_id']}")
        if rec["include_in_primary_score"] and rec["scope_status"] != "direct_cannabinoid":
            raise AssertionError(f"Non-direct record in primary score: {rec['record_id']}")

    by_pmid = {rec.get("pmid"): rec for rec in d1c}
    for pmid in ("37062216", "38683724"):
        if by_pmid[pmid]["scope_status"] != "out_of_scope" or by_pmid[pmid]["include_in_primary_score"]:
            raise AssertionError(f"Out-of-scope false positive not excluded: PMID {pmid}")
    if by_pmid["42613898"]["scope_status"] != "indirect_endocannabinoid":
        raise AssertionError("Berberine indirect-scope record not labeled")
    if by_pmid["41233461"]["evidence_tier"] != "in_vitro":
        raise AssertionError("PMID 41233461 must be in_vitro")
    if by_pmid["33477420"]["primary_tumor"] != "cns_other":
        raise AssertionError("PMID 33477420 must not be scored as GBM")
    if by_pmid["40766353"]["peer_review_status"] != "preprint" or by_pmid["40766353"]["include_in_primary_score"]:
        raise AssertionError("PMID 40766353 preprint policy not applied")
    if not by_pmid["40766353"]["include_in_preprint_sensitivity"]:
        raise AssertionError("PMID 40766353 must remain in preprint sensitivity")
    if set(by_pmid["36254639"]["tumor_attributions"]) != {"pancreatic_cancer", "breast_cancer"}:
        raise AssertionError("PMID 36254639 multi-tumor attribution missing")
    for pmid in ("30670598", "32872248"):
        if by_pmid[pmid]["endpoint_class"] != "ici_interaction" or by_pmid[pmid]["include_in_primary_score"]:
            raise AssertionError(f"ICI interaction record misclassified as antitumor: PMID {pmid}")

    dos_lines = (REPO_ROOT / "dossiers" / "gate1_pancancer_ranking.md").read_text(encoding="utf-8").splitlines()
    doc_lines = (REPO_ROOT / "docs" / "GATE1_SCORING.md").read_text(encoding="utf-8").splitlines()

    for r in d2e["rankings"]:
        proj = r["gdc_project"]
        s4 = f"{r['gate1_score_4comp_no_safety']:.1f}"
        s5 = f"{r['gate1_score_5comp_with_safety']:.1f}"
        ot4 = f"{r['opentargets_official_therap_sum']:.4f}"
        lit = f"{r['experimental_antitumor_lit_count']} ({r['verified_receptor_rescue_ko_count']})"

        dos_rank = find_table_row(dos_lines, f"`{proj}`", r["mondo_id"])
        doc_rank = find_table_row(doc_lines, f"`{proj}`", r["mondo_id"])
        for label, line in (("dossier", dos_rank), ("GATE1_SCORING", doc_rank)):
            if not (s4 in line and s5 in line and ot4 in line and lit in line):
                raise AssertionError(f"Ranking drift in {label} for {proj}: {line}")

        dos_som = find_table_row(dos_lines, f"| `{proj}` | {r['tcga_n']} |", f"({r['tcga_cnr2_p90_rsem']:.2f})")
        expected_cells = [
            f"{r['tcga_cnr1_med_rsem']:.1f}",
            f"{r['tcga_cnr2_med_rsem']:.1f} ({r['tcga_cnr2_p90_rsem']:.2f})",
            f"{r['tcga_gpr55_med_rsem']:.1f}",
            f"{r['tcga_trpv2_med_rsem']:.1f}",
            f"{r['tcga_pparg_med_rsem']:.1f}",
            f"{r['tcga_faah_med_rsem']:.1f}",
            f"{r['tcga_mgll_med_rsem']:.1f}",
            f"{r['tcga_abcb1_med_rsem']:.1f}",
            f"{r['tcga_abcg2_med_rsem']:.1f}",
        ]
        for cell in expected_cells:
            if cell not in dos_som:
                raise AssertionError(f"Somatic table drift in dossier for {proj}: missing {cell} in {dos_som}")

    print("GATE1_INTEGRITY_VERIFIED: row hashes, review-scope/tier regressions, direct OT sensitivity, provisional gate decision, HPA isolation, and 0.0 drift across JSON, somatic table, dossier, and GATE1_SCORING.md.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

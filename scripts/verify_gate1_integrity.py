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
    sha256_file,
)
from pipeline_2e_gate1_score import (
    DISPLAY_BREAK_EVEN_PLACES,
    DISPLAY_MARGIN_PLACES,
    DISPLAY_SUBSCORE_PLACES,
    DISPLAY_TOTAL_PLACES,
    PERIPHERAL_PAIR,
    PERIPHERAL_STATUS_PROVISIONAL,
    REQUIRED_SENSITIVITY_CASES,
    SEPARATION_WITHIN_SENSITIVITY_BAND,
    SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    build_ranking_document,
    display_rounded,
    peripheral_leaders_in_record,
    separation_from_leaders,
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


def verify_gate1_decision_record(progress: dict, ranking: dict, mirror_text: str) -> None:
    gate = progress["gates"]["gate1"]
    if gate.get("gate_id") != "gate1":
        raise AssertionError("gates.gate1.gate_id must be gate1")
    if gate["status"] != "passed_provisional":
        raise AssertionError("Gate 1 status must stay passed_provisional while the peripheral lock is deferred")
    rankings = {row["gdc_project"]: row for row in ranking["rankings"]}
    rank1_projects = {
        row["gdc_project"]
        for row in ranking["rankings"]
        if row["rank_4comp_no_safety"] == 1 or row["rank_5comp_with_safety"] == 1
    }
    if rank1_projects != {gate["cns_lock"]["gdc_project"]}:
        raise AssertionError("Recorded CNS lock must be the sole rank-1 cohort on both scores")
    cns_project = gate["cns_lock"]["gdc_project"]
    cns_row = rankings[cns_project]
    if cns_row["rank_4comp_no_safety"] != 1 or cns_row["rank_5comp_with_safety"] != 1:
        raise AssertionError("Recorded CNS lock is not rank 1 on both scores")
    if gate["cns_lock"]["status"] != "locked" or gate["cns_lock"]["lock"] != "hard":
        raise AssertionError("Recorded CNS lock must stay hard and locked")
    if cns_project != ranking["gate1_decision"]["cns_lock"]["gdc_project"]:
        raise AssertionError("PROGRESS CNS lock does not match 2e")
    if ranking["gate1_decision"]["cns_lock"]["status"] != "locked":
        raise AssertionError("2e CNS lock status drifted")
    peripheral = gate["peripheral"]
    if peripheral["disposition"] != PERIPHERAL_STATUS_PROVISIONAL:
        raise AssertionError("Gate 1 peripheral disposition must stay provisional_no_hard_lock")
    if peripheral["disposition"] != ranking["gate1_decision"]["peripheral"]["status"]:
        raise AssertionError("PROGRESS peripheral disposition does not match 2e")
    if ranking["gate1_decision"]["peripheral"]["separation"] != SEPARATION_WITHIN_SENSITIVITY_BAND:
        raise AssertionError("2e peripheral separation is not within the sensitivity band")
    band = set(ranking["sensitivity_cases"]["opentargets_weight_break_even"]["peripheral_pair"])
    if len(band) != 2 or set(peripheral["candidates"]) != band:
        raise AssertionError("Peripheral candidates must be exactly the two within-sensitivity-band cohorts")
    decision = ranking["gate1_decision"]["peripheral"]
    if decision["leader_4comp"] not in band or decision["leader_5comp"] not in band:
        raise AssertionError("Primary peripheral leaders left the recorded candidate pair")
    if peripheral["deferred_to"] != "phase3_gate2":
        raise AssertionError("Peripheral hard lock must stay deferred to phase3_gate2")
    frozen = gate["frozen_scores"]["cohorts"]
    if set(frozen) != band | {cns_project}:
        raise AssertionError("Frozen scores must cover the CNS lock and the two peripheral candidates")
    for project, scores in frozen.items():
        row = rankings[project]
        for field in ("gate1_score_4comp_no_safety", "gate1_score_5comp_with_safety"):
            if scores[field] != row[field]:
                raise AssertionError(f"Frozen {field} for {project} does not match 2e")
            if display_rounded(scores[field], DISPLAY_TOTAL_PLACES) != display_rounded(row[field], DISPLAY_TOTAL_PLACES):
                raise AssertionError(f"Display-rounded {field} for {project} does not match 2e")
            rendered = json.dumps(scores[field])
            if rendered not in mirror_text or display_rounded(scores[field], DISPLAY_TOTAL_PLACES) not in mirror_text:
                raise AssertionError(f"Decision mirror drifted for {project} {field}")
    source_commit = gate["source_commit"]
    if len(source_commit) != 40 or any(ch not in "0123456789abcdef" for ch in source_commit):
        raise AssertionError("source_commit must be a 40-character hex SHA")
    required_mirror = [
        gate["gate_id"],
        gate["status"],
        gate["decision_utc"],
        gate["decided_by"],
        source_commit,
        gate["cns_lock"]["gdc_project"],
        gate["cns_lock"]["lock"],
        gate["cns_lock"]["status"],
        peripheral["disposition"],
        peripheral["deferred_to"],
        gate["scoring_spec"],
        gate["dossier"],
        gate["frozen_scores"]["source"],
        gate["decision_mirror"],
        *peripheral["candidates"],
        *gate["provenance"].values(),
    ]
    missing = [item for item in required_mirror if item not in mirror_text]
    if missing:
        raise AssertionError(f"Decision mirror missing {missing}")


def table_lines(lines: list[str]) -> list[str]:
    return [ln for ln in lines if ln.lstrip().startswith("|")]


def require_substrings(line: str, pieces: list[str], label: str) -> None:
    missing = [piece for piece in pieces if piece not in line]
    if missing:
        raise AssertionError(f"{label} missing {missing} in {line}")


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
    recomputed = build_ranking_document(out, d2e["generated_utc"])
    if json.loads(json.dumps(recomputed)) != d2e:
        raise AssertionError("Recomputed Gate 1 ranking does not match 2e_gate1_ranking_table.json")
    if "breast_with_tnbc_mondo_0005494_addon" in d2e.get("sensitivity_cases", {}):
        raise AssertionError("TNBC add-on must be removed because ontology descendants are already included")
    rankings = {row["gdc_project"]: row for row in d2e["rankings"]}
    if rankings["TCGA-GBM"]["rank_4comp_no_safety"] != 1 or rankings["TCGA-GBM"]["rank_5comp_with_safety"] != 1:
        raise AssertionError("GBM must remain rank 1 on both primary scores")
    peripheral = d2e["gate1_decision"]["peripheral"]
    if peripheral["status"] != PERIPHERAL_STATUS_PROVISIONAL:
        raise AssertionError("Peripheral hard lock must remain deferred")
    if peripheral["separation"] != SEPARATION_WITHIN_SENSITIVITY_BAND:
        raise AssertionError("Peripheral separation must be marked within the sensitivity band")
    if separation_from_leaders(peripheral_leaders_in_record(d2e)) != SEPARATION_WITHIN_SENSITIVITY_BAND:
        raise AssertionError("Peripheral within-band flag is not justified by the stored sensitivity leaders")
    ordered = sorted(d2e["rankings"], key=lambda row: row["rank_4comp_no_safety"])
    peripheral_rows = [row for row in ordered if row["compartment"] == "peripheral"]
    if peripheral["working_pick"] != peripheral_rows[0]["gdc_project"]:
        raise AssertionError("working_pick must match the primary 4-component peripheral order")
    if peripheral["alternate"] != peripheral_rows[1]["gdc_project"]:
        raise AssertionError("alternate must match the second primary 4-component peripheral cohort")
    if peripheral["leader_4comp"] not in PERIPHERAL_PAIR or peripheral["leader_5comp"] not in PERIPHERAL_PAIR:
        raise AssertionError("Peripheral leaders must stay inside the Breast/PDAC pair")
    missing_cases = [key for key in REQUIRED_SENSITIVITY_CASES if key not in d2e["sensitivity_cases"]]
    if missing_cases:
        raise AssertionError(f"Missing sensitivity cases: {missing_cases}")
    ferro = d2e["sensitivity_cases"][SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD]
    if ferro["rescue_bonus_applied"] or ferro["classification"] != "concordant_target_validation" or not ferro["applied_in_primary_score"]:
        raise AssertionError("Ferro 2018 sensitivity case must withhold the rescue bonus inside the primary score")
    for proj in ("TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"):
        tracked = ferro["tracked_scores"][proj]
        if tracked["score_4comp_no_safety"] != rankings[proj]["gate1_score_4comp_no_safety"]:
            raise AssertionError(f"Ferro withheld-bonus 4-component score drifted for {proj}")
        if tracked["score_5comp_with_safety"] != rankings[proj]["gate1_score_5comp_with_safety"]:
            raise AssertionError(f"Ferro withheld-bonus 5-component score drifted for {proj}")
        if proj == "TCGA-GBM" and (tracked["rank_4comp_no_safety"] != 1 or tracked["rank_5comp_with_safety"] != 1):
            raise AssertionError("GBM must remain rank 1 when the Ferro rescue bonus is withheld")
    for key in (
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    ):
        case = d2e["sensitivity_cases"][key]
        gbm_case = case["tracked_scores"]["TCGA-GBM"]
        if gbm_case["rank_4comp_no_safety"] != 1 or gbm_case["rank_5comp_with_safety"] != 1:
            raise AssertionError(f"GBM must remain rank 1 in sensitivity case {key}")
        if case["peripheral_leader_4comp"] not in PERIPHERAL_PAIR or case["peripheral_leader_5comp"] not in PERIPHERAL_PAIR:
            raise AssertionError(f"Sensitivity leaders left the Breast/PDAC pair in {key}")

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
        s4 = display_rounded(r["gate1_score_4comp_no_safety"], DISPLAY_TOTAL_PLACES)
        s5 = display_rounded(r["gate1_score_5comp_with_safety"], DISPLAY_TOTAL_PLACES)
        ot4 = f"{r['opentargets_official_therap_sum']:.4f}"
        lit = f"{r['experimental_antitumor_lit_count']} ({r['verified_receptor_rescue_ko_count']})"
        subscore_text = [
            display_rounded(r["subscores"][name], DISPLAY_SUBSCORE_PLACES)
            for name in (
                "antitumor_intent_trial_activity",
                "peer_reviewed_experimental_literature",
                "opentargets_official_with_indirect",
                "bulk_tcga_rna_expression",
                "regimen_ddi_compatibility",
            )
        ]

        for label, lines in (("dossier", dos_lines), ("GATE1_SCORING", doc_lines)):
            matches = [ln for ln in table_lines(lines) if f"`{proj}`" in ln and r["mondo_id"] in ln]
            if not matches:
                raise AssertionError(f"Missing ranking row in {label} for {proj}")
            for line in matches:
                require_substrings(line, [s4, s5], f"{label} score row {proj}")
            detail = [ln for ln in matches if lit in ln and ot4 in ln]
            if not detail:
                raise AssertionError(f"Ranking detail drift in {label} for {proj}")
            if label == "GATE1_SCORING":
                require_substrings(detail[-1], subscore_text, f"GATE1_SCORING subscores {proj}")
            if label == "dossier":
                support_cell = (
                    f"| {r['antitumor_distinct_studies_count']} | "
                    f"{r['supportive_care_trials_count_excluded_from_score']} | {lit} |"
                )
                if not any(support_cell in ln for ln in detail):
                    raise AssertionError(f"Dossier supportive/literature drift for {proj}")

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

    scenario_keys = (
        "including_preprints",
        "direct_opentargets_only",
        "including_preprints_and_direct_opentargets",
        SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    )
    for label, lines in (("dossier", dos_lines), ("GATE1_SCORING", doc_lines)):
        text = "\n".join(lines)
        if PERIPHERAL_STATUS_PROVISIONAL not in text or SEPARATION_WITHIN_SENSITIVITY_BAND not in text:
            raise AssertionError(f"{label} does not record the provisional within-band peripheral decision")
        for key in scenario_keys:
            case = d2e["sensitivity_cases"][key]
            pieces = [key]
            for proj in ("TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"):
                tracked = case["tracked_scores"][proj]
                pieces.append(display_rounded(tracked["score_4comp_no_safety"], DISPLAY_TOTAL_PLACES))
                pieces.append(display_rounded(tracked["score_5comp_with_safety"], DISPLAY_TOTAL_PLACES))
            rows = [ln for ln in table_lines(lines) if key in ln]
            if not rows:
                raise AssertionError(f"{label} missing sensitivity row {key}")
            if not any(all(piece in ln for piece in pieces) for ln in rows):
                raise AssertionError(f"{label} sensitivity scores drifted for {key}")
            margin_4 = display_rounded(case["breast_minus_pdac_4comp"], DISPLAY_MARGIN_PLACES)
            margin_5 = display_rounded(case["breast_minus_pdac_5comp"], DISPLAY_MARGIN_PLACES)
            if margin_4 not in text or margin_5 not in text:
                raise AssertionError(f"{label} missing Breast-minus-PDAC margins for {key}: {margin_4}, {margin_5}")
        break_even = d2e["sensitivity_cases"]["opentargets_weight_break_even"]
        for scheme in ("four_component", "five_component"):
            shown = display_rounded(break_even[scheme]["break_even_ot_weight"], DISPLAY_BREAK_EVEN_PLACES)
            if shown not in text:
                raise AssertionError(f"{label} missing break-even display {shown}")

    for line in (CURATED_DIR / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, name = line.split()
        actual = sha256_file(CURATED_DIR / name)
        if actual != digest:
            raise AssertionError(f"MANIFEST.sha256 mismatch for {name}")
    progress = json.loads((CURATED_DIR / "PROGRESS.json").read_text(encoding="utf-8"))
    mirror_text = (REPO_ROOT / "docs" / "gate_decisions" / "gate1.md").read_text(encoding="utf-8")
    verify_gate1_decision_record(progress, d2e, mirror_text)
    for step in progress["steps"].values():
        for output in step["outputs"]:
            actual = sha256_file(REPO_ROOT / output["path"])
            if actual != output["sha256"]:
                raise AssertionError(f"PROGRESS.json hash mismatch for {output['path']}")

    print("GATE1_INTEGRITY_VERIFIED: row hashes, recomputed ranking, review regressions, provisional within-band decision, Gate 1 decision record, sensitivity cases, manifest/provenance hashes, and display-rounded agreement across JSON, dossier, GATE1_SCORING.md, and docs/gate_decisions/gate1.md.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

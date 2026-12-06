#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, REPO_ROOT, canonical_row_sha256, sha256_file
from pipeline_3f_gate2_filter import (
    DIRECT_TARGET_ASSAYS,
    LIPOPHILIC_ARTIFACT_THRESHOLD_NM,
    MAX_TARGET_BINDING_NM,
    REFERENCE_PROBE_IDS,
    evaluate_gate2_row,
    summarize_cohort_pathway_evidence,
)

INDEPENDENT_SENSITIVITY_BAND_5COMP_POINTS = 2.0
INDEPENDENT_MIN_NORMAL_CELL_SELECTIVITY_INDEX = 3.0

EXPECTED_PHASE3_STEPS = (
    "3a_library_build",
    "3b_bioactivity_curation",
    "3c_admet_physchem",
    "3d_synthesis_precedents",
    "3e_msms_chemotyping",
    "3f_gate2_filter",
    "3g_gate2_dossier",
)

FORBIDDEN_PHRASES = (
    "phenocopies",
    "Gpr55 KO + gemcitabine",
    "dual orthogonal",
    "discarded_cellular_artifacts_count",
)

GATE2_PASSED_WITHIN_BAND = "passed_within_band"
PERIPHERAL_NO_LOCK_CARRIED_JOINTLY = "within_band_no_lock_carried_jointly"
PERIPHERAL_UNLOCKED_BY_MAINTAINER = "unlocked_by_maintainer_decision"
PERIPHERAL_CARRIED_TO = "phase5"
PERIPHERAL_CARRIED_CANDIDATES = ("TCGA-BRCA", "TCGA-PAAD")
RULE_WITHIN_BAND_DISPOSITION = "within_band_pending_maintainer_approval"


def verify_row_list(rows: list[dict[str, Any]], label: str) -> None:
    if not rows:
        raise AssertionError(f"Expected non-empty curated rows for {label}")
    for idx, row in enumerate(rows):
        if row.get("license_lane") != LICENSE_LANE_PERMISSIVE:
            raise AssertionError(f"{label}[{idx}] license_lane={row.get('license_lane')!r} != {LICENSE_LANE_PERMISSIVE!r}")
        expected = canonical_row_sha256(row)
        actual = row.get("provenance_sha256")
        if actual != expected:
            raise AssertionError(f"{label}[{idx}] provenance_sha256 mismatch: {actual} != {expected}")


def verify_phase3_provenance_and_manifest(curated_dir: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    progress = json.loads((curated_dir / "PROGRESS.json").read_text(encoding="utf-8"))
    if progress.get("license_lane") != LICENSE_LANE_PERMISSIVE:
        raise AssertionError("PROGRESS.json license_lane must be permissive_core")

    manifest_lines = (curated_dir / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines()
    manifest_map: dict[str, str] = {}
    for line in manifest_lines:
        if not line.strip():
            continue
        digest, name = line.split()
        target = curated_dir / name
        if not target.exists():
            raise AssertionError(f"MANIFEST.sha256 points to missing file: {name}")
        actual = sha256_file(target)
        if actual != digest:
            raise AssertionError(f"MANIFEST.sha256 mismatch for {name}: {actual} != {digest}")
        manifest_map[name] = digest

    expected_names = {
        p.name for p in curated_dir.iterdir() if p.is_file() and p.name != "MANIFEST.sha256"
    }
    if set(manifest_map.keys()) != expected_names:
        raise AssertionError("MANIFEST.sha256 does not cover all data/curated files")

    for step_name in EXPECTED_PHASE3_STEPS:
        step = progress["steps"].get(step_name)
        if not step or step.get("status") != "done":
            raise AssertionError(f"Phase 3 step {step_name} is not done")
        if not step.get("outputs"):
            raise AssertionError(f"Phase 3 step {step_name} has empty outputs")
        for out in step["outputs"]:
            rel = out["path"]
            full = REPO_ROOT / rel
            if not full.exists():
                raise AssertionError(f"Missing step output {rel}")
            if sha256_file(full) != out["sha256"]:
                raise AssertionError(f"PROGRESS.json hash mismatch for {rel}")

    loaded: dict[str, Any] = {}
    for fn in (
        "3a_compound_library.json",
        "3a_target_pocket_context.json",
        "3b_bioactivity_curated.json",
        "3b_chembl_congeneric_series.json",
        "3c_admet_physchem.json",
        "3d_synthesis_precedents.json",
        "3e_msms_chemotyping.json",
        "3f_gate2_filter_results.json",
        "3g_citation_audit_summary.json",
    ):
        obj = json.loads((curated_dir / fn).read_text(encoding="utf-8"))
        if obj.get("license_lane") != LICENSE_LANE_PERMISSIVE:
            raise AssertionError(f"{fn} license_lane must be {LICENSE_LANE_PERMISSIVE}")
        loaded[fn] = obj

    verify_row_list(loaded["3a_compound_library.json"]["compounds"], "3a.compounds")
    verify_row_list(loaded["3a_target_pocket_context.json"]["targets"], "3a.targets")
    verify_row_list(loaded["3b_bioactivity_curated.json"]["compound_target_summaries"], "3b.summaries")
    verify_row_list(loaded["3b_bioactivity_curated.json"]["named_target_measurements"], "3b.named_measurements")
    verify_row_list(loaded["3b_bioactivity_curated.json"]["cellular_oncology_measurements"], "3b.cellular")
    verify_row_list(loaded["3b_bioactivity_curated.json"]["preclinical_pathway_evidence"], "3b.pathway")
    verify_row_list(loaded["3c_admet_physchem.json"]["named_compounds_admet"], "3c.named")
    verify_row_list(loaded["3c_admet_physchem.json"]["top_cb2_series_admet"], "3c.series")
    verify_row_list(loaded["3d_synthesis_precedents.json"]["decarboxylation_routes"], "3d.decarb")
    verify_row_list(loaded["3d_synthesis_precedents.json"]["synthesis_precedents"], "3d.precedents")
    verify_row_list(loaded["3f_gate2_filter_results.json"]["named_compound_decisions"], "3f.named")
    verify_row_list(loaded["3f_gate2_filter_results.json"]["cellular_artifact_and_rescue_decisions"], "3f.cellular")
    verify_row_list(loaded["3f_gate2_filter_results.json"]["top_cb2_series_decisions"], "3f.series")
    verify_row_list(loaded["3g_citation_audit_summary.json"]["references"], "3g.refs")
    verify_row_list(loaded["3g_citation_audit_summary.json"]["fact_check_summary_rows"], "3g.claims")

    parquet_path = REPO_ROOT / loaded["3b_chembl_congeneric_series.json"]["parquet_file"]
    parquet_bytes = parquet_path.read_bytes()
    if len(parquet_bytes) < 16 or parquet_bytes[:4] != b"PAR1" or parquet_bytes[-4:] != b"PAR1":
        raise AssertionError(f"Invalid Parquet header/footer on {parquet_path}")

    return progress, loaded


def verify_scientific_controls_and_rules(loaded: dict[str, Any]) -> None:
    d3a = loaded["3a_compound_library.json"]
    if d3a["compound_count"] != len(d3a["compounds"]) or len(d3a["compounds"]) == 0:
        raise AssertionError("Compound count mismatch in 3a_compound_library.json")

    by_id = {c["id"]: c for c in d3a["compounds"]}
    if by_id["d9_thc"]["inchikey"] == by_id["d8_thc"]["inchikey"]:
        raise AssertionError("Δ9-THC and Δ8-THC must have distinct InChIKeys")
    if by_id["d9_thc"]["molecular_formula"] != "C21H30O2" or by_id["d8_thc"]["molecular_formula"] != "C21H30O2":
        raise AssertionError("Δ9-THC and Δ8-THC must both have formula C21H30O2")
    sc = d3a["stereochemical_controls"]
    if not sc["delta9_vs_delta8_distinct_inchikey"]["passed"]:
        raise AssertionError("Δ9 vs Δ8 stereochemical control failed")
    if not sc["enantiomer_stereo_block_distinct"]["passed"]:
        raise AssertionError("Enantiomer stereo block control failed")
    if sc["enantiomer_stereo_block_distinct"]["natural_minus_d9_thc"] == sc["enantiomer_stereo_block_distinct"]["synthetic_plus_d9_thc"]:
        raise AssertionError("Enantiomers must have distinct InChIKeys")
    if not sc["acid_neutral_decarboxylation_deltas_da"]["passed"]:
        raise AssertionError("Acid/neutral CO2 mass delta control failed")

    d3b = loaded["3b_bioactivity_curated.json"]
    thca_contaminated = [
        m for m in d3b["named_target_measurements"]
        if m["compound_id"] == "thca_a" and m["target_symbol"] in ("CNR1", "CNR2") and m.get("document_chembl_id") == "CHEMBL4422692"
    ]
    if not thca_contaminated:
        raise AssertionError("Expected flagged CHEMBL4422692 THCA-A CB1/CB2 rows for audit transparency")
    for row in thca_contaminated:
        if row.get("exact_measurement") is not False:
            raise AssertionError("THCA-A CHEMBL4422692 row must set exact_measurement=False")
        if "contamination" not in str(row.get("artifact_or_caveat_flag", "")).lower():
            raise AssertionError("THCA-A CHEMBL4422692 row must carry contamination artifact flag")

    for row in d3b["cellular_oncology_measurements"]:
        if row["assay_type"] != "IC50_cell":
            raise AssertionError(f"Cellular table must contain only IC50_cell assays, found {row['assay_type']!r} in {row['record_id']}")

    pathway_by_id = {r["record_id"]: r for r in d3b["preclinical_pathway_evidence"]}
    for invitro_id in ("paad_carracedo_2006_invitro_rescue", "paad_karelia_2024_invitro_screen", "brca_tomko_2019_gpr55_gpr18"):
        if pathway_by_id[invitro_id]["evidence_tier"] != "in_vitro":
            raise AssertionError(f"{invitro_id} must carry evidence_tier='in_vitro'")
    carracedo = pathway_by_id["paad_carracedo_2006_invitro_rescue"]
    if carracedo.get("fulltext_verified") is not True:
        raise AssertionError("Carracedo 2006 in-vivo rescue negative claim requires full-text verification")
    if "neither animal arm included SR144528 or CB2-KO rescue" not in carracedo["provenance"]["notes"]:
        raise AssertionError("Carracedo 2006 full-text provenance note is missing")
    if pathway_by_id["paad_karelia_2024_invitro_screen"]["library_compound_matched"] is not False:
        raise AssertionError("Karelia 2024 (±)5-epi-CP55,940 must not be marked as a library compound")
    if pathway_by_id["paad_ferro_2018_gpr55_lof"]["mechanism_direction"] != "loss_of_function_inhibition":
        raise AssertionError("Ferro 2018 GPR55 must be tagged as loss_of_function_inhibition")
    perez = pathway_by_id["brca_perez_gomez_2015_her2_caveat"]
    if perez["endpoint_class"] != "pro_oncogenic_caveat":
        raise AssertionError("Perez-Gomez 2015 is a pro-oncogenic caveat, not antitumor efficacy")
    if perez["include_in_antitumor_pathway_counts"] is not False:
        raise AssertionError("Perez-Gomez 2015 must be excluded from antitumor pathway counts")
    if perez["antitumor_efficacy_evidence"] is not False:
        raise AssertionError("Perez-Gomez 2015 must not be marked as antitumor efficacy evidence")

    d3c = loaded["3c_admet_physchem.json"]
    c3 = d3c["controls"]
    if not c3["ph74_acids_anionic_minus1"]["passed"] or not c3["ph74_neutral_phytocannabinoids_zero"]["passed"]:
        raise AssertionError("pH 7.4 ionization controls failed")
    pains_ctrl = c3["pains_positive_vs_negative_control"]
    if not pains_ctrl["passed"] or pains_ctrl["positive_control_pains_alerts"] < 1:
        raise AssertionError("Rhodanine PAINS positive control failed")

    d3d = loaded["3d_synthesis_precedents.json"]
    if d3d["summary"]["decarboxylation_routes_conserved"] != len(d3d["decarboxylation_routes"]):
        raise AssertionError("All decarboxylation routes must pass atom-conservation")

    d3e = loaded["3e_msms_chemotyping.json"]
    if d3e["status"] != "skipped_no_spectra_provided" or d3e["spectra_files_detected"] != 0:
        raise AssertionError("3e_msms_chemotyping must cleanly record skipped_no_spectra_provided when 0 spectra")

    admet_by_id = {a["id"]: a for a in d3c["named_compounds_admet"]}
    target_syms = {t["symbol"] for t in loaded["3a_target_pocket_context.json"]["targets"]}
    d3f = loaded["3f_gate2_filter_results.json"]

    strict_pd_vals: dict[tuple[str, str], list[float]] = defaultdict(list)
    passing_pd_cids: set[str] = set()
    for row in d3b["named_target_measurements"]:
        if row["target_category"] != "pharmacodynamic" or not row["exact_measurement"]:
            continue
        pains = admet_by_id[row["compound_id"]]["pains_alerts"]
        expected_v, _ = evaluate_gate2_row(
            assay_type=row["assay_type"],
            value_nm=float(row["value_nm"]),
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=None,
            pains_alerts=pains,
        )
        if d3f["row_verdicts"].get(row["record_id"]) != expected_v:
            raise AssertionError(f"Row verdict mismatch for {row['record_id']}")
        if expected_v == "pass":
            passing_pd_cids.add(row["compound_id"])
        if row["assay_type"] in DIRECT_TARGET_ASSAYS:
            strict_pd_vals[(row["compound_id"], row["target_symbol"])].append(float(row["value_nm"]))

    passing_cell_cids: set[str] = set()
    cell_by_id = {c["record_id"]: c for c in d3f["cellular_artifact_and_rescue_decisions"]}
    for row in d3b["cellular_oncology_measurements"]:
        pains = admet_by_id[row["compound_id"]]["pains_alerts"]
        expected_v, _ = evaluate_gate2_row(
            assay_type=row["assay_type"],
            value_nm=float(row["value_nm"]),
            antagonist_or_ko_verified=bool(row["antagonist_or_ko_verified"]),
            normal_cell_selectivity_index=row["normal_cell_selectivity_index"],
            pains_alerts=pains,
        )
        if row["value_nm"] > LIPOPHILIC_ARTIFACT_THRESHOLD_NM and expected_v != "reject":
            raise AssertionError(f"High-dose >10 uM assay must be rejected: {row['record_id']}")
        if d3f["row_verdicts"].get(row["record_id"]) != expected_v:
            raise AssertionError(f"Cellular row verdict mismatch for {row['record_id']}")
        if cell_by_id[row["record_id"]]["verdict"] != expected_v:
            raise AssertionError(f"Cellular decision object mismatch for {row['record_id']}")
        if expected_v == "pass":
            passing_cell_cids.add(row["compound_id"])

    recomputed_named: dict[str, str] = {}
    for comp in d3a["compounds"]:
        cid = comp["id"]
        pains = admet_by_id[cid]["pains_alerts"]
        in_panel_meds = {
            t: statistics.median(vals)
            for (ci, t), vals in strict_pd_vals.items()
            if ci == cid and t in target_syms
        }
        best_nm = min(in_panel_meds.values()) if in_panel_meds else None
        if pains > 0:
            recomputed_named[cid] = "discard"
        elif (cid in passing_pd_cids and best_nm is not None and best_nm <= MAX_TARGET_BINDING_NM) or cid in passing_cell_cids:
            recomputed_named[cid] = "advance_reference_probe" if cid in REFERENCE_PROBE_IDS else "advance"
        else:
            recomputed_named[cid] = "discard"

    for dec in d3f["named_compound_decisions"]:
        cid = dec["compound_id"]
        if dec["verdict"] != recomputed_named[cid]:
            raise AssertionError(f"Named verdict mismatch for {cid}: {dec['verdict']} != {recomputed_named[cid]}")
        if dec["verdict"] != "discard" and dec["pains_alerts"] > 0:
            raise AssertionError(f"Advancing compound {cid} violates PAINS == 0 rule")

    series_by_id = {s["molecule_chembl_id"]: s for s in d3f["top_cb2_series_decisions"]}
    for s in d3c["top_cb2_series_admet"]:
        raw_v, _ = evaluate_gate2_row(
            assay_type="Ki",
            value_nm=float(s["cnr2_ki_nm"]),
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=None,
            pains_alerts=int(s["pains_alerts"]),
        )
        expected_sv = "advance" if raw_v == "pass" else "discard"
        if series_by_id[s["molecule_chembl_id"]]["verdict"] != expected_sv:
            raise AssertionError(f"Series verdict mismatch for {s['molecule_chembl_id']}")

    summ = d3f["summary"]
    expected_summary = {
        "named_total": len(d3f["named_compound_decisions"]),
        "named_advance_leads": sum(1 for r in d3f["named_compound_decisions"] if r["verdict"] == "advance"),
        "named_advance_reference_probes": sum(1 for r in d3f["named_compound_decisions"] if r["verdict"] == "advance_reference_probe"),
        "named_discard": sum(1 for r in d3f["named_compound_decisions"] if r["verdict"] == "discard"),
        "cellular_records_total": len(d3f["cellular_artifact_and_rescue_decisions"]),
        "cellular_records_pass": sum(1 for c in d3f["cellular_artifact_and_rescue_decisions"] if c["verdict"] == "pass"),
        "cellular_records_reject": sum(1 for c in d3f["cellular_artifact_and_rescue_decisions"] if c["verdict"] == "reject"),
        "top50_cb2_series_advance": sum(1 for s in d3f["top_cb2_series_decisions"] if s["verdict"] == "advance"),
        "top50_cb2_series_discard_pains": sum(1 for s in d3f["top_cb2_series_decisions"] if s["verdict"] == "discard"),
        "top50_cb2_series_advance_cns_mpo_ge_4": sum(
            1 for s in d3f["top_cb2_series_decisions"] if s["verdict"] == "advance" and s["gbm_cns_mpo_pass"]
        ),
        "congeneric_series_total_paired_cb2_cb1": loaded["3b_chembl_congeneric_series.json"]["paired_cb2_cb1_compound_count"],
        "congeneric_series_cb2_selective_scaffolds": len(loaded["3b_chembl_congeneric_series.json"]["top_cb2_selective_scaffolds"]),
    }
    if summ != expected_summary:
        raise AssertionError(f"Summary mismatch: {summ} != {expected_summary}")

    cellular_evidence = d3f.get("cellular_rescue_si_evidence")
    if not isinstance(cellular_evidence, dict):
        raise AssertionError("3f missing cellular_rescue_si_evidence")
    raw_cellular = d3b["cellular_oncology_measurements"]
    expected_rescue = sum(1 for row in raw_cellular if row["antagonist_or_ko_verified"])
    expected_rescue_si = sum(
        1
        for row in raw_cellular
        if row["antagonist_or_ko_verified"]
        and row["normal_cell_selectivity_index"] is not None
        and float(row["normal_cell_selectivity_index"]) > INDEPENDENT_MIN_NORMAL_CELL_SELECTIVITY_INDEX
    )
    if cellular_evidence["records_with_antagonist_or_ko_rescue"] != expected_rescue:
        raise AssertionError("Cellular rescue-count evidence does not match 3b")
    if cellular_evidence["records_with_rescue_and_si_gt_3"] != expected_rescue_si:
        raise AssertionError("Cellular rescue+SI evidence does not match 3b")
    if expected_rescue_si == 0:
        if cellular_evidence["branch_b_exercised"] is not False:
            raise AssertionError("Gate 2 branch (b) must be marked unexercised when no rescue+SI row exists")
        if cellular_evidence["advanceable_shortlist_basis"] != "receptor_potency_only":
            raise AssertionError("Advanceable shortlist must be receptor-potency only when branch (b) is empty")


def _independent_metric_leader(paad_value: float, brca_value: float) -> str | None:
    if paad_value > brca_value:
        return "TCGA-PAAD"
    if brca_value > paad_value:
        return "TCGA-BRCA"
    return None


def independently_derive_peripheral_decision(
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
    diff_5c = paad_5c - brca_5c

    paad_dominant = (
        ((paad_4c > brca_4c and paad_5c > brca_5c) or diff_5c > INDEPENDENT_SENSITIVITY_BAND_5COMP_POINTS)
        and paad_ddi >= brca_ddi
        and paad_rescue >= brca_rescue
    )
    brca_dominant = (
        ((brca_4c > paad_4c and brca_5c > paad_5c) or (-diff_5c) > INDEPENDENT_SENSITIVITY_BAND_5COMP_POINTS)
        and brca_ddi >= paad_ddi
        and brca_rescue >= paad_rescue
    )
    if paad_dominant:
        disposition = "recommended_pending_maintainer_approval"
        recommended_pick: str | None = "TCGA-PAAD"
        alternate: str | None = "TCGA-BRCA"
    elif brca_dominant:
        disposition = "recommended_pending_maintainer_approval"
        recommended_pick = "TCGA-BRCA"
        alternate = "TCGA-PAAD"
    else:
        disposition = RULE_WITHIN_BAND_DISPOSITION
        recommended_pick = None
        alternate = None

    return {
        "disposition": disposition,
        "recommended_pick": recommended_pick,
        "alternate": alternate,
        "ddi_ici_differentiator_leader": _independent_metric_leader(paad_ddi, brca_ddi),
        "gate1_4comp_and_invivo_rescue_leader": _independent_metric_leader(paad_4c, brca_4c),
        "gate1_4comp_leader": _independent_metric_leader(paad_4c, brca_4c),
        "gate1_5comp_leader": _independent_metric_leader(paad_5c, brca_5c),
        "bulk_rna_leader": _independent_metric_leader(paad_rna, brca_rna),
        "in_vivo_rescue_leader": _independent_metric_leader(float(paad_rescue), float(brca_rescue)),
        "sensitivity_band_5comp_points": INDEPENDENT_SENSITIVITY_BAND_5COMP_POINTS,
    }


def _expected_leader_phrase(label: str, leader: str | None, tied_text: str | None = None) -> str:
    if leader is not None:
        return f"{leader} leads {label}"
    return tied_text if tied_text is not None else f"{label} is tied"


def verify_recommendation_rationale(
    paad_metrics: dict[str, Any],
    brca_metrics: dict[str, Any],
    rationale: str,
) -> None:
    derived = independently_derive_peripheral_decision(paad_metrics, brca_metrics)
    checks = [
        (
            "Gate 1 5-component safety-adjusted score",
            derived["gate1_5comp_leader"],
            None,
        ),
        ("Gate 1 4-component score", derived["gate1_4comp_leader"], None),
        ("regimen DDI/ICI compatibility", derived["ddi_ici_differentiator_leader"], None),
        ("bulk TCGA target RNA subscore", derived["bulk_rna_leader"], None),
        (
            "in-vivo antagonist-rescued library studies",
            derived["in_vivo_rescue_leader"],
            "in-vivo antagonist-rescued library studies are tied",
        ),
    ]
    for label, leader, tied_text in checks:
        expected = _expected_leader_phrase(label, leader, tied_text)
        if expected not in rationale:
            raise AssertionError(f"Recommendation rationale has wrong direction: missing {expected!r}")
        other = "TCGA-BRCA" if leader == "TCGA-PAAD" else "TCGA-PAAD" if leader == "TCGA-BRCA" else None
        if other is not None and f"{other} leads {label}" in rationale:
            raise AssertionError(f"Recommendation rationale has contradictory direction for {label}")
    if "TCGA-PAAD leads on the real regimen DDI/ICI differentiator" in rationale:
        raise AssertionError("Recommendation rationale retains fixed PAAD-leading prose")
    for value in (
        float(paad_metrics["gate1_4comp_no_safety"]),
        float(brca_metrics["gate1_4comp_no_safety"]),
        float(paad_metrics["gate1_5comp_with_safety"]),
        float(brca_metrics["gate1_5comp_with_safety"]),
    ):
        if f"{value:.2f}" not in rationale:
            raise AssertionError(f"Recommendation rationale missing numeric value {value:.2f}")


def verify_gate2_decision_record(
    progress: dict[str, Any],
    d3b: dict[str, Any],
    d3f: dict[str, Any],
    d3g: dict[str, Any],
    gate2_md: str,
    dossier_md: str,
) -> None:
    g2 = progress["gates"].get("gate2")
    if not isinstance(g2, dict):
        raise AssertionError("Missing gates.gate2 in data/curated/PROGRESS.json")
    if g2["gate_id"] != "gate2" or g2["status"] != GATE2_PASSED_WITHIN_BAND:
        raise AssertionError(f"Unexpected gate2 status: {g2.get('status')}")
    decision_utc = g2.get("decision_utc")
    decided_by = g2.get("decided_by")
    if not isinstance(decision_utc, str) or not decision_utc.strip():
        raise AssertionError("Gate 2 decision_utc must be set")
    if not isinstance(decided_by, str) or not decided_by.strip():
        raise AssertionError("Gate 2 decided_by must be a non-empty maintainer identity")
    if g2["cns_lock"] != {"gdc_project": "TCGA-GBM", "lock": "hard", "status": "locked", "carried_from": "gate1"}:
        raise AssertionError(f"Unexpected CNS lock in gates.gate2: {g2['cns_lock']}")

    periph = g2["peripheral"]
    if periph["lock"] != PERIPHERAL_UNLOCKED_BY_MAINTAINER:
        raise AssertionError(f"Unexpected peripheral lock: {periph.get('lock')}")
    if periph["disposition"] != PERIPHERAL_NO_LOCK_CARRIED_JOINTLY:
        raise AssertionError(f"Unexpected peripheral disposition: {periph.get('disposition')}")
    if periph["recommended_pick"] is not None:
        raise AssertionError("recommended_pick must remain null; no peripheral cohort is locked")
    if periph.get("carried_to") != PERIPHERAL_CARRIED_TO:
        raise AssertionError(f"Unexpected peripheral carried_to: {periph.get('carried_to')}")
    if periph.get("carried_candidates") != list(PERIPHERAL_CARRIED_CANDIDATES):
        raise AssertionError(f"Unexpected carried_candidates: {periph.get('carried_candidates')}")
    if periph["carried_candidates"] != periph["candidates"]:
        raise AssertionError("carried_candidates must equal both peripheral candidates")

    q_3f = d3f["peripheral_indication_comparison"]["quantitative_comparison"]
    recomputed_paad_pw = summarize_cohort_pathway_evidence("TCGA-PAAD", d3b["preclinical_pathway_evidence"])
    recomputed_brca_pw = summarize_cohort_pathway_evidence("TCGA-BRCA", d3b["preclinical_pathway_evidence"])
    if q_3f["TCGA-PAAD"]["in_vivo_antagonist_rescue_library_count"] != recomputed_paad_pw["in_vivo_antagonist_rescue_library_count"]:
        raise AssertionError("PAAD pathway rescue summary disagrees with 3b preclinical_pathway_evidence")
    if q_3f["TCGA-BRCA"]["in_vivo_antagonist_rescue_library_count"] != recomputed_brca_pw["in_vivo_antagonist_rescue_library_count"]:
        raise AssertionError("BRCA pathway rescue summary disagrees with 3b preclinical_pathway_evidence")
    for cohort in ("TCGA-PAAD", "TCGA-BRCA"):
        independent_in_vivo_ids = {
            row["provenance"]["source_id"]
            for row in d3b["preclinical_pathway_evidence"]
            if row["tumor_cohort"] == cohort
            and row["evidence_tier"] == "in_vivo"
            and row["endpoint_class"] == "antitumor"
            and row.get("antitumor_efficacy_evidence") is True
            and row.get("include_in_antitumor_pathway_counts") is True
        }
        if q_3f[cohort]["in_vivo_pathway_studies_count"] != len(independent_in_vivo_ids):
            raise AssertionError(f"{cohort} in-vivo pathway count is not independently reproducible")
        if "PMID:25855725" in independent_in_vivo_ids:
            raise AssertionError("Perez-Gomez 2015 must not be counted as an antitumor in-vivo study")

    recomputed_periph = independently_derive_peripheral_decision(q_3f["TCGA-PAAD"], q_3f["TCGA-BRCA"])
    if (
        recomputed_periph["disposition"] != RULE_WITHIN_BAND_DISPOSITION
        or recomputed_periph["recommended_pick"] is not None
    ):
        raise AssertionError("Rule-derived peripheral comparison must stay within band with recommended_pick null")
    for key in (
        "recommended_pick",
        "alternate",
        "ddi_ici_differentiator_leader",
        "gate1_4comp_and_invivo_rescue_leader",
        "gate1_4comp_leader",
        "gate1_5comp_leader",
        "bulk_rna_leader",
        "in_vivo_rescue_leader",
        "sensitivity_band_5comp_points",
    ):
        if periph.get(key) != recomputed_periph[key]:
            raise AssertionError(f"Peripheral {key} mismatch: {periph.get(key)} != {recomputed_periph[key]}")
    rationale = g2["frozen_scores"]["recommendation_rationale"]
    verify_recommendation_rationale(q_3f["TCGA-PAAD"], q_3f["TCGA-BRCA"], rationale)
    if rationale != d3f["peripheral_indication_comparison"]["recommendation_rationale"]:
        raise AssertionError("gates.gate2 recommendation_rationale diverges from 3f output")
    if "spans [" in rationale or "target_axes_evidenced" in rationale:
        raise AssertionError("Curation-coverage axis counts must not be used as comparative evidence")
    for label, text in (("docs/gate_decisions/gate2.md", gate2_md), ("dossiers/gate2_specificity_filter.md", dossier_md)):
        if "curation-coverage metadata" not in text:
            raise AssertionError(f"{label} must qualify pathway-count interpretation")

    if g2["thresholds"] != d3f["thresholds"]:
        raise AssertionError("gates.gate2 thresholds diverge from 3f_gate2_filter_results.json")
    if g2["frozen_scores"]["summary"] != d3f["summary"]:
        raise AssertionError("gates.gate2 summary diverges from 3f_gate2_filter_results.json")
    if g2["frozen_scores"]["cellular_rescue_si_evidence"] != d3f["cellular_rescue_si_evidence"]:
        raise AssertionError("gates.gate2 cellular rescue/SI evidence diverges from 3f")
    if d3f["cellular_rescue_si_evidence"]["records_with_rescue_and_si_gt_3"] == 0:
        for label, text in (("docs/gate_decisions/gate2.md", gate2_md), ("dossiers/gate2_specificity_filter.md", dossier_md)):
            if "branch (b) is unexercised" not in text or "receptor-potency only" not in text:
                raise AssertionError(f"{label} must state that Gate 2 branch (b) is unexercised")

    q_g2 = g2["frozen_scores"]["peripheral_comparison"]
    for cohort in ("TCGA-PAAD", "TCGA-BRCA"):
        for k, v3f in q_3f[cohort].items():
            vg2 = q_g2[cohort][k]
            if isinstance(v3f, float):
                if not math.isclose(vg2, v3f, rel_tol=1e-12, abs_tol=1e-12):
                    raise AssertionError(f"Float mismatch on {cohort}.{k}: {vg2} != {v3f}")
            elif vg2 != v3f:
                raise AssertionError(f"Value mismatch on {cohort}.{k}: {vg2} != {v3f}")

    if d3g["fact_check_verdict_counts"].get("CONTRADICTED", 0) != 0:
        raise AssertionError("Found contradicted claims in 3g_citation_audit_summary.json")
    if d3g["fact_check_verdict_counts"].get("INCONCLUSIVE", 0) != 0:
        raise AssertionError("Found inconclusive fulltext claims in 3g_citation_audit_summary.json")

    supported = int(d3g["fact_check_verdict_counts"].get("SUPPORTED", 0))
    total_claims = int(d3g["fact_check_claim_count"])
    no_fulltext = int(d3g["fact_check_verdict_counts"].get("NO_FULLTEXT", 0))
    expected_audit_phrase = f"{supported} of {total_claims} claims verified against full text, {no_fulltext} without full text"
    if expected_audit_phrase not in gate2_md:
        raise AssertionError(f"docs/gate_decisions/gate2.md missing exact citation summary: {expected_audit_phrase!r}")

    for blob_label, text in (
        ("3b_bioactivity_curated.json", json.dumps(d3b)),
        ("3f_gate2_filter_results.json", json.dumps(d3f)),
        ("docs/gate_decisions/gate2.md", gate2_md),
        ("dossiers/gate2_specificity_filter.md", dossier_md),
        ("PROGRESS.json:gates.gate2", json.dumps(g2)),
    ):
        for phrase in FORBIDDEN_PHRASES:
            if phrase in text:
                raise AssertionError(f"Forbidden phrase {phrase!r} found in {blob_label}")

    for required in (
        GATE2_PASSED_WITHIN_BAND,
        periph["disposition"],
        periph["lock"],
        periph["carried_to"],
        g2["decision_utc"],
        g2["decided_by"],
        "TCGA-PAAD",
        "TCGA-BRCA",
        "TCGA-GBM",
        "dossiers/gate2_specificity_filter.md",
        g2["source_commit"],
    ):
        if required not in gate2_md:
            raise AssertionError(f"docs/gate_decisions/gate2.md missing {required!r}")

    for required in (
        "Research-Use-Only Guardrail",
        "TCGA-GBM",
        "TCGA-PAAD",
        "TCGA-BRCA",
        recomputed_periph["disposition"],
        "THCA-A",
        "28861508",
        "20649976",
        "27340777",
        "30323891",
        "31611800",
    ):
        if required not in dossier_md:
            raise AssertionError(f"dossiers/gate2_specificity_filter.md missing {required!r}")


def main() -> int:
    progress, loaded = verify_phase3_provenance_and_manifest(CURATED_DIR)
    verify_scientific_controls_and_rules(loaded)
    gate2_md = (REPO_ROOT / "docs" / "gate_decisions" / "gate2.md").read_text(encoding="utf-8")
    dossier_md = (REPO_ROOT / "dossiers" / "gate2_specificity_filter.md").read_text(encoding="utf-8")
    verify_gate2_decision_record(
        progress,
        loaded["3b_bioactivity_curated.json"],
        loaded["3f_gate2_filter_results.json"],
        loaded["3g_citation_audit_summary.json"],
        gate2_md,
        dossier_md,
    )
    print("GATE2_INTEGRITY_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, REPO_ROOT, canonical_row_sha256, sha256_file

EXPECTED_PHASE3_STEPS = (
    "3a_library_build",
    "3b_bioactivity_curation",
    "3c_admet_physchem",
    "3d_synthesis_precedents",
    "3e_msms_chemotyping",
    "3f_gate2_filter",
    "3g_gate2_dossier",
)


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


def verify_scientific_controls(loaded: dict[str, Any]) -> None:
    d3a = loaded["3a_compound_library.json"]
    if d3a["compound_count"] != 31 or len(d3a["compounds"]) != 31:
        raise AssertionError("Expected 31 named compounds in 3a_compound_library.json")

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

    d3c = loaded["3c_admet_physchem.json"]
    c3 = d3c["controls"]
    if not c3["ph74_acids_anionic_minus1"]["passed"] or not c3["ph74_neutral_phytocannabinoids_zero"]["passed"]:
        raise AssertionError("pH 7.4 ionization controls failed")
    pains_ctrl = c3["pains_positive_vs_negative_control"]
    if not pains_ctrl["passed"] or pains_ctrl["positive_control_pains_alerts"] < 1:
        raise AssertionError("Rhodanine PAINS positive control failed")
    if d3c["summary"]["pains_clean_named_count"] != 31:
        raise AssertionError("All 31 named compounds should be PAINS-clean")

    d3d = loaded["3d_synthesis_precedents.json"]
    if d3d["summary"]["decarboxylation_routes_conserved"] != 3:
        raise AssertionError("All 3 decarboxylation routes must pass atom-conservation")

    d3e = loaded["3e_msms_chemotyping.json"]
    if d3e["status"] != "skipped_no_spectra_provided" or d3e["spectra_files_detected"] != 0:
        raise AssertionError("3e_msms_chemotyping must cleanly record skipped_no_spectra_provided when 0 spectra")

    d3f = loaded["3f_gate2_filter_results.json"]
    summ = d3f["summary"]
    if (summ["named_advance_leads"], summ["named_advance_reference_probes"], summ["named_discard"]) != (15, 3, 13):
        raise AssertionError(f"Unexpected named verdict split: {summ}")
    if (summ["cellular_records_pass"], summ["cellular_records_reject"]) != (3, 6):
        raise AssertionError(f"Unexpected cellular pass/reject split: {summ}")
    if (summ["top50_cb2_series_advance"], summ["top50_cb2_series_discard_pains"]) != (48, 2):
        raise AssertionError(f"Unexpected top50 series split: {summ}")

    for dec in d3f["cellular_artifact_and_rescue_decisions"]:
        if dec["value_nm"] > 10000.0 and dec["verdict"] != "reject":
            raise AssertionError(f"High-dose >10 uM assay must be rejected: {dec['record_id']}")


def verify_gate2_decision_record(
    progress: dict[str, Any],
    d3f: dict[str, Any],
    d3g: dict[str, Any],
    gate2_md: str,
    dossier_md: str,
) -> None:
    g2 = progress["gates"].get("gate2")
    if not isinstance(g2, dict):
        raise AssertionError("Missing gates.gate2 in data/curated/PROGRESS.json")
    if g2["gate_id"] != "gate2" or g2["status"] != "pending_maintainer_approval":
        raise AssertionError(f"Unexpected gate2 status: {g2.get('status')}")
    if g2["cns_lock"] != {"gdc_project": "TCGA-GBM", "lock": "hard", "status": "locked", "carried_from": "gate1"}:
        raise AssertionError(f"Unexpected CNS lock in gates.gate2: {g2['cns_lock']}")

    periph = g2["peripheral"]
    if periph["disposition"] != "recommended_pending_maintainer_approval":
        raise AssertionError("Gate 2 peripheral must remain unlocked pending maintainer approval")
    if periph["lock"] != "unlocked_pending_maintainer_approval":
        raise AssertionError("Gate 2 peripheral lock field must remain unlocked")
    if periph["recommended_pick"] != "TCGA-PAAD" or periph["candidates"] != ["TCGA-BRCA", "TCGA-PAAD"]:
        raise AssertionError(f"Unexpected peripheral candidates/recommendation: {periph}")

    if g2["thresholds"] != d3f["thresholds"]:
        raise AssertionError("gates.gate2 thresholds diverge from 3f_gate2_filter_results.json")
    if g2["frozen_scores"]["summary"] != d3f["summary"]:
        raise AssertionError("gates.gate2 summary diverges from 3f_gate2_filter_results.json")

    q_g2 = g2["frozen_scores"]["peripheral_comparison"]
    q_3f = d3f["peripheral_indication_comparison"]["quantitative_comparison"]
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

    for required in (
        "pending_maintainer_approval",
        "recommended_pending_maintainer_approval",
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
        "recommended_pending_maintainer_approval",
        "THCA-A",
        "28861508",
    ):
        if required not in dossier_md:
            raise AssertionError(f"dossiers/gate2_specificity_filter.md missing {required!r}")


def main() -> int:
    progress, loaded = verify_phase3_provenance_and_manifest(CURATED_DIR)
    verify_scientific_controls(loaded)
    gate2_md = (REPO_ROOT / "docs" / "gate_decisions" / "gate2.md").read_text(encoding="utf-8")
    dossier_md = (REPO_ROOT / "dossiers" / "gate2_specificity_filter.md").read_text(encoding="utf-8")
    verify_gate2_decision_record(
        progress,
        loaded["3f_gate2_filter_results.json"],
        loaded["3g_citation_audit_summary.json"],
        gate2_md,
        dossier_md,
    )
    print("GATE2_INTEGRITY_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())

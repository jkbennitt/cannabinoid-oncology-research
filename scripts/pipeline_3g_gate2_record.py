#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, REPO_ROOT, utc_now_iso

GATE2_SOURCE_COMMIT = "3a6a0ff602eee8493b43f73dce3d04627eadfb58"
GATE1_BASELINE_COMMIT = "7b0ab651c7400a9a2ec949a433bc34d2d7205e33"
GATE1_TAG = "gate1-2026-12-06"


def build_gate2_record(d3f: dict[str, Any]) -> dict[str, Any]:
    advancing_leads = [
        r["compound_id"] for r in d3f["named_compound_decisions"] if r["verdict"] == "advance"
    ]
    advancing_probes = [
        r["compound_id"]
        for r in d3f["named_compound_decisions"]
        if r["verdict"] == "advance_reference_probe"
    ]
    discarded = [
        r["compound_id"] for r in d3f["named_compound_decisions"] if r["verdict"] == "discard"
    ]
    periph = d3f["peripheral_indication_comparison"]
    return {
        "gate_id": "gate2",
        "status": "pending_maintainer_approval",
        "generated_utc": utc_now_iso(),
        "decision_utc": None,
        "decided_by": None,
        "scope": "Preclinical compound specificity and artifact filtering + peripheral indication recommendation. Not a clinical efficacy, treatment, or dosing decision.",
        "cns_lock": {
            "gdc_project": "TCGA-GBM",
            "lock": "hard",
            "status": "locked",
            "carried_from": "gate1",
        },
        "peripheral": {
            "disposition": periph["disposition"],
            "candidates": periph["candidates"],
            "recommended_pick": periph["recommended_pick"],
            "alternate": periph["alternate"],
            "lock": "unlocked_pending_maintainer_approval",
        },
        "source_commit": GATE2_SOURCE_COMMIT,
        "thresholds": d3f["thresholds"],
        "frozen_scores": {
            "source": "data/curated/3f_gate2_filter_results.json",
            "summary": d3f["summary"],
            "peripheral_comparison": periph["quantitative_comparison"],
            "advancing_lead_ids": advancing_leads,
            "advancing_reference_probe_ids": advancing_probes,
            "discarded_compound_ids": discarded,
        },
        "dossier": "dossiers/gate2_specificity_filter.md",
        "decision_mirror": "docs/gate_decisions/gate2.md",
        "citation_audit": "data/curated/3g_citation_audit_summary.json",
        "provenance": {
            "branch": "feat/phase3-gate2",
            "base_commit": GATE1_BASELINE_COMMIT,
            "gate1_tag": GATE1_TAG,
            "license_lane": LICENSE_LANE_PERMISSIVE,
        },
    }


def render_gate2_markdown(gate2: dict[str, Any], d3g: dict[str, Any]) -> str:
    summ = gate2["frozen_scores"]["summary"]
    qcomp = gate2["frozen_scores"]["peripheral_comparison"]
    paad = qcomp["TCGA-PAAD"]
    brca = qcomp["TCGA-BRCA"]
    thresh = gate2["thresholds"]
    lines = [
        "# Gate 2 decision record (pending maintainer approval)",
        "",
        "Preclinical compound specificity and artifact filtering plus peripheral indication recommendation. Not a clinical efficacy, treatment, or dosing decision. Primary record: `gates.gate2` in `data/curated/PROGRESS.json`.",
        "",
        "| Field | Value |",
        "| :--- | :--- |",
        f"| Gate | `{gate2['gate_id']}` |",
        f"| Status | `{gate2['status']}` |",
        f"| Generated UTC | `{gate2['generated_utc']}` |",
        "| Decided by | `null` (awaiting Jason Bennitt maintainer review & merge approval) |",
        f"| Source commit | `{gate2['source_commit']}` |",
        f"| Gate 1 baseline | `{GATE1_BASELINE_COMMIT}` (`{GATE1_TAG}`) |",
        "| Dossier | `dossiers/gate2_specificity_filter.md` |",
        "| Filter results | `data/curated/3f_gate2_filter_results.json` |",
        "| Citation audit | `data/curated/3g_citation_audit_summary.json` |",
        "| Mirror | `docs/gate_decisions/gate2.md` |",
        "",
        "## Gate 2 Thresholds & Summary Counts",
        "",
        f"- Max human target Ki/EC50/IC50: `{thresh['max_target_binding_nm']}` nM",
        f"- Max rescued tumor cellular IC50: `{thresh['max_cellular_ic50_nm']}` nM (with normal-cell SI > `{thresh['min_normal_cell_selectivity_index']}` or KO/antagonist rescue)",
        f"- Max PAINS alerts: `{thresh['max_pains_alerts']}`",
        f"- Named library (31 compounds): **{summ['named_advance_leads']}** `advance` leads, **{summ['named_advance_reference_probes']}** `advance_reference_probe` (`SR141716A`, `SR144528`, `AM630`), **{summ['named_discard']}** `discard`",
        f"- Curated cellular tumor/rescue records (9 assays): **{summ['cellular_records_pass']}** `pass`, **{summ['cellular_records_reject']}** `reject` (14.6–26.7 uM artifacts)",
        f"- ChEMBL CB2-selective top 50 series: **{summ['top50_cb2_series_advance']}** `advance` (**{summ['top50_cb2_series_advance_cns_mpo_ge_4']}** with CNS MPO >= 4.0), **{summ['top50_cb2_series_discard_pains']}** `discard` (PAINS); **{summ['congeneric_series_total_paired_cb2_cb1']}** paired CB2/CB1 compounds across **{summ['congeneric_series_cb2_selective_scaffolds']}** selective scaffolds (n >= 15)",
        f"- Citation audit (`dossiers/gate2_specificity_filter.md`): {d3g['reference_count']} references verified ({d3g['verification_status_counts']}), {d3g['open_access_fulltext_pdfs_downloaded']} open-access PDFs audited, {d3g['fact_check_claim_count']} claims ({d3g['fact_check_verdict_counts']})",
        "",
        "## Peripheral Hard-Pick Comparison (Full-Precision Frozen Values)",
        "",
        "| Cohort | Disposition | Gate 1 4c | Gate 1 5c | Regimen DDI | Bulk TCGA Subscore | `CNR2` p90 RSEM | `GPR55` Med RSEM | `TRPV2` Med RSEM | `PPARG` Med RSEM |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        f"| `TCGA-PAAD` | Recommended (`recommended_pending_maintainer_approval`) | {paad['gate1_4comp_no_safety']} | {paad['gate1_5comp_with_safety']} | {paad['regimen_ddi_compatibility']} | {paad['bulk_tcga_rna_subscore']} | {paad['tcga_cnr2_p90_rsem']} | {paad['tcga_gpr55_med_rsem']} | {paad['tcga_trpv2_med_rsem']} | {paad['tcga_pparg_med_rsem']} |",
        f"| `TCGA-BRCA` | Alternate | {brca['gate1_4comp_no_safety']} | {brca['gate1_5comp_with_safety']} | {brca['regimen_ddi_compatibility']} | {brca['bulk_tcga_rna_subscore']} | {brca['tcga_cnr2_p90_rsem']} | {brca['tcga_gpr55_med_rsem']} | {brca['tcga_trpv2_med_rsem']} | {brca['tcga_pparg_med_rsem']} |",
        "",
        "## Disposition",
        "",
        "| Track | Record |",
        "| :--- | :--- |",
        "| CNS | `TCGA-GBM` `hard` `locked` (carried from `gate1`) |",
        f"| Peripheral | `{gate2['peripheral']['disposition']}` (`{gate2['peripheral']['lock']}`) |",
        f"| Recommended Pick | `{gate2['peripheral']['recommended_pick']}` (alternate: `{gate2['peripheral']['alternate']}`) |",
        f"| Candidates | `{'`, `'.join(gate2['peripheral']['candidates'])}` |",
        "",
        "Peripheral lock decision is intentionally deferred to maintainer Jason Bennitt.",
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description="Write gates.gate2 into data/curated/PROGRESS.json and docs/gate_decisions/gate2.md.")
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--mirror-path", type=Path, default=REPO_ROOT / "docs" / "gate_decisions" / "gate2.md")
    args = parser.parse_args()

    d3f = json.loads((args.curated_dir / "3f_gate2_filter_results.json").read_text(encoding="utf-8"))
    d3g = json.loads((args.curated_dir / "3g_citation_audit_summary.json").read_text(encoding="utf-8"))
    progress_path = args.curated_dir / "PROGRESS.json"
    progress = json.loads(progress_path.read_text(encoding="utf-8"))

    gate2 = build_gate2_record(d3f)
    progress["gates"]["gate2"] = gate2
    progress["updated_utc"] = utc_now_iso()
    progress_path.write_text(json.dumps(progress, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    args.mirror_path.parent.mkdir(parents=True, exist_ok=True)
    args.mirror_path.write_text(render_gate2_markdown(gate2, d3g), encoding="utf-8")
    print(f"GATE2_RECORD_WRITTEN: {progress_path} & {args.mirror_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

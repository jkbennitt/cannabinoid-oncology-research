#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    DEFAULT_PLUGINS_ROOT,
    LICENSE_LANE_PERMISSIVE,
    stamp_row_provenance,
    utc_now_iso,
)

PRODUCTS = [
    ("EPIDIOLEX", "CANNABIDIOL", None),
    ("MARINOL", "DRONABINOL", "supportive_care"),
    ("SYNDROS", "DRONABINOL", "supportive_care"),
    ("CESAMET", "NABILONE", "supportive_care"),
]

FAERS_DRUGS = ["CANNABIDIOL", "DRONABINOL", "NABILONE", "NABIXIMOLS"]

ONCOLOGY_DDI_PROBES = [
    ("CANNABIDIOL", "EVEROLIMUS", "CYP3A4+P-gp_substrate_mTORi"),
    ("CANNABIDIOL", "TACROLIMUS", "CYP3A4+P-gp_calcineurin_inhibitor"),
    ("CANNABIDIOL", "TEMOZOLOMIDE", "GBM_SOC_alkylator"),
    ("CANNABIDIOL", "PACLITAXEL", "CYP2C8+CYP3A4+P-gp_taxane"),
    ("CANNABIDIOL", "TAMOXIFEN", "CYP2D6+CYP3A4+CYP2C9_endocrine"),
    ("CANNABIDIOL", "PEMBROLIZUMAB", "PD-1_checkpoint_inhibitor"),
    ("CANNABIDIOL", "NIVOLUMAB", "PD-1_checkpoint_inhibitor"),
    ("CANNABIDIOL", "WARFARIN", "CYP2C9_narrow_TI_control"),
    ("CANNABIDIOL", "CLOBAZAM", "CYP2C19_positive_control"),
    ("DRONABINOL", "PACLITAXEL", "CYP2C8+CYP3A4_taxane"),
    ("DRONABINOL", "PEMBROLIZUMAB", "PD-1_checkpoint_inhibitor"),
    ("DRONABINOL", "NIVOLUMAB", "PD-1_checkpoint_inhibitor"),
    ("DRONABINOL", "WARFARIN", "CYP2C9_narrow_TI_control"),
    ("DRONABINOL", "TEMOZOLOMIDE", "GBM_SOC_alkylator"),
    ("NABILONE", "CISPLATIN", "Oncology_CINV_coexposure"),
]


def run_fda(fda_dir: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["uv", "run", "scripts/openfda_query.py", *args], cwd=fda_dir, capture_output=True, text=True, check=False)


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproducibly curate openFDA cannabinoid SPL labels and FAERS DDI probes.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fda_dir = args.plugins_dir / "scientific-literature" / "skills" / "openfda_database"
    now = utc_now_iso()

    labels_out: list[dict[str, Any]] = []
    for brand, generic, endpoint_cls in PRODUCTS:
        out_f = args.cache_dir / ("label_nabilone_fallback.json" if brand == "CESAMET" else f"label_{brand.lower()}.json")
        if not out_f.exists():
            query = '"nabilone"+AND+"cesamet"' if brand == "CESAMET" else f'openfda.brand_name:"{brand}"'
            run_fda(fda_dir, ["search", "--category", "drug", "--endpoint", "label", "--search", query, "--limit", "5", "--output", str(out_f)])
        if not out_f.exists():
            continue
        results = json.loads(out_f.read_text(encoding="utf-8")).get("results", [])
        if not results:
            continue
        best = max(results, key=lambda r: len(" ".join(r.get("drug_interactions", []))) + len(" ".join(r.get("clinical_pharmacology", []))))
        ofda = best.get("openfda", {})
        di_text = " ".join(best.get("drug_interactions", []))
        cp_text = " ".join(best.get("clinical_pharmacology", []))
        warn_text = " ".join(best.get("warnings_and_cautions", []) + best.get("warnings", []))
        ind_text = " ".join(best.get("indications_and_usage", []))
        full_blob = f"{di_text} {cp_text} {warn_text}"
        flags = sorted(set(re.findall(r"\b(CYP2C9|CYP2C19|CYP3A4|CYP1A2|CYP2B6|CYP2C8|UGT1A9|UGT2B7|P-gp|P-glycoprotein|ABCB1|BCRP|ABCG2|BSEP)\b", full_blob, re.I)))
        set_id = best.get("set_id") or best.get("id") or brand
        source_id = f"SPL:{set_id}"
        row = {
            "brand_name": brand,
            "generic_name": generic,
            "openfda_brand_names": ofda.get("brand_name", [brand]),
            "openfda_generic_names": ofda.get("generic_name", [generic]),
            "application_number": ofda.get("application_number", []),
            "effective_time": best.get("effective_time"),
            "set_id": set_id,
            "approved_indications_excerpt": ind_text[:400],
            "cyp_and_transporter_flags": flags,
            "provenance": {
                "source_db": "openFDA_drug_label",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_CC0",
            },
        }
        labels_out.append(stamp_row_provenance(row, source_id, "clinical", endpoint_cls, LICENSE_LANE_PERMISSIVE))

    drug_summaries: list[dict[str, Any]] = []
    for drug in FAERS_DRUGS:
        prefix = "faers_mp" if drug in ("NABILONE", "NABIXIMOLS") else "faers"
        tot_f = args.cache_dir / f"{prefix}_tot_{drug.lower()}.json"
        rx_f = args.cache_dir / f"{prefix}_rx_{drug.lower()}.json"
        ddi_f = args.cache_dir / f"{prefix}_ddi_{drug.lower()}.json"
        total_events = json.loads(tot_f.read_text(encoding="utf-8")).get("meta", {}).get("results", {}).get("total", 0) if tot_f.exists() else 0
        ddi_total = json.loads(ddi_f.read_text(encoding="utf-8")).get("meta", {}).get("results", {}).get("total", 0) if ddi_f.exists() else 0
        top_rx = json.loads(rx_f.read_text(encoding="utf-8")).get("results", [])[:15] if rx_f.exists() else []
        source_id = f"FAERS:{drug}"
        row = {
            "generic_name": drug,
            "total_faers_reports": total_events,
            "ddi_or_hepatotoxicity_reports": ddi_total,
            "top_meddra_reactions": top_rx,
            "provenance": {
                "source_db": "openFDA_FAERS",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_CC0",
            },
        }
        drug_summaries.append(stamp_row_provenance(row, source_id, "clinical", None, LICENSE_LANE_PERMISSIVE))

    probes_out: list[dict[str, Any]] = []
    for cann, partner, mech in ONCOLOGY_DDI_PROBES:
        tot_f = args.cache_dir / f"faers_pair_tot_{cann.lower()}_{partner.lower()}.json"
        rx_f = args.cache_dir / f"faers_pair_{cann.lower()}_{partner.lower()}.json"
        total_pair = json.loads(tot_f.read_text(encoding="utf-8")).get("meta", {}).get("results", {}).get("total", 0) if tot_f.exists() else 0
        top_rx = json.loads(rx_f.read_text(encoding="utf-8")).get("results", [])[:8] if rx_f.exists() else []
        source_id = f"FAERS_PAIR:{cann}+{partner}"
        row = {
            "cannabinoid": cann,
            "oncology_or_control_partner": partner,
            "ddi_mechanism_pathway": mech,
            "co_reported_faers_cases": total_pair,
            "top_co_reported_reactions": top_rx,
            "provenance": {
                "source_db": "openFDA_FAERS",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_CC0",
            },
        }
        probes_out.append(stamp_row_provenance(row, source_id, "clinical", None, LICENSE_LANE_PERMISSIVE))

    (args.output_dir / "1d_openfda_labels_ddi.json").write_text(
        json.dumps(
            {
                "schema_version": "1.1",
                "generated_utc": now,
                "caveat": "openFDA label text reflects FDA-approved labeling for specific products (Epidiolex, Marinol, Syndros, Cesamet). FAERS counts are spontaneous reporting data and cannot establish incidence rates or causality.",
                "labels": labels_out,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (args.output_dir / "1d_openfda_faers_signals.json").write_text(
        json.dumps(
            {
                "schema_version": "1.1",
                "generated_utc": now,
                "caveat": "FAERS is a spontaneous adverse event reporting system subject to reporting bias and confounding; co-reported counts identify pharmacovigilance hypotheses for CYP/transporter/ICI DDI screening, not causal risk ratios.",
                "drug_summaries": drug_summaries,
                "oncology_and_control_co_exposure_probes": probes_out,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"1d complete: {len(labels_out)} labels, {len(drug_summaries)} drug summaries, {len(probes_out)} co-exposure probes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

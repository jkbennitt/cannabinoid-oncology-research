#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    DEFAULT_PLUGINS_ROOT,
    LICENSE_LANE_PERMISSIVE,
    LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
    stamp_row_provenance,
    utc_now_iso,
)


def run_cmd(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)


def main() -> int:
    parser = argparse.ArgumentParser(description="Curate GTEx v2 (permissive_core) and HPA (isolated share_alike_cc_by_sa_3_0) tissue expression.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    gtex_dir = args.plugins_dir / "genomics" / "skills" / "gtex_database"
    hpa_dir = args.plugins_dir / "structural-biology" / "skills" / "human_protein_atlas_database"
    now = utc_now_iso()

    targets = json.loads((args.output_dir / "1a_target_panel_standardized.json").read_text(encoding="utf-8"))["targets"]

    gtex_profiles: list[dict[str, Any]] = []
    hpa_profiles: list[dict[str, Any]] = []

    for t in targets:
        sym = t["symbol"]
        ens = t["ensembl_gene_id"]

        gid_f = args.cache_dir / f"gtex_id_{sym}.json"
        gexpr_f = args.cache_dir / f"gtex_expr_{sym}.json"
        if not gid_f.exists():
            run_cmd(["uv", "run", "scripts/gtex_cli.py", "resolve-gencode-id", sym, "--output", str(gid_f)], gtex_dir)
        gd = json.loads(gid_f.read_text(encoding="utf-8"))
        gencode_id = gd.get("gencode_id") or gd.get("gencodeId")

        if gencode_id and not gexpr_f.exists():
            run_cmd(["uv", "run", "scripts/gtex_cli.py", "get-median-expression", gencode_id, "--output", str(gexpr_f)], gtex_dir)
        ed = json.loads(gexpr_f.read_text(encoding="utf-8"))
        rows = ed if isinstance(ed, list) else (ed.get("data") or ed.get("expression") or [])
        tissue_tpm: dict[str, float] = {}
        for r in rows:
            tid = r.get("tissueSiteDetailId") or r.get("tissue_id") or r.get("tissue")
            val = r.get("median") if r.get("median") is not None else r.get("median_tpm")
            if tid is not None and val is not None:
                tissue_tpm[tid] = round(float(val), 4)

        cns_vals = {k: v for k, v in tissue_tpm.items() if k.startswith("Brain") or "Spinal" in k}
        immune_vals = {k: v for k, v in tissue_tpm.items() if k in {"Spleen", "Whole_Blood", "Whole Blood", "Cells_EBV-transformed_lymphocytes"}}
        cns_max = max(cns_vals.values()) if cns_vals else 0.0
        cns_mean = round(sum(cns_vals.values()) / len(cns_vals), 4) if cns_vals else 0.0
        immune_max = max(immune_vals.values()) if immune_vals else 0.0
        top5 = sorted(tissue_tpm.items(), key=lambda kv: kv[1], reverse=True)[:5]

        grow: dict[str, Any] = {
            "symbol": sym,
            "ensembl_gene_id": ens,
            "gencode_id": gencode_id,
            "panel_category": t["panel_category"],
            "gtex_cns_max_tpm": round(cns_max, 4),
            "gtex_cns_mean_tpm": cns_mean,
            "gtex_immune_max_tpm": round(immune_max, 4),
            "gtex_spleen_tpm": tissue_tpm.get("Spleen"),
            "gtex_whole_blood_tpm": tissue_tpm.get("Whole_Blood"),
            "gtex_liver_tpm": tissue_tpm.get("Liver"),
            "gtex_cns_to_immune_ratio": round((cns_max + 0.01) / (immune_max + 0.01), 3),
            "gtex_top5_tissues_tpm": [{"tissue": k, "median_tpm": v} for k, v in top5],
            "gtex_all_tissues_tpm": tissue_tpm,
            "provenance": {
                "source_db": "GTEx_APIv2",
                "source_id": str(gencode_id),
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "GTEx_Open_Access",
            },
        }
        gtex_profiles.append(stamp_row_provenance(grow, str(gencode_id), "in_silico", None, LICENSE_LANE_PERMISSIVE))

        hpa_f = args.cache_dir / f"hpa_{sym}.json"
        hpa_t_f = args.cache_dir / f"hpa_tissue_{sym}.json"
        if not hpa_f.exists():
            run_cmd(["uv", "run", "scripts/hpa_cli.py", "get-atlas-entry", ens, "--output", str(hpa_f)], hpa_dir)
        if not hpa_t_f.exists():
            run_cmd(["uv", "run", "scripts/hpa_cli.py", "get-tissue-expression", ens, "--output", str(hpa_t_f)], hpa_dir)
        hd = json.loads(hpa_f.read_text(encoding="utf-8"))
        if isinstance(hd, list) and hd:
            hd = hd[0]
        htd = json.loads(hpa_t_f.read_text(encoding="utf-8")) if hpa_t_f.exists() else {}
        hrow: dict[str, Any] = {
            "symbol": sym,
            "ensembl_gene_id": ens,
            "panel_category": t["panel_category"],
            "hpa_rna_tissue_specificity": hd.get("RNA tissue specificity"),
            "hpa_rna_tissue_distribution": hd.get("RNA tissue distribution"),
            "hpa_rna_protein_agreement": hd.get("RNA_protein_agreement"),
            "hpa_subcellular_main_location": hd.get("Subcellular main location") or hd.get("Subcellular location") or [],
            "hpa_tissue_expression_summary": (
                htd.get("tissue_expression") or htd.get("tissues") or htd if isinstance(htd, dict) else htd
            ),
            "provenance": {
                "source_db": "HumanProteinAtlas_Latest",
                "source_id": ens,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
                "upstream_license": "CC-BY-SA-3.0",
            },
        }
        hpa_profiles.append(stamp_row_provenance(hrow, ens, "in_silico", None, LICENSE_LANE_SHARE_ALIKE_CC_BY_SA))

    by_sym = {r["symbol"]: r for r in gtex_profiles}
    cnr1, cnr2, cyp3a4 = by_sym["CNR1"], by_sym["CNR2"], by_sym["CYP3A4"]
    controls = {
        "cnr1_cns_enriched_positive_control": {
            "passed": cnr1["gtex_cns_max_tpm"] > 5.0 and cnr1["gtex_cns_max_tpm"] > 5.0 * max(cnr1["gtex_immune_max_tpm"], 0.01),
            "cnr1_cns_max_tpm": cnr1["gtex_cns_max_tpm"],
            "cnr1_immune_max_tpm": cnr1["gtex_immune_max_tpm"],
            "ratio": cnr1["gtex_cns_to_immune_ratio"],
        },
        "cnr2_immune_vs_cns_positive_control": {
            "passed": cnr2["gtex_immune_max_tpm"] > cnr2["gtex_cns_max_tpm"] and cnr2["gtex_cns_max_tpm"] < 1.0,
            "cnr2_immune_max_tpm": cnr2["gtex_immune_max_tpm"],
            "cnr2_cns_max_tpm": cnr2["gtex_cns_max_tpm"],
            "ratio": cnr2["gtex_cns_to_immune_ratio"],
        },
        "cyp3a4_hepatic_adme_positive_control": {
            "passed": (cyp3a4["gtex_liver_tpm"] or 0.0) > 50.0 and cyp3a4["gtex_cns_max_tpm"] < 1.0,
            "cyp3a4_liver_tpm": cyp3a4["gtex_liver_tpm"],
            "cyp3a4_cns_max_tpm": cyp3a4["gtex_cns_max_tpm"],
        },
    }

    (args.output_dir / "2b_gtex_expression.json").write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "generated_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "biological_controls": controls,
                "expression_profiles": gtex_profiles,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (args.output_dir / "2b_hpa_cc_by_sa.json").write_text(
        json.dumps(
            {
                "schema_version": "2.0",
                "generated_utc": now,
                "license_lane": LICENSE_LANE_SHARE_ALIKE_CC_BY_SA,
                "license_notice": "Human Protein Atlas data is licensed under CC BY-SA 3.0 (https://www.proteinatlas.org/about/licence) and is isolated from permissive_core CC-BY 4.0 datasets.",
                "expression_profiles": hpa_profiles,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"2b complete: {len(gtex_profiles)} GTEx permissive_core rows, {len(hpa_profiles)} HPA CC-BY-SA-3.0 rows isolated")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, REPO_ROOT, stamp_row_provenance


def run(
    scratch_dir: Path,
    curated_dir: Path = CURATED_DIR,
    top_per_context: int = 20,
    max_per_parent: int = 3,
    seed: int = 20261206,
) -> None:
    input_json = scratch_dir / "rust_screen_input.json"
    out_json = curated_dir / "4e_rust_screened_shortlist.json"
    out_parquet = curated_dir / "4e_rust_screened_shortlist.parquet"

    subprocess.run(
        [
            "cargo",
            "run",
            "--release",
            "-p",
            "cannabis-onc-cli",
            "--",
            "screen-phase4",
            "--input",
            str(input_json),
            "--input-4d-parquet",
            str(curated_dir / "4d_enumerated_analogues.parquet"),
            "--input-4d-summary",
            str(curated_dir / "4d_enumeration_summary.json"),
            "--output",
            str(out_json),
            "--top-per-context",
            str(top_per_context),
            "--max-per-parent",
            str(max_per_parent),
            "--seed",
            str(seed),
        ],
        cwd=REPO_ROOT,
        check=True,
    )

    doc = json.loads(out_json.read_text(encoding="utf-8"))
    flat_rows = []
    for row in doc["shortlist"]:
        stamp_row_provenance(
            row,
            source_id=row["source_id"],
            evidence_tier="in_silico",
            endpoint_class=None,
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        flat_rows.append(
            {
                "candidate_id": row["candidate_id"],
                "inchikey": row["inchikey"],
                "isomeric_smiles": row["isomeric_smiles"],
                "murcko_scaffold_smiles": row["murcko_scaffold_smiles"],
                "generation_mode": row["generation_mode"],
                "parent_id": row["parent_id"],
                "parent_name": row["parent_name"],
                "parent_has_pubchem_vendors": row["parent_has_pubchem_vendors"],
                "parent_ord_hits": row["parent_ord_hits"],
                "parent_patent_hits": row["parent_patent_hits"],
                "mmpa_transform_id": row["mmpa_transform_id"],
                "mmpa_transform": row["mmpa_transform"],
                "pred_cnr2_pki": row["pred_cnr2_pki"],
                "pred_cnr2_ki_nm": row["pred_cnr2_ki_nm"],
                "pred_cnr1_pki": row["pred_cnr1_pki"],
                "pred_cnr1_ki_nm": row["pred_cnr1_ki_nm"],
                "pred_cb2_over_cb1_delta_pki_unrounded": row["pred_cb2_over_cb1_delta_pki_unrounded"],
                "pred_cb2_over_cb1_delta_pki": row["pred_cb2_over_cb1_delta_pki"],
                "pred_cb2_over_cb1_selectivity_tier": row["pred_cb2_over_cb1_selectivity_tier"],
                "pred_gpr55_pactivity": row["pred_gpr55_pactivity"],
                "pred_trpv1_pactivity": row["pred_trpv1_pactivity"],
                "gpr55_in_ad": row["gpr55_in_ad"],
                "in_applicability_domain": row["in_applicability_domain"],
                "mw": row["mw"],
                "clogp": row["clogp"],
                "tpsa": row["tpsa"],
                "cns_mpo": row["cns_mpo"],
                "sa_score": row["sa_score"],
                "pains_alerts": row["pains_alerts"],
                "morgan_tanimoto_max": row["morgan_tanimoto_max"],
                "morgan_best_query_id": row["morgan_best_query_id"],
                "pharmacophore_tanimoto_max": row["pharmacophore_tanimoto_max"],
                "gbm_eligible": row["gbm_context"]["eligible"],
                "gbm_score": row["gbm_context"]["composite_score"],
                "gbm_rank": row["gbm_context"]["rank"],
                "brca_eligible": row["brca_context"]["eligible"],
                "brca_score": row["brca_context"]["composite_score"],
                "brca_rank": row["brca_context"]["rank"],
                "paad_eligible": row["paad_context"]["eligible"],
                "paad_score": row["paad_context"]["composite_score"],
                "paad_rank": row["paad_context"]["rank"],
                "source_id": row["source_id"],
                "evidence_tier": row["evidence_tier"],
                "endpoint_class": row["endpoint_class"],
                "license_lane": row["license_lane"],
                "provenance_sha256": row["provenance_sha256"],
            }
        )

    out_json.write_text(
        json.dumps(doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    parquet_script = (
        "import json, sys, pandas as pd; "
        "rows = json.loads(sys.stdin.read()); "
        f"pd.DataFrame(rows).to_parquet({str(out_parquet)!r}, index=False)"
    )
    subprocess.run(
        ["uv", "run", "--with", "pandas>=2.2.0", "--with", "pyarrow>=17.0.0", "python", "-c", parquet_script],
        input=json.dumps(flat_rows),
        text=True,
        cwd=REPO_ROOT,
        check=True,
    )

    subprocess.run(
        [
            "cargo",
            "run",
            "-p",
            "cannabis-onc-cli",
            "--",
            "validate-phase4",
            "--models",
            str(curated_dir / "4b_qsar_models_and_metrics.json"),
            "--shortlist",
            str(out_json),
            "--input-4d-parquet",
            str(curated_dir / "4d_enumerated_analogues.parquet"),
            "--input-4d-summary",
            str(curated_dir / "4d_enumeration_summary.json"),
        ],
        cwd=REPO_ROOT,
        check=True,
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 4e Rust rayon + SIMD screening and validation.")
    parser.add_argument("--scratch-dir", type=Path, required=True)
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--top-per-context", type=int, default=20)
    parser.add_argument("--max-per-parent", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20261206)
    args = parser.parse_args()
    run(args.scratch_dir, args.curated_dir, args.top_per_context, args.max_per_parent, args.seed)
    return 0


if __name__ == "__main__":
    sys.exit(main())

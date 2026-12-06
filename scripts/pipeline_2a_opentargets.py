#!/usr/bin/env python3
from __future__ import annotations

import argparse
import concurrent.futures
import json
import subprocess
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    DEFAULT_PLUGINS_ROOT,
    LICENSE_LANE_PERMISSIVE,
    THERAPEUTIC_SYMBOLS,
    stamp_row_provenance,
    utc_now_iso,
)

DISEASE_PANEL_QUERY = """
query DiseasePanelTargets($efoId: String!, $targets: [String!]!) {
  disease(efoId: $efoId) {
    id
    name
    default: associatedTargets(Bs: $targets, page: {index: 0, size: 50}) {
      count
      rows {
        score
        target {
          id
          approvedSymbol
        }
        datatypeScores {
          id
          score
        }
        datasourceScores {
          id
          score
        }
      }
    }
    direct: associatedTargets(Bs: $targets, enableIndirect: false, page: {index: 0, size: 50}) {
      count
      rows {
        score
        target {
          id
          approvedSymbol
        }
        datatypeScores {
          id
          score
        }
        datasourceScores {
          id
          score
        }
      }
    }
  }
}
"""


def run_ot(ot_dir: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(["uv", "run", "scripts/query_opentargets.py", *args], cwd=ot_dir, capture_output=True, text=True, check=False)


def summarize_association_rows(rows: list[dict[str, Any]]) -> dict[str, Any]:
    scores_by_gene: dict[str, float] = {}
    datatypes_by_gene: dict[str, dict[str, float]] = {}
    for row in rows:
        symbol = row["target"]["approvedSymbol"]
        scores_by_gene[symbol] = round(float(row["score"]), 4)
        datatypes_by_gene[symbol] = {
            dt["id"]: round(float(dt["score"]), 4)
            for dt in (row.get("datatypeScores") or [])
            if float(dt.get("score", 0.0)) > 0.0
        }
    therapeutic_scores = {k: v for k, v in scores_by_gene.items() if k in THERAPEUTIC_SYMBOLS}
    genetic = sum(
        datatypes_by_gene.get(k, {}).get("genetic_association", 0.0)
        + datatypes_by_gene.get(k, {}).get("somatic_mutation", 0.0)
        for k in therapeutic_scores
    )
    literature = sum(datatypes_by_gene.get(k, {}).get("literature", 0.0) for k in therapeutic_scores)
    clinical = sum(datatypes_by_gene.get(k, {}).get("clinical", 0.0) for k in therapeutic_scores)
    return {
        "panel_targets_associated": len(scores_by_gene),
        "therapeutic_targets_associated": len(therapeutic_scores),
        "sum_official_therapeutic_ot_score": round(sum(therapeutic_scores.values()), 4),
        "max_official_therapeutic_ot_score": round(max(therapeutic_scores.values()), 4) if therapeutic_scores else 0.0,
        "therapeutic_datatype_sums": {
            "literature": round(literature, 4),
            "genetic_plus_somatic": round(genetic, 4),
            "clinical": round(clinical, 4),
        },
        "official_scores_by_gene": scores_by_gene,
        "datatype_scores_by_gene": datatypes_by_gene,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch official Open Targets disease-target overall association scores and target druggability/safety.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--drug-cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.drug_cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    ot_dir = args.plugins_dir / "genomics" / "skills" / "opentargets_database"
    now = utc_now_iso()

    targets_meta = json.loads((args.output_dir / "1a_target_panel_standardized.json").read_text(encoding="utf-8"))["targets"]
    tumors_meta = json.loads((args.output_dir / "1a_tumor_tissue_ontologies.json").read_text(encoding="utf-8"))["tumors"]
    ensembl_ids = [t["ensembl_gene_id"] for t in targets_meta]

    def fetch_disease(tm: dict[str, Any]) -> dict[str, Any]:
        did = tm["opentargets_disease_id"]
        out_f = args.cache_dir / f"ot_disease_v2_{did}.json"
        if not out_f.exists():
            run_ot(
                ot_dir,
                [
                    "--output", str(out_f),
                    "custom-query", DISEASE_PANEL_QUERY,
                    "--variables", json.dumps({"efoId": did, "targets": ensembl_ids}),
                ],
            )
        raw = json.loads(out_f.read_text(encoding="utf-8"))
        dis = raw.get("disease") or (raw.get("data") or {}).get("disease") or {}
        default_summary = summarize_association_rows((dis.get("default") or {}).get("rows") or [])
        direct_summary = summarize_association_rows((dis.get("direct") or {}).get("rows") or [])

        row: dict[str, Any] = {
            "tumor_name": tm["query_term"],
            "compartment": tm["compartment"],
            "disease_id": did,
            "opentargets_disease_name": dis.get("name"),
            **default_summary,
            "direct_panel_targets_associated": direct_summary["panel_targets_associated"],
            "direct_therapeutic_targets_associated": direct_summary["therapeutic_targets_associated"],
            "direct_sum_official_therapeutic_ot_score": direct_summary["sum_official_therapeutic_ot_score"],
            "direct_max_official_therapeutic_ot_score": direct_summary["max_official_therapeutic_ot_score"],
            "direct_therapeutic_datatype_sums": direct_summary["therapeutic_datatype_sums"],
            "direct_official_scores_by_gene": direct_summary["official_scores_by_gene"],
            "direct_datatype_scores_by_gene": direct_summary["datatype_scores_by_gene"],
            "provenance": {
                "source_db": "OpenTargets_Platform_GraphQL_Official_AssociatedTargets",
                "source_id": did,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "OpenTargets_Open_Access",
            },
        }
        return stamp_row_provenance(row, did, "in_silico", None, LICENSE_LANE_PERMISSIVE)

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        tumor_matrix = list(pool.map(fetch_disease, tumors_meta))
    tumor_matrix.sort(key=lambda x: x["sum_official_therapeutic_ot_score"], reverse=True)

    targets_out: list[dict[str, Any]] = []
    for t in targets_meta:
        sym = t["symbol"]
        ens = t["ensembl_gene_id"]
        drug_f = args.drug_cache_dir / f"ot_drug_{sym}.json"
        if not drug_f.exists():
            run_ot(ot_dir, ["--output", str(drug_f), "--limit", "100", "get-target-druggability", ens])
        dd = json.loads(drug_f.read_text(encoding="utf-8"))
        t_node = dd.get("target") or (dd.get("data") or {}).get("target") or dd
        tract = t_node.get("tractability") or []
        sm_tract = [x.get("label") for x in tract if x.get("modality") == "SM" and x.get("value") is True]
        ab_tract = [x.get("label") for x in tract if x.get("modality") == "AB" and x.get("value") is True]
        safety = t_node.get("safetyLiabilities") or []
        safety_sample = [
            {
                "event": s.get("event") or s.get("eventId"),
                "effects": [e.get("direction") for e in (s.get("effects") or []) if isinstance(e, dict)],
                "biosamples": [b.get("tissueLabel") or b.get("cellLabel") for b in (s.get("biosamples") or []) if isinstance(b, dict)][:4],
            }
            for s in safety[:8]
        ]
        per_tumor = {
            row["tumor_name"]: {
                "disease_id": row["disease_id"],
                "official_overall_score": row["official_scores_by_gene"][sym],
                "datatype_scores": row["datatype_scores_by_gene"].get(sym, {}),
                "direct_official_overall_score": row["direct_official_scores_by_gene"].get(sym),
                "direct_datatype_scores": row["direct_datatype_scores_by_gene"].get(sym, {}),
            }
            for row in tumor_matrix
            if sym in row["official_scores_by_gene"]
        }
        trow: dict[str, Any] = {
            "symbol": sym,
            "ensembl_gene_id": ens,
            "panel_category": t["panel_category"],
            "small_molecule_tractability": sm_tract,
            "antibody_tractability": ab_tract,
            "safety_liability_count": len(safety),
            "safety_liabilities_sample": safety_sample,
            "official_panel_tumor_scores": per_tumor,
            "provenance": {
                "source_db": "OpenTargets_Platform_GraphQL_Official",
                "source_id": ens,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "OpenTargets_Open_Access",
            },
        }
        targets_out.append(stamp_row_provenance(trow, ens, "in_silico", None, LICENSE_LANE_PERMISSIVE))

    (args.output_dir / "2a_opentargets_pancancer.json").write_text(
        json.dumps(
            {
                "schema_version": "2.1",
                "generated_utc": now,
                "query_method": "Direct Open Targets GraphQL disease(efoId).associatedTargets(Bs: [17 Ensembl IDs]) with default ontology-propagated and enableIndirect:false direct association rows, official overall scores, and datatypeScores without top-N truncation.",
                "targets": targets_out,
                "pan_cancer_tumor_matrix": tumor_matrix,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"2a complete: {len(targets_out)} targets, {len(tumor_matrix)} tumors with official untruncated Open Targets scores")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

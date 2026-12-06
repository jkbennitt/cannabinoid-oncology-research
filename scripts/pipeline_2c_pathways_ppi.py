#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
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


def read_tsv(path: Path) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    parser = argparse.ArgumentParser(description="Curate Reactome, STRING (taxon 9606), and QuickGO (ECO:0000269) annotations.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    qgo_dir = args.plugins_dir / "genomics" / "skills" / "quickgo_database"
    react_dir = args.plugins_dir / "structural-biology" / "skills" / "reactome_database"
    string_dir = args.plugins_dir / "structural-biology" / "skills" / "string_database"
    now = utc_now_iso()

    targets = json.loads((args.output_dir / "1a_target_panel_standardized.json").read_text(encoding="utf-8"))["targets"]
    symbols = [t["symbol"] for t in targets]
    ther_syms = [t["symbol"] for t in targets if t["symbol"] in THERAPEUTIC_SYMBOLS]

    react_all_f = args.cache_dir / "reactome_all17.json"
    react_ther_f = args.cache_dir / "reactome_ther12.json"
    if not react_all_f.exists():
        subprocess.run(["uv", "run", "scripts/reactome_analysis.py", "analyze", "--data", ",".join(symbols), "--fdr", "0.05", "--page-size", "40", "--output", str(react_all_f)], cwd=react_dir, check=False)
    if not react_ther_f.exists():
        subprocess.run(["uv", "run", "scripts/reactome_analysis.py", "analyze", "--data", ",".join(ther_syms), "--fdr", "0.05", "--page-size", "40", "--output", str(react_ther_f)], cwd=react_dir, check=False)

    def parse_reactome(path: Path) -> list[dict[str, Any]]:
        d = json.loads(path.read_text(encoding="utf-8"))
        out = []
        for p in d.get("pathways", [])[:25]:
            ent = p.get("entities", {})
            st_id = p.get("stId", "")
            row = {
                "stId": st_id,
                "name": p.get("name"),
                "species": (p.get("species") or {}).get("name"),
                "found_entities": ent.get("found"),
                "total_entities": ent.get("total"),
                "p_value": ent.get("pValue"),
                "fdr": ent.get("fdr"),
            }
            out.append(stamp_row_provenance(row, st_id, "in_silico", None, LICENSE_LANE_PERMISSIVE))
        return out

    str_map_f = args.cache_dir / "string_map.tsv"
    str_net_f = args.cache_dir / "string_network.tsv"
    str_ext_f = args.cache_dir / "string_extended.tsv"
    if not str_map_f.exists():
        subprocess.run(["uv", "run", "scripts/string_cli.py", "map", "--identifiers", *symbols, "--species", "9606", "--output", str(str_map_f)], cwd=string_dir, check=False)
    if not str_net_f.exists():
        subprocess.run(["uv", "run", "scripts/string_cli.py", "network", "--identifiers", *symbols, "--species", "9606", "--required_score", "400", "--output", str(str_net_f)], cwd=string_dir, check=False)
    if not str_ext_f.exists():
        subprocess.run(["uv", "run", "scripts/string_cli.py", "network", "--identifiers", *ther_syms, "--species", "9606", "--required_score", "700", "--add_nodes", "10", "--output", str(str_ext_f)], cwd=string_dir, check=False)

    go_summary: list[dict[str, Any]] = []
    go_ids_all: set[str] = set()
    for t in targets:
        sym = t["symbol"]
        acc = t["uniprot_accession"]
        gf = args.cache_dir / f"qgo_{sym}.json"
        if not gf.exists():
            subprocess.run(
                [
                    "uv", "run", "scripts/quickgo_tool.py", "annotation", "search",
                    "--geneProductId", f"UniProtKB:{acc}",
                    "--taxonId", "9606",
                    "--evidenceCode", "ECO:0000269",
                    "--limit", "50",
                    "--output", str(gf),
                ],
                cwd=qgo_dir,
                check=False,
            )
        rows = json.loads(gf.read_text(encoding="utf-8")).get("results", []) if gf.exists() else []
        seen_go: dict[str, dict[str, Any]] = {}
        for r in rows:
            gid = r.get("goId")
            if gid and gid not in seen_go:
                seen_go[gid] = {
                    "go_id": gid,
                    "aspect": r.get("goAspect"),
                    "qualifier": r.get("qualifier"),
                    "reference": r.get("reference"),
                    "eco_id": r.get("goEvidence") or r.get("evidenceCode"),
                }
                go_ids_all.add(gid)
        go_summary.append({"symbol": sym, "uniprot_accession": acc, "experimental_go_term_count": len(seen_go), "go_annotations": list(seen_go.values())[:25]})

    go_names: dict[str, str] = {}
    go_id_list = sorted(go_ids_all)
    for i in range(0, len(go_id_list), 40):
        chunk = go_id_list[i : i + 40]
        tf = args.cache_dir / f"qgo_terms_{i}.json"
        if not tf.exists():
            subprocess.run(["uv", "run", "scripts/quickgo_tool.py", "go", "terms", "--ids", ",".join(chunk), "--output", str(tf)], cwd=qgo_dir, check=False)
        if tf.exists():
            for term in json.loads(tf.read_text(encoding="utf-8")).get("results", []):
                go_names[term.get("id")] = term.get("name")

    go_stamped: list[dict[str, Any]] = []
    for g in go_summary:
        for ann in g["go_annotations"]:
            ann["go_name"] = go_names.get(ann["go_id"])
        go_stamped.append(stamp_row_provenance(g, f"UniProtKB:{g['uniprot_accession']}", "in_silico", None, LICENSE_LANE_PERMISSIVE))

    (args.output_dir / "2c_pathways_ppi_go.json").write_text(
        json.dumps(
            {
                "schema_version": "1.1",
                "generated_utc": now,
                "species_taxon_id": 9606,
                "reactome_all17_fdr05": parse_reactome(react_all_f),
                "reactome_therapeutic12_fdr05": parse_reactome(react_ther_f),
                "string_mapped_proteins": read_tsv(str_map_f),
                "string_intrapanel_edges_ge400": read_tsv(str_net_f),
                "string_therapeutic_extended_edges_ge700": read_tsv(str_ext_f),
                "quickgo_experimental_annotations": go_stamped,
                "provenance": {
                    "source_db": "Reactome+STRING_9606+QuickGO_ECO0000269",
                    "source_id": "17-gene-panel-human",
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "CC0/CC-BY-4.0",
                },
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"2c complete: {len(go_stamped)} QuickGO target entries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

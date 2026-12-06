#!/usr/bin/env python3
from __future__ import annotations

import argparse
import concurrent.futures
import json
import subprocess
from pathlib import Path
from typing import Any

from common_provenance import (
    CORE_PANEL_GENES,
    CURATED_DIR,
    DEFAULT_PLUGINS_ROOT,
    LICENSE_LANE_PERMISSIVE,
    stamp_row_provenance,
    utc_now_iso,
)

TUMOR_PANEL: list[tuple[str, str]] = [
    ("glioblastoma", "cns"),
    ("astrocytoma", "cns"),
    ("breast carcinoma", "peripheral"),
    ("triple-negative breast cancer", "peripheral"),
    ("colorectal carcinoma", "peripheral"),
    ("pancreatic ductal adenocarcinoma", "peripheral"),
    ("non-small cell lung carcinoma", "peripheral"),
    ("prostate carcinoma", "peripheral"),
    ("melanoma", "peripheral"),
    ("hepatocellular carcinoma", "peripheral"),
    ("clear cell renal cell carcinoma", "peripheral"),
    ("ovarian carcinoma", "peripheral"),
    ("acute myeloid leukemia", "hematologic_immune"),
    ("diffuse large B-cell lymphoma", "hematologic_immune"),
    ("head and neck squamous cell carcinoma", "peripheral"),
    ("urothelial carcinoma", "peripheral"),
]

TISSUE_PANEL: list[tuple[str, str, str]] = [
    ("brain", "uberon", "cns"),
    ("cerebral cortex", "uberon", "cns"),
    ("hippocampal formation", "uberon", "cns"),
    ("cerebellum", "uberon", "cns"),
    ("striatum", "uberon", "cns"),
    ("spleen", "uberon", "immune"),
    ("lymph node", "uberon", "immune"),
    ("blood", "uberon", "immune"),
    ("bone marrow", "uberon", "immune"),
    ("thymus", "uberon", "immune"),
    ("palatine tonsil", "uberon", "immune"),
    ("liver", "uberon", "adme_metabolic"),
    ("small intestine", "uberon", "adme_metabolic"),
    ("colon", "uberon", "peripheral"),
    ("lung", "uberon", "peripheral"),
    ("mammary gland", "uberon", "peripheral"),
    ("pancreas", "uberon", "peripheral"),
    ("prostate gland", "uberon", "peripheral"),
    ("kidney", "uberon", "peripheral"),
    ("skin of body", "uberon", "peripheral"),
    ("ovary", "uberon", "peripheral"),
    ("heart", "uberon", "safety_organ"),
    ("testis", "uberon", "peripheral"),
    ("B cell", "cl", "immune_cell"),
    ("T cell", "cl", "immune_cell"),
    ("macrophage", "cl", "immune_cell"),
    ("microglial cell", "cl", "cns_immune_cell"),
    ("astrocyte", "cl", "cns_cell"),
    ("neuron", "cl", "cns_cell"),
    ("natural killer cell", "cl", "immune_cell"),
]


def run_wrapper(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)


def pick_best_ols_term(path: Path, query_name: str, preferred_prefix: str) -> dict[str, Any] | None:
    if not path.exists():
        return None
    data = json.loads(path.read_text(encoding="utf-8"))
    terms = data.get("terms", [])
    if not terms:
        return None
    lower = query_name.lower()
    for term in terms:
        if term.get("label", "").lower() == lower and (term.get("obo_id") or "").startswith(preferred_prefix):
            return term
    for term in terms:
        if term.get("label", "").lower() == lower:
            return term
    for term in terms:
        if (term.get("obo_id") or term.get("short_form") or "").startswith(preferred_prefix):
            return term
    return terms[0]


def main() -> int:
    parser = argparse.ArgumentParser(description="Standardize 17 core targets and MONDO/EFO/UBERON/CL ontologies.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    now = utc_now_iso()

    ensembl_dir = args.plugins_dir / "genomics" / "skills" / "ensembl_database"
    uniprot_dir = args.plugins_dir / "structural-biology" / "skills" / "uniprot_database"
    ols_dir = args.plugins_dir / "genomics" / "skills" / "embl_ebi_ols"

    def fetch_gene(item: tuple[str, str, str]) -> dict[str, Any]:
        sym, category, desc = item
        ens_f = args.cache_dir / f"ens_{sym}.json"
        if not ens_f.exists():
            run_wrapper(
                ["uv", "run", "scripts/ensembl_api.py", "resolve-gene", sym, "--species", "human", "--output", str(ens_f)],
                ensembl_dir,
            )
        ed = json.loads(ens_f.read_text(encoding="utf-8"))
        ens_id = ed.get("id")
        if not ens_id and "matches" in ed:
            for match in ed["matches"]:
                if match.get("id", "").startswith("ENSG") and match.get("seq_region_name") in [str(x) for x in range(1, 23)] + ["X", "Y", "MT"]:
                    ed = match
                    ens_id = ed.get("id")
                    break

        tx_f = args.cache_dir / f"tx_{sym}.json"
        if ens_id and not tx_f.exists():
            run_wrapper(
                ["uv", "run", "scripts/ensembl_api.py", "transcripts", ens_id, "--only-mane", "--output", str(tx_f)],
                ensembl_dir,
            )
        td = json.loads(tx_f.read_text(encoding="utf-8"))
        txs = td.get("Transcript", [])
        chosen = None
        mane_refseq = None
        for tx in txs:
            mane = tx.get("MANE") or []
            if any(m.get("type") == "MANE_Select" for m in mane):
                chosen = tx
                mane_refseq = next((m.get("refseq_match") for m in mane if m.get("type") == "MANE_Select"), None)
                break
        if not chosen:
            chosen = next((t for t in txs if t.get("is_canonical") == 1), txs[0] if txs else None)
        mane_tx = chosen.get("id") if chosen else None
        ensp_id = (chosen.get("Translation") or {}).get("id") if chosen else None

        up_f = args.cache_dir / f"up_{sym}.json"
        if not up_f.exists():
            res = run_wrapper(
                [
                    "uv", "run", "scripts/uniprot_tools.py", "search",
                    f"gene_exact:{sym} AND organism_id:9606 AND reviewed:true",
                    "--format", "json", "--limit", "5",
                ],
                uniprot_dir,
            )
            if res.returncode == 0 and res.stdout.strip():
                up_f.write_text(res.stdout, encoding="utf-8")
        ud = json.loads(up_f.read_text(encoding="utf-8"))
        results = ud.get("results", [])
        r0 = next(
            (r for r in results if sym.upper() in [g.get("geneName", {}).get("value", "").upper() for g in r.get("genes", [])]),
            results[0],
        )
        uniprot_acc = r0.get("primaryAccession")
        hgnc_id = next((x.get("id") for x in r0.get("uniProtKBCrossReferences", []) if x.get("database") == "HGNC"), None)
        source_id = f"{ens_id}|{uniprot_acc}"
        row: dict[str, Any] = {
            "symbol": sym,
            "panel_category": category,
            "panel_description": desc,
            "hgnc_id": hgnc_id,
            "ensembl_gene_id": ens_id,
            "mane_or_canonical_transcript": mane_tx,
            "mane_refseq_match": mane_refseq,
            "ensembl_protein_id": ensp_id,
            "chromosome": ed.get("seq_region_name"),
            "grch38_start": ed.get("start"),
            "grch38_end": ed.get("end"),
            "strand": ed.get("strand"),
            "biotype": ed.get("biotype"),
            "ensembl_description": ed.get("description"),
            "uniprot_accession": uniprot_acc,
            "uniprot_entry_name": r0.get("uniProtkbId"),
            "uniprot_protein_name": r0.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value"),
            "protein_length_aa": r0.get("sequence", {}).get("length"),
            "provenance": {
                "source_db": "Ensembl_GRCh38+UniProtKB_SwissProt",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Apache-2.0/CC-BY-4.0",
            },
        }
        return stamp_row_provenance(row, source_id, "in_silico", None, LICENSE_LANE_PERMISSIVE)

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        targets_out = list(pool.map(fetch_gene, CORE_PANEL_GENES))

    tumors_out: list[dict[str, Any]] = []
    for name, compartment in TUMOR_PANEL:
        slug = name.replace(" ", "_").replace("-", "_")
        exact_m = args.cache_dir / f"mondo_{slug}_exact.json"
        m_f = exact_m if exact_m.exists() else (args.cache_dir / f"mondo_{slug}.json")
        if not m_f.exists():
            extra = ["--exact"] if name == "astrocytoma" else ["--defining"]
            run_wrapper(
                ["uv", "run", "scripts/search_ols.py", "--query", name, "--ontology", "mondo", *extra, "--rows", "5", "--output", str(m_f)],
                ols_dir,
            )
        exact_e = args.cache_dir / f"efo_{slug}_exact.json"
        e_f = exact_e if exact_e.exists() else (args.cache_dir / f"efo_{slug}.json")
        if not e_f.exists():
            extra = ["--exact"] if name == "astrocytoma" else []
            run_wrapper(
                ["uv", "run", "scripts/search_ols.py", "--query", name, "--ontology", "efo", *extra, "--rows", "5", "--output", str(e_f)],
                ols_dir,
            )
        m = pick_best_ols_term(m_f, name, "MONDO")
        e = pick_best_ols_term(e_f, name, "EFO")
        mondo_id = m["obo_id"]
        efo_id = mondo_id if name == "clear cell renal cell carcinoma" else ((e.get("obo_id") or e.get("short_form")) if e else mondo_id)
        efo_label = m["label"] if name == "clear cell renal cell carcinoma" else (e.get("label") if e else m["label"])
        source_id = f"{mondo_id}|{efo_id}"
        row = {
            "query_term": name,
            "compartment": compartment,
            "mondo_id": mondo_id,
            "mondo_label": m["label"],
            "efo_id": efo_id,
            "efo_label": efo_label,
            "opentargets_disease_id": mondo_id.replace(":", "_"),
            "provenance": {
                "source_db": "EMBL-EBI_OLS4",
                "source_id": source_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "CC-BY-4.0",
            },
        }
        tumors_out.append(stamp_row_provenance(row, source_id, "in_silico", None, LICENSE_LANE_PERMISSIVE))

    tissues_out: list[dict[str, Any]] = []
    for name, ont, group in TISSUE_PANEL:
        slug = name.replace(" ", "_")
        tf = args.cache_dir / f"{ont}_{slug}.json"
        if not tf.exists():
            run_wrapper(
                ["uv", "run", "scripts/search_ols.py", "--query", name, "--ontology", ont, "--defining", "--rows", "5", "--output", str(tf)],
                ols_dir,
            )
        best = pick_best_ols_term(tf, name, ont.upper())
        obo_id = best["obo_id"]
        row = {
            "query_term": name,
            "ontology": ont.upper(),
            "compartment": group,
            "obo_id": obo_id,
            "label": best.get("label"),
            "iri": best.get("iri"),
            "provenance": {
                "source_db": "EMBL-EBI_OLS4",
                "source_id": obo_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "CC-BY-3.0/CC-BY-4.0",
            },
        }
        tissues_out.append(stamp_row_provenance(row, obo_id, "in_silico", None, LICENSE_LANE_PERMISSIVE))

    (args.output_dir / "1a_target_panel_standardized.json").write_text(
        json.dumps(
            {
                "schema_version": "1.1",
                "generated_utc": now,
                "species": "Homo sapiens (GRCh38)",
                "note_panel_count": "17 standardized human genes (10 receptors/channels, 2 endocannabinoid hydrolases, 2 ABC efflux transporters, 3 CYP450 enzymes)",
                "targets": targets_out,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (args.output_dir / "1a_tumor_tissue_ontologies.json").write_text(
        json.dumps(
            {
                "schema_version": "1.1",
                "generated_utc": now,
                "attribution": "EMBL-EBI OLS4; Uberon (https://purl.obolibrary.org/obo/uberon.owl, Mungall et al. Genome Biology 2012, CC BY 3.0); CL (CC BY 4.0); MONDO (CC BY 4.0); EFO (Apache-2.0).",
                "tumors": tumors_out,
                "tissues_and_cells": tissues_out,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"1a complete: {len(targets_out)} targets, {len(tumors_out)} tumors, {len(tissues_out)} tissues/cells")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

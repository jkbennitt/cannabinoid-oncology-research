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
    stamp_row_provenance,
    utc_now_iso,
)

DECARB_PAIRS: list[tuple[str, str, str]] = [
    ("thca_a", "d9_thc", "Thermal decarboxylation of THCA-A to (-)-trans-Δ9-THC + CO2 (retaining (6aR,10aR) stereocenters)"),
    ("cbda", "cbd", "Thermal decarboxylation of CBDA to (-)-CBD + CO2 (retaining (1'R,2'R) stereocenters)"),
    ("cbga", "cbg", "Thermal decarboxylation of CBGA to CBG + CO2 (retaining (E)-geranyl geometry)"),
]

PRECEDENT_NAMED_IDS: tuple[str, ...] = (
    "jwh_133",
    "hu_308",
    "hu_910",
    "am1241",
    "gw405833",
    "sr141716a",
    "sr144528",
    "am630",
    "cbd",
    "d9_thc",
    "cbg",
    "cannflavin_a",
    "cannflavin_b",
)

LITERATURE_ROUTE_NOTES: dict[str, list[dict[str, str]]] = {
    "thca_a": [
        {"ref_id": "PMID:41545891", "note": "Review of acidic cannabinoid biosynthesis and thermal decarboxylation to neutral cannabinoids."},
        {"ref_id": "PMID:31649855", "note": "THCA-A carboxylic stability and depsidic dimer stabilization."},
    ],
    "cbda": [
        {"ref_id": "PMID:41545891", "note": "CBDA thermal decarboxylation kinetics and acidic cannabinoid stability."},
        {"ref_id": "PMID:35695545", "note": "Ultrasonic-assisted extraction of CBDA from Cannabis biomass."},
    ],
    "cbga": [
        {"ref_id": "PMID:37323510", "note": "Biosynthesis of CBGA/CBG via olivetolic acid prenylation as central cannabinoid gateway."},
    ],
    "cannflavin_a": [
        {"ref_id": "PMID:31151063", "note": "Rea et al. 2019: enzymatic biosynthesis of cannflavins A and B via CsPT3 prenyltransferase in Cannabis sativa."},
        {"ref_id": "PMID:36290320", "note": "Gram-scale isolation/purification of cannflavin A from hemp aerial material."},
    ],
    "cannflavin_b": [
        {"ref_id": "PMID:18454537", "note": "Minassi et al. 2008 Org. Lett.: regiodivergent total synthesis of 6-prenylflavone cannflavin B via modified Robinson synthesis."},
        {"ref_id": "PMID:31151063", "note": "CsPT3 prenyltransferase biosynthesis of cannflavin B."},
    ],
}


def fetch_patent_xrefs(cid: int, cache_dir: Path, pubchem_dir: Path) -> list[str]:
    out = cache_dir / f"pc_patents_{cid}.json"
    if not out.exists():
        subprocess.run(
            ["uv", "run", "scripts/pubchem_api.py", "xrefs", "--cid", str(cid), "--type", "PatentID", "--output", str(out)],
            cwd=pubchem_dir,
            capture_output=True,
            text=True,
            check=False,
        )
    if not out.exists():
        return []
    data = json.loads(out.read_text(encoding="utf-8"))
    for info in (data.get("InformationList") or {}).get("Information", []):
        pats = info.get("PatentID") or []
        if pats:
            return [str(p) for p in pats]
    return []


def run_decarb_check(
    acid: dict[str, Any],
    neutral: dict[str, Any],
    label: str,
    cache_dir: Path,
    rxn_dir: Path,
    now: str,
) -> dict[str, Any]:
    out_json = cache_dir / f"decarb_{acid['id']}_{neutral['id']}.json"
    res = subprocess.run(
        [
            "uv",
            "run",
            "scripts/verify_atom_conservation.py",
            "--precursor",
            acid["isomeric_smiles"],
            "--product",
            neutral["isomeric_smiles"],
            "--byproducts",
            "smiles:O=C=O",
            "--strict-hydrogen",
            "--json",
            "--output",
            str(out_json),
        ],
        cwd=rxn_dir,
        capture_output=True,
        text=True,
        check=True,
    )
    stoich = json.loads(out_json.read_text(encoding="utf-8"))
    if not (stoich.get("valid") and stoich.get("carbon_conserved") and stoich.get("heavy_atoms_conserved") and stoich.get("hydrogen_conserved")):
        raise AssertionError(f"Decarboxylation stoichiometry failed for {acid['id']} -> {neutral['id']}: {stoich}")

    pro_res = subprocess.run(
        [
            "uv",
            "run",
            "scripts/prochirality.py",
            "--precursor",
            acid["isomeric_smiles"],
            "--product",
            neutral["isomeric_smiles"],
        ],
        cwd=rxn_dir,
        capture_output=True,
        text=True,
        check=True,
    )
    src_id = f"CID:{acid['pubchem_cid']}>>CID:{neutral['pubchem_cid']}"
    row = {
        "reaction_id": f"decarb_{acid['id']}_to_{neutral['id']}",
        "description": label,
        "precursor_id": acid["id"],
        "precursor_smiles": acid["isomeric_smiles"],
        "product_id": neutral["id"],
        "product_smiles": neutral["isomeric_smiles"],
        "byproduct_smiles": "O=C=O",
        "atom_conserved": bool(stoich.get("valid")),
        "stoichiometry_audit": stoich,
        "stereogenesis_check_summary": pro_res.stdout.strip().splitlines()[:8],
        "literature_precedents": LITERATURE_ROUTE_NOTES.get(acid["id"], []),
        "provenance": {
            "source_db": "RDKit_Reactions+PubMed",
            "source_id": src_id,
            "retrieved_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "upstream_license": "Apache-2.0+RDKit_BSD-3",
            "notes": label,
        },
    }
    stamp_row_provenance(row, src_id, "in_silico", None, LICENSE_LANE_PERMISSIVE)
    return row


def main() -> int:
    parser = argparse.ArgumentParser(description="Collect ORD/patent synthesis precedents and verify decarboxylation routes.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    now = utc_now_iso()
    pubchem_dir = args.plugins_dir / "chemistry" / "skills" / "pubchem_database"
    doc2mol_dir = args.plugins_dir / "chemistry" / "skills" / "cheminformatics_doc2mol"
    rxn_dir = args.plugins_dir / "chemistry" / "skills" / "cheminformatics_reactions"

    lib = json.loads((args.output_dir / "3a_compound_library.json").read_text(encoding="utf-8"))["compounds"]
    by_id = {c["id"]: c for c in lib}
    series = json.loads((args.output_dir / "3b_chembl_congeneric_series.json").read_text(encoding="utf-8"))
    top_scaffolds = series["top_cb2_selective_scaffolds"][:3]
    top_series_by_id = {s["molecule_chembl_id"]: s for s in series["top_50_cb2_selective_compounds"]}

    decarb_rows = [
        run_decarb_check(by_id[acid_id], by_id[neut_id], label, args.cache_dir, rxn_dir, now)
        for acid_id, neut_id, label in DECARB_PAIRS
    ]

    steps_payload: list[dict[str, Any]] = []
    for cid in PRECEDENT_NAMED_IDS:
        comp = by_id[cid]
        steps_payload.append(
            {
                "proposal_id": cid,
                "step_id": cid,
                "title": comp["name"],
                "product": comp["isomeric_smiles"],
                "api": "all",
                "include_patents": True,
                "max_patents": 5,
                "limit": 10,
            }
        )
    for sc in top_scaffolds:
        ex_id = sc["exemplar_chembl_id"]
        ex_smi = top_series_by_id[ex_id]["isomeric_smiles"] if ex_id in top_series_by_id else None
        if not ex_smi:
            continue
        steps_payload.append(
            {
                "proposal_id": ex_id,
                "step_id": ex_id,
                "title": f"ChEMBL CB2 scaffold exemplar {ex_id}",
                "product": ex_smi,
                "api": "all",
                "include_patents": True,
                "max_patents": 5,
                "limit": 10,
            }
        )

    batch_in = args.cache_dir / "3d_precedent_batch.json"
    batch_out = args.cache_dir / "3d_precedent_out.json"
    batch_md = args.cache_dir / "3d_precedent_out.md"
    batch_in.write_text(json.dumps({"steps": steps_payload}, indent=2), encoding="utf-8")
    if not batch_out.exists():
        res_prec = subprocess.run(
            [
                "uv",
                "run",
                "scripts/precedent_lookup.py",
                "--batch-json",
                str(batch_in),
                "--api",
                "all",
                "--output-json",
                str(batch_out),
                "--output-markdown",
                str(batch_md),
            ],
            cwd=doc2mol_dir,
            capture_output=True,
            text=True,
            check=False,
        )
        if not batch_out.exists():
            raise RuntimeError(f"precedent_lookup.py failed without output: {res_prec.stderr}")
    precedent_raw = json.loads(batch_out.read_text(encoding="utf-8"))
    raw_steps = precedent_raw.get("steps", precedent_raw) if isinstance(precedent_raw, dict) else precedent_raw
    prec_by_step = {s.get("step_id") or s.get("proposal_id"): s for s in raw_steps}

    cids = [by_id[cid]["pubchem_cid"] for cid in PRECEDENT_NAMED_IDS]
    patents_by_cid: dict[int, list[str]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_patent_xrefs, pcid, args.cache_dir, pubchem_dir): pcid for pcid in cids}
        for fut in concurrent.futures.as_completed(futs):
            pcid = futs[fut]
            patents_by_cid[pcid] = fut.result()

    target_rows: list[dict[str, Any]] = []
    for step in steps_payload:
        sid = step["step_id"]
        res = prec_by_step.get(sid, {})
        all_precs = res.get("precedents") or []
        ord_hits = [p for p in all_precs if isinstance(p, dict) and str(p.get("source") or "").startswith("ORD")]
        patent_hits = [p for p in all_precs if isinstance(p, dict) and "Patent" in str(p.get("source") or "")]
        if sid in by_id:
            comp = by_id[sid]
            xref_pats = patents_by_cid.get(comp["pubchem_cid"], [])
            src_id = f"CID:{comp['pubchem_cid']}|{comp['chembl_id']}"
        else:
            xref_pats = []
            src_id = sid
        lit_notes = LITERATURE_ROUTE_NOTES.get(sid, [])
        row = {
            "target_id": sid,
            "title": step["title"],
            "product_smiles": step["product"],
            "ord_hit_count": len(ord_hits),
            "ord_citations_sample": [
                {
                    "reaction_id": h.get("reaction_id"),
                    "citation": h.get("citation"),
                    "yield_percent": h.get("yield_percent"),
                    "similarity_score": h.get("similarity_score"),
                }
                for h in ord_hits[:5]
            ],
            "google_patents_hit_count": len(patent_hits),
            "google_patents_sample": [
                {
                    "citation": p.get("citation"),
                    "title": p.get("title"),
                    "url": p.get("url"),
                    "similarity_score": p.get("similarity_score"),
                }
                for p in patent_hits[:5]
            ],
            "condition_cluster_count": len(res.get("clusters") or []),
            "pubchem_patent_xref_count": len(xref_pats),
            "pubchem_patent_xref_sample": xref_pats[:8],
            "literature_precedents": lit_notes,
            "lookup_warnings": [str(e)[:180] for e in (res.get("errors") or [])[:3]],
            "provenance": {
                "source_db": "ORD_v2+GooglePatents+PubChem+PubMed",
                "source_id": src_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "ORD_CC-BY-SA-4.0+PubChem_PublicDomain",
                "notes": f"ORD hits={len(ord_hits)}, Google Patents hits={len(patent_hits)}, PubChem PatentID xrefs={len(xref_pats)}",
            },
        }
        stamp_row_provenance(row, src_id, "in_silico", None, LICENSE_LANE_PERMISSIVE)
        target_rows.append(row)

    doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "decarboxylation_routes": decarb_rows,
        "synthesis_precedents": target_rows,
        "summary": {
            "decarboxylation_routes_conserved": sum(1 for r in decarb_rows if r["atom_conserved"]),
            "targets_evaluated": len(target_rows),
            "targets_with_ord_hits": sum(1 for r in target_rows if r["ord_hit_count"] > 0),
            "targets_with_patent_xrefs_or_hits": sum(
                1 for r in target_rows if r["pubchem_patent_xref_count"] > 0 or r["google_patents_hit_count"] > 0
            ),
        },
    }
    (args.output_dir / "3d_synthesis_precedents.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(f"STEP_3D_OK summary={doc['summary']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

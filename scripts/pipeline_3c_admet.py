#!/usr/bin/env python3
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import re
import subprocess
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    DEFAULT_PLUGINS_ROOT,
    LICENSE_LANE_PERMISSIVE,
    REPO_ROOT,
    stamp_row_provenance,
    utc_now_iso,
)

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")
RHODANINE_PAINS_CONTROL_SMILES = "O=C1NC(=S)SC1=Cc2ccccc2"
ACIDIC_COMPOUND_IDS = ("thca_a", "cbda", "cbga", "11_cooh_d9_thc", "7_cooh_cbd")
NEUTRAL_PHYTO_IDS = ("d9_thc", "d8_thc", "cbd", "cbg", "cbc", "cbn", "d9_thcv", "cbdv")


def is_valid_cas_mod10(cas: str) -> bool:
    if not CAS_RE.match(cas):
        return False
    digits = cas.replace("-", "")
    check_digit = int(digits[-1])
    body = digits[:-1][::-1]
    total = sum((idx + 1) * int(ch) for idx, ch in enumerate(body))
    return (total % 10) == check_digit


def fetch_vendor_and_cas(cid: int, cache_dir: Path, pubchem_dir: Path) -> dict[str, Any]:
    syn_out = cache_dir / f"pc_syn_{cid}.json"
    if not syn_out.exists():
        subprocess.run(
            ["uv", "run", "scripts/pubchem_api.py", "synonyms", "--cid", str(cid), "--output", str(syn_out)],
            cwd=pubchem_dir,
            capture_output=True,
            text=True,
            check=False,
        )
    cas_list: list[str] = []
    if syn_out.exists():
        syn_data = json.loads(syn_out.read_text(encoding="utf-8"))
        for info in (syn_data.get("InformationList") or {}).get("Information", []):
            for s in info.get("Synonym", []):
                if is_valid_cas_mod10(s) and s not in cas_list:
                    cas_list.append(s)

    vend_out = cache_dir / f"pc_vend_{cid}.json"
    if not vend_out.exists():
        subprocess.run(
            [
                "uv",
                "run",
                "scripts/pubchem_api.py",
                "view",
                "--cid",
                str(cid),
                "--heading",
                "Chemical Vendors",
                "--output",
                str(vend_out),
            ],
            cwd=pubchem_dir,
            capture_output=True,
            text=True,
            check=False,
        )
    has_pubchem_vendors = False
    if vend_out.exists():
        vend_data = json.loads(vend_out.read_text(encoding="utf-8"))
        for sec in (vend_data.get("Record") or {}).get("Section", []):
            for info in sec.get("Information", []):
                val = info.get("Value") or {}
                if True in (val.get("Boolean") or []):
                    has_pubchem_vendors = True
                    break

    return {
        "cid": cid,
        "verified_cas_numbers": cas_list[:5],
        "primary_cas": cas_list[0] if cas_list else None,
        "has_pubchem_chemical_vendors": has_pubchem_vendors,
        "pubchem_vendor_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}#section=Chemical-Vendors",
    }


def verify_admet_controls(by_id: dict[str, dict[str, Any]], pains_ctrl: dict[str, Any]) -> dict[str, Any]:
    for aid in ACIDIC_COMPOUND_IDS:
        rec = by_id[aid]
        if rec["ph74_formal_charge"] != -1 or rec["ph74_ionization_class"] != "anion":
            raise AssertionError(f"Acidic compound {aid} failed pH 7.4 anionic control: {rec['ph74_formal_charge']}")
    for nid in NEUTRAL_PHYTO_IDS:
        rec = by_id[nid]
        if rec["ph74_formal_charge"] != 0 or rec["ph74_ionization_class"] != "neutral":
            raise AssertionError(f"Neutral cannabinoid {nid} failed pH 7.4 neutral control: {rec['ph74_formal_charge']}")
    if pains_ctrl["pains_alerts"] < 1:
        raise AssertionError("Rhodanine PAINS positive control returned 0 PAINS alerts")
    for clean_id in ("jwh_133", "d9_thc", "cbd"):
        if by_id[clean_id]["pains_alerts"] != 0:
            raise AssertionError(f"Clean cannabinoid {clean_id} unexpectedly flagged for PAINS")

    return {
        "ph74_acids_anionic_minus1": {
            "passed": True,
            "compound_ids": list(ACIDIC_COMPOUND_IDS),
        },
        "ph74_neutral_phytocannabinoids_zero": {
            "passed": True,
            "compound_ids": list(NEUTRAL_PHYTO_IDS),
        },
        "pains_positive_vs_negative_control": {
            "passed": True,
            "positive_control_smiles": RHODANINE_PAINS_CONTROL_SMILES,
            "positive_control_pains_alerts": pains_ctrl["pains_alerts"],
            "positive_control_names": pains_ctrl["pains_alert_names"],
            "negative_controls_clean": ["jwh_133", "d9_thc", "cbd"],
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute Phase 3 ADMET, pH 7.4 ionization, CNS MPO, PAINS/Brenk, and vendors.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    parser.add_argument("--grid-html", type=Path, default=None)
    args = parser.parse_args()

    now = utc_now_iso()
    pubchem_dir = args.plugins_dir / "chemistry" / "skills" / "pubchem_database"
    rdkit_general_dir = args.plugins_dir / "chemistry" / "skills" / "rdkit_general"

    lib = json.loads((args.output_dir / "3a_compound_library.json").read_text(encoding="utf-8"))["compounds"]
    series = json.loads((args.output_dir / "3b_chembl_congeneric_series.json").read_text(encoding="utf-8"))
    top_series = series["top_50_cb2_selective_compounds"]

    admet_inputs = [
        {"id": c["id"], "name": c["name"], "tier": c["tier"], "input_smiles": c["isomeric_smiles"]}
        for c in lib
    ] + [
        {
            "id": "_control_rhodanine_pains",
            "name": "Rhodanine PAINS positive control",
            "tier": "control",
            "input_smiles": RHODANINE_PAINS_CONTROL_SMILES,
        }
    ] + [
        {
            "id": f"series_{s['molecule_chembl_id']}",
            "name": s["molecule_chembl_id"],
            "tier": "chembl_cb2_selective_series",
            "input_smiles": s["isomeric_smiles"],
        }
        for s in top_series
    ]

    admet_in = args.cache_dir / "3c_admet_in.json"
    admet_out = args.cache_dir / "3c_admet_out.json"
    admet_in.write_text(json.dumps(admet_inputs, indent=2), encoding="utf-8")
    subprocess.run(
        [
            "uv",
            "run",
            str(REPO_ROOT / "kernels" / "phase3_rdkit_admet.py"),
            "admet",
            "--input-json",
            str(admet_in),
            "--output-json",
            str(admet_out),
        ],
        cwd=REPO_ROOT,
        check=True,
    )
    admet_results = json.loads(admet_out.read_text(encoding="utf-8"))

    cids = [c["pubchem_cid"] for c in lib]
    vendor_by_cid: dict[int, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_vendor_and_cas, cid, args.cache_dir, pubchem_dir): cid for cid in cids}
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            vendor_by_cid[res["cid"]] = res

    named_admet: list[dict[str, Any]] = []
    series_admet: list[dict[str, Any]] = []
    pains_ctrl: dict[str, Any] = {}

    lib_by_id = {c["id"]: c for c in lib}
    series_by_id = {f"series_{s['molecule_chembl_id']}": s for s in top_series}

    for rec in admet_results:
        rid = rec["id"]
        if rid == "_control_rhodanine_pains":
            pains_ctrl = rec
            continue
        if rid in lib_by_id:
            comp = lib_by_id[rid]
            vend = vendor_by_cid[comp["pubchem_cid"]]
            merged = {
                **rec,
                "pubchem_cid": comp["pubchem_cid"],
                "chembl_id": comp["chembl_id"],
                "primary_cas": vend["primary_cas"],
                "verified_cas_numbers": vend["verified_cas_numbers"],
                "has_pubchem_chemical_vendors": vend["has_pubchem_chemical_vendors"],
                "pubchem_vendor_url": vend["pubchem_vendor_url"],
                "provenance": {
                    "source_db": "RDKit+cheminformatics_core+PubChem",
                    "source_id": f"CID:{comp['pubchem_cid']}|{comp['chembl_id']}",
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "RDKit_BSD-3+PubChem_PublicDomain",
                    "notes": f"pH7.4={rec['ph74_ionization_class']}({rec['ph74_formal_charge']}), CNS_MPO={rec['cns_mpo']}, PAINS={rec['pains_alerts']}, Brenk={rec['brenk_alerts']}",
                },
            }
            stamp_row_provenance(merged, merged["provenance"]["source_id"], "in_silico", None, LICENSE_LANE_PERMISSIVE)
            named_admet.append(merged)
        elif rid in series_by_id:
            s_meta = series_by_id[rid]
            merged = {
                **rec,
                "molecule_chembl_id": s_meta["molecule_chembl_id"],
                "cnr2_ki_nm": s_meta["cnr2_ki_nm"],
                "cnr1_ki_nm": s_meta["cnr1_ki_nm"],
                "cb2_over_cb1_selectivity": s_meta["cb2_over_cb1_selectivity"],
                "provenance": {
                    "source_db": "RDKit+cheminformatics_core+ChEMBL",
                    "source_id": f"{s_meta['molecule_chembl_id']}|CNR2_KI",
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "RDKit_BSD-3+ChEMBL_CC-BY-SA-3.0",
                    "notes": f"Top CB2-selective ChEMBL series representative (Ki={s_meta['cnr2_ki_nm']} nM, sel={s_meta['cb2_over_cb1_selectivity']}x)",
                },
            }
            stamp_row_provenance(merged, merged["provenance"]["source_id"], "in_silico", None, LICENSE_LANE_PERMISSIVE)
            series_admet.append(merged)

    by_id = {r["id"]: r for r in named_admet}
    controls = verify_admet_controls(by_id, pains_ctrl)

    if args.grid_html is not None:
        grid_csv = args.cache_dir / "3c_grid_compounds.csv"
        with grid_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(
                fh,
                fieldnames=[
                    "Name",
                    "SMILES",
                    "Tier",
                    "MW",
                    "cLogP",
                    "TPSA",
                    "CNS_MPO",
                    "pH74_Charge",
                    "PAINS",
                    "Brenk",
                    "SA_Score",
                ],
            )
            writer.writeheader()
            for r in named_admet:
                writer.writerow(
                    {
                        "Name": r["name"],
                        "SMILES": r["isomeric_smiles"],
                        "Tier": r["tier"],
                        "MW": round(float(r["molecular_weight"]), 2),
                        "cLogP": round(float(r["clogp"]), 2),
                        "TPSA": round(float(r["tpsa"]), 1),
                        "CNS_MPO": round(float(r["cns_mpo"]), 2),
                        "pH74_Charge": r["ph74_formal_charge"],
                        "PAINS": r["pains_alerts"],
                        "Brenk": r["brenk_alerts"],
                        "SA_Score": round(float(r["sa_score"]), 2),
                    }
                )
        subprocess.run(
            [
                "uv",
                "run",
                "scripts/interactive_grid_viewer.py",
                "--input",
                str(grid_csv),
                "--smiles_col",
                "SMILES",
                "--id_col",
                "Name",
                "--output",
                str(args.grid_html),
                "--title",
                "Phase 3 4-Tier Cannabinoid Oncology Compound Library",
                "--all_compounds",
            ],
            cwd=rdkit_general_dir,
            check=True,
        )

    doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "named_compound_count": len(named_admet),
        "top_series_admet_count": len(series_admet),
        "controls": controls,
        "summary": {
            "gbm_cns_mpo_ge_4_count": sum(1 for r in named_admet if r["gbm_cns_mpo_pass"]),
            "pains_clean_named_count": sum(1 for r in named_admet if r["pains_alerts"] == 0),
            "ph74_anionic_named_count": sum(1 for r in named_admet if r["ph74_formal_charge"] == -1),
            "commercial_vendors_verified_count": sum(1 for r in named_admet if r["has_pubchem_chemical_vendors"]),
        },
        "named_compounds_admet": named_admet,
        "top_cb2_series_admet": series_admet,
    }
    (args.output_dir / "3c_admet_physchem.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    print(
        f"STEP_3C_OK named={len(named_admet)} series_admet={len(series_admet)} "
        f"mpo_ge_4={doc['summary']['gbm_cns_mpo_ge_4_count']} "
        f"pains_clean={doc['summary']['pains_clean_named_count']} "
        f"vendors={doc['summary']['commercial_vendors_verified_count']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

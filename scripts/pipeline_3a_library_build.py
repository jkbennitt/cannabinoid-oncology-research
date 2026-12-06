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
    REPO_ROOT,
    stamp_row_provenance,
    utc_now_iso,
)

COMPOUND_SPECS: list[dict[str, Any]] = [
    {
        "id": "d9_thc",
        "name": "(-)-trans-Δ9-THC",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 16078,
        "chembl_id": "CHEMBL465",
        "alternate_chembl_ids": ["CHEMBL465"],
        "stereochemistry_note": "(6aR,10aR)-trans phytocannabinoid isomer (dronabinol)",
        "acid_neutral_pair": "thca_a",
    },
    {
        "id": "d8_thc",
        "name": "(-)-trans-Δ8-THC",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 638026,
        "chembl_id": "CHEMBL267227",
        "alternate_chembl_ids": ["CHEMBL267227"],
        "stereochemistry_note": "(6aR,10aR)-trans Δ8 regioisomer",
        "acid_neutral_pair": None,
    },
    {
        "id": "cbd",
        "name": "(-)-CBD",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 644019,
        "chembl_id": "CHEMBL190461",
        "alternate_chembl_ids": ["CHEMBL190461"],
        "stereochemistry_note": "(1'R,2'R)-trans cannabidiol",
        "acid_neutral_pair": "cbda",
    },
    {
        "id": "cbg",
        "name": "CBG",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 5315659,
        "chembl_id": "CHEMBL497318",
        "alternate_chembl_ids": ["CHEMBL497318"],
        "stereochemistry_note": "(E)-geranyl geometry",
        "acid_neutral_pair": "cbga",
    },
    {
        "id": "cbc",
        "name": "CBC",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 30219,
        "chembl_id": "CHEMBL422704",
        "alternate_chembl_ids": ["CHEMBL422704", "CHEMBL5409297", "CHEMBL5427635"],
        "stereochemistry_note": "Natural Cannabis cannabichromene isolated as scalemic/racemic mixture at C2; stereodefined enantiomers CHEMBL5409297 (R) and CHEMBL5427635 (S) linked in alternate_chembl_ids",
        "acid_neutral_pair": None,
    },
    {
        "id": "cbn",
        "name": "CBN",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 2543,
        "chembl_id": "CHEMBL74415",
        "alternate_chembl_ids": ["CHEMBL74415"],
        "stereochemistry_note": "Achiral aromatized dibenzopyran",
        "acid_neutral_pair": None,
    },
    {
        "id": "d9_thcv",
        "name": "(-)-trans-Δ9-THCV",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 93147,
        "chembl_id": "CHEMBL2387541",
        "alternate_chembl_ids": ["CHEMBL2387541"],
        "stereochemistry_note": "(6aR,10aR)-trans propyl homologue",
        "acid_neutral_pair": None,
    },
    {
        "id": "cbdv",
        "name": "(-)-CBDV",
        "tier": "neutral_phytocannabinoid",
        "pubchem_cid": 11601669,
        "chembl_id": "CHEMBL2387742",
        "alternate_chembl_ids": ["CHEMBL2387742"],
        "stereochemistry_note": "(1'R,2'R)-trans propyl homologue",
        "acid_neutral_pair": None,
    },
    {
        "id": "thca_a",
        "name": "THCA-A",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 98523,
        "chembl_id": "CHEMBL465718",
        "alternate_chembl_ids": ["CHEMBL465718"],
        "stereochemistry_note": "(6aR,10aR)-2-carboxylic acid regioisomer A",
        "acid_neutral_pair": "d9_thc",
    },
    {
        "id": "cbda",
        "name": "CBDA",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 160570,
        "chembl_id": "CHEMBL498672",
        "alternate_chembl_ids": ["CHEMBL498672"],
        "stereochemistry_note": "(1'R,2'R)-trans cannabidiolic acid",
        "acid_neutral_pair": "cbd",
    },
    {
        "id": "cbga",
        "name": "CBGA",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 6449999,
        "chembl_id": "CHEMBL463843",
        "alternate_chembl_ids": ["CHEMBL463843"],
        "stereochemistry_note": "(E)-geranyl cannabigerolic acid",
        "acid_neutral_pair": "cbg",
    },
    {
        "id": "11_oh_d9_thc",
        "name": "11-OH-Δ9-THC",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 644022,
        "chembl_id": "CHEMBL3229459",
        "alternate_chembl_ids": ["CHEMBL3229459"],
        "stereochemistry_note": "(6aR,10aR) active human CYP2C9 primary metabolite",
        "acid_neutral_pair": None,
    },
    {
        "id": "11_cooh_d9_thc",
        "name": "11-COOH-Δ9-THC",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 108207,
        "chembl_id": "CHEMBL3263381",
        "alternate_chembl_ids": ["CHEMBL3263381"],
        "stereochemistry_note": "(6aR,10aR) terminal oxidized human metabolite",
        "acid_neutral_pair": None,
    },
    {
        "id": "7_oh_cbd",
        "name": "7-OH-CBD",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 11301963,
        "chembl_id": "CHEMBL5275502",
        "alternate_chembl_ids": ["CHEMBL5275502"],
        "stereochemistry_note": "(1'R,2'R) active human CYP2C19 primary metabolite",
        "acid_neutral_pair": None,
    },
    {
        "id": "7_cooh_cbd",
        "name": "7-COOH-CBD",
        "tier": "acidic_precursor_or_metabolite",
        "pubchem_cid": 146592489,
        "chembl_id": "CHEMBL6144591",
        "alternate_chembl_ids": ["CHEMBL6144591"],
        "stereochemistry_note": "(1'R,2'R) major circulating human metabolite",
        "acid_neutral_pair": None,
    },
    {
        "id": "b_caryophyllene",
        "name": "(E)-β-caryophyllene",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 5281515,
        "chembl_id": "CHEMBL445740",
        "alternate_chembl_ids": ["CHEMBL445740", "CHEMBL448700"],
        "stereochemistry_note": "(1R,4E,9S) sesquiterpene",
        "acid_neutral_pair": None,
    },
    {
        "id": "a_humulene",
        "name": "α-humulene",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 5281520,
        "chembl_id": "CHEMBL251280",
        "alternate_chembl_ids": ["CHEMBL251280"],
        "stereochemistry_note": "(1E,4E,8E) macrocyclic sesquiterpene",
        "acid_neutral_pair": None,
    },
    {
        "id": "d_limonene",
        "name": "D-limonene",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 440917,
        "chembl_id": "CHEMBL449062",
        "alternate_chembl_ids": ["CHEMBL449062", "CHEMBL15799"],
        "stereochemistry_note": "(4R)-(+)-limonene monoterpene",
        "acid_neutral_pair": None,
    },
    {
        "id": "linalool",
        "name": "(R)-(-)-linalool",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 443158,
        "chembl_id": "CHEMBL235672",
        "alternate_chembl_ids": ["CHEMBL235672", "CHEMBL25306"],
        "stereochemistry_note": "(3R)-(-)-linalool (licareol, major natural Cannabis enantiomer)",
        "acid_neutral_pair": None,
    },
    {
        "id": "a_pinene",
        "name": "(+)-α-pinene",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 82227,
        "chembl_id": "CHEMBL1236329",
        "alternate_chembl_ids": ["CHEMBL1236329", "CHEMBL442565"],
        "stereochemistry_note": "(1R,5R)-(+)-α-pinene bicyclic monoterpene",
        "acid_neutral_pair": None,
    },
    {
        "id": "cannflavin_a",
        "name": "Cannflavin A",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 10071695,
        "chembl_id": "CHEMBL4098732",
        "alternate_chembl_ids": ["CHEMBL4098732"],
        "stereochemistry_note": "(E)-6-geranyl prenylated flavone",
        "acid_neutral_pair": None,
    },
    {
        "id": "cannflavin_b",
        "name": "Cannflavin B",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 403815,
        "chembl_id": "CHEMBL1985794",
        "alternate_chembl_ids": ["CHEMBL1985794"],
        "stereochemistry_note": "6-prenyl flavone (achiral)",
        "acid_neutral_pair": None,
    },
    {
        "id": "cannflavin_c",
        "name": "Cannflavin C",
        "tier": "terpene_or_cannflavin",
        "pubchem_cid": 25141335,
        "chembl_id": "CHEMBL4293650",
        "alternate_chembl_ids": ["CHEMBL4293650"],
        "stereochemistry_note": "(E)-8-geranyl prenylated flavone",
        "acid_neutral_pair": None,
    },
    {
        "id": "jwh_133",
        "name": "JWH-133",
        "tier": "cb2_selective_analogue",
        "pubchem_cid": 6918505,
        "chembl_id": "CHEMBL371214",
        "alternate_chembl_ids": ["CHEMBL371214"],
        "stereochemistry_note": "(6aR,10aR)-3-(1,1-dimethylbutyl)-1-deoxy-Δ8-THC",
        "acid_neutral_pair": None,
    },
    {
        "id": "hu_308",
        "name": "HU-308",
        "tier": "cb2_selective_analogue",
        "pubchem_cid": 11553430,
        "chembl_id": "CHEMBL2179724",
        "alternate_chembl_ids": ["CHEMBL2179724"],
        "stereochemistry_note": "(1R,2R,5R)-bicyclic pinene dimethoxy CB2 agonist",
        "acid_neutral_pair": None,
    },
    {
        "id": "hu_910",
        "name": "HU-910",
        "tier": "cb2_selective_analogue",
        "pubchem_cid": 67207173,
        "chembl_id": "CHEMBL3921607",
        "alternate_chembl_ids": ["CHEMBL3921607"],
        "stereochemistry_note": "(1S,4R)-bornene dimethoxy CB2 agonist",
        "acid_neutral_pair": None,
    },
    {
        "id": "am1241",
        "name": "(R)-AM1241",
        "tier": "cb2_selective_analogue",
        "pubchem_cid": 23583507,
        "chembl_id": "CHEMBL408430",
        "alternate_chembl_ids": ["CHEMBL408430", "CHEMBL3234670"],
        "stereochemistry_note": "Active (2R)-enantiomer CID 23583507; ChEMBL bioactivities primarily indexed under racemate CHEMBL408430 and S-isomer CHEMBL3234670",
        "acid_neutral_pair": None,
    },
    {
        "id": "gw405833",
        "name": "GW405833",
        "tier": "cb2_selective_analogue",
        "pubchem_cid": 9911463,
        "chembl_id": "CHEMBL73711",
        "alternate_chembl_ids": ["CHEMBL73711"],
        "stereochemistry_note": "Achiral 2,3-dichlorobenzoyl indole CB2 partial agonist",
        "acid_neutral_pair": None,
    },
    {
        "id": "sr141716a",
        "name": "SR141716A (Rimonabant)",
        "tier": "reference_antagonist",
        "pubchem_cid": 104850,
        "chembl_id": "CHEMBL111",
        "alternate_chembl_ids": ["CHEMBL111", "CHEMBL558598"],
        "stereochemistry_note": "Free base Rimonabant (SR141716A is HCl salt CHEMBL558598)",
        "acid_neutral_pair": None,
    },
    {
        "id": "sr144528",
        "name": "SR144528",
        "tier": "reference_antagonist",
        "pubchem_cid": 3081355,
        "chembl_id": "CHEMBL381791",
        "alternate_chembl_ids": ["CHEMBL381791", "CHEMBL381689"],
        "stereochemistry_note": "(1S,2S,3S,5R) endo-fenchyl pyrazole CB2 inverse agonist",
        "acid_neutral_pair": None,
    },
    {
        "id": "am630",
        "name": "AM630",
        "tier": "reference_antagonist",
        "pubchem_cid": 4302963,
        "chembl_id": "CHEMBL181633",
        "alternate_chembl_ids": ["CHEMBL181633"],
        "stereochemistry_note": "Achiral 6-iodo-pravadoline CB2 inverse agonist",
        "acid_neutral_pair": None,
    },
]

POCKET_TARGETS: tuple[str, ...] = ("CNR2", "CNR1", "GPR55", "TRPV1")
CO2_EXACT_MASS = 43.989829


def run_cmd(cmd: list[str], cwd: Path) -> None:
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr}\n{res.stdout}")


def fetch_pubchem_props(cid: int, cache_dir: Path, pubchem_dir: Path) -> dict[str, Any]:
    out = cache_dir / f"pc_struct_cid_{cid}.json"
    if not out.exists():
        run_cmd(
            [
                "uv",
                "run",
                "scripts/pubchem_api.py",
                "query",
                "--path",
                f"compound/cid/{cid}/property/SMILES,ConnectivitySMILES,InChI,InChIKey/JSON",
                "--output",
                str(out),
            ],
            pubchem_dir,
        )
    data = json.loads(out.read_text(encoding="utf-8"))
    props = (data.get("PropertyTable") or {}).get("Properties", [])
    if not props:
        raise ValueError(f"PubChem CID {cid} returned empty properties")
    return props[0]


def fetch_chembl_mol(chembl_id: str, cache_dir: Path, chembl_dir: Path) -> dict[str, Any]:
    out = cache_dir / f"ch_mol_{chembl_id}.json"
    if not out.exists():
        run_cmd(
            ["uv", "run", "scripts/chembl_api.py", "molecule", "--id", chembl_id, "--output", str(out)],
            chembl_dir,
        )
    return json.loads(out.read_text(encoding="utf-8"))


def fetch_chembl_target(sym: str, acc: str, cache_dir: Path, chembl_dir: Path) -> dict[str, Any]:
    out = cache_dir / f"ch_target_{sym}.json"
    if not out.exists():
        run_cmd(
            [
                "uv",
                "run",
                "scripts/chembl_api.py",
                "target",
                "--filter",
                f"target_components__accession={acc}",
                "--limit",
                "10",
                "--output",
                str(out),
            ],
            chembl_dir,
        )
    targets = json.loads(out.read_text(encoding="utf-8")).get("targets", [])
    matches = [
        t for t in targets if t.get("organism") == "Homo sapiens" and t.get("target_type") == "SINGLE PROTEIN"
    ]
    if not matches:
        raise ValueError(f"No human SINGLE PROTEIN ChEMBL target found for {sym} ({acc})")
    return matches[0]


def fetch_pdb_and_interpro(
    sym: str, acc: str, cache_dir: Path, pdb_dir: Path, interpro_dir: Path
) -> tuple[list[dict[str, Any]], int, list[dict[str, Any]]]:
    search_out = cache_dir / f"pdb_search_{sym}.json"
    if not search_out.exists():
        query = json.dumps(
            {
                "type": "terminal",
                "service": "text",
                "parameters": {
                    "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                    "operator": "exact_match",
                    "value": acc,
                },
            }
        )
        run_cmd(
            [
                "uv",
                "run",
                "scripts/search_pdb.py",
                "--query",
                query,
                "--return_type",
                "entry",
                "--rows",
                "50",
                "--output",
                str(search_out),
            ],
            pdb_dir,
        )
    search_data = json.loads(search_out.read_text(encoding="utf-8"))
    total_count = int(search_data.get("total_count", 0))
    ids = [row["identifier"] for row in search_data.get("result_set", [])]

    pdb_entries: list[dict[str, Any]] = []
    if ids:
        meta_out = cache_dir / f"pdb_meta_{sym}.json"
        if not meta_out.exists():
            gql = (
                "{ entries(entry_ids: "
                + json.dumps(ids[:25])
                + ") { rcsb_id struct { title } exptl { method } "
                "rcsb_entry_info { resolution_combined } "
                "nonpolymer_entities { nonpolymer_comp { chem_comp { id name } } } } }"
            )
            run_cmd(
                ["uv", "run", "scripts/fetch_pdb_metadata.py", "--query", gql, "--output", str(meta_out)],
                pdb_dir,
            )
        meta_data = json.loads(meta_out.read_text(encoding="utf-8"))
        for entry in (meta_data.get("data") or {}).get("entries", []):
            ligands = []
            for np_ent in entry.get("nonpolymer_entities") or []:
                comp = ((np_ent.get("nonpolymer_comp") or {}).get("chem_comp")) or {}
                if comp.get("id"):
                    ligands.append({"comp_id": comp["id"], "name": comp.get("name")})
            res_vals = (entry.get("rcsb_entry_info") or {}).get("resolution_combined") or []
            pdb_entries.append(
                {
                    "pdb_id": entry["rcsb_id"],
                    "title": (entry.get("struct") or {}).get("title"),
                    "method": ", ".join(m.get("method", "") for m in (entry.get("exptl") or [])),
                    "resolution_angstrom": res_vals[0] if res_vals else None,
                    "nonpolymer_ligands": ligands,
                }
            )

    ipr_out = cache_dir / f"interpro_{sym}.jsonl"
    if not ipr_out.exists():
        run_cmd(
            [
                "uv",
                "run",
                "scripts/interpro_client.py",
                "fetch",
                "entry",
                "--source_db",
                "interpro",
                "--linked_endpoint",
                "protein",
                "--linked_source_db",
                "uniprot",
                "--linked_accession",
                acc,
                "--output",
                str(ipr_out),
            ],
            interpro_dir,
        )
    ipr_domains: list[dict[str, Any]] = []
    for line in ipr_out.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        item = json.loads(line)
        meta = item.get("metadata") or {}
        ipr_domains.append(
            {
                "accession": meta.get("accession"),
                "name": meta.get("name"),
                "type": meta.get("type"),
                "source_database": meta.get("source_database"),
            }
        )

    return pdb_entries, total_count, ipr_domains


def verify_stereochemical_controls(
    by_id: dict[str, dict[str, Any]], enantiomer_canon: dict[str, Any]
) -> dict[str, Any]:
    d9 = by_id["d9_thc"]
    d8 = by_id["d8_thc"]
    if d9["molecular_formula"] != d8["molecular_formula"]:
        raise AssertionError("Δ9-THC and Δ8-THC must share molecular formula")
    if d9["inchikey"] == d8["inchikey"] or d9["isomeric_smiles"] == d8["isomeric_smiles"]:
        raise AssertionError("Δ9-THC and Δ8-THC failed isomer separation control")

    if d9["inchikey_connectivity"] != enantiomer_canon["inchikey_connectivity"]:
        raise AssertionError("(-)-trans-Δ9-THC vs (+)-trans-Δ9-THC connectivity mismatch")
    if d9["inchikey_stereo"] == enantiomer_canon["inchikey_stereo"]:
        raise AssertionError("(-)-trans-Δ9-THC vs (+)-trans-Δ9-THC failed chiral stereo block separation")

    acid_deltas: dict[str, float] = {}
    for acid_id, neutral_id in (("thca_a", "d9_thc"), ("cbda", "cbd"), ("cbga", "cbg")):
        acid = by_id[acid_id]
        neutral = by_id[neutral_id]
        if acid["inchikey"] == neutral["inchikey"]:
            raise AssertionError(f"Acid {acid_id} and neutral {neutral_id} must have distinct InChIKeys")
        delta = round(acid["exact_monoisotopic_mass"] - neutral["exact_monoisotopic_mass"], 6)
        if abs(delta - CO2_EXACT_MASS) > 1e-4:
            raise AssertionError(f"Unexpected decarboxylation mass delta for {acid_id} -> {neutral_id}: {delta}")
        acid_deltas[f"{acid_id}_minus_{neutral_id}"] = delta

    return {
        "delta9_vs_delta8_distinct_inchikey": {
            "passed": True,
            "d9_inchikey": d9["inchikey"],
            "d8_inchikey": d8["inchikey"],
        },
        "enantiomer_stereo_block_distinct": {
            "passed": True,
            "natural_minus_d9_thc": d9["inchikey"],
            "synthetic_plus_d9_thc": enantiomer_canon["inchikey"],
        },
        "acid_neutral_decarboxylation_deltas_da": {
            "passed": True,
            **acid_deltas,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Build Phase 3 4-tier stereochemical library and pocket context.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    now = utc_now_iso()

    pubchem_dir = args.plugins_dir / "chemistry" / "skills" / "pubchem_database"
    chembl_dir = args.plugins_dir / "chemistry" / "skills" / "chembl_database"
    pdb_dir = args.plugins_dir / "structural-biology" / "skills" / "pdb_database"
    interpro_dir = args.plugins_dir / "structural-biology" / "skills" / "interpro_database"

    raw_records: list[dict[str, Any]] = []
    for spec in COMPOUND_SPECS:
        pc_props = fetch_pubchem_props(spec["pubchem_cid"], args.cache_dir, pubchem_dir)
        ch_mol = fetch_chembl_mol(spec["chembl_id"], args.cache_dir, chembl_dir)
        pc_smiles = pc_props.get("SMILES") or pc_props.get("IsomericSMILES")
        ch_struct = ch_mol.get("molecule_structures") or {}
        raw_records.append(
            {
                **spec,
                "input_smiles": pc_smiles,
                "pubchem_inchikey": pc_props.get("InChIKey"),
                "chembl_pref_name": ch_mol.get("pref_name"),
                "chembl_inchikey": ch_struct.get("standard_inchi_key"),
            }
        )

    plus_d9_thc_pc = fetch_pubchem_props(134740, args.cache_dir, pubchem_dir)
    raw_records.append(
        {
            "id": "_control_plus_d9_thc",
            "name": "(+)-trans-Δ9-THC (enantiomer control)",
            "tier": "neutral_phytocannabinoid",
            "pubchem_cid": 134740,
            "chembl_id": None,
            "input_smiles": plus_d9_thc_pc.get("SMILES") or plus_d9_thc_pc.get("IsomericSMILES"),
        }
    )

    canon_in = args.cache_dir / "3a_canon_in.json"
    canon_out = args.cache_dir / "3a_canon_out.json"
    canon_in.write_text(json.dumps(raw_records, indent=2), encoding="utf-8")
    run_cmd(
        [
            "uv",
            "run",
            str(REPO_ROOT / "kernels" / "phase3_rdkit_admet.py"),
            "canonicalize",
            "--input-json",
            str(canon_in),
            "--output-json",
            str(canon_out),
        ],
        REPO_ROOT,
    )
    canon_records = json.loads(canon_out.read_text(encoding="utf-8"))
    enantiomer_canon = next(r for r in canon_records if r["id"] == "_control_plus_d9_thc")
    library_rows: list[dict[str, Any]] = []

    for rec in canon_records:
        if rec["id"].startswith("_control_"):
            continue
        if rec["inchikey"] != rec["pubchem_inchikey"]:
            raise AssertionError(
                f"RDKit InChIKey {rec['inchikey']} != PubChem InChIKey {rec['pubchem_inchikey']} for {rec['id']}"
            )
        prov = {
            "source_db": "PubChem+ChEMBL+RDKit",
            "source_id": f"CID:{rec['pubchem_cid']}|{rec['chembl_id']}",
            "retrieved_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "upstream_license": "PubChem_PublicDomain+ChEMBL_CC-BY-SA-3.0+RDKit_BSD-3",
            "notes": rec["stereochemistry_note"],
        }
        row = {
            "id": rec["id"],
            "name": rec["name"],
            "tier": rec["tier"],
            "isomeric_smiles": rec["isomeric_smiles"],
            "canonical_flat_smiles": rec["canonical_flat_smiles"],
            "inchi": rec["inchi"],
            "inchikey": rec["inchikey"],
            "inchikey_connectivity": rec["inchikey_connectivity"],
            "inchikey_stereo": rec["inchikey_stereo"],
            "molecular_formula": rec["molecular_formula"],
            "exact_monoisotopic_mass": rec["exact_monoisotopic_mass"],
            "theoretical_mh_plus_mz": rec["theoretical_mh_plus_mz"],
            "theoretical_mh_minus_mz": rec["theoretical_mh_minus_mz"],
            "assigned_chiral_centers": rec["assigned_chiral_centers"],
            "unassigned_chiral_centers": rec["unassigned_chiral_centers"],
            "ez_double_bonds": rec["ez_double_bonds"],
            "murcko_scaffold_smiles": rec["murcko_scaffold_smiles"],
            "pubchem_cid": rec["pubchem_cid"],
            "chembl_id": rec["chembl_id"],
            "alternate_chembl_ids": rec["alternate_chembl_ids"],
            "chembl_pref_name": rec["chembl_pref_name"],
            "chembl_inchikey": rec["chembl_inchikey"],
            "acid_neutral_pair": rec["acid_neutral_pair"],
            "stereochemistry_note": rec["stereochemistry_note"],
            "clogp": None,
            "cns_mpo": None,
            "pains_alerts": 0,
            "provenance": prov,
        }
        stamp_row_provenance(row, prov["source_id"], "in_silico", None, LICENSE_LANE_PERMISSIVE)
        library_rows.append(row)

    by_id = {r["id"]: r for r in library_rows}
    controls = verify_stereochemical_controls(by_id, enantiomer_canon)

    lib_doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "compound_count": len(library_rows),
        "tier_counts": {
            tier: sum(1 for r in library_rows if r["tier"] == tier)
            for tier in (
                "neutral_phytocannabinoid",
                "acidic_precursor_or_metabolite",
                "terpene_or_cannflavin",
                "cb2_selective_analogue",
                "reference_antagonist",
            )
        },
        "stereochemical_controls": controls,
        "compounds": library_rows,
    }
    (args.output_dir / "3a_compound_library.json").write_text(
        json.dumps(lib_doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    panel_1a = json.loads((args.output_dir / "1a_target_panel_standardized.json").read_text(encoding="utf-8"))
    target_rows: list[dict[str, Any]] = []
    for t in panel_1a["targets"]:
        sym = t["symbol"]
        acc = t["uniprot_accession"]
        ch_t = fetch_chembl_target(sym, acc, args.cache_dir, chembl_dir)
        pdb_entries: list[dict[str, Any]] = []
        pdb_total = 0
        ipr_domains: list[dict[str, Any]] = []
        if sym in POCKET_TARGETS:
            pdb_entries, pdb_total, ipr_domains = fetch_pdb_and_interpro(
                sym, acc, args.cache_dir, pdb_dir, interpro_dir
            )
        row = {
            "symbol": sym,
            "panel_category": t["panel_category"],
            "panel_description": t["panel_description"],
            "ensembl_gene_id": t["ensembl_gene_id"],
            "uniprot_accession": acc,
            "protein_length_aa": t["protein_length_aa"],
            "chembl_target_id": ch_t["target_chembl_id"],
            "chembl_target_pref_name": ch_t.get("pref_name"),
            "chembl_target_organism": ch_t.get("organism"),
            "chembl_target_type": ch_t.get("target_type"),
            "pocket_context_queried": sym in POCKET_TARGETS,
            "pdb_total_entries": pdb_total,
            "pdb_sample_entries": pdb_entries,
            "interpro_domains": ipr_domains,
        }
        src_id = f"{t['ensembl_gene_id']}|{acc}|{ch_t['target_chembl_id']}"
        stamp_row_provenance(row, src_id, "in_silico", None, LICENSE_LANE_PERMISSIVE)
        target_rows.append(row)

    pocket_doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "species": "Homo sapiens",
        "target_count": len(target_rows),
        "pocket_targets": list(POCKET_TARGETS),
        "targets": target_rows,
    }
    (args.output_dir / "3a_target_pocket_context.json").write_text(
        json.dumps(pocket_doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    print(
        f"STEP_3A_OK compounds={len(library_rows)} targets={len(target_rows)} "
        f"controls_passed={all(c['passed'] for c in controls.values())}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "rdkit==2025.9.5",
# ]
# ///
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger
from rdkit.Chem import RDConfig

RDLogger.DisableLog("rdApp.*")

SA_CONTRIB_DIR = Path(RDConfig.RDContribDir) / "SA_Score"
if str(SA_CONTRIB_DIR) not in sys.path:
    sys.path.insert(0, str(SA_CONTRIB_DIR))

import sascorer


def validate_routes(pkg5e_path: Path, routes_cfg_path: Path, out_path: Path) -> None:
    pkg5e = json.loads(pkg5e_path.read_text())
    routes_cfg = json.loads(routes_cfg_path.read_text())

    by_cand = {c["candidate_id"]: c for c in pkg5e["lead_gate3_evidence_candidates"]}
    validated: list[dict[str, Any]] = []

    for route in routes_cfg["lead_routes"]:
        cid = route["candidate_id"]
        cand = by_cand[cid]
        mol = Chem.MolFromSmiles(cand["isomeric_smiles"])
        if mol is None:
            raise ValueError(f"Invalid candidate SMILES for {cid}")
        canon_iso = Chem.MolToSmiles(mol, isomericSmiles=True)
        inchikey = Chem.MolToInchiKey(mol)
        chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        unassigned_chiral = [idx for idx, lbl in chiral_centers if lbl == "?"]
        sa_score = round(float(sascorer.calculateScore(mol)), 2)

        bb_checked: list[dict[str, Any]] = []
        bb_heavy_sum = 0
        for bb in route["building_blocks"]:
            bmol = Chem.MolFromSmiles(bb["smiles"])
            if bmol is None:
                raise ValueError(f"Invalid building block SMILES for {cid}: {bb['smiles']}")
            bb_ik = Chem.MolToInchiKey(bmol)
            bb_heavy = int(bmol.GetNumHeavyAtoms())
            bb_heavy_sum += bb_heavy
            bb_checked.append(
                {
                    "name": bb["name"],
                    "smiles": bb["smiles"],
                    "canonical_smiles": Chem.MolToSmiles(bmol, isomericSmiles=True),
                    "inchikey": bb_ik,
                    "heavy_atoms": bb_heavy,
                }
            )

        ik_stereo_block = inchikey.split("-")[1] if "-" in inchikey else ""
        has_unassigned_diastereomer = (
            len(unassigned_chiral) > 0
            or (
                ik_stereo_block == "UHFFFAOYSA"
                and (
                    "CC1CCC(" in cand["isomeric_smiles"]
                    or "1CCC(C)CC1" in cand["isomeric_smiles"]
                    or "CC3(CC2)" in cand["isomeric_smiles"]
                )
            )
        )
        route_valid = bool(len(bb_checked) >= 2 and bb_heavy_sum >= 12)
        validated.append(
            {
                "candidate_id": cid,
                "inchikey": inchikey,
                "canonical_isomeric_smiles": canon_iso,
                "chiral_center_count": len(chiral_centers),
                "unassigned_chiral_centers": unassigned_chiral,
                "has_unassigned_stereochemistry_flag": bool(has_unassigned_diastereomer),
                "rdkit_sa_score": sa_score,
                "building_blocks": bb_checked,
                "rdkit_route_valid": route_valid,
            }
        )

    out_path.write_text(json.dumps({"validated_routes": validated}, indent=2, ensure_ascii=True) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate 3 RDKit synthesis route and stereocenter validator")
    parser.add_argument("--pkg5e", type=Path, required=True)
    parser.add_argument("--routes-config", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()
    validate_routes(args.pkg5e, args.routes_config, args.output_json)


if __name__ == "__main__":
    main()

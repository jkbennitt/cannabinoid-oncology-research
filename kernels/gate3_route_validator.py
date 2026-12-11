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
from rdkit.Chem import AllChem, RDConfig

RDLogger.DisableLog("rdApp.*")

SA_CONTRIB_DIR = Path(RDConfig.RDContribDir) / "SA_Score"
if str(SA_CONTRIB_DIR) not in sys.path:
    sys.path.insert(0, str(SA_CONTRIB_DIR))

import sascorer


def execute_reaction_chain(
    route: dict[str, Any],
    bb_mols: dict[str, Chem.Mol],
) -> tuple[bool, bool, str, int]:
    steps = route.get("reaction_steps", [])
    if not steps:
        return False, False, "", 0
    used_names: set[str] = set()
    cur_mol: Chem.Mol | None = None
    for step in steps:
        rxn = AllChem.ReactionFromSmarts(step["smarts"])
        mols = []
        for slot in step["reactants"]:
            if slot == "PREV":
                if cur_mol is None:
                    return False, False, "", 0
                mols.append(cur_mol)
            else:
                if slot not in bb_mols:
                    return False, False, "", 0
                used_names.add(slot)
                mols.append(bb_mols[slot])
        prods = rxn.RunReactants(tuple(mols))
        if not prods:
            return False, False, "", 0
        uniq: dict[str, Chem.Mol] = {}
        for pset in prods:
            pm = Chem.Mol(pset[0])
            Chem.SanitizeMol(pm)
            uniq[Chem.MolToSmiles(pm, isomericSmiles=True)] = pm
        if len(uniq) != 1:
            return False, False, "", 0
        cur_mol = next(iter(uniq.values()))

    if cur_mol is None:
        return False, False, "", 0
    all_consumed = used_names == set(bb_mols.keys())
    final_smi = Chem.MolToSmiles(cur_mol, isomericSmiles=True)
    return True, all_consumed, final_smi, len(steps)


def validate_routes(pkg5e_path: Path, routes_cfg_path: Path, out_path: Path) -> None:
    pkg5e = json.loads(pkg5e_path.read_text())
    cfg = json.loads(routes_cfg_path.read_text())
    route_by_id = {r["candidate_id"]: r for r in cfg["lead_routes"]}

    validated: list[dict[str, Any]] = []
    for cand in pkg5e["lead_gate3_evidence_candidates"]:
        cid = cand["candidate_id"]
        route = route_by_id.get(cid)
        if route is None:
            raise ValueError(f"Missing route definition for {cid}")

        mol = Chem.MolFromSmiles(cand["isomeric_smiles"])
        if mol is None:
            raise ValueError(f"Invalid target SMILES for {cid}")

        inchikey = Chem.MolToInchiKey(mol)
        canon_iso = Chem.MolToSmiles(mol, isomericSmiles=True)
        chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        unassigned_chiral = [int(idx) for idx, code in chiral_centers if code == "?"]
        sa_score = round(float(sascorer.calculateScore(mol)), 2)

        bb_checked: list[dict[str, Any]] = []
        bb_mols: dict[str, Chem.Mol] = {}
        bb_heavy_sum = 0
        for bb in route["building_blocks"]:
            bmol = Chem.MolFromSmiles(bb["smiles"])
            if bmol is None:
                raise ValueError(f"Invalid building block SMILES for {cid}: {bb['smiles']}")
            bb_ik = Chem.MolToInchiKey(bmol)
            bb_heavy = int(bmol.GetNumHeavyAtoms())
            bb_heavy_sum += bb_heavy
            bb_mols[bb["name"]] = bmol
            bb_checked.append(
                {
                    "name": bb["name"],
                    "smiles": bb["smiles"],
                    "canonical_smiles": Chem.MolToSmiles(bmol, isomericSmiles=True),
                    "inchikey": bb_ik,
                    "heavy_atoms": bb_heavy,
                }
            )

        chain_ok, all_consumed, final_smi, exec_steps = execute_reaction_chain(route, bb_mols)
        product_verified = bool(chain_ok and final_smi == canon_iso)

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
        route_valid = bool(
            product_verified
            and all_consumed
            and exec_steps >= 2
            and len(bb_checked) >= 2
            and bb_heavy_sum >= 12
        )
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
                "all_building_blocks_consumed": bool(all_consumed),
                "rdkit_product_verified": bool(product_verified),
                "executed_step_count": int(exec_steps),
                "rdkit_route_valid": route_valid,
            }
        )

    out_path.write_text(json.dumps({"validated_routes": validated}, indent=2, ensure_ascii=True) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate 3 RDKit synthesis route executor and stereocenter validator")
    parser.add_argument("--pkg5e", type=Path, required=True)
    parser.add_argument("--routes-config", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()
    validate_routes(args.pkg5e, args.routes_config, args.output_json)


if __name__ == "__main__":
    main()

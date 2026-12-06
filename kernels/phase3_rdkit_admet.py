#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "rdkit==2025.9.5",
#     "numpy>=2.0.0",
#     "pandas>=2.2.0",
#     "pyarrow>=17.0.0",
#     "scipy>=1.14.0",
#     "scikit-learn>=1.5.0",
#     "matplotlib>=3.9.0",
# ]
# ///
from __future__ import annotations

import argparse
import json
import os
import random
import sys
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

PROTON_MASS = 1.007276466621
DETERMINISTIC_SEED = 20261206
DEFAULT_CHEMINFORMATICS_SCRIPTS = (
    Path(os.environ.get("AGY_PLUGINS_DIR", str(Path.home() / ".gemini" / "config" / "plugins")))
    / "chemistry"
    / "skills"
    / "cheminformatics_core"
    / "scripts"
)


def seed_determinism(seed: int = DETERMINISTIC_SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)


def load_skill_helpers(scripts_dir: Path = DEFAULT_CHEMINFORMATICS_SCRIPTS) -> tuple[Any, Any, Any, Any]:
    path_str = str(scripts_dir)
    if path_str not in sys.path:
        sys.path.insert(0, path_str)
    from descriptors import calculate_cns_mpo, compute_standard_descriptors
    from filter_catalogs import get_filter_catalog
    from standardize_physiological_ionization import standardize_to_ph74

    return calculate_cns_mpo, compute_standard_descriptors, get_filter_catalog, standardize_to_ph74


def mol_from_record(rec: dict[str, Any]) -> Chem.Mol:
    smiles = rec.get("input_smiles") or rec.get("isomeric_smiles") or rec.get("smiles")
    inchi = rec.get("input_inchi") or rec.get("inchi")
    mol = Chem.MolFromSmiles(smiles, sanitize=True) if smiles else None
    if mol is None and inchi:
        mol = Chem.MolFromInchi(inchi, sanitize=True)
    if mol is None:
        raise ValueError(f"Failed to parse structure for {rec.get('id') or rec.get('name') or rec}")
    return mol


def canonicalize_record(rec: dict[str, Any]) -> dict[str, Any]:
    mol = mol_from_record(rec)
    chiral_smiles = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    flat_smiles = Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)
    inchi = Chem.MolToInchi(mol)
    inchikey = Chem.MolToInchiKey(mol)
    ez_bonds = [
        {
            "begin_atom": bond.GetBeginAtomIdx(),
            "end_atom": bond.GetEndAtomIdx(),
            "stereo": str(bond.GetStereo()),
        }
        for bond in mol.GetBonds()
        if bond.GetBondType() == Chem.BondType.DOUBLE
        and bond.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
    ]
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    assigned_centers = [(idx, label) for idx, label in chiral_centers if label in ("R", "S")]
    unassigned_centers = [idx for idx, label in chiral_centers if label == "?"]
    exact_mass = round(float(rdMolDescriptors.CalcExactMolWt(mol)), 6)
    formula = rdMolDescriptors.CalcMolFormula(mol)
    murcko = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol), isomericSmiles=False, canonical=True)
    return {
        **rec,
        "isomeric_smiles": chiral_smiles,
        "canonical_flat_smiles": flat_smiles,
        "inchi": inchi,
        "inchikey": inchikey,
        "inchikey_connectivity": inchikey.split("-")[0],
        "inchikey_stereo": inchikey.split("-")[1],
        "molecular_formula": formula,
        "exact_monoisotopic_mass": exact_mass,
        "theoretical_mh_plus_mz": round(exact_mass + PROTON_MASS, 5),
        "theoretical_mh_minus_mz": round(exact_mass - PROTON_MASS, 5),
        "assigned_chiral_centers": [{"atom_idx": idx, "cip": label} for idx, label in assigned_centers],
        "unassigned_chiral_centers": unassigned_centers,
        "ez_double_bonds": ez_bonds,
        "murcko_scaffold_smiles": murcko,
    }


def compute_admet_record(
    rec: dict[str, Any],
    calculate_cns_mpo: Any,
    compute_standard_descriptors: Any,
    get_filter_catalog: Any,
    standardize_to_ph74: Any,
    pains_cat: Any,
    brenk_cat: Any,
    nih_cat: Any,
) -> dict[str, Any]:
    mol = mol_from_record(rec)
    chiral_smiles = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    inchikey = Chem.MolToInchiKey(mol)
    desc = compute_standard_descriptors(mol, style="snake")
    cns_mpo = round(float(calculate_cns_mpo(mol)), 4)
    ph74 = standardize_to_ph74(chiral_smiles)
    pains_matches = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
    brenk_matches = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]
    nih_matches = [m.GetDescription() for m in nih_cat.GetMatches(mol)]
    exact_mass = round(float(rdMolDescriptors.CalcExactMolWt(mol)), 6)
    murcko = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol), isomericSmiles=False, canonical=True)
    ro5_violations = int(
        (float(desc["molecular_weight"]) > 500.0)
        + (float(desc["clogp"]) > 5.0)
        + (int(desc["hbd"]) > 5)
        + (int(desc["hba"]) > 10)
    )
    veber_pass = bool(int(desc["rotatable_bonds"]) <= 10 and float(desc["tpsa"]) <= 140.0)
    return {
        "id": rec.get("id") or inchikey,
        "name": rec.get("name") or rec.get("id") or inchikey,
        "tier": rec.get("tier"),
        "isomeric_smiles": chiral_smiles,
        "inchikey": inchikey,
        "murcko_scaffold_smiles": murcko,
        "molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
        "exact_monoisotopic_mass": exact_mass,
        "theoretical_mh_plus_mz": round(exact_mass + PROTON_MASS, 5),
        "theoretical_mh_minus_mz": round(exact_mass - PROTON_MASS, 5),
        **desc,
        "cns_mpo": cns_mpo,
        "gbm_cns_mpo_pass": cns_mpo >= 4.0,
        "ro5_violations": ro5_violations,
        "veber_pass": veber_pass,
        "ph74_smiles": ph74["SMILES_pH74"],
        "ph74_formal_charge": int(ph74["net_charge"]),
        "ph74_ionization_class": ph74["species_class"],
        "ph74_is_zwitterion": bool(ph74["is_zwitterion"]),
        "estimated_logd_ph74": float(ph74["logD_pH74"]),
        "pains_alerts": len(pains_matches),
        "pains_alert_names": pains_matches,
        "brenk_alerts": len(brenk_matches),
        "brenk_alert_names": brenk_matches,
        "nih_alerts": len(nih_matches),
        "nih_alert_names": nih_matches,
        "formal_charge_neutral_ref": int(sum(a.GetFormalCharge() for a in mol.GetAtoms())),
        "mol_logp_rdkit": round(float(Descriptors.MolLogP(mol)), 4),
    }


def main() -> int:
    seed_determinism()
    parser = argparse.ArgumentParser(description="Hermetic RDKit stereochemistry and ADMET kernel.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_canon = sub.add_parser("canonicalize")
    p_canon.add_argument("--input-json", type=Path, required=True)
    p_canon.add_argument("--output-json", type=Path, required=True)

    p_admet = sub.add_parser("admet")
    p_admet.add_argument("--input-json", type=Path, required=True)
    p_admet.add_argument("--output-json", type=Path, required=True)
    p_admet.add_argument("--skills-scripts-dir", type=Path, default=DEFAULT_CHEMINFORMATICS_SCRIPTS)

    args = parser.parse_args()
    payload = json.loads(args.input_json.read_text(encoding="utf-8"))
    records = payload if isinstance(payload, list) else payload["compounds"]

    if args.cmd == "canonicalize":
        out = [canonicalize_record(rec) for rec in records]
        args.output_json.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        return 0

    calculate_cns_mpo, compute_standard_descriptors, get_filter_catalog, standardize_to_ph74 = load_skill_helpers(
        args.skills_scripts_dir
    )
    pains_cat = get_filter_catalog(include_pains=True, include_brenk=False, include_nih=False)
    brenk_cat = get_filter_catalog(include_pains=False, include_brenk=True, include_nih=False)
    nih_cat = get_filter_catalog(include_pains=False, include_brenk=False, include_nih=True)

    out = [
        compute_admet_record(
            rec,
            calculate_cns_mpo,
            compute_standard_descriptors,
            get_filter_catalog,
            standardize_to_ph74,
            pains_cat,
            brenk_cat,
            nih_cat,
        )
        for rec in records
    ]
    args.output_json.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())

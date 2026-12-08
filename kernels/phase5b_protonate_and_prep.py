#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "numpy==2.4.6",
#     "openmm==8.6.1",
#     "pdbfixer==1.12",
#     "rdkit==2026.3.5",
# ]
# ///

import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path

from openmm import app
import pdbfixer
from rdkit import Chem
from rdkit.Chem import AllChem


RECEPTOR_SPECS = [
    ("CNR2_active_agonist", "CNR2", "6PT0", "data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb"),
    ("CNR2_inactive_antagonist", "CNR2", "5ZTY", "data/curated/phase5_structures/5ZTY_CNR2_inactive_antagonist_receptor.pdb"),
    ("CNR1_active_agonist", "CNR1", "5XRA", "data/curated/phase5_structures/5XRA_CNR1_active_agonist_receptor.pdb"),
    ("CNR1_inactive_antagonist", "CNR1", "5TGZ", "data/curated/phase5_structures/5TGZ_CNR1_inactive_antagonist_receptor.pdb"),
    ("GPR55_active_agonist", "GPR55", "9GE2", "data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb"),
]

CRYSTAL_CONTROLS = [
    ("CTRL_6PT0_WI5", "WIN 55,212-2 (6PT0 native)", "Cc1c(C(=O)c2cccc3ccccc23)c2cccc3c2n1[C@H](CO3)CN1CCOCC1", "CNR2_active_agonist"),
    ("CTRL_5ZTY_9JU", "AM10257 (5ZTY native)", "Cc1c(C(=O)NC23CC4CC(CC(C4)C2)C3)nn(CCCCCO)c1-c1ccccc1", "CNR2_inactive_antagonist"),
    ("CTRL_5XRA_8D3", "AM11542 (5XRA native)", "CC1=CC[C@@H]2[C@@H](C1)c1c(O)cc(C(C)(C)CCCCCCBr)cc1OC2(C)C", "CNR1_active_agonist"),
    ("CTRL_5TGZ_ZDG", "AM6538 (5TGZ native)", "Cc1c(C(=O)NN2CCCCC2)nn(-c2ccc(Cl)cc2Cl)c1-c1ccc(C#CCCO[N+](=O)[O-])cc1", "CNR1_inactive_antagonist"),
    ("CTRL_9GE2_A1IKH", "ML184 (9GE2 native)", "Cc1cccc(N2CCN(C(=O)c3cc(S(=O)(=O)N(C)C)ccc3N3CCCC3)CC2)c1C", "GPR55_active_agonist"),
]

REFERENCE_BENCHMARKS = [
    ("BENCH_JWH133", "JWH-133 (CB2 selective agonist)", "CCCC(C)(C)c1ccc2c(c1)OC(C)(C)[C@@H]1CC=C(C)C[C@@H]21"),
    ("BENCH_HU308", "HU-308 (CB2 selective agonist)", "CCCCCCC(C)(C)c1cc(OC)c([C@H]2C=C(CO)[C@H]3C[C@@H]2C3(C)C)c(OC)c1"),
    ("BENCH_D9THC", "(-)-trans-delta9-THC", "CCCCCc1cc(O)c2c(c1)OC(C)(C)[C@@H]1CCC(C)=C[C@@H]21"),
    ("BENCH_CBD", "(-)-CBD", "C=C(C)[C@@H]1CCC(C)=C[C@H]1c1c(O)cc(CCCCC)cc1O"),
    ("BENCH_BCP", "(E)-beta-caryophyllene", "C=C1CC/C=C(\\C)CC[C@@H]2[C@@H]1CC2(C)C"),
    ("BENCH_SR144528", "SR144528 (CB2 antagonist)", "Cc1ccc(Cn2nc(C(=O)N[C@@H]3C(C)(C)[C@@H]4CC[C@@]3(C)C4)cc2-c2ccc(Cl)c(C)c2)cc1"),
    ("BENCH_SR141716A", "SR141716A (CB1 antagonist)", "Cc1c(C(=O)NN2CCCCC2)nn(-c2ccc(Cl)cc2Cl)c1-c1ccc(Cl)cc1"),
]

NEGATIVE_DECOYS = [
    ("DECOY_D_GLUCOSE", "D-glucose (polar non-binder decoy)", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("DECOY_UREA", "Urea (low-MW fragment decoy)", "NC(=O)N"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def protonate_receptor(pdb_in: Path, pdb_out: Path, pdbqt_out: Path, obabel_bin: str, ph: float) -> dict:
    fixer = pdbfixer.PDBFixer(filename=str(pdb_in))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    modeller = app.Modeller(fixer.topology, fixer.positions)
    ff = app.ForceField("amber14-all.xml")
    modeller.addHydrogens(ff, pH=ph)

    pdb_out.parent.mkdir(parents=True, exist_ok=True)
    with open(pdb_out, "w", encoding="utf-8") as f:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, f, keepIds=True)

    subprocess.run(
        [obabel_bin, str(pdb_out), "-O", str(pdbqt_out), "-xr"],
        check=True,
        capture_output=True,
        text=True,
    )
    atom_count = modeller.topology.getNumAtoms()
    return {
        "input_pdb": str(pdb_in),
        "protonated_pdb": str(pdb_out),
        "receptor_pdbqt": str(pdbqt_out),
        "receptor_pdbqt_sha256": sha256_file(pdbqt_out),
        "atom_count_with_h": atom_count,
        "ph": ph,
    }


def protonate_smiles_obabel(smiles: str, ph: float, obabel_bin: str) -> str:
    proc = subprocess.run(
        [obabel_bin, f"-:{smiles}", "-ocan", "-p", str(ph)],
        check=True,
        capture_output=True,
        text=True,
    )
    tokens = proc.stdout.strip().split()
    if not tokens:
        raise ValueError(f"Open Babel failed to protonate SMILES: {smiles}")
    return tokens[0]


def prepare_ligand_etkdg(
    lig_id: str,
    name: str,
    smiles: str,
    role: str,
    out_dir: Path,
    ph: float,
    num_confs: int,
    seed: int,
    obabel_bin: str,
    mk_prepare_ligand_bin: str,
) -> dict:
    prot_smiles = protonate_smiles_obabel(smiles, ph, obabel_bin)
    mol = Chem.MolFromSmiles(prot_smiles)
    if mol is None:
        mol = Chem.MolFromSmiles(smiles)
        prot_smiles = smiles
    if mol is None:
        raise ValueError(f"RDKit failed to parse SMILES for {lig_id}: {smiles}")

    mol_h = Chem.AddHs(mol, addCoords=True)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=num_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=num_confs, params=params))
    if not cids:
        raise RuntimeError(f"ETKDGv3 embedding failed for {lig_id}")

    ff_used = "MMFF94s"
    if AllChem.MMFFHasAllMoleculeParams(mol_h):
        results = AllChem.MMFFOptimizeMoleculeConfs(
            mol_h, maxIters=500, numThreads=0, mmffVariant="MMFF94s"
        )
    else:
        ff_used = "UFF"
        results = AllChem.UFFOptimizeMoleculeConfs(mol_h, maxIters=500, numThreads=0)

    best_cid = cids[0]
    best_e = float("inf")
    for cid, (not_conv, energy) in zip(cids, results):
        if energy < best_e:
            best_e = float(energy)
            best_cid = cid

    best_mol = Chem.Mol(mol_h)
    best_mol.RemoveAllConformers()
    best_mol.AddConformer(mol_h.GetConformer(best_cid), assignId=True)
    best_mol.SetProp("_Name", lig_id)

    sdf_path = out_dir / f"{lig_id}.sdf"
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(best_mol)
    writer.close()

    pdbqt_path = out_dir / f"{lig_id}.pdbqt"
    subprocess.run(
        [
            mk_prepare_ligand_bin,
            "-i",
            str(sdf_path),
            "-o",
            str(pdbqt_path),
            "--rigid_macrocycles",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    if not pdbqt_path.is_file() or pdbqt_path.stat().st_size == 0:
        raise RuntimeError(f"Meeko CLI PDBQT generation failed for {lig_id}")

    return {
        "ligand_id": lig_id,
        "name": name,
        "role": role,
        "input_smiles": smiles,
        "protonated_smiles_ph74": Chem.MolToSmiles(mol, isomericSmiles=True),
        "formal_charge_ph74": int(Chem.GetFormalCharge(mol)),
        "heavy_atoms": int(mol.GetNumHeavyAtoms()),
        "rotatable_bonds": int(Chem.rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "force_field": ff_used,
        "conformer_count": len(cids),
        "e_free_min_kcal_mol": round(best_e, 4),
        "sdf_path": str(sdf_path),
        "pdbqt_path": str(pdbqt_path),
        "pdbqt_sha256": sha256_file(pdbqt_path),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--shortlist", default="data/curated/4e_rust_screened_shortlist.json")
    parser.add_argument("--work-dir", default=".scratch/phase5/docking")
    parser.add_argument("--obabel-bin", default=".scratch/phase5/pixi-env/.pixi/envs/default/bin/obabel")
    parser.add_argument(
        "--mk-prepare-ligand-bin",
        default=".scratch/phase5/pixi-env/.pixi/envs/default/bin/mk_prepare_ligand.py",
    )
    parser.add_argument("--ph", type=float, default=7.4)
    parser.add_argument("--num-confs", type=int, default=25)
    parser.add_argument("--seed", type=int, default=20261207)
    args = parser.parse_args()

    work_dir = Path(args.work_dir)
    rec_dir = work_dir / "receptors"
    lig_dir = work_dir / "ligands"
    rec_dir.mkdir(parents=True, exist_ok=True)
    lig_dir.mkdir(parents=True, exist_ok=True)

    receptors_summary = {}
    for rec_key, sym, pdb_id, pdb_path in RECEPTOR_SPECS:
        info = protonate_receptor(
            Path(pdb_path),
            rec_dir / f"{pdb_id}.pdb",
            rec_dir / f"{pdb_id}.pdbqt",
            args.obabel_bin,
            args.ph,
        )
        info["receptor_key"] = rec_key
        info["symbol"] = sym
        info["pdb_id"] = pdb_id
        receptors_summary[rec_key] = info

    with open(args.shortlist, "r", encoding="utf-8") as f:
        shortlist_doc = json.load(f)

    lig_specs = []
    for cand in shortlist_doc["shortlist"]:
        lig_specs.append((cand["candidate_id"], cand["candidate_id"], cand["isomeric_smiles"], "shortlist"))
    for cid, cname, smi, _target in CRYSTAL_CONTROLS:
        lig_specs.append((cid, cname, smi, "positive_control"))
    for bid, bname, smi in REFERENCE_BENCHMARKS:
        lig_specs.append((bid, bname, smi, "reference_benchmark"))
    for did, dname, smi in NEGATIVE_DECOYS:
        lig_specs.append((did, dname, smi, "negative_decoy"))

    ligands_summary = {}
    for idx, (lid, lname, smi, role) in enumerate(lig_specs):
        info = prepare_ligand_etkdg(
            lid,
            lname,
            smi,
            role,
            lig_dir,
            args.ph,
            args.num_confs,
            args.seed + idx,
            args.obabel_bin,
            args.mk_prepare_ligand_bin,
        )
        ligands_summary[lid] = info

    out_summary = {
        "ph": args.ph,
        "num_confs": args.num_confs,
        "seed": args.seed,
        "receptors": receptors_summary,
        "ligands": ligands_summary,
    }
    summary_path = work_dir / "prep_summary.json"
    summary_path.write_text(json.dumps(out_summary, indent=2) + "\n", encoding="utf-8")
    print(f"PHASE5B_PREP_OK receptors={len(receptors_summary)} ligands={len(ligands_summary)}")


if __name__ == "__main__":
    main()

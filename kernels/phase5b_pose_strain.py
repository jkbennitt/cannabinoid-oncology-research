#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "numpy==2.4.6",
#     "rdkit==2026.3.5",
# ]
# ///

import argparse
import json
import subprocess
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign


CRYSTAL_LIGAND_PDBS = {
    ("CNR2_active_agonist", "CTRL_6PT0_WI5"): "data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb",
    ("CNR2_inactive_antagonist", "CTRL_5ZTY_9JU"): "data/curated/phase5_structures/5ZTY_CNR2_inactive_antagonist_ligand.pdb",
    ("CNR1_active_agonist", "CTRL_5XRA_8D3"): "data/curated/phase5_structures/5XRA_CNR1_active_agonist_ligand.pdb",
    ("CNR1_inactive_antagonist", "CTRL_5TGZ_ZDG"): "data/curated/phase5_structures/5TGZ_CNR1_inactive_antagonist_ligand.pdb",
    ("GPR55_active_agonist", "CTRL_9GE2_A1IKH"): "data/curated/phase5_structures/9GE2_GPR55_active_agonist_ligand.pdb",
}


def compute_two_stage_bound_energy(mol_h: Chem.Mol, ff_name: str) -> tuple[float, Chem.Mol]:
    restrained = Chem.Mol(mol_h)
    if ff_name == "MMFF94s" and AllChem.MMFFHasAllMoleculeParams(restrained):
        props = AllChem.MMFFGetMoleculeProperties(restrained, mmffVariant="MMFF94s")
        ff_fix = AllChem.MMFFGetMoleculeForceField(restrained, props)
        if ff_fix is not None:
            for atom in restrained.GetAtoms():
                if atom.GetAtomicNum() > 1:
                    ff_fix.AddFixedPoint(atom.GetIdx())
            ff_fix.Initialize()
            ff_fix.Minimize(maxIts=50)
        ff_rest = AllChem.MMFFGetMoleculeForceField(restrained, props)
        if ff_rest is not None:
            for atom in restrained.GetAtoms():
                if atom.GetAtomicNum() > 1:
                    ff_rest.MMFFAddPositionConstraint(atom.GetIdx(), maxDispl=0.35, forceConstant=10.0)
            ff_rest.Initialize()
            ff_rest.Minimize(maxIts=100)
        ff_eval = AllChem.MMFFGetMoleculeForceField(restrained, props)
        if ff_eval is not None:
            ff_eval.Initialize()
            ff_eval.Minimize(maxIts=50)
            return float(ff_eval.CalcEnergy()), restrained
    ff_uff = AllChem.UFFGetMoleculeForceField(restrained)
    for atom in restrained.GetAtoms():
        if atom.GetAtomicNum() > 1:
            ff_uff.UFFAddPositionConstraint(atom.GetIdx(), maxDispl=0.35, forceConstant=10.0)
    ff_uff.Initialize()
    ff_uff.Minimize(maxIts=100)
    ff_uff_eval = AllChem.UFFGetMoleculeForceField(restrained)
    ff_uff_eval.Initialize()
    ff_uff_eval.Minimize(maxIts=50)
    return float(ff_uff_eval.CalcEnergy()), restrained


def matched_free_min_energy(mol_h: Chem.Mol, ff_name: str, seed: int = 20261207) -> float:
    mol_free = Chem.Mol(mol_h)
    Chem.AssignStereochemistryFrom3D(mol_free)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mol_free, numConfs=25, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_free, numConfs=25, params=params))
    if not cids:
        ff = AllChem.MMFFGetMoleculeForceField(
            mol_free, AllChem.MMFFGetMoleculeProperties(mol_free, mmffVariant="MMFF94s")
        )
        if ff is not None:
            ff.Initialize()
            ff.Minimize(maxIts=300)
            return float(ff.CalcEnergy())
        return 0.0
    if ff_name == "MMFF94s" and AllChem.MMFFHasAllMoleculeParams(mol_free):
        res = AllChem.MMFFOptimizeMoleculeConfs(
            mol_free, maxIters=500, numThreads=0, mmffVariant="MMFF94s"
        )
    else:
        res = AllChem.UFFOptimizeMoleculeConfs(mol_free, maxIters=500, numThreads=0)
    return float(min(e for _, e in res))


def symmetry_aware_heavy_rmsd(probe_mol: Chem.Mol, crystal_pdb_path: Path) -> float:
    ref = Chem.MolFromPDBFile(str(crystal_pdb_path), removeHs=True, sanitize=False)
    if ref is None:
        raise RuntimeError(f"Failed to parse crystal ligand PDB {crystal_pdb_path}")
    probe_no_h = Chem.RemoveHs(probe_mol, sanitize=False)

    ref_coords = ref.GetConformer().GetPositions()
    probe_coords = probe_no_h.GetConformer().GetPositions()

    mol_copy = Chem.Mol(probe_no_h)
    try:
        Chem.SanitizeMol(mol_copy)
        if ref_coords.shape[0] == probe_coords.shape[0]:
            template_with_bo = AllChem.AssignBondOrdersFromTemplate(mol_copy, ref)
            return float(rdMolAlign.CalcRMS(mol_copy, template_with_bo))
        mcs = rdFMCS.FindMCS([mol_copy, ref], ringMatchesRingOnly=True, timeout=5)
        if mcs.numAtoms >= 10:
            q = Chem.MolFromSmarts(mcs.smartsString)
            m_probe = mol_copy.GetSubstructMatch(q)
            m_ref = ref.GetSubstructMatch(q)
            if m_probe and m_ref and len(m_probe) == len(m_ref):
                sq = [
                    float(((probe_coords[ip] - ref_coords[ir]) ** 2).sum())
                    for ip, ir in zip(m_probe, m_ref)
                ]
                return float((sum(sq) / len(sq)) ** 0.5)
    except Exception:
        pass

    dists = []
    for r in ref_coords:
        d2 = ((probe_coords - r) ** 2).sum(axis=1)
        dists.append(float(d2.min()))
    return float((sum(dists) / len(dists)) ** 0.5)


def load_pdbqt_poses_via_subprocess(
    pose_pdbqt: Path, tmp_sdf: Path, mk_export_bin: str
) -> list:
    subprocess.run(
        [mk_export_bin, str(pose_pdbqt), "-s", str(tmp_sdf)],
        check=True,
        capture_output=True,
        text=True,
    )
    mols = [m for m in Chem.SDMolSupplier(str(tmp_sdf), removeHs=False) if m is not None]
    if not mols:
        raise RuntimeError(f"Meeko mk_export.py reconstruction produced no poses for {pose_pdbqt}")
    return mols


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", default=".scratch/phase5/docking")
    parser.add_argument("--bundles-dir", default=".scratch/phase5/docking/bundles")
    parser.add_argument("--poses-pdb-dir", default=".scratch/phase5/docking/poses_pdb")
    parser.add_argument("--output-json", default=".scratch/phase5/docking/strain_results.json")
    parser.add_argument(
        "--mk-export-bin",
        default=".scratch/phase5/pixi-env/.pixi/envs/default/bin/mk_export.py",
    )
    args = parser.parse_args()

    work_dir = Path(args.work_dir)
    prep = json.loads((work_dir / "prep_summary.json").read_text(encoding="utf-8"))
    poses_pdb_dir = Path(args.poses_pdb_dir)
    poses_pdb_dir.mkdir(parents=True, exist_ok=True)
    export_sdf_dir = work_dir / "exported_sdf"
    export_sdf_dir.mkdir(parents=True, exist_ok=True)

    strain_rows = []
    matched_free_cache = {}
    bundle_files = sorted(Path(args.bundles_dir).glob("*.json"))
    for bfile in bundle_files:
        bundle = json.loads(bfile.read_text(encoding="utf-8"))
        rec_key = bundle["receptor_key"] if "receptor_key" in bundle else bfile.stem.replace("_bundle", "")
        for task in bundle["results"]:
            lig_id = task["ligand_id"]
            pose_pdbqt = Path(task["pose_pdbqt_path"])
            lig_info = prep["ligands"][lig_id]
            ff_name = lig_info["force_field"]

            tmp_sdf = export_sdf_dir / f"{rec_key}__{lig_id}.sdf"
            pose_mols = load_pdbqt_poses_via_subprocess(pose_pdbqt, tmp_sdf, args.mk_export_bin)

            modes = task["modes"]
            for idx, m in enumerate(modes):
                if idx >= len(pose_mols):
                    break
                pose_mol_h = Chem.AddHs(pose_mols[idx], addCoords=True)
                if lig_id not in matched_free_cache:
                    matched_free_cache[lig_id] = matched_free_min_energy(pose_mol_h, ff_name)
                e_free_min = matched_free_cache[lig_id]
                e_bound, relaxed_mol = compute_two_stage_bound_energy(pose_mol_h, ff_name)
                delta_strain = max(0.0, e_bound - e_free_min)

                pose_pdb_name = f"{rec_key}__{lig_id}__mode{m['mode']}.pdb"
                pose_pdb_path = poses_pdb_dir / pose_pdb_name
                Chem.MolToPDBFile(Chem.RemoveHs(relaxed_mol), str(pose_pdb_path))

                rmsd_crystal = None
                if (rec_key, lig_id) in CRYSTAL_LIGAND_PDBS:
                    rmsd_crystal = round(
                        symmetry_aware_heavy_rmsd(
                            pose_mol_h, Path(CRYSTAL_LIGAND_PDBS[(rec_key, lig_id)])
                        ),
                        4,
                    )

                strain_rows.append({
                    "receptor_key": rec_key,
                    "ligand_id": lig_id,
                    "mode": int(m["mode"]),
                    "vina_affinity_kcal_mol": float(m["affinity_kcal_mol"]),
                    "e_free_min_kcal_mol": round(e_free_min, 4),
                    "e_bound_relaxed_kcal_mol": round(e_bound, 4),
                    "delta_e_strain_kcal_mol": round(delta_strain, 4),
                    "pose_pdb_relpath": str(pose_pdb_path),
                    "heavy_atom_rmsd_vs_crystal": rmsd_crystal,
                })

    Path(args.output_json).write_text(json.dumps(strain_rows, indent=2) + "\n", encoding="utf-8")
    print(f"PHASE5B_STRAIN_OK poses={len(strain_rows)}")


if __name__ == "__main__":
    main()

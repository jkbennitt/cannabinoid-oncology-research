#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "numpy==2.4.6",
#     "openff-toolkit==0.18.0",
#     "openmm==8.6.1",
#     "openmmforcefields==0.16.0",
#     "pdbfixer==1.12",
#     "rdkit==2026.3.5",
# ]
# ///

import argparse
import json
from pathlib import Path

import numpy as np
import openmm
from openmm import app, unit
from openmmforcefields.generators import SMIRNOFFTemplateGenerator
from openff.toolkit import Molecule as OffMolecule
import pdbfixer
from rdkit import Chem
from rdkit.Chem import AllChem


def kabsch_align(mobile: np.ndarray, target: np.ndarray):
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    h = (mobile - mc).T @ (target - tc)
    u, _, vt = np.linalg.svd(h)
    d = np.linalg.det(vt.T @ u.T)
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return r, mc, tc


def split_complex_pdb(complex_pdb: Path, rec_out: Path, lig_sdf_out: Path, smiles: str):
    prot_lines = []
    lig_lines = []
    for line in complex_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  "):
            prot_lines.append(line)
        elif line.startswith("HETATM"):
            lig_lines.append(line)
    if not prot_lines or not lig_lines:
        raise RuntimeError(f"Complex {complex_pdb} missing ATOM or HETATM records")
    rec_out.write_text("\n".join(prot_lines) + "\nEND\n", encoding="utf-8")

    lig_pdb_block = "\n".join(lig_lines) + "\nEND\n"
    raw_lig = Chem.MolFromPDBBlock(lig_pdb_block, removeHs=False, sanitize=False)
    if raw_lig is None:
        raise RuntimeError(f"RDKit failed to read ligand block from {complex_pdb}")
    tmpl = Chem.MolFromSmiles(smiles)
    if tmpl is None:
        raise RuntimeError(f"Invalid SMILES {smiles}")
    raw_no_h = Chem.RemoveHs(raw_lig, sanitize=False)
    try:
        lig_bo = AllChem.AssignBondOrdersFromTemplate(tmpl, raw_no_h)
    except Exception:
        tmpl_h = Chem.AddHs(tmpl, addCoords=True)
        AllChem.EmbedMolecule(tmpl_h, randomSeed=20261207)
        lig_bo = Chem.RemoveHs(tmpl_h)
        if lig_bo.GetNumAtoms() == raw_no_h.GetNumAtoms():
            conf = raw_no_h.GetConformer()
            new_conf = Chem.Conformer(lig_bo.GetNumAtoms())
            for i in range(lig_bo.GetNumAtoms()):
                new_conf.SetAtomPosition(i, conf.GetAtomPosition(i))
            lig_bo.RemoveAllConformers()
            lig_bo.AddConformer(new_conf, assignId=True)
    lig_h = Chem.AddHs(lig_bo, addCoords=True)
    w = Chem.SDWriter(str(lig_sdf_out))
    w.write(lig_h)
    w.close()
    return lig_h


def run_complex_md(
    complex_id: str,
    receptor_symbol: str,
    receptor_source: str,
    ligand_id: str,
    ligand_name: str,
    role: str,
    complex_pdb: Path,
    ligand_smiles: str,
    work_dir: Path,
    medoid_out_pdb: Path,
    eq_ps: float,
    prod_ps: float,
    seed: int,
    preferred_platform: str,
) -> dict:
    job_dir = work_dir / complex_id
    job_dir.mkdir(parents=True, exist_ok=True)
    rec_raw = job_dir / "receptor_raw.pdb"
    lig_sdf = job_dir / "ligand.sdf"
    split_complex_pdb(complex_pdb, rec_raw, lig_sdf, ligand_smiles)

    fixer = pdbfixer.PDBFixer(filename=str(rec_raw))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    fixer.addMissingHydrogens(7.4)
    rec_mod = app.Modeller(fixer.topology, fixer.positions)

    off_mol = OffMolecule.from_file(str(lig_sdf))
    charge_method = "AM1-BCC"
    try:
        off_mol.assign_partial_charges(partial_charge_method="am1bcc")
    except Exception:
        charge_method = "RDKit-MMFF94"
        off_mol.assign_partial_charges(partial_charge_method="mmff94")

    smirnoff = SMIRNOFFTemplateGenerator(molecules=[off_mol], forcefield="openff-2.2.0.offxml")
    ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
    ff.registerTemplateGenerator(smirnoff.generator)

    lig_pdb_tmp = job_dir / "ligand_h.pdb"
    off_mol.to_file(str(lig_pdb_tmp), file_format="PDB")
    lig_pdb = app.PDBFile(str(lig_pdb_tmp))

    modeller = app.Modeller(rec_mod.topology, rec_mod.positions)
    modeller.add(lig_pdb.topology, lig_pdb.positions)

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=3.0 * unit.amu,
    )

    pos_nm = np.array([[p.x, p.y, p.z] for p in modeller.positions.value_in_unit(unit.nanometer)])
    lig_heavy_idx = []
    prot_ca_idx = []
    prot_heavy_idx = []
    prot_atom_meta = {}
    for atom in modeller.topology.atoms():
        if atom.residue.chain.index == len(list(modeller.topology.chains())) - 1:
            if atom.element is not None and atom.element.symbol != "H":
                lig_heavy_idx.append(atom.index)
        else:
            if atom.element is not None and atom.element.symbol != "H":
                prot_heavy_idx.append(atom.index)
                prot_atom_meta[atom.index] = f"{atom.residue.name}{atom.residue.id}"
                if atom.name == "CA":
                    prot_ca_idx.append(atom.index)

    lig_pts0 = pos_nm[lig_heavy_idx]
    pocket_ca_idx = []
    restraint = openmm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", 418.4)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for idx in prot_ca_idx:
        d_min = float(np.min(np.linalg.norm(lig_pts0 - pos_nm[idx], axis=1)))
        if d_min <= 0.8:
            pocket_ca_idx.append(idx)
        else:
            restraint.addParticle(idx, pos_nm[idx].tolist())
    system.addForce(restraint)

    if len(pocket_ca_idx) < 5:
        pocket_ca_idx = prot_ca_idx[: min(30, len(prot_ca_idx))]

    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.004 * unit.picoseconds
    )
    integrator.setRandomNumberSeed(seed)

    platform_name = preferred_platform
    try:
        platform = openmm.Platform.getPlatformByName(platform_name)
    except Exception:
        platform_name = "CPU"
        platform = openmm.Platform.getPlatformByName("CPU")

    sim = app.Simulation(modeller.topology, system, integrator, platform)
    sim.context.setPositions(modeller.positions)

    initial_e = float(
        sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    )
    sim.minimizeEnergy(maxIterations=300)
    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, seed)

    eq_steps = max(250, int(round(eq_ps * 250)))
    sim.step(eq_steps)

    n_frames = max(20, int(round(prod_ps / 5.0)))
    steps_per_frame = max(125, int(round((prod_ps * 250) / n_frames)))

    ref_state = sim.context.getState(getPositions=True)
    ref_pos_ang = np.array(
        [[p.x, p.y, p.z] for p in ref_state.getPositions().value_in_unit(unit.angstrom)]
    )
    ref_pocket_ca = ref_pos_ang[pocket_ca_idx]
    ref_lig = ref_pos_ang[lig_heavy_idx]
    ref_prot_heavy = ref_pos_ang[prot_heavy_idx]

    init_contacts = set()
    for p_idx in prot_heavy_idx:
        d = float(np.min(np.linalg.norm(ref_lig - ref_pos_ang[p_idx], axis=1)))
        if d <= 4.2:
            init_contacts.add(prot_atom_meta[p_idx])

    lig_rmsds = []
    ca_rmsds = []
    contact_fractions = []
    contact_counts = {}
    frames_pos = []
    aligned_lig_frames = []
    final_e = initial_e

    for frame_idx in range(n_frames):
        sim.step(steps_per_frame)
        if (frame_idx + 1) % 5 == 0:
            print(f"OPENMM_PROGRESS {complex_id} frame={frame_idx + 1}/{n_frames}", flush=True)
        st = sim.context.getState(getPositions=True, getEnergy=True)
        final_e = float(st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
        pos_ang = np.array(
            [[p.x, p.y, p.z] for p in st.getPositions().value_in_unit(unit.angstrom)]
        )
        frames_pos.append(st.getPositions())

        r, mc, tc = kabsch_align(pos_ang[pocket_ca_idx], ref_pocket_ca)
        aligned_ca = (pos_ang[pocket_ca_idx] - mc) @ r.T + tc
        ca_rmsd = float(np.sqrt(np.mean(np.sum((aligned_ca - ref_pocket_ca) ** 2, axis=1))))
        ca_rmsds.append(ca_rmsd)

        aligned_lig = (pos_ang[lig_heavy_idx] - mc) @ r.T + tc
        aligned_lig_frames.append(aligned_lig)
        lig_rmsd = float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig) ** 2, axis=1))))
        lig_rmsds.append(lig_rmsd)

        cur_lig = pos_ang[lig_heavy_idx]
        cur_contacts = set()
        for p_idx in prot_heavy_idx:
            d = float(np.min(np.linalg.norm(cur_lig - pos_ang[p_idx], axis=1)))
            if d <= 4.5:
                cur_contacts.add(prot_atom_meta[p_idx])
        for c_res in cur_contacts:
            contact_counts[c_res] = contact_counts.get(c_res, 0) + 1
        if init_contacts:
            contact_fractions.append(len(init_contacts & cur_contacts) / len(init_contacts))
        else:
            contact_fractions.append(1.0 if cur_contacts else 0.0)

    arr_lig = np.array(aligned_lig_frames)
    dist_mat = np.zeros((len(arr_lig), len(arr_lig)))
    for i in range(len(arr_lig)):
        for j in range(i + 1, len(arr_lig)):
            d = float(np.sqrt(np.mean(np.sum((arr_lig[i] - arr_lig[j]) ** 2, axis=1))))
            dist_mat[i, j] = d
            dist_mat[j, i] = d
    medoid_idx = int(np.argmin(dist_mat.sum(axis=1)))

    medoid_raw_pdb = job_dir / "medoid_raw.pdb"
    list(modeller.topology.chains())[-1].id = "L"
    with open(medoid_raw_pdb, "w", encoding="utf-8") as f:
        app.PDBFile.writeFile(modeller.topology, frames_pos[medoid_idx], f, keepIds=True)

    clean_lines = []
    hetatm_count = 0
    for line in medoid_raw_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            elem = line[76:78].strip().upper()
            if elem == "H":
                continue
            ch = line[21:22].strip()
            resname = line[17:20].strip()
            if ch == "L" or resname in {"UNL", "LIG"}:
                clean_lines.append("HETATM" + line[6:17] + "LIG L   1" + line[26:])
                hetatm_count += 1
            else:
                clean_lines.append("ATOM  " + line[6:21] + "A" + line[22:])
    if hetatm_count == 0:
        raise RuntimeError(f"Medoid PDB for {complex_id} has zero HETATM ligand atoms")
    clean_lines.append("END")
    medoid_out_pdb.parent.mkdir(parents=True, exist_ok=True)
    medoid_out_pdb.write_text("\n".join(clean_lines) + "\n", encoding="utf-8")

    persistent_res = sorted([k for k, cnt in contact_counts.items() if cnt / len(arr_lig) >= 0.5])
    return {
        "complex_id": complex_id,
        "receptor_symbol": receptor_symbol,
        "receptor_source": receptor_source,
        "ligand_id": ligand_id,
        "ligand_name": ligand_name,
        "role": role,
        "engine": f"OpenMM {openmm.__version__}",
        "force_field_protein": "amber14-all.xml",
        "force_field_ligand": "openff-2.2.0.offxml",
        "charge_method": charge_method,
        "solvent_model": "OBC2_Cutoff1.2nm",
        "platform": platform_name,
        "temperature_k": 300.0,
        "timestep_fs": 4.0,
        "equilibration_ps": float(eq_ps),
        "production_ps": float(prod_ps),
        "n_frames": int(n_frames),
        "initial_potential_energy_kj_mol": round(initial_e, 2),
        "final_potential_energy_kj_mol": round(final_e, 2),
        "ligand_rmsd_mean_angstrom": round(float(np.mean(lig_rmsds)), 3),
        "ligand_rmsd_sd_angstrom": round(float(np.std(lig_rmsds)), 3),
        "ligand_rmsd_max_angstrom": round(float(np.max(lig_rmsds)), 3),
        "ligand_rmsd_final_angstrom": round(float(lig_rmsds[-1]), 3),
        "pocket_ca_rmsd_mean_angstrom": round(float(np.mean(ca_rmsds)), 3),
        "pocket_contact_persistence": round(float(np.mean(contact_fractions)), 4),
        "persistent_contacts": persistent_res,
        "medoid_pdb_relpath": str(medoid_out_pdb),
    }


def write_openmm_popc_shard(docking_json: Path, out_manifest_path: Path, seed: int) -> None:
    doc = json.loads(docking_json.read_text(encoding="utf-8"))
    cands = sorted(
        [c for c in doc["candidates"] if c["cb2_active_strain_pass"]],
        key=lambda c: c["structural_score"],
        reverse=True,
    )[:10]
    tasks = []
    idx = 0
    for rec_sym, pdb_id in [("CNR2", "6PT0"), ("CNR1", "5XRA"), ("GPR55", "9GE2")]:
        for c in cands:
            tasks.append({
                "task_id": f"openmm_popc_{rec_sym}__{c['candidate_id']}",
                "receptor_symbol": rec_sym,
                "receptor_pdb_or_af": pdb_id,
                "ligand_id": c["candidate_id"],
                "ligand_isomeric_smiles": c["isomeric_smiles"],
                "random_seed": seed + idx,
            })
            idx += 1
    manifest = {
        "shard_id": "phase5_openmm_popc",
        "engine": "open_mm_sage",
        "license_lane": "permissive_core",
        "tasks": tasks,
    }
    out_manifest_path.parent.mkdir(parents=True, exist_ok=True)
    out_manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--docking-rankings", default="data/curated/5b_docking_rankings.json")
    parser.add_argument("--cofold-json", default="data/curated/5c_cofolding_plif.json")
    parser.add_argument("--work-dir", default=".scratch/phase5/md")
    parser.add_argument("--structures-dir", default="data/curated/phase5_structures")
    parser.add_argument("--output-json", default=".scratch/phase5/md/md_raw.json")
    parser.add_argument("--shard-manifest-out", default="data/manifests/shards/phase5_openmm_popc.json")
    parser.add_argument("--eq-ps", type=float, default=50.0)
    parser.add_argument("--prod-ps", type=float, default=500.0)
    parser.add_argument("--platform", default="OpenCL")
    parser.add_argument("--seed", type=int, default=20261207)
    parser.add_argument("--benchmark-only", action="store_true")
    args = parser.parse_args()

    s5b = json.loads(Path(args.docking_rankings).read_text(encoding="utf-8"))
    s5c = json.loads(Path(args.cofold_json).read_text(encoding="utf-8"))
    work_dir = Path(args.work_dir)
    structures_dir = Path(args.structures_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    ctrl_pdb = work_dir / "CTRL_CB2_WIN55212_2_init.pdb"
    rec_6pt0 = Path("data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb").read_text(encoding="utf-8")
    lig_6pt0 = Path("data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb").read_text(encoding="utf-8")
    ctrl_lines = [l for l in rec_6pt0.splitlines() if l.startswith("ATOM  ")] + [
        l for l in lig_6pt0.splitlines() if l.startswith("HETATM")
    ] + ["END"]
    ctrl_pdb.write_text("\n".join(ctrl_lines) + "\n", encoding="utf-8")

    jobs = [
        (
            "MD_CTRL_CB2_WIN55212_2",
            "CNR2",
            "6PT0",
            "CTRL_6PT0_WI5",
            "WIN 55,212-2",
            "positive_control",
            ctrl_pdb,
            "Cc1c(C(=O)c2cccc3ccccc23)c2cccc3c2n1[C@H](CO3)CN1CCOCC1",
        )
    ]

    if not args.benchmark_only:
        cands = [c for c in s5b["candidates"] if c["cb2_active_strain_pass"]]
        gbm1 = min([c for c in cands if c.get("gbm_structural_rank") is not None], key=lambda c: c["gbm_structural_rank"])
        brca1 = min([c for c in cands if c.get("brca_structural_rank") is not None], key=lambda c: c["brca_structural_rank"])
        paad1 = min([c for c in cands if c.get("paad_structural_rank") is not None], key=lambda c: c["paad_structural_rank"])

        selected = [("gbm_lead", gbm1), ("peripheral_brca_lead", brca1)]
        if paad1["candidate_id"] != brca1["candidate_id"]:
            selected.append(("peripheral_paad_lead", paad1))
        else:
            gbm_rest = [
                x for x in sorted(
                    [c for c in cands if c.get("gbm_structural_rank") is not None],
                    key=lambda c: c["gbm_structural_rank"],
                )
                if x["candidate_id"] not in {gbm1["candidate_id"], brca1["candidate_id"]}
            ]
            if gbm_rest:
                selected.append(("gbm_runner_up_lead", gbm_rest[0]))

        for role, c in selected:
            cid = c["candidate_id"]
            p_cb2 = structures_dir / f"docked_CNR2_active_agonist__{cid}.pdb"
            if not p_cb2.is_file():
                p_cb2 = structures_dir / f"cofold_CNR2__{cid}.pdb"
            jobs.append((f"MD_CB2_{cid}", "CNR2", "6PT0_docked", cid, cid, role, p_cb2, c["isomeric_smiles"]))

        p_cb1 = structures_dir / f"docked_CNR1_active_agonist__{gbm1['candidate_id']}.pdb"
        if not p_cb1.is_file():
            p_cb1 = structures_dir / f"cofold_CNR1__{gbm1['candidate_id']}.pdb"
        jobs.append((
            f"MD_CB1_{gbm1['candidate_id']}",
            "CNR1",
            "5XRA_docked",
            gbm1["candidate_id"],
            gbm1["candidate_id"],
            "cb1_offtarget_comparison",
            p_cb1,
            gbm1["isomeric_smiles"],
        ))

        gpr55_cf = [e for e in s5c["complexes"] if e["receptor_symbol"] == "GPR55" and e["role"] != "structural_positive_control"]
        if gpr55_cf:
            top_g = max(gpr55_cf, key=lambda e: e["iptm"])
            smi_g = next(x["isomeric_smiles"] for x in s5b["candidates"] if x["candidate_id"] == top_g["ligand_id"])
            jobs.append((
                f"MD_GPR55_{top_g['ligand_id']}",
                "GPR55",
                "Boltz2_cofold",
                top_g["ligand_id"],
                top_g["ligand_name"],
                "gpr55_cofold_stability",
                Path(top_g["cofolded_pdb_relpath"]),
                smi_g,
            ))

    results = []
    for idx, (cid, rec_sym, rec_src, lig_id, lig_name, role, cpdb, smi) in enumerate(jobs):
        medoid_path = structures_dir / f"md_medoid_{cid}.pdb"
        res = run_complex_md(
            cid,
            rec_sym,
            rec_src,
            lig_id,
            lig_name,
            role,
            cpdb,
            smi,
            work_dir,
            medoid_path,
            args.eq_ps,
            args.prod_ps,
            args.seed + idx,
            args.platform,
        )
        results.append(res)
        print(
            f"OPENMM_MD_DONE {cid} rmsd={res['ligand_rmsd_mean_angstrom']} persistence={res['pocket_contact_persistence']} charge={res['charge_method']}"
        )

    Path(args.output_json).write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    write_openmm_popc_shard(Path(args.docking_rankings), Path(args.shard_manifest_out), args.seed)
    print(f"PHASE5D_MD_OK trajectories={len(results)}")


if __name__ == "__main__":
    main()

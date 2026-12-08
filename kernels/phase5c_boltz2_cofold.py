#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10, <3.13"
# dependencies = [
#     "gemmi==0.7.5",
#     "numpy==2.4.6",
#     "rdkit==2026.3.5",
# ]
# ///

import argparse
import hashlib
import importlib.metadata as md
import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
from rdkit import Chem


RECEPTOR_REF_PDB = {
    "CNR2": "data/curated/phase5_structures/6PT0_CNR2_active_agonist_receptor.pdb",
    "CNR1": "data/curated/phase5_structures/5XRA_CNR1_active_agonist_receptor.pdb",
    "GPR55": "data/curated/phase5_structures/9GE2_GPR55_active_agonist_receptor.pdb",
}

RECEPTOR_DOCKING_KEY = {
    "CNR2": "CNR2_active_agonist",
    "CNR1": "CNR1_active_agonist",
    "GPR55": "GPR55_active_agonist",
}


def kabsch_transform(mobile: np.ndarray, target: np.ndarray):
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    h = (mobile - mc).T @ (target - tc)
    u, _, vt = np.linalg.svd(h)
    d = np.linalg.det(vt.T @ u.T)
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    aligned = (mobile - mc) @ r.T + tc
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return rmsd, r, mc, tc


def parse_pdb_ca_and_lig(pdb_path: Path):
    ca_map = {}
    prot_lines = []
    lig_coords = []
    lig_lines = []
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  "):
            chain = line[21:22].strip()
            resseq = int(line[22:26])
            aname = line[12:16].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            if chain == "A":
                prot_lines.append((line, np.array([x, y, z])))
                if aname == "CA":
                    ca_map[resseq] = np.array([x, y, z])
            else:
                lig_lines.append((line, np.array([x, y, z])))
                elem = line[76:78].strip().upper()
                if elem != "H":
                    lig_coords.append(np.array([x, y, z]))
        elif line.startswith("HETATM"):
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            lig_lines.append((line, np.array([x, y, z])))
            elem = line[76:78].strip().upper()
            if elem != "H":
                lig_coords.append(np.array([x, y, z]))
    return ca_map, prot_lines, lig_lines, np.array(lig_coords) if lig_coords else np.zeros((0, 3))


def transform_pdb_to_ref(cofold_pdb: Path, ref_pdb: Path, out_pdb: Path, vina_lig_pdb: Path | None):
    cf_ca, prot_lines, lig_lines, _ = parse_pdb_ca_and_lig(cofold_pdb)
    ref_ca, _, _, _ = parse_pdb_ca_and_lig(ref_pdb)
    common = sorted(set(cf_ca.keys()) & set(ref_ca.keys()))
    if len(common) < 30:
        raise RuntimeError(f"Insufficient shared CA residues ({len(common)}) between {cofold_pdb} and {ref_pdb}")
    mob = np.array([cf_ca[k] for k in common])
    tgt = np.array([ref_ca[k] for k in common])
    ca_rmsd, r, mc, tc = kabsch_transform(mob, tgt)

    out_lines = []
    for raw_line, xyz in prot_lines:
        new_xyz = (xyz - mc) @ r.T + tc
        out_lines.append(
            f"{raw_line[:30]}{new_xyz[0]:8.3f}{new_xyz[1]:8.3f}{new_xyz[2]:8.3f}{raw_line[54:]}"
        )
    aligned_lig_heavy = []
    for raw_line, xyz in lig_lines:
        new_xyz = (xyz - mc) @ r.T + tc
        elem = raw_line[76:78].strip().upper()
        if elem != "H":
            aligned_lig_heavy.append(new_xyz)
        fixed = "HETATM" + raw_line[6:17] + "LIG L   1    " + f"{new_xyz[0]:8.3f}{new_xyz[1]:8.3f}{new_xyz[2]:8.3f}{raw_line[54:]}"
        out_lines.append(fixed)
    out_lines.append("END")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    out_pdb.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    vina_rmsd = None
    if vina_lig_pdb is not None and vina_lig_pdb.is_file() and aligned_lig_heavy:
        _, _, _, vina_coords = parse_pdb_ca_and_lig(vina_lig_pdb)
        if len(vina_coords) > 0:
            cf_arr = np.array(aligned_lig_heavy)
            if len(cf_arr) == len(vina_coords):
                dists = [float(np.min(np.sum((vina_coords - p) ** 2, axis=1))) for p in cf_arr]
                vina_rmsd = round(float(np.sqrt(np.mean(dists))), 3)
            else:
                dists = [float(np.min(np.sum((vina_coords - p) ** 2, axis=1))) for p in cf_arr]
                vina_rmsd = round(float(np.sqrt(np.mean(dists))), 3)

    return round(ca_rmsd, 3), vina_rmsd


def select_cofold_panel(docking_json: Path) -> list:
    doc = json.loads(docking_json.read_text(encoding="utf-8"))
    cands = [c for c in doc["candidates"] if c["cb2_active_strain_pass"]]

    def top_distinct(ctx_field: str, limit: int, exclude_ids: set):
        elig = [c for c in cands if c.get(ctx_field) is not None and c["candidate_id"] not in exclude_ids]
        elig.sort(key=lambda c: c[ctx_field])
        picked = []
        seen_parents = set()
        for c in elig:
            if c["parent_id"] in seen_parents:
                continue
            seen_parents.add(c["parent_id"])
            picked.append(c)
            if len(picked) >= limit:
                break
        return picked

    used = set()
    panel = []

    for c in top_distinct("gbm_structural_rank", 2, used):
        used.add(c["candidate_id"])
        panel.append(("gbm_lead", c))
    for c in top_distinct("brca_structural_rank", 1, used):
        used.add(c["candidate_id"])
        panel.append(("brca_lead", c))
    for c in top_distinct("paad_structural_rank", 1, used):
        used.add(c["candidate_id"])
        panel.append(("paad_lead", c))

    if len(panel) < 4:
        for c in top_distinct("brca_structural_rank", 2, used):
            used.add(c["candidate_id"])
            panel.append(("peripheral_lead", c))
            if len(panel) >= 4:
                break

    return panel


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def verify_boltz_cache_weights(
    boltz_cache: Path, tool_pins_path: Path, require_present: bool = True
) -> None:
    if not tool_pins_path.is_file():
        raise FileNotFoundError(f"Tool pins config missing: {tool_pins_path}")
    pins = json.loads(tool_pins_path.read_text(encoding="utf-8"))
    expected = pins.get("boltz2_weight_sha256", {})
    if not expected:
        raise RuntimeError(f"Missing boltz2_weight_sha256 in {tool_pins_path}")
    for fname, exp_sha in expected.items():
        fpath = boltz_cache / fname
        if not fpath.is_file():
            if require_present:
                raise FileNotFoundError(f"Boltz-2 required cached artifact missing: {fpath}")
            continue
        actual = sha256_file(fpath)
        if actual != exp_sha:
            raise RuntimeError(
                f"Boltz-2 cached artifact {fname} SHA-256 mismatch: {actual} != {exp_sha}"
            )


def verify_msa_dir_pins(
    msa_dir: Path, tool_pins_path: Path, receptor_symbols: set[str]
) -> None:
    if not tool_pins_path.is_file():
        raise FileNotFoundError(f"Tool pins config missing: {tool_pins_path}")
    pins = json.loads(tool_pins_path.read_text(encoding="utf-8"))
    expected = pins.get("boltz2_msa_reference_sha256", {})
    if not expected:
        raise RuntimeError(f"Missing boltz2_msa_reference_sha256 in {tool_pins_path}")
    for rec_sym in sorted(receptor_symbols):
        if rec_sym not in expected:
            raise RuntimeError(f"Missing MSA reference hash for {rec_sym} in {tool_pins_path}")
        local_msa = msa_dir / f"{rec_sym}.csv"
        if not local_msa.is_file():
            raise FileNotFoundError(f"Offline MSA file missing: {local_msa}")
        actual = sha256_file(local_msa)
        exp_sha = expected[rec_sym]
        if actual != exp_sha:
            raise RuntimeError(
                f"Offline MSA {local_msa} SHA-256 mismatch: {actual} != {exp_sha}"
            )


def run_boltz2_batch(
    batch_jobs: list,
    batch_dir: Path,
    boltz_cache: Path,
    accelerator: str,
    use_msa_server: bool,
    msa_dir: Path | None,
    recycling_steps: int,
    sampling_steps: int,
    max_msa_seqs: int,
    num_subsampled_msa: int,
    seed: int,
) -> dict:
    inputs_dir = batch_dir / "inputs"
    out_dir = batch_dir / "out"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    missing = False
    pred_paths = {}
    for cid, rec_sym, protein_seq, ligand_smiles in batch_jobs:
        yaml_path = inputs_dir / f"{cid}.yaml"
        if msa_dir is not None:
            local_msa = (msa_dir / f"{rec_sym}.csv").resolve()
            if not local_msa.is_file():
                raise FileNotFoundError(f"Offline MSA file missing: {local_msa}")
            msa_line = f"\n      msa: {local_msa}"
        elif use_msa_server:
            msa_line = ""
        else:
            msa_line = "\n      msa: empty"
        yaml_text = (
            "version: 1\n"
            "sequences:\n"
            "  - protein:\n"
            "      id: A\n"
            f"      sequence: {protein_seq}{msa_line}\n"
            "  - ligand:\n"
            "      id: B\n"
            f"      smiles: '{ligand_smiles}'\n"
        )
        yaml_path.write_text(yaml_text, encoding="utf-8")
        res_root = out_dir / "boltz_results_inputs" / "predictions" / cid
        pred_pdb = res_root / f"{cid}_model_0.pdb"
        conf_json = res_root / f"confidence_{cid}_model_0.json"
        pred_paths[cid] = (pred_pdb, conf_json)
        if not (pred_pdb.is_file() and conf_json.is_file()):
            missing = True

    if missing:
        cmd = [
            "uvx",
            "--python",
            "3.11",
            "--from",
            "boltz==2.2.1",
            "boltz",
            "predict",
            str(inputs_dir),
            "--out_dir",
            str(out_dir),
            "--cache",
            str(boltz_cache),
            "--model",
            "boltz2",
            "--output_format",
            "pdb",
            "--accelerator",
            accelerator,
            "--recycling_steps",
            str(recycling_steps),
            "--sampling_steps",
            str(sampling_steps),
            "--diffusion_samples",
            "1",
            "--max_msa_seqs",
            str(max_msa_seqs),
            "--num_subsampled_msa",
            str(num_subsampled_msa),
            "--num_workers",
            "0",
            "--seed",
            str(seed),
            "--no_kernels",
        ]
        if use_msa_server and msa_dir is None:
            cmd.append("--use_msa_server")

        env = os.environ.copy()
        env["PYTORCH_ENABLE_MPS_FALLBACK"] = "1"
        if accelerator == "cpu":
            env["OMP_NUM_THREADS"] = "8"
        subprocess.run(cmd, check=True, env=env)

    outputs = {}
    for cid, (pred_pdb, conf_json) in pred_paths.items():
        outputs[cid] = (pred_pdb, json.loads(conf_json.read_text(encoding="utf-8")))
    return outputs


def write_boltz2_all46_shard(shortlist_path: Path, out_manifest_path: Path, seed: int) -> None:
    doc = json.loads(shortlist_path.read_text(encoding="utf-8"))
    tasks = []
    targets = [("CNR2", "P34972"), ("CNR1", "P21554"), ("GPR55", "Q9Y2T6")]
    idx = 0
    for rec_sym, uniprot in targets:
        for cand in doc["shortlist"]:
            tasks.append({
                "task_id": f"boltz2_{rec_sym}__{cand['candidate_id']}",
                "receptor_symbol": rec_sym,
                "receptor_pdb_or_af": uniprot,
                "ligand_id": cand["candidate_id"],
                "ligand_isomeric_smiles": cand["isomeric_smiles"],
                "random_seed": seed + idx,
            })
            idx += 1
    manifest = {
        "shard_id": "phase5_boltz2_all46",
        "engine": "boltz2_mit",
        "license_lane": "permissive_core",
        "tasks": tasks,
    }
    out_manifest_path.parent.mkdir(parents=True, exist_ok=True)
    out_manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pocket-map", default="data/curated/5a_pocket_selectivity_map.json")
    parser.add_argument("--docking-rankings", default="data/curated/5b_docking_rankings.json")
    parser.add_argument("--shortlist", default="data/curated/4e_rust_screened_shortlist.json")
    parser.add_argument("--work-dir", default=".scratch/phase5/cofold")
    parser.add_argument("--boltz-cache", default=".scratch/phase5/boltz_cache")
    parser.add_argument("--structures-out", default="data/curated/phase5_structures")
    parser.add_argument("--output-json", default=".scratch/phase5/cofold/cofold_raw.json")
    parser.add_argument("--shard-manifest-out", default="data/manifests/shards/phase5_boltz2_all46.json")
    parser.add_argument("--accelerator", default="gpu", choices=["cpu", "gpu"])
    parser.add_argument("--use-msa-server", action="store_true")
    parser.add_argument("--msa-dir", default="data/curated/phase5_msa")
    parser.add_argument("--tool-pins", default="data/config/phase5_tool_pins.json")
    parser.add_argument("--recycling-steps", type=int, default=1)
    parser.add_argument("--sampling-steps", type=int, default=20)
    parser.add_argument("--max-msa-seqs", type=int, default=64)
    parser.add_argument("--num-subsampled-msa", type=int, default=64)
    parser.add_argument("--batch-size", type=int, default=5)
    parser.add_argument("--seed", type=int, default=20261207)
    parser.add_argument("--benchmark-only", action="store_true")
    args = parser.parse_args()

    s5a = json.loads(Path(args.pocket_map).read_text(encoding="utf-8"))
    seq_by_sym = {t["symbol"]: (t["uniprot_accession"], t["sequence"]) for t in s5a["targets"]}
    work_dir = Path(args.work_dir)
    boltz_cache = Path(args.boltz_cache)
    structures_out = Path(args.structures_out)
    work_dir.mkdir(parents=True, exist_ok=True)
    boltz_cache.mkdir(parents=True, exist_ok=True)
    structures_out.mkdir(parents=True, exist_ok=True)

    jobs = [
        (
            "CTRL_GPR55_ML184",
            "GPR55",
            "CTRL_9GE2_A1IKH",
            "ML184",
            "Cc1cccc(N2CCN(C(=O)c3cc(S(=O)(=O)N(C)C)ccc3N3CCCC3)CC2)c1C",
            "structural_positive_control",
            Path("data/curated/phase5_structures/9GE2_GPR55_active_agonist_ligand.pdb"),
        ),
        (
            "CTRL_CB2_WIN55212_2",
            "CNR2",
            "CTRL_6PT0_WI5",
            "WIN 55,212-2",
            "Cc1c(C(=O)c2cccc3ccccc23)c2cccc3c2n1[C@H](CO3)CN1CCOCC1",
            "structural_positive_control",
            Path("data/curated/phase5_structures/6PT0_CNR2_active_agonist_ligand.pdb"),
        ),
    ]

    if not args.benchmark_only:
        panel = select_cofold_panel(Path(args.docking_rankings))
        for role, cand in panel:
            for rec_sym in ["CNR2", "CNR1", "GPR55"]:
                dock_key = RECEPTOR_DOCKING_KEY[rec_sym]
                mode = cand["receptor_poses"][dock_key]["selected_mode"]
                vina_lig = Path(f".scratch/phase5/docking/poses_pdb/{dock_key}__{cand['candidate_id']}__mode{mode}.pdb")
                jobs.append((
                    f"{rec_sym}__{cand['candidate_id']}",
                    rec_sym,
                    cand["candidate_id"],
                    cand["candidate_id"],
                    cand["isomeric_smiles"],
                    role,
                    vina_lig if vina_lig.is_file() else None,
                ))
    else:
        jobs = jobs[:1]

    if args.use_msa_server:
        msa_dir = None
        msa_mode = "mmseqs2_server"
    else:
        msa_dir = Path(args.msa_dir)
        verify_msa_dir_pins(
            msa_dir, Path(args.tool_pins), {r for _, r, _, _, _, _, _ in jobs}
        )
        msa_mode = "pinned_offline_msa_csv"
    verify_boltz_cache_weights(boltz_cache, Path(args.tool_pins), require_present=False)
    batch_results = {}
    for b_idx in range(0, len(jobs), args.batch_size):
        chunk = jobs[b_idx : b_idx + args.batch_size]
        batch_inputs = [(cid, rec_sym, seq_by_sym[rec_sym][1], smi) for cid, rec_sym, _, _, smi, _, _ in chunk]
        batch_out = run_boltz2_batch(
            batch_inputs,
            work_dir / f"batch_{b_idx // args.batch_size}",
            boltz_cache,
            args.accelerator,
            args.use_msa_server,
            msa_dir,
            args.recycling_steps,
            args.sampling_steps,
            args.max_msa_seqs,
            args.num_subsampled_msa,
            args.seed + b_idx,
        )
        batch_results.update(batch_out)
    verify_boltz_cache_weights(boltz_cache, Path(args.tool_pins), require_present=True)

    raw_records = []
    for cid, rec_sym, lig_id, lig_name, smi, role, ref_lig_pdb in jobs:
        uniprot, _ = seq_by_sym[rec_sym]
        pred_pdb, conf = batch_results[cid]
        out_pdb = structures_out / f"cofold_{cid}.pdb"
        ca_rmsd, lig_rmsd = transform_pdb_to_ref(
            pred_pdb,
            Path(RECEPTOR_REF_PDB[rec_sym]),
            out_pdb,
            ref_lig_pdb,
        )
        raw_records.append({
            "complex_id": cid,
            "receptor_symbol": rec_sym,
            "uniprot_accession": uniprot,
            "ligand_id": lig_id,
            "ligand_name": lig_name,
            "role": role,
            "engine": "boltz2",
            "engine_version": "2.2.1",
            "engine_license": "MIT",
            "accelerator": args.accelerator,
            "msa_mode": msa_mode,
            "confidence_score": float(conf.get("confidence_score", 0.0)),
            "ptm": float(conf.get("ptm", 0.0)),
            "iptm": float(conf.get("iptm", 0.0)),
            "ligand_iptm": conf.get("ligand_iptm"),
            "complex_plddt": float(conf.get("complex_plddt", 0.0)),
            "receptor_ca_rmsd_vs_crystal_angstrom": ca_rmsd,
            "ligand_rmsd_vs_vina_angstrom": None if role == "structural_positive_control" else lig_rmsd,
            "ligand_rmsd_vs_crystal_angstrom": lig_rmsd if role == "structural_positive_control" else None,
            "cofolded_pdb_relpath": str(out_pdb),
        })
        print(
            f"BOLTZ2_DONE {cid} iptm={conf.get('iptm')} plddt={conf.get('complex_plddt')} ca_rmsd={ca_rmsd} lig_rmsd={lig_rmsd}"
        )

    Path(args.output_json).write_text(json.dumps(raw_records, indent=2) + "\n", encoding="utf-8")
    write_boltz2_all46_shard(Path(args.shortlist), Path(args.shard_manifest_out), args.seed)
    print(f"PHASE5C_COFOLD_OK complexes={len(raw_records)}")


if __name__ == "__main__":
    main()

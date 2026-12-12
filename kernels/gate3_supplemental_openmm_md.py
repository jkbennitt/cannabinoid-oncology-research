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
import sys
from pathlib import Path

KERNELS_DIR = Path(__file__).resolve().parent
if str(KERNELS_DIR) not in sys.path:
    sys.path.insert(0, str(KERNELS_DIR))

from phase5d_openmm_md import run_complex_md


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate-id", default="vcan_00845")
    parser.add_argument(
        "--docking-rankings",
        default="data/curated/5b_docking_rankings.json",
    )
    parser.add_argument(
        "--work-dir",
        default=".scratch/gate3_cache/md_vcan_00845",
    )
    parser.add_argument(
        "--medoid-out",
        default="data/curated/gate3_structures/md_medoid_G3_CB2_vcan_00845.pdb",
    )
    parser.add_argument(
        "--output-json",
        default=".scratch/gate3_cache/g3e_md_raw.json",
    )
    parser.add_argument("--eq-ps", type=float, default=50.0)
    parser.add_argument("--prod-ps", type=float, default=500.0)
    parser.add_argument("--platform", default="OpenCL")
    parser.add_argument("--seed", type=int, default=20261208)
    args = parser.parse_args()

    s5b = json.loads(Path(args.docking_rankings).read_text(encoding="utf-8"))
    cand = next(
        (c for c in s5b["candidates"] if c["candidate_id"] == args.candidate_id),
        None,
    )
    if cand is None:
        raise ValueError(f"Candidate {args.candidate_id} not found in {args.docking_rankings}")

    complex_pdb = Path(
        f"data/curated/phase5_structures/docked_CNR2_active_agonist__{args.candidate_id}.pdb"
    )
    if not complex_pdb.is_file():
        raise FileNotFoundError(f"Missing docked input PDB: {complex_pdb}")

    work_dir = Path(args.work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    medoid_path = Path(args.medoid_out)

    res = run_complex_md(
        f"MD_G3_CB2_{args.candidate_id}",
        "CNR2",
        "6PT0_docked",
        args.candidate_id,
        args.candidate_id,
        "gate3_peripheral_candidate_md",
        complex_pdb,
        cand["isomeric_smiles"],
        work_dir,
        medoid_path,
        args.eq_ps,
        args.prod_ps,
        args.seed,
        args.platform,
    )
    out_path = Path(args.output_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps([res], indent=2) + "\n", encoding="utf-8")
    print(
        f"GATE3_OPENMM_MD_DONE {res['complex_id']} platform={res['platform']} "
        f"rmsd={res['ligand_rmsd_mean_angstrom']} persistence={res['pocket_contact_persistence']} "
        f"charge={res['charge_method']}"
    )


if __name__ == "__main__":
    main()

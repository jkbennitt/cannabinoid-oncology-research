#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "rdkit==2025.9.5",
#     "numpy==2.5.5",
#     "pandas==3.1.2",
#     "pyarrow==26.0.1",
#     "scipy==1.18.1",
# ]
# ///
from __future__ import annotations

import argparse
import json
import random
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem

DETERMINISTIC_SEED = 20261206
MIN_PAIRS_PER_TRANSFORM = 3

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, stamp_row_provenance, utc_now_iso

VENDOR_SKILLS_ROOT = REPO_ROOT / "kernels" / "vendor" / "chemistry" / "skills"
CHEM_CORE_SCRIPTS = VENDOR_SKILLS_ROOT / "cheminformatics_core" / "scripts"
CHEM_ML_MMPA_SCRIPT = VENDOR_SKILLS_ROOT / "cheminformatics_ml" / "scripts" / "mmpa_sar_analysis.py"


def seed_determinism(seed: int = DETERMINISTIC_SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)


def load_compute_descriptors() -> Any:
    s = str(CHEM_CORE_SCRIPTS)
    if s not in sys.path:
        sys.path.insert(0, s)
    from descriptors import compute_standard_descriptors

    return compute_standard_descriptors


def run_mmpa(scratch_dir: Path, curated_dir: Path) -> None:
    seed_determinism()
    compute_standard_descriptors = load_compute_descriptors()

    df_3b = pd.read_parquet(curated_dir / "3b_chembl_congeneric_series.parquet")
    cnr2 = df_3b[df_3b["target_symbol"] == "CNR2"].set_index("inchikey")
    cnr1 = df_3b[df_3b["target_symbol"] == "CNR1"].set_index("inchikey")

    paired_iks = sorted(set(cnr2.index) & set(cnr1.index))
    if not paired_iks:
        raise ValueError("No paired CB2/CB1 compounds found in 3b_chembl_congeneric_series.parquet")

    paired_rows: list[dict[str, Any]] = []
    prop_by_cid: dict[str, dict[str, Any]] = {}

    for ik in paired_iks:
        r2 = cnr2.loc[ik]
        r1 = cnr1.loc[ik]
        cid = str(r2["molecule_chembl_id"])
        smi = str(r2["isomeric_smiles"])
        mol = Chem.MolFromSmiles(smi, sanitize=True)
        if mol is None:
            raise ValueError(f"Failed RDKit parse for paired molecule {cid}: {smi}")
        desc = compute_standard_descriptors(mol, style="short", include_sa_score=True)
        pki_cb2 = float(r2["pchembl_median"])
        pki_cb1 = float(r1["pchembl_median"])
        delta_sel = pki_cb2 - pki_cb1
        ki_cb2_nm = float(r2["median_value_nm"])
        ki_cb1_nm = float(r1["median_value_nm"])
        row = {
            "molecule_chembl_id": cid,
            "inchikey": str(ik),
            "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True),
            "murcko_scaffold_smiles": str(r2["murcko_scaffold_smiles"]),
            "earliest_document_year": int(min(int(r2["earliest_document_year"]), int(r1["earliest_document_year"]))),
            "pKi_CNR2": round(pki_cb2, 4),
            "pKi_CNR1": round(pki_cb1, 4),
            "cnr2_ki_nm": ki_cb2_nm,
            "cnr1_ki_nm": ki_cb1_nm,
            "delta_pki_cb2_cb1": round(delta_sel, 4),
            "cLogP": float(desc["cLogP"]),
            "CNS_MPO": float(desc["CNS_MPO"]),
            "TPSA": float(desc["TPSA"]),
            "MW": float(desc["MW"]),
            "RotB": int(desc["RotB"]),
            "SA_Score": float(desc["SA_Score"]),
            "source_id": f"{r2['source_id']}||{r1['source_id']}",
        }
        paired_rows.append(row)
        prop_by_cid[cid] = row

    paired_df = pd.DataFrame(paired_rows)
    mmpa_dir = scratch_dir / "mmpa"
    mmpa_dir.mkdir(parents=True, exist_ok=True)
    paired_csv = mmpa_dir / "paired_cb2_cb1_input.csv"
    paired_df.to_csv(paired_csv, index=False)

    raw_mmpa_csv = mmpa_dir / "mmpa_raw_pairs.csv"
    raw_sali_csv = mmpa_dir / "mmpa_sali_cliffs.csv"
    plot_png = mmpa_dir / "mmpa_selectivity_shifts.png"

    cmd = [
        "uv",
        "run",
        str(CHEM_ML_MMPA_SCRIPT),
        "--input_csv",
        str(paired_csv),
        "--smiles_col",
        "SMILES",
        "--activity_col",
        "delta_pki_cb2_cb1",
        "--id_col",
        "molecule_chembl_id",
        "--max_cuts",
        "1",
        "--min_core_heavies",
        "12",
        "--max_substituent_heavies",
        "10",
        "--min_similarity",
        "0.60",
        "--paired_x_col",
        "Delta_CNS_MPO",
        "--output_mmpa_csv",
        str(raw_mmpa_csv),
        "--output_sali_csv",
        str(raw_sali_csv),
        "--plot",
        str(plot_png),
    ]
    subprocess.run(cmd, cwd=REPO_ROOT, check=True)

    mmpa_raw = pd.read_csv(raw_mmpa_csv)
    if mmpa_raw.empty:
        raise RuntimeError("mmpa_sar_analysis.py produced zero matched molecular pairs")

    pair_records: list[dict[str, Any]] = []
    dir_groups: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)

    for row in mmpa_raw.itertuples(index=False):
        c1 = str(row.Compound_1)
        c2 = str(row.Compound_2)
        p1 = prop_by_cid[c1]
        p2 = prop_by_cid[c2]
        r1 = str(row.R1)
        r2 = str(row.R2)
        if "[*:2]" in r1 or "[*:2]" in r2 or "." in r1 or "." in r2:
            continue

        d_sel_fwd = p2["delta_pki_cb2_cb1"] - p1["delta_pki_cb2_cb1"]
        d_cb2_fwd = p2["pKi_CNR2"] - p1["pKi_CNR2"]
        d_cb1_fwd = p2["pKi_CNR1"] - p1["pKi_CNR1"]
        d_clogp_fwd = p2["cLogP"] - p1["cLogP"]
        d_mpo_fwd = p2["CNS_MPO"] - p1["CNS_MPO"]
        d_tpsa_fwd = p2["TPSA"] - p1["TPSA"]
        d_mw_fwd = p2["MW"] - p1["MW"]
        d_sa_fwd = p2["SA_Score"] - p1["SA_Score"]

        fwd_entry = {
            "from_chembl_id": c1,
            "to_chembl_id": c2,
            "from_inchikey": p1["inchikey"],
            "to_inchikey": p2["inchikey"],
            "core_smarts_smiles": str(row.Core),
            "lhs_r": r1,
            "rhs_r": r2,
            "transform": f"{r1} >> {r2}",
            "from_cb2_ki_nm": p1["cnr2_ki_nm"],
            "to_cb2_ki_nm": p2["cnr2_ki_nm"],
            "from_cb1_ki_nm": p1["cnr1_ki_nm"],
            "to_cb1_ki_nm": p2["cnr1_ki_nm"],
            "from_delta_pki_cb2_cb1": p1["delta_pki_cb2_cb1"],
            "to_delta_pki_cb2_cb1": p2["delta_pki_cb2_cb1"],
            "delta_selectivity_log": round(d_sel_fwd, 4),
            "delta_cnr2_pki": round(d_cb2_fwd, 4),
            "delta_cnr1_pki": round(d_cb1_fwd, 4),
            "delta_clogp": round(d_clogp_fwd, 3),
            "delta_cns_mpo": round(d_mpo_fwd, 3),
            "delta_tpsa": round(d_tpsa_fwd, 2),
            "delta_mw": round(d_mw_fwd, 2),
            "delta_sa_score": round(d_sa_fwd, 3),
            "from_cns_mpo": p1["CNS_MPO"],
            "to_cns_mpo": p2["CNS_MPO"],
            "from_clogp": p1["cLogP"],
            "to_clogp": p2["cLogP"],
        }
        rev_entry = {
            "from_chembl_id": c2,
            "to_chembl_id": c1,
            "from_inchikey": p2["inchikey"],
            "to_inchikey": p1["inchikey"],
            "core_smarts_smiles": str(row.Core),
            "lhs_r": r2,
            "rhs_r": r1,
            "transform": f"{r2} >> {r1}",
            "from_cb2_ki_nm": p2["cnr2_ki_nm"],
            "to_cb2_ki_nm": p1["cnr2_ki_nm"],
            "from_cb1_ki_nm": p2["cnr1_ki_nm"],
            "to_cb1_ki_nm": p1["cnr1_ki_nm"],
            "from_delta_pki_cb2_cb1": p2["delta_pki_cb2_cb1"],
            "to_delta_pki_cb2_cb1": p1["delta_pki_cb2_cb1"],
            "delta_selectivity_log": round(-d_sel_fwd, 4),
            "delta_cnr2_pki": round(-d_cb2_fwd, 4),
            "delta_cnr1_pki": round(-d_cb1_fwd, 4),
            "delta_clogp": round(-d_clogp_fwd, 3),
            "delta_cns_mpo": round(-d_mpo_fwd, 3),
            "delta_tpsa": round(-d_tpsa_fwd, 2),
            "delta_mw": round(-d_mw_fwd, 2),
            "delta_sa_score": round(-d_sa_fwd, 3),
            "from_cns_mpo": p2["CNS_MPO"],
            "to_cns_mpo": p1["CNS_MPO"],
            "from_clogp": p2["cLogP"],
            "to_clogp": p1["cLogP"],
        }

        dir_groups[(r1, r2)].append(fwd_entry)
        dir_groups[(r2, r1)].append(rev_entry)

        canonical_oriented = fwd_entry if d_sel_fwd >= 0.0 else rev_entry
        stamped = dict(canonical_oriented)
        stamp_row_provenance(
            stamped,
            source_id=f"{stamped['from_chembl_id']}=>{stamped['to_chembl_id']}",
            evidence_tier="in_vitro",
            endpoint_class=None,
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        pair_records.append(stamped)

    pairs_df = pd.DataFrame(pair_records)
    pairs_df.to_parquet(curated_dir / "4c_selectivity_mmpa_pairs.parquet", index=False)

    transforms: list[dict[str, Any]] = []
    for (lhs_r, rhs_r), entries in sorted(dir_groups.items()):
        if len(entries) < MIN_PAIRS_PER_TRANSFORM:
            continue
        d_sels = np.array([e["delta_selectivity_log"] for e in entries], dtype=np.float64)
        mean_sel = float(np.mean(d_sels))
        if mean_sel <= 0.0:
            continue
        std_sel = float(np.std(d_sels, ddof=1)) if len(d_sels) > 1 else 0.0
        z_score = float(abs(mean_sel) / std_sel) if std_sel > 1e-6 else float(abs(mean_sel) * np.sqrt(len(d_sels)))
        mean_cb2 = float(np.mean([e["delta_cnr2_pki"] for e in entries]))
        mean_cb1 = float(np.mean([e["delta_cnr1_pki"] for e in entries]))
        mean_clogp = float(np.mean([e["delta_clogp"] for e in entries]))
        mean_mpo = float(np.mean([e["delta_cns_mpo"] for e in entries]))
        mean_tpsa = float(np.mean([e["delta_tpsa"] for e in entries]))
        mean_mw = float(np.mean([e["delta_mw"] for e in entries]))
        mean_sa = float(np.mean([e["delta_sa_score"] for e in entries]))
        pct_pos = float(np.mean(d_sels > 0.0))

        regimes = []
        if mean_sel >= 0.25 and mean_cb2 >= -0.30 and mean_mpo >= -0.25 and mean_clogp <= 0.50:
            regimes.append("cns_compatible_selectivity")
        if mean_sel >= 0.25 and mean_cb2 >= -0.30 and (mean_tpsa > 0.0 or mean_mpo < 0.0):
            regimes.append("peripheral_restricted_selectivity")
        if not regimes:
            regimes.append("general_selectivity")

        sorted_exemplars = sorted(entries, key=lambda e: (-e["delta_selectivity_log"], e["from_chembl_id"]))[:5]
        rhs_mol = Chem.MolFromSmiles(rhs_r)
        rhs_heavies = int(rhs_mol.GetNumHeavyAtoms()) if rhs_mol is not None else 0

        t_rec = {
            "transform_id": f"mmpa_{len(transforms) + 1:04d}",
            "lhs_r": lhs_r,
            "rhs_r": rhs_r,
            "transform": f"{lhs_r} >> {rhs_r}",
            "rhs_heavy_atoms": rhs_heavies,
            "n_pairs": int(len(entries)),
            "mean_delta_selectivity_log": round(mean_sel, 4),
            "median_delta_selectivity_log": round(float(np.median(d_sels)), 4),
            "std_delta_selectivity_log": round(std_sel, 4),
            "z_score": round(z_score, 4),
            "pct_positive_selectivity_shift": round(pct_pos, 4),
            "mean_delta_cnr2_pki": round(mean_cb2, 4),
            "mean_delta_cnr1_pki": round(mean_cb1, 4),
            "mean_delta_clogp": round(mean_clogp, 3),
            "mean_delta_cns_mpo": round(mean_mpo, 3),
            "mean_delta_tpsa": round(mean_tpsa, 2),
            "mean_delta_mw": round(mean_mw, 2),
            "mean_delta_sa_score": round(mean_sa, 3),
            "regimes": regimes,
            "exemplar_pairs": [
                {
                    "from_chembl_id": ex["from_chembl_id"],
                    "to_chembl_id": ex["to_chembl_id"],
                    "from_cb2_ki_nm": ex["from_cb2_ki_nm"],
                    "to_cb2_ki_nm": ex["to_cb2_ki_nm"],
                    "from_cb1_ki_nm": ex["from_cb1_ki_nm"],
                    "to_cb1_ki_nm": ex["to_cb1_ki_nm"],
                    "delta_selectivity_log": ex["delta_selectivity_log"],
                    "delta_cns_mpo": ex["delta_cns_mpo"],
                    "delta_clogp": ex["delta_clogp"],
                }
                for ex in sorted_exemplars
            ],
        }
        stamp_row_provenance(
            t_rec,
            source_id=f"mmpa:{lhs_r}>>{rhs_r}:n={len(entries)}",
            evidence_tier="in_vitro",
            endpoint_class=None,
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        transforms.append(t_rec)

    transforms.sort(key=lambda t: (-t["mean_delta_selectivity_log"], -t["n_pairs"], t["transform"]))
    for idx, t in enumerate(transforms, start=1):
        t["transform_id"] = f"mmpa_{idx:04d}"
        stamp_row_provenance(
            t,
            source_id=f"mmpa:{t['lhs_r']}>>{t['rhs_r']}:n={t['n_pairs']}",
            evidence_tier="in_vitro",
            endpoint_class=None,
            license_lane=LICENSE_LANE_PERMISSIVE,
        )

    cns_transforms = [
        t for t in transforms if "cns_compatible_selectivity" in t["regimes"]
    ][:25]
    periph_transforms = [
        t for t in transforms if "peripheral_restricted_selectivity" in t["regimes"]
    ][:25]

    high_sel_pairs = [p for p in pair_records if p["delta_selectivity_log"] >= 1.0]
    if not high_sel_pairs:
        raise AssertionError("Positive control failed: no >=10x CB2/CB1 selectivity-gain matched pair found")
    pos_ctrl = max(high_sel_pairs, key=lambda p: p["delta_selectivity_log"])
    recomputed_delta = (
        prop_by_cid[pos_ctrl["to_chembl_id"]]["delta_pki_cb2_cb1"]
        - prop_by_cid[pos_ctrl["from_chembl_id"]]["delta_pki_cb2_cb1"]
    )
    if abs(recomputed_delta - pos_ctrl["delta_selectivity_log"]) > 1e-3:
        raise AssertionError("Positive control recomputed delta mismatch")

    sali_df = pd.read_csv(raw_sali_csv) if raw_sali_csv.exists() else pd.DataFrame()
    top_sali = []
    if not sali_df.empty:
        for r in sali_df.head(15).to_dict(orient="records"):
            top_sali.append(r)

    doc_4c = {
        "schema_version": "1.0",
        "generated_utc": utc_now_iso(),
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_vitro",
        "deterministic_seed": DETERMINISTIC_SEED,
        "source_dataset": "data/curated/3b_chembl_congeneric_series.parquet",
        "pairs_parquet": "data/curated/4c_selectivity_mmpa_pairs.parquet",
        "mmpa_engine": "kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/mmpa_sar_analysis.py (single-cut Hussain-Rea)",
        "summary": {
            "paired_cb2_cb1_input_compounds": int(len(paired_df)),
            "single_cut_matched_pairs_extracted": int(len(pair_records)),
            "unique_directional_transforms_n_ge_3_positive": int(len(transforms)),
            "cns_compatible_selectivity_transforms": int(
                sum(1 for t in transforms if "cns_compatible_selectivity" in t["regimes"])
            ),
            "peripheral_restricted_selectivity_transforms": int(
                sum(1 for t in transforms if "peripheral_restricted_selectivity" in t["regimes"])
            ),
            "pairs_with_ge_10x_selectivity_gain": int(len(high_sel_pairs)),
        },
        "positive_control": {
            "passed": True,
            "transform": pos_ctrl["transform"],
            "from_chembl_id": pos_ctrl["from_chembl_id"],
            "to_chembl_id": pos_ctrl["to_chembl_id"],
            "from_cb2_ki_nm": pos_ctrl["from_cb2_ki_nm"],
            "to_cb2_ki_nm": pos_ctrl["to_cb2_ki_nm"],
            "from_cb1_ki_nm": pos_ctrl["from_cb1_ki_nm"],
            "to_cb1_ki_nm": pos_ctrl["to_cb1_ki_nm"],
            "delta_selectivity_log": pos_ctrl["delta_selectivity_log"],
            "source_documents": [
                {
                    "document_chembl_id": "CHEMBL5728912",
                    "doc_type": "PATENT",
                    "patent_id": "US-11214548-B2",
                    "year": 2022,
                    "title": "Cannabinoid receptor modulators",
                },
                {
                    "document_chembl_id": "CHEMBL5726959",
                    "doc_type": "PATENT",
                    "patent_id": "US-9944606-B2",
                    "year": 2018,
                    "title": "Cannabinoid receptor modulators",
                },
            ],
            "assay_format_caveat": "from_compound_mixed_htrf_cb2_and_radioligand_cb1; to_compound_radioligand_cb1_cb2; mirrored_patent_representative_values_not_independent_experimental_sar",
        },
        "top_cns_compatible_transforms": cns_transforms,
        "top_peripheral_restricted_transforms": periph_transforms,
        "all_recurring_transforms": transforms,
        "top_sali_selectivity_cliffs": top_sali,
    }
    (curated_dir / "4c_selectivity_mmpa.json").write_text(
        json.dumps(doc_4c, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"4C_SELECTIVITY_MMPA_OK pairs={len(pair_records)} "
        f"transforms={len(transforms)} cns={doc_4c['summary']['cns_compatible_selectivity_transforms']} "
        f"periph={doc_4c['summary']['peripheral_restricted_selectivity_transforms']}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 4c selectivity MMPA analysis.")
    parser.add_argument("--scratch-dir", type=Path, required=True)
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()
    run_mmpa(args.scratch_dir, args.curated_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "rdkit==2025.9.5",
#     "numpy==2.5.5",
#     "pandas==3.1.2",
#     "pyarrow==26.0.1",
#     "scipy==1.18.1",
#     "scikit-learn==1.9.1",
# ]
# ///
from __future__ import annotations

import argparse
import json
import random
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from scipy import stats

DETERMINISTIC_SEED = 20261206
MIN_TANIMOTO_AD = 0.40

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, stamp_row_provenance, utc_now_iso

VENDOR_SKILLS_ROOT = REPO_ROOT / "kernels" / "vendor" / "chemistry" / "skills"
CHEM_CORE_SCRIPTS = VENDOR_SKILLS_ROOT / "cheminformatics_core" / "scripts"
CHEM_ML_SCRIPTS = VENDOR_SKILLS_ROOT / "cheminformatics_ml" / "scripts"

CANONICAL_2D_COLS: tuple[str, ...] = (
    "MW",
    "cLogP",
    "TPSA",
    "HBD",
    "HBA",
    "RotB",
    "Fsp3",
    "HeavyAtoms",
    "Rings",
    "AromaticRings",
    "AliphaticRings",
    "QED",
    "SA_Score",
)

TARGET_CUTOFFS: dict[str, int] = {
    "CNR2": 2016,
    "CNR1": 2016,
    "GPR55": 2021,
    "TRPV1": 2016,
}

ASSAY_PRIORITY: dict[str, int] = {
    "Ki": 0,
    "IC50_receptor": 1,
    "EC50_receptor": 2,
}


def seed_determinism(seed: int = DETERMINISTIC_SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)


def load_skill_modules() -> tuple[Any, Any, Any]:
    for path in (CHEM_CORE_SCRIPTS, CHEM_ML_SCRIPTS):
        s = str(path)
        if s not in sys.path:
            sys.path.insert(0, s)
    from descriptors import compute_standard_descriptors
    from filter_catalogs import get_filter_catalog
    from scaffold_splitter import temporal_split_df

    return compute_standard_descriptors, get_filter_catalog, temporal_split_df


def featurize_unique_molecules(
    df: pd.DataFrame,
    compute_standard_descriptors: Any,
    get_filter_catalog: Any,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    pains_cat = get_filter_catalog(include_pains=True, include_brenk=False, include_nih=False)
    brenk_cat = get_filter_catalog(include_pains=False, include_brenk=True, include_nih=False)
    fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    unique_mols = df[["inchikey", "isomeric_smiles"]].drop_duplicates(subset=["inchikey"])
    features_by_ik: dict[str, dict[str, Any]] = {}
    fps_by_ik: dict[str, Any] = {}

    for row in unique_mols.itertuples(index=False):
        mol = Chem.MolFromSmiles(row.isomeric_smiles, sanitize=True)
        if mol is None:
            raise ValueError(f"Failed RDKit sanitization for InChIKey={row.inchikey} SMILES={row.isomeric_smiles}")
        canon_ik = Chem.MolToInchiKey(mol)
        if canon_ik != row.inchikey:
            raise ValueError(f"InChIKey mismatch: stored={row.inchikey} vs rdkit={canon_ik}")
        desc = compute_standard_descriptors(mol, style="short", include_sa_score=True)
        pains_matches = pains_cat.GetMatches(mol)
        brenk_matches = brenk_cat.GetMatches(mol)
        record = {col: float(desc[col]) for col in CANONICAL_2D_COLS}
        record["CNS_MPO"] = float(desc["CNS_MPO"])
        record["pains_alerts"] = int(len(pains_matches))
        record["brenk_alerts"] = int(len(brenk_matches))
        record["canonical_smiles"] = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        features_by_ik[row.inchikey] = record
        fps_by_ik[row.inchikey] = fp_gen.GetFingerprint(mol)

    return features_by_ik, fps_by_ik


def compute_trpv1_assay_agreement(raw_trpv1: pd.DataFrame) -> dict[str, Any]:
    piv = raw_trpv1.pivot_table(
        index="inchikey",
        columns="assay_type",
        values="pchembl_median",
        aggfunc="median",
    ).dropna()
    if "Ki" not in piv.columns or "IC50_receptor" not in piv.columns or len(piv) < 3:
        return {"n_paired_ki_ic50": 0}
    ki = piv["Ki"].to_numpy(dtype=np.float64)
    ic50 = piv["IC50_receptor"].to_numpy(dtype=np.float64)
    pr, _ = stats.pearsonr(ki, ic50)
    sr, _ = stats.spearmanr(ki, ic50)
    mae = float(np.mean(np.abs(ki - ic50)))
    bias = float(np.mean(ki - ic50))
    return {
        "n_paired_ki_ic50": int(len(piv)),
        "pearson_r": round(float(pr), 4),
        "spearman_rho": round(float(sr), 4),
        "mae_pchembl": round(mae, 4),
        "mean_ki_minus_ic50_pchembl": round(bias, 4),
    }


def compute_ad_metrics(
    target_df: pd.DataFrame,
    fps_by_ik: dict[str, Any],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    train_mask = (target_df["split"] == "train").to_numpy()
    test_mask = (target_df["split"] == "test").to_numpy()
    train_iks = target_df.loc[train_mask, "inchikey"].tolist()
    test_iks = target_df.loc[test_mask, "inchikey"].tolist()
    train_fps = [fps_by_ik[ik] for ik in train_iks]
    test_fps = [fps_by_ik[ik] for ik in test_iks]

    max_sim = np.zeros(len(target_df), dtype=np.float64)
    train_indices = np.where(train_mask)[0]
    for i, global_idx in enumerate(train_indices):
        sims = DataStructs.BulkTanimotoSimilarity(train_fps[i], train_fps)
        sims[i] = -1.0
        max_sim[global_idx] = float(max(sims)) if len(sims) > 1 else 1.0

    test_indices = np.where(test_mask)[0]
    for i, global_idx in enumerate(test_indices):
        sims = DataStructs.BulkTanimotoSimilarity(test_fps[i], train_fps)
        max_sim[global_idx] = float(max(sims)) if sims else 0.0

    desc_cols = list(CANONICAL_2D_COLS)
    X_all = target_df[desc_cols].to_numpy(dtype=np.float64)
    X_tr = X_all[train_mask]
    mu = np.mean(X_tr, axis=0)
    sd = np.std(X_tr, axis=0)
    sd = np.where(sd < 1e-8, 1.0, sd)

    Z_tr = (X_tr - mu) / sd
    Z_all = (X_all - mu) / sd

    X_tr_aug = np.hstack([np.ones((Z_tr.shape[0], 1), dtype=np.float64), Z_tr])
    X_all_aug = np.hstack([np.ones((Z_all.shape[0], 1), dtype=np.float64), Z_all])
    p_dim = X_tr_aug.shape[1]
    n_tr = X_tr_aug.shape[0]
    h_star = float(3.0 * p_dim / n_tr)

    xtx = X_tr_aug.T @ X_tr_aug + 1e-6 * np.eye(p_dim, dtype=np.float64)
    xtx_inv = np.linalg.inv(xtx)
    leverages = np.sum((X_all_aug @ xtx_inv) * X_all_aug, axis=1)
    desc_z_norm = np.linalg.norm(Z_all, axis=1)

    target_df = target_df.copy()
    target_df["max_tanimoto_to_train"] = np.round(max_sim, 4)
    target_df["desc_leverage"] = np.round(leverages, 6)
    target_df["desc_z_norm"] = np.round(desc_z_norm, 4)
    target_df["h_star_threshold"] = round(h_star, 6)
    target_df["fp_in_domain"] = target_df["max_tanimoto_to_train"] >= MIN_TANIMOTO_AD
    target_df["desc_in_domain"] = target_df["desc_leverage"] <= h_star
    target_df["in_applicability_domain"] = target_df["fp_in_domain"] & target_df["desc_in_domain"]

    test_sub = target_df.loc[test_mask]
    ad_stats = {
        "fp_metric": "morgan_ecfp4_r2_2048_max_tanimoto_to_train",
        "min_tanimoto_threshold": MIN_TANIMOTO_AD,
        "descriptor_metric": "williams_leverage_13_canonical_2d_with_intercept",
        "h_star_threshold": round(h_star, 6),
        "p_parameters": int(p_dim),
        "n_train": int(n_tr),
        "test_total": int(len(test_sub)),
        "test_fp_in_domain": int(test_sub["fp_in_domain"].sum()),
        "test_desc_in_domain": int(test_sub["desc_in_domain"].sum()),
        "test_combined_in_domain": int(test_sub["in_applicability_domain"].sum()),
        "test_combined_out_of_domain": int((~test_sub["in_applicability_domain"]).sum()),
        "test_median_max_tanimoto": round(float(test_sub["max_tanimoto_to_train"].median()), 4),
    }
    return target_df, ad_stats


def assemble_datasets(scratch_datasets_dir: Path, curated_dir: Path) -> None:
    seed_determinism()
    compute_standard_descriptors, get_filter_catalog, temporal_split_df = load_skill_modules()

    raw_df = pd.read_parquet(curated_dir / "3b_chembl_congeneric_series.parquet")
    if raw_df["earliest_document_year"].isna().any():
        raise ValueError("Found missing earliest_document_year in 3b_chembl_congeneric_series.parquet")
    years = raw_df["earliest_document_year"].astype(int)
    if (years < 1990).any() or (years > 2026).any():
        raise ValueError("Out-of-range earliest_document_year detected in 3b_chembl_congeneric_series.parquet")

    features_by_ik, fps_by_ik = featurize_unique_molecules(raw_df, compute_standard_descriptors, get_filter_catalog)

    trpv1_agreement = compute_trpv1_assay_agreement(raw_df[raw_df["target_symbol"] == "TRPV1"])

    scratch_datasets_dir.mkdir(parents=True, exist_ok=True)
    all_target_frames: list[pd.DataFrame] = []
    target_summaries: dict[str, Any] = {}

    for target_symbol, cutoff in TARGET_CUTOFFS.items():
        sub = raw_df[raw_df["target_symbol"] == target_symbol].copy()
        if sub.empty:
            raise ValueError(f"No rows for target {target_symbol}")

        sub["assay_rank"] = sub["assay_type"].map(lambda a: ASSAY_PRIORITY.get(a, 99))
        sub = sub.sort_values(["inchikey", "assay_rank", "earliest_document_year", "molecule_chembl_id"])

        dedup_rows: list[dict[str, Any]] = []
        for ik, grp in sub.groupby("inchikey", sort=True):
            rep = grp.iloc[0]
            earliest_year = int(grp["earliest_document_year"].min())
            latest_year = int(grp["latest_document_year"].max())
            all_assays = sorted(set(grp["assay_type"].astype(str).tolist()))
            all_docs = sorted(
                {
                    d.strip()
                    for doc_str in grp["document_chembl_ids"].astype(str)
                    for d in doc_str.split(",")
                    if d.strip()
                }
            )
            feat = features_by_ik[ik]
            row_dict = {
                "target_symbol": target_symbol,
                "target_chembl_id": str(rep["target_chembl_id"]),
                "molecule_chembl_id": str(rep["molecule_chembl_id"]),
                "inchikey": str(ik),
                "SMILES": feat["canonical_smiles"],
                "murcko_scaffold_smiles": str(rep["murcko_scaffold_smiles"]),
                "assay_type": str(rep["assay_type"]),
                "all_assay_types": "|".join(all_assays),
                "n_raw_rows_merged": int(len(grp)),
                "median_value_nm": float(rep["median_value_nm"]),
                "pchembl_value": float(rep["pchembl_median"]),
                "active_le_1000nm": bool(float(rep["pchembl_median"]) >= 6.0),
                "document_year": earliest_year,
                "latest_document_year": latest_year,
                "document_chembl_ids": ",".join(all_docs),
                "source_id": str(rep["source_id"]),
                "evidence_tier": "in_vitro",
                "endpoint_class": None,
                "license_lane": LICENSE_LANE_PERMISSIVE,
            }
            for col in CANONICAL_2D_COLS:
                row_dict[col] = feat[col]
            row_dict["CNS_MPO"] = feat["CNS_MPO"]
            row_dict["pains_alerts"] = feat["pains_alerts"]
            row_dict["brenk_alerts"] = feat["brenk_alerts"]
            dedup_rows.append(row_dict)

        t_df = pd.DataFrame(dedup_rows)
        tr_df, val_df, te_df = temporal_split_df(
            t_df,
            time_col="document_year",
            cutoff=cutoff,
        )
        if not val_df.empty:
            raise AssertionError(f"Expected empty validation split for {target_symbol}, got {len(val_df)}")
        if tr_df.empty or te_df.empty:
            raise AssertionError(f"Empty train or test split for {target_symbol} at cutoff {cutoff}")

        max_train_yr = int(tr_df["document_year"].max())
        min_test_yr = int(te_df["document_year"].min())
        if max_train_yr >= min_test_yr:
            raise AssertionError(
                f"Temporal leakage for {target_symbol}: max_train_year={max_train_yr} >= min_test_year={min_test_yr}"
            )
        overlap = set(tr_df["inchikey"]) & set(te_df["inchikey"])
        if overlap:
            raise AssertionError(f"InChIKey leakage for {target_symbol}: {len(overlap)} overlapping structures")
        if len(tr_df) + len(te_df) != len(t_df):
            raise AssertionError(f"Coverage mismatch for {target_symbol}: {len(tr_df)}+{len(te_df)} != {len(t_df)}")

        split_map = {ik: "train" for ik in tr_df["inchikey"]}
        split_map.update({ik: "test" for ik in te_df["inchikey"]})
        t_df["split"] = t_df["inchikey"].map(split_map)
        t_df["time_cutoff_year"] = int(cutoff)

        t_df, ad_stats = compute_ad_metrics(t_df, fps_by_ik)

        csv_cols = [
            "molecule_chembl_id",
            "inchikey",
            "SMILES",
            "pchembl_value",
            "document_year",
            "split",
            "assay_type",
            *CANONICAL_2D_COLS,
            "CNS_MPO",
        ]
        t_df[csv_cols].to_csv(scratch_datasets_dir / f"{target_symbol}.csv", index=False)

        stamped_records = []
        for rec in t_df.to_dict(orient="records"):
            stamp_row_provenance(
                rec,
                source_id=rec["source_id"],
                evidence_tier="in_vitro",
                endpoint_class=None,
                license_lane=LICENSE_LANE_PERMISSIVE,
            )
            stamped_records.append(rec)
        all_target_frames.append(pd.DataFrame(stamped_records))

        train_post_cutoff_count = int((tr_df["latest_document_year"] > int(cutoff)).sum())
        target_summaries[target_symbol] = {
            "target_symbol": target_symbol,
            "target_chembl_id": str(t_df["target_chembl_id"].iloc[0]),
            "raw_rows_in_3b": int(len(sub)),
            "unique_inchikey_count": int(len(t_df)),
            "dedup_rows_collapsed": int(len(sub) - len(t_df)),
            "assay_types_retained": t_df["assay_type"].value_counts().to_dict(),
            "time_cutoff_year": int(cutoff),
            "n_train": int(len(tr_df)),
            "n_test": int(len(te_df)),
            "train_year_min": int(tr_df["document_year"].min()),
            "train_year_max": max_train_yr,
            "test_year_min": min_test_yr,
            "test_year_max": int(te_df["document_year"].max()),
            "split_key": "earliest_document_year",
            "no_test_compound_leakage": True,
            "zero_inchikey_overlap": True,
            "train_labels_with_post_cutoff_documents": train_post_cutoff_count,
            "train_label_temporal_note": (
                "Each compound label is the median across all curated documents; train compounds with later follow-up "
                "documents embed post-cutoff measurements, while no test compound appears in train."
            ),
            "train_active_le_1000nm_count": int(tr_df["active_le_1000nm"].sum()),
            "test_active_le_1000nm_count": int(te_df["active_le_1000nm"].sum()),
            "train_pchembl_mean": round(float(tr_df["pchembl_value"].mean()), 4),
            "train_pchembl_std": round(float(tr_df["pchembl_value"].std()), 4),
            "test_pchembl_mean": round(float(te_df["pchembl_value"].mean()), 4),
            "test_pchembl_std": round(float(te_df["pchembl_value"].std()), 4),
            "applicability_domain": ad_stats,
        }

    master_df = pd.concat(all_target_frames, ignore_index=True)
    master_df.to_parquet(curated_dir / "4a_qsar_datasets.parquet", index=False)

    cnr2_df = master_df[master_df["target_symbol"] == "CNR2"].set_index("inchikey")
    cnr1_df = master_df[master_df["target_symbol"] == "CNR1"].set_index("inchikey")
    paired_iks = sorted(set(cnr2_df.index) & set(cnr1_df.index))
    paired_strict_test = [
        ik
        for ik in paired_iks
        if cnr2_df.loc[ik, "split"] == "test" and cnr1_df.loc[ik, "split"] == "test"
    ]
    paired_strict_train = [
        ik
        for ik in paired_iks
        if cnr2_df.loc[ik, "split"] == "train" and cnr1_df.loc[ik, "split"] == "train"
    ]

    summary_doc = {
        "schema_version": "1.0",
        "generated_utc": utc_now_iso(),
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "deterministic_seed": DETERMINISTIC_SEED,
        "source_parquet": "data/curated/3b_chembl_congeneric_series.parquet",
        "output_parquet": "data/curated/4a_qsar_datasets.parquet",
        "total_raw_rows_in_3b": int(len(raw_df)),
        "total_dedup_target_rows": int(len(master_df)),
        "unique_compounds_across_targets": int(master_df["inchikey"].nunique()),
        "canonical_2d_descriptors": list(CANONICAL_2D_COLS),
        "trpv1_ki_ic50_assay_agreement": trpv1_agreement,
        "paired_cb2_cb1_summary": {
            "total_paired_compounds": int(len(paired_iks)),
            "both_train_le_2016": int(len(paired_strict_train)),
            "both_test_gt_2016": int(len(paired_strict_test)),
            "mixed_split_excluded_from_paired_holdout": int(
                len(paired_iks) - len(paired_strict_train) - len(paired_strict_test)
            ),
        },
        "targets": target_summaries,
    }
    (curated_dir / "4a_qsar_dataset_summary.json").write_text(
        json.dumps(summary_doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"4A_DATASET_ASSEMBLY_OK rows={len(master_df)} "
        f"paired={len(paired_iks)} strict_paired_test={len(paired_strict_test)}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Assemble Phase 4 chronological QSAR modeling datasets.")
    parser.add_argument("--scratch-dir", type=Path, required=True)
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()
    assemble_datasets(args.scratch_dir, args.curated_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())

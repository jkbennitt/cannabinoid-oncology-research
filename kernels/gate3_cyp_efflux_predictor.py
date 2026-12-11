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
#     "joblib==1.6.0",
# ]
# ///
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import sklearn
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, QED, RDConfig, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.calibration import CalibratedClassifierCV
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier, RandomForestRegressor
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    mean_absolute_error,
    mean_squared_error,
    r2_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[1]
KERNELS_DIR = REPO_ROOT / "kernels"
SA_CONTRIB_DIR = Path(RDConfig.RDContribDir) / "SA_Score"
for p in (str(KERNELS_DIR), str(SA_CONTRIB_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import sascorer
from provenance import LICENSE_LANE_PERMISSIVE, stamp_row_provenance, utc_now_iso

MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N=C);!$([n])]")
ACIDIC_GROUP_SMARTS = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
DESC_NAMES: tuple[str, ...] = (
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
    "FormalCharge",
    "BasicNitrogenCount",
    "AcidicGroupCount",
)


def round_sigfigs_2(val: float) -> float:
    if val <= 0.0 or not math.isfinite(val):
        return 0.0
    exp = math.floor(math.log10(abs(val)))
    return float(round(val, 1 - exp))


def expected_calibration_error(y_true: np.ndarray, y_prob: np.ndarray, n_bins: int = 10) -> float:
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = float(len(y_true))
    for i in range(n_bins):
        lo, hi = edges[i], edges[i + 1]
        if i == n_bins - 1:
            mask = (y_prob >= lo) & (y_prob <= hi)
        else:
            mask = (y_prob >= lo) & (y_prob < hi)
        cnt = int(np.sum(mask))
        if cnt == 0:
            continue
        acc = float(np.mean(y_true[mask]))
        conf = float(np.mean(y_prob[mask]))
        ece += (cnt / n) * abs(acc - conf)
    return float(ece)


def tanimoto_cluster_groups(fps_list: list[Any], threshold: float = 0.50) -> np.ndarray:
    n = len(fps_list)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    for i in range(n - 1):
        sims = DataStructs.BulkTanimotoSimilarity(fps_list[i], fps_list[i + 1 :])
        for offset, sim in enumerate(sims):
            if sim >= threshold:
                union(i, i + 1 + offset)

    return np.array([find(i) for i in range(n)], dtype=np.int64)


def fold_nn_bleed_fraction(
    fps_list: list[Any],
    folds: list[tuple[np.ndarray, np.ndarray]],
    threshold: float = 0.50,
) -> float:
    ge_cnt = 0
    tot = 0
    for tr_idx, va_idx in folds:
        tr_fps = [fps_list[int(i)] for i in tr_idx]
        for vi in va_idx:
            max_sim = max(DataStructs.BulkTanimotoSimilarity(fps_list[int(vi)], tr_fps))
            if max_sim >= threshold:
                ge_cnt += 1
            tot += 1
    return float(ge_cnt / tot) if tot > 0 else 0.0


def featurize_smiles(smiles: str) -> dict[str, Any] | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    inchikey = Chem.MolToInchiKey(mol)
    if not inchikey:
        return None
    scaffold_mol = MurckoScaffold.GetScaffoldForMol(mol)
    scaffold_smi = Chem.MolToSmiles(scaffold_mol, isomericSmiles=False) if scaffold_mol is not None else ""
    if not scaffold_smi:
        scaffold_smi = Chem.MolToSmiles(mol, isomericSmiles=False)
    fp = MORGAN_GEN.GetFingerprint(mol)
    arr = np.zeros((2048,), dtype=np.float32)
    DataStructs.ConvertToNumpyArray(fp, arr)
    desc = np.array(
        [
            float(Descriptors.MolWt(mol)),
            float(Descriptors.MolLogP(mol)),
            float(rdMolDescriptors.CalcTPSA(mol)),
            float(rdMolDescriptors.CalcNumHBD(mol)),
            float(rdMolDescriptors.CalcNumHBA(mol)),
            float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
            float(rdMolDescriptors.CalcFractionCSP3(mol)),
            float(mol.GetNumHeavyAtoms()),
            float(rdMolDescriptors.CalcNumRings(mol)),
            float(rdMolDescriptors.CalcNumAromaticRings(mol)),
            float(rdMolDescriptors.CalcNumAliphaticRings(mol)),
            float(QED.qed(mol)),
            float(sascorer.calculateScore(mol)),
            float(Chem.GetFormalCharge(mol)),
            float(len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))),
            float(len(mol.GetSubstructMatches(ACIDIC_GROUP_SMARTS))),
        ],
        dtype=np.float32,
    )
    return {
        "inchikey": inchikey,
        "inchikey_14": inchikey.split("-")[0],
        "scaffold": scaffold_smi,
        "fp_obj": fp,
        "fp_arr": arr,
        "desc": desc,
    }


def make_classifier(family: str, seed: int) -> Any:
    if family == "rf_balanced":
        return RandomForestClassifier(
            n_estimators=150,
            max_depth=24,
            min_samples_leaf=2,
            class_weight="balanced_subsample",
            random_state=seed,
            n_jobs=1,
        )
    if family == "et_balanced":
        return ExtraTreesClassifier(
            n_estimators=150,
            max_depth=24,
            min_samples_leaf=2,
            class_weight="balanced_subsample",
            random_state=seed,
            n_jobs=1,
        )
    return LogisticRegression(C=0.25, max_iter=500, class_weight="balanced", random_state=seed)


def make_calibrated_classifier(family: str, seed: int) -> CalibratedClassifierCV:
    return CalibratedClassifierCV(
        estimator=make_classifier(family, seed),
        method="sigmoid",
        cv=3,
    )


def make_regressor(family: str, seed: int) -> Any:
    if family == "rf_reg":
        return RandomForestRegressor(
            n_estimators=120,
            max_depth=22,
            max_features="sqrt",
            min_samples_leaf=2,
            random_state=seed,
            n_jobs=1,
        )
    return Ridge(alpha=50.0, random_state=seed)


def build_feature_matrix(
    fp_mat: np.ndarray,
    desc_mat: np.ndarray,
    scaler: StandardScaler | None = None,
    fit_scaler: bool = False,
) -> tuple[np.ndarray, StandardScaler]:
    if scaler is None:
        scaler = StandardScaler()
    scaled_desc = scaler.fit_transform(desc_mat) if fit_scaler else scaler.transform(desc_mat)
    x_full = np.hstack([fp_mat, scaled_desc.astype(np.float32)])
    return x_full, scaler


def liability_tier(prob: float) -> str:
    if prob >= 0.65:
        return "high"
    if prob >= 0.35:
        return "moderate"
    return "low"


def predict_reg_with_ci(
    reg_model: Any,
    x_row: np.ndarray,
    oof_abs_resid_q90: float,
) -> tuple[float, float, float, float]:
    pred_pic50 = float(np.clip(reg_model.predict(x_row)[0], 2.5, 11.0))
    if hasattr(reg_model, "estimators_"):
        tree_preds = np.array([float(est.predict(x_row)[0]) for est in reg_model.estimators_], dtype=np.float64)
        tree_std = float(np.std(tree_preds))
        half_width = max(1.645 * tree_std, oof_abs_resid_q90)
    else:
        half_width = oof_abs_resid_q90
    half_width = float(np.clip(half_width, 0.25, 2.5))
    low_pic50 = float(np.clip(pred_pic50 - half_width, 2.0, 11.0))
    high_pic50 = float(np.clip(pred_pic50 + half_width, 2.0, 11.0))
    ic50_um = round_sigfigs_2(10.0 ** (6.0 - pred_pic50))
    ic50_ci_low_um = round_sigfigs_2(10.0 ** (6.0 - high_pic50))
    ic50_ci_high_um = round_sigfigs_2(10.0 ** (6.0 - low_pic50))
    return round(pred_pic50, 3), ic50_um, ic50_ci_low_um, ic50_ci_high_um


def compute_bbb_physicochemical_heuristic(
    tpsa: float,
    hbd: float,
    mw: float,
    cns_mpo: float,
) -> dict[str, Any]:
    phys_efflux_risk = (
        0.35 * min(max((tpsa - 60.0) / 80.0, 0.0), 1.0)
        + 0.30 * min(max((hbd - 1.0) / 3.0, 0.0), 1.0)
        + 0.20 * min(max((mw - 380.0) / 220.0, 0.0), 1.0)
        + 0.15 * min(max((4.5 - cns_mpo) / 2.5, 0.0), 1.0)
    )
    score = round(phys_efflux_risk, 4)
    return {
        "physicochemical_bbb_efflux_score": score,
        "bbb_heuristic_tier": liability_tier(score),
        "units": "heuristic index [0,1] (TPSA/HBD/MW/CNS_MPO only)",
        "method": "Desai/Hitchcock CNS physicochemical BBB/efflux heuristic (strictly separated from transporter inhibition IC50 models)",
    }


def control_miss_note(ctrl_id: str, ep_id: str, in_domain: bool, max_sim: float) -> str:
    if in_domain:
        return (
            f"Genuine in-domain misclassification (max_tanimoto={max_sim:.3f}) on {ep_id}; "
            "likely polar functional group / pKa sensitivity near the IC50 <= 10 uM threshold."
        )
    if ctrl_id in {"fluconazole", "fluvoxamine"} and ep_id == "CYP2C19_inhibition":
        return (
            f"Out-of-domain miss (max_tanimoto={max_sim:.3f} < 0.30): low-MW polar heme-coordinating "
            "motif under-represented among larger lipophilic ChEMBL CYP2C19 IC50 scaffolds."
        )
    return f"Out-of-domain miss (max_tanimoto={max_sim:.3f} < 0.30) on {ep_id}."


def run_predictor(curated_dir: Path, seed: int) -> dict[str, Any]:
    np.random.seed(seed)
    random.seed(seed)

    cfg_path = REPO_ROOT / "data" / "config" / "gate3_cyp_efflux_config.json"
    pins_path = REPO_ROOT / "data" / "config" / "gate3_tool_pins.json"
    pkg5e_path = curated_dir / "5e_gate3_evidence_package.json"
    train_pq_path = curated_dir / "g3a_cyp_efflux_training_datasets_cc_by_sa.parquet"

    cfg = json.loads(cfg_path.read_text())
    pins = json.loads(pins_path.read_text())
    pkg5e = json.loads(pkg5e_path.read_text())
    df_raw = pd.read_parquet(train_pq_path)

    lanes = set(df_raw["license_lane"].unique())
    if lanes != {"share_alike_cc_by_sa_3_0"}:
        raise ValueError(f"Training parquet must use share_alike_cc_by_sa_3_0, got {lanes}")

    y_scramble_seeds: list[int] = [int(s) for s in pins["y_scramble_seeds"]]
    min_ad_tanimoto = float(cfg["min_tanimoto_ad"])
    now_utc = utc_now_iso()
    model_version = f"sklearn-{sklearn.__version__}_platt-calibrated_seed-{seed}"

    candidates = pkg5e["lead_gate3_evidence_candidates"]
    cand_feats: dict[str, dict[str, Any]] = {}
    for c in candidates:
        cid = c["candidate_id"]
        feat = featurize_smiles(c["isomeric_smiles"])
        if feat is None:
            raise ValueError(f"Failed RDKit featurization for candidate {cid}")
        cand_feats[cid] = feat

    control_specs = cfg["drug_controls"] + cfg["cannabinoid_benchmarks"]
    ctrl_feats: dict[str, dict[str, Any]] = {}
    for ctrl in control_specs:
        cid = ctrl["control_id"]
        feat = featurize_smiles(ctrl["isomeric_smiles"])
        if feat is None:
            raise ValueError(f"Failed RDKit featurization for control {cid}")
        ctrl_feats[cid] = feat

    endpoint_models_summary: dict[str, Any] = {}
    cand_predictions: dict[str, dict[str, Any]] = {c["candidate_id"]: {} for c in candidates}
    control_predictions: dict[str, dict[str, Any]] = {ctrl["control_id"]: {} for ctrl in control_specs}
    parquet_rows: list[dict[str, Any]] = []

    for ep in cfg["endpoints"]:
        ep_id = ep["endpoint_id"]
        sub = df_raw[df_raw["endpoint_id"] == ep_id].copy()
        records: list[dict[str, Any]] = []
        seen_ik14: dict[str, int] = {}
        for _, row in sub.iterrows():
            feat = featurize_smiles(str(row["canonical_smiles"]))
            if feat is None:
                continue
            ik14 = feat["inchikey_14"]
            exact_flag = bool(row["exact_ic50"])
            doc_year = int(row["document_year_min"]) if pd.notna(row["document_year_min"]) else None
            rec = {
                "molecule_chembl_id": str(row["molecule_chembl_id"]),
                "inchikey": feat["inchikey"],
                "inchikey_14": ik14,
                "scaffold": feat["scaffold"],
                "fp_obj": feat["fp_obj"],
                "fp_arr": feat["fp_arr"],
                "desc": feat["desc"],
                "active": int(row["active_le_10um"]),
                "exact_ic50": exact_flag,
                "pic50": float(row["pic50"]) if pd.notna(row["pic50"]) else None,
                "document_year_min": doc_year,
            }
            if ik14 in seen_ik14:
                prev_idx = seen_ik14[ik14]
                if exact_flag and not records[prev_idx]["exact_ic50"]:
                    records[prev_idx] = rec
                continue
            seen_ik14[ik14] = len(records)
            records.append(rec)

        n_total = len(records)
        n_active = sum(r["active"] for r in records)
        n_inactive = n_total - n_active
        fp_mat = np.vstack([r["fp_arr"] for r in records])
        desc_mat = np.vstack([r["desc"] for r in records])
        y_cls = np.array([r["active"] for r in records], dtype=np.int64)
        groups = np.array([r["scaffold"] for r in records])
        fps_list = [r["fp_obj"] for r in records]
        mol_ids = [r["molecule_chembl_id"] for r in records]
        ik14_arr = np.array([r["inchikey_14"] for r in records])

        sgkf = StratifiedGroupKFold(n_splits=5)
        scaffold_folds = [(tr_idx, va_idx) for tr_idx, va_idx in sgkf.split(fp_mat, y_cls, groups)]
        scaffold_bleed = fold_nn_bleed_fraction(fps_list, scaffold_folds, threshold=0.50)

        cls_benchmarks: dict[str, Any] = {}
        best_cls_family = ""
        best_cls_auc = -1.0
        best_cls_brier = 999.0

        for fam in ("rf_balanced", "et_balanced", "logreg_l2"):
            raw_oof = np.zeros(n_total, dtype=np.float64)
            cal_oof = np.zeros(n_total, dtype=np.float64)
            for fold_idx, (tr_idx, va_idx) in enumerate(scaffold_folds):
                x_tr, sc = build_feature_matrix(fp_mat[tr_idx], desc_mat[tr_idx], fit_scaler=True)
                x_va, _ = build_feature_matrix(fp_mat[va_idx], desc_mat[va_idx], scaler=sc, fit_scaler=False)
                raw_clf = make_classifier(fam, seed + fold_idx)
                raw_clf.fit(x_tr, y_cls[tr_idx])
                raw_oof[va_idx] = raw_clf.predict_proba(x_va)[:, 1]
                cal_clf = make_calibrated_classifier(fam, seed + fold_idx)
                cal_clf.fit(x_tr, y_cls[tr_idx])
                cal_oof[va_idx] = cal_clf.predict_proba(x_va)[:, 1]
            roc = float(roc_auc_score(y_cls, cal_oof))
            pr = float(average_precision_score(y_cls, cal_oof))
            raw_brier = float(brier_score_loss(y_cls, raw_oof))
            cal_brier = float(brier_score_loss(y_cls, cal_oof))
            raw_ece = expected_calibration_error(y_cls, raw_oof, n_bins=10)
            cal_ece = expected_calibration_error(y_cls, cal_oof, n_bins=10)
            bal_acc = float(balanced_accuracy_score(y_cls, (cal_oof >= 0.5).astype(int)))
            cls_benchmarks[fam] = {
                "scaffold_cv_roc_auc": round(roc, 4),
                "scaffold_cv_pr_auc": round(pr, 4),
                "scaffold_cv_raw_brier": round(raw_brier, 4),
                "scaffold_cv_calibrated_brier": round(cal_brier, 4),
                "scaffold_cv_raw_ece": round(raw_ece, 4),
                "scaffold_cv_calibrated_ece": round(cal_ece, 4),
                "scaffold_cv_balanced_accuracy": round(bal_acc, 4),
            }
            if roc > best_cls_auc + 1e-6 or (abs(roc - best_cls_auc) <= 1e-6 and cal_brier < best_cls_brier):
                best_cls_auc = roc
                best_cls_brier = cal_brier
                best_cls_family = fam

        cluster_groups = tanimoto_cluster_groups(fps_list, threshold=0.50)
        cluster_folds = [(tr_idx, va_idx) for tr_idx, va_idx in sgkf.split(fp_mat, y_cls, cluster_groups)]
        cluster_bleed = fold_nn_bleed_fraction(fps_list, cluster_folds, threshold=0.50)
        cl_oof = np.zeros(n_total, dtype=np.float64)
        for fold_idx, (tr_idx, va_idx) in enumerate(cluster_folds):
            x_tr, sc = build_feature_matrix(fp_mat[tr_idx], desc_mat[tr_idx], fit_scaler=True)
            x_va, _ = build_feature_matrix(fp_mat[va_idx], desc_mat[va_idx], scaler=sc, fit_scaler=False)
            cal_clf = make_calibrated_classifier(best_cls_family, seed + 100 + fold_idx)
            cal_clf.fit(x_tr, y_cls[tr_idx])
            cl_oof[va_idx] = cal_clf.predict_proba(x_va)[:, 1]
        cluster_roc = float(roc_auc_score(y_cls, cl_oof))
        cluster_pr = float(average_precision_score(y_cls, cl_oof))
        cluster_brier = float(brier_score_loss(y_cls, cl_oof))
        cluster_ece = expected_calibration_error(y_cls, cl_oof, n_bins=10)

        tr_t_idx = np.array(
            [i for i, r in enumerate(records) if r["document_year_min"] is not None and r["document_year_min"] <= 2018],
            dtype=np.int64,
        )
        te_t_idx = np.array(
            [i for i, r in enumerate(records) if r["document_year_min"] is not None and r["document_year_min"] > 2018],
            dtype=np.int64,
        )
        if len(te_t_idx) >= 30 and len(np.unique(y_cls[te_t_idx])) == 2 and len(np.unique(y_cls[tr_t_idx])) == 2:
            x_tr_t, sc_t = build_feature_matrix(fp_mat[tr_t_idx], desc_mat[tr_t_idx], fit_scaler=True)
            x_te_t, _ = build_feature_matrix(fp_mat[te_t_idx], desc_mat[te_t_idx], scaler=sc_t, fit_scaler=False)
            t_clf = make_calibrated_classifier(best_cls_family, seed + 300)
            t_clf.fit(x_tr_t, y_cls[tr_t_idx])
            t_probs = t_clf.predict_proba(x_te_t)[:, 1]
            temp_roc = round(float(roc_auc_score(y_cls[te_t_idx], t_probs)), 4)
            temp_pr = round(float(average_precision_score(y_cls[te_t_idx], t_probs)), 4)
            temp_brier = round(float(brier_score_loss(y_cls[te_t_idx], t_probs)), 4)
            temp_ece = round(expected_calibration_error(y_cls[te_t_idx], t_probs, n_bins=10), 4)
        else:
            temp_roc = None
            temp_pr = None
            temp_brier = None
            temp_ece = None

        scramble_aucs: list[float] = []
        for s_seed in y_scramble_seeds:
            rng = np.random.default_rng(s_seed)
            y_perm = rng.permutation(y_cls)
            oof_perm = np.zeros(n_total, dtype=np.float64)
            for fold_idx, (tr_idx, va_idx) in enumerate(scaffold_folds):
                x_tr, sc = build_feature_matrix(fp_mat[tr_idx], desc_mat[tr_idx], fit_scaler=True)
                x_va, _ = build_feature_matrix(fp_mat[va_idx], desc_mat[va_idx], scaler=sc, fit_scaler=False)
                clf = make_classifier("logreg_l2", s_seed + fold_idx)
                clf.fit(x_tr, y_perm[tr_idx])
                oof_perm[va_idx] = clf.predict_proba(x_va)[:, 1]
            scramble_aucs.append(float(roc_auc_score(y_perm, oof_perm)))

        exact_mask = np.array([r["exact_ic50"] and r["pic50"] is not None for r in records], dtype=bool)
        fp_reg = fp_mat[exact_mask]
        desc_reg = desc_mat[exact_mask]
        y_reg = np.array([r["pic50"] for r, m in zip(records, exact_mask) if m], dtype=np.float64)
        grp_reg = groups[exact_mask]
        gkf = GroupKFold(n_splits=5)
        reg_benchmarks: dict[str, Any] = {}
        best_reg_family = ""
        best_reg_rmse = 999.0
        best_oof_q90 = 1.0

        for rfam in ("rf_reg", "ridge_reg"):
            oof_pred = np.zeros(len(y_reg), dtype=np.float64)
            for fold_idx, (tr_idx, va_idx) in enumerate(gkf.split(fp_reg, y_reg, grp_reg)):
                x_tr, sc = build_feature_matrix(fp_reg[tr_idx], desc_reg[tr_idx], fit_scaler=True)
                x_va, _ = build_feature_matrix(fp_reg[va_idx], desc_reg[va_idx], scaler=sc, fit_scaler=False)
                reg = make_regressor(rfam, seed + fold_idx)
                reg.fit(x_tr, y_reg[tr_idx])
                oof_pred[va_idx] = reg.predict(x_va)
            rmse = float(math.sqrt(mean_squared_error(y_reg, oof_pred)))
            mae = float(mean_absolute_error(y_reg, oof_pred))
            r2 = float(r2_score(y_reg, oof_pred))
            q90 = float(np.quantile(np.abs(y_reg - oof_pred), 0.90))
            reg_benchmarks[rfam] = {
                "scaffold_cv_rmse_pic50": round(rmse, 4),
                "scaffold_cv_mae_pic50": round(mae, 4),
                "scaffold_cv_r2": round(r2, 4),
                "oof_abs_error_q90_pic50": round(q90, 4),
                "n_exact_ic50": int(len(y_reg)),
            }
            if rmse < best_reg_rmse:
                best_reg_rmse = rmse
                best_reg_family = rfam
                best_oof_q90 = q90

        x_full_cls, full_cls_scaler = build_feature_matrix(fp_mat, desc_mat, fit_scaler=True)
        full_clf = make_calibrated_classifier(best_cls_family, seed)
        full_clf.fit(x_full_cls, y_cls)

        x_full_reg, full_reg_scaler = build_feature_matrix(fp_reg, desc_reg, fit_scaler=True)
        full_reg = make_regressor(best_reg_family, seed)
        full_reg.fit(x_full_reg, y_reg)

        mean_scr_auc = float(np.mean(scramble_aucs))
        max_scr_auc = float(np.max(scramble_aucs))
        best_bench = cls_benchmarks[best_cls_family]
        print(
            f"G3A_ENDPOINT {ep_id} n={n_total} cls={best_cls_family} scaf_auc={best_bench['scaffold_cv_roc_auc']:.4f} "
            f"clust_auc={cluster_roc:.4f} temp_auc={temp_roc} cal_ece={best_bench['scaffold_cv_calibrated_ece']:.4f} "
            f"scr_auc={mean_scr_auc:.4f}",
            flush=True,
        )
        assay_scope = (
            "transporter_IC50_inhibition_NOT_substrate_efflux"
            if ep["role"] == "efflux_transporter"
            else "cyp_isoform_inhibition_IC50"
        )
        endpoint_models_summary[ep_id] = {
            "endpoint_id": ep_id,
            "target_symbol": ep["target_symbol"],
            "target_chembl_id": ep["target_chembl_id"],
            "pubchem_reference_aid": ep["pubchem_reference_aid"],
            "assay_scope": assay_scope,
            "calibration_method": "sigmoid_platt_3fold",
            "regression_role": "secondary_informational_estimate_only_not_gating",
            "n_unique_compounds": n_total,
            "n_active_le_10um": n_active,
            "n_inactive_gt_10um": n_inactive,
            "n_exact_ic50_regression": int(len(y_reg)),
            "selected_classifier_family": best_cls_family,
            "selected_regressor_family": best_reg_family,
            "scaffold_cv_roc_auc": best_bench["scaffold_cv_roc_auc"],
            "scaffold_cv_pr_auc": best_bench["scaffold_cv_pr_auc"],
            "scaffold_cv_raw_brier": best_bench["scaffold_cv_raw_brier"],
            "scaffold_cv_calibrated_brier": best_bench["scaffold_cv_calibrated_brier"],
            "scaffold_cv_raw_ece": best_bench["scaffold_cv_raw_ece"],
            "scaffold_cv_calibrated_ece": best_bench["scaffold_cv_calibrated_ece"],
            "scaffold_cv_balanced_accuracy": best_bench["scaffold_cv_balanced_accuracy"],
            "scaffold_cv_test_nn_ge_050_fraction": round(scaffold_bleed, 4),
            "cluster_cv_roc_auc": round(cluster_roc, 4),
            "cluster_cv_pr_auc": round(cluster_pr, 4),
            "cluster_cv_calibrated_brier": round(cluster_brier, 4),
            "cluster_cv_calibrated_ece": round(cluster_ece, 4),
            "cluster_cv_test_nn_ge_050_fraction": round(cluster_bleed, 4),
            "temporal_cutoff_year": 2018,
            "temporal_n_train": int(len(tr_t_idx)),
            "temporal_n_test": int(len(te_t_idx)),
            "temporal_roc_auc": temp_roc,
            "temporal_pr_auc": temp_pr,
            "temporal_calibrated_brier": temp_brier,
            "temporal_calibrated_ece": temp_ece,
            "scaffold_cv_rmse_pic50": reg_benchmarks[best_reg_family]["scaffold_cv_rmse_pic50"],
            "scaffold_cv_r2_pic50": reg_benchmarks[best_reg_family]["scaffold_cv_r2"],
            "y_scramble_mean_roc_auc": round(mean_scr_auc, 4),
            "y_scramble_max_roc_auc": round(max_scr_auc, 4),
            "y_scramble_auc_margin": round(best_bench["scaffold_cv_roc_auc"] - mean_scr_auc, 4),
            "classifier_benchmarks": cls_benchmarks,
            "regressor_benchmarks": reg_benchmarks,
            "model_version": model_version,
            "seed": seed,
            "evidence_tier": "in_silico",
        }

        for c in candidates:
            cid = c["candidate_id"]
            cf = cand_feats[cid]
            xc, _ = build_feature_matrix(
                cf["fp_arr"].reshape(1, -1),
                cf["desc"].reshape(1, -1),
                scaler=full_cls_scaler,
                fit_scaler=False,
            )
            xr, _ = build_feature_matrix(
                cf["fp_arr"].reshape(1, -1),
                cf["desc"].reshape(1, -1),
                scaler=full_reg_scaler,
                fit_scaler=False,
            )
            prob = round(float(full_clf.predict_proba(xc)[0, 1]), 4)
            pred_pic50, pred_ic50_um, ci_low, ci_high = predict_reg_with_ci(full_reg, xr, best_oof_q90)
            sims = DataStructs.BulkTanimotoSimilarity(cf["fp_obj"], fps_list)
            best_pos = int(np.argmax(sims))
            max_sim = round(float(sims[best_pos]), 4)
            in_ad = bool(max_sim >= min_ad_tanimoto)
            tier = liability_tier(prob)
            pred_obj = {
                "endpoint_id": ep_id,
                "target_symbol": ep["target_symbol"],
                "assay_scope": assay_scope,
                "predicted_inhibition_probability": prob,
                "probability_units": ep["unit_probability"],
                "calibration_method": "sigmoid_platt_3fold",
                "predicted_pic50_informational": pred_pic50,
                "pic50_units": "-log10(M)",
                "predicted_ic50_um_informational": pred_ic50_um,
                "ic50_ci90_low_um": ci_low,
                "ic50_ci90_high_um": ci_high,
                "potency_units": ep["unit_potency"],
                "liability_tier": tier,
                "applicability_domain": {
                    "max_tanimoto_train": max_sim,
                    "nearest_train_chembl_id": mol_ids[best_pos],
                    "min_tanimoto_threshold": min_ad_tanimoto,
                    "in_domain": in_ad,
                },
                "classifier_model": f"Calibrated({best_cls_family},sigmoid)",
                "regressor_model": best_reg_family,
                "model_version": model_version,
                "seed": seed,
                "evidence_tier": "in_silico",
            }
            cand_predictions[cid][ep_id] = pred_obj
            parquet_rows.append(
                {
                    "candidate_id": cid,
                    "endpoint_id": ep_id,
                    "target_symbol": ep["target_symbol"],
                    "predicted_inhibition_probability": prob,
                    "predicted_pic50": pred_pic50,
                    "predicted_ic50_um": pred_ic50_um,
                    "ic50_ci90_low_um": ci_low,
                    "ic50_ci90_high_um": ci_high,
                    "liability_tier": tier,
                    "max_tanimoto_train": max_sim,
                    "in_domain": in_ad,
                    "classifier_model": f"Calibrated({best_cls_family},sigmoid)",
                    "regressor_model": best_reg_family,
                    "seed": int(seed),
                    "evidence_tier": "in_silico",
                }
            )

        all_ctrl_ik14 = {ctrl_feats[ctrl["control_id"]]["inchikey_14"] for ctrl in control_specs}
        keep_cls = np.array([ik not in all_ctrl_ik14 for ik in ik14_arr], dtype=bool)
        if int(np.sum(~keep_cls)) > 0:
            x_tr_c, sc_c = build_feature_matrix(fp_mat[keep_cls], desc_mat[keep_cls], fit_scaler=True)
            clf_c = make_calibrated_classifier(best_cls_family, seed)
            clf_c.fit(x_tr_c, y_cls[keep_cls])
            keep_reg = np.array(
                [r["inchikey_14"] not in all_ctrl_ik14 for r, m in zip(records, exact_mask) if m],
                dtype=bool,
            )
            x_tr_r, sc_r = build_feature_matrix(fp_reg[keep_reg], desc_reg[keep_reg], fit_scaler=True)
            reg_c = make_regressor(best_reg_family, seed)
            reg_c.fit(x_tr_r, y_reg[keep_reg])
            ctrl_train_fps = [fp for fp, k in zip(fps_list, keep_cls) if k]
        else:
            sc_c = full_cls_scaler
            clf_c = full_clf
            sc_r = full_reg_scaler
            reg_c = full_reg
            ctrl_train_fps = fps_list

        for ctrl in control_specs:
            ctrl_id = ctrl["control_id"]
            cf = ctrl_feats[ctrl_id]
            excluded_cnt = int(np.sum(ik14_arr == cf["inchikey_14"]))
            c_sims = DataStructs.BulkTanimotoSimilarity(cf["fp_obj"], ctrl_train_fps)
            c_max_sim = round(float(max(c_sims)), 4) if c_sims else 0.0
            c_in_ad = bool(c_max_sim >= min_ad_tanimoto)
            xc, _ = build_feature_matrix(
                cf["fp_arr"].reshape(1, -1),
                cf["desc"].reshape(1, -1),
                scaler=sc_c,
                fit_scaler=False,
            )
            xr, _ = build_feature_matrix(
                cf["fp_arr"].reshape(1, -1),
                cf["desc"].reshape(1, -1),
                scaler=sc_r,
                fit_scaler=False,
            )
            prob_c = round(float(clf_c.predict_proba(xc)[0, 1]), 4)
            pic50_c, ic50_c, _, _ = predict_reg_with_ci(reg_c, xr, best_oof_q90)
            control_predictions[ctrl_id][ep_id] = {
                "predicted_inhibition_probability": prob_c,
                "predicted_pic50": pic50_c,
                "predicted_ic50_um": ic50_c,
                "excluded_matching_inchikey14_rows": excluded_cnt,
                "max_tanimoto_train": c_max_sim,
                "in_domain": c_in_ad,
            }

    drug_control_results: list[dict[str, Any]] = []
    control_miss_disclosures: list[dict[str, Any]] = []
    for ctrl in cfg["drug_controls"]:
        cid = ctrl["control_id"]
        exp_map = ctrl["expected_classes"]
        preds_for_ctrl = control_predictions[cid]
        checks: dict[str, Any] = {}
        all_passed = True
        for ep_id, exp_cls in exp_map.items():
            pred_info = preds_for_ctrl[ep_id]
            prob = pred_info["predicted_inhibition_probability"]
            passed = (prob >= 0.50) if int(exp_cls) == 1 else (prob < 0.50)
            if not passed:
                all_passed = False
                control_miss_disclosures.append(
                    {
                        "control_id": cid,
                        "name": ctrl["name"],
                        "endpoint_id": ep_id,
                        "expected_class": int(exp_cls),
                        "predicted_probability": prob,
                        "max_tanimoto_train": pred_info["max_tanimoto_train"],
                        "in_domain": pred_info["in_domain"],
                        "disclosure_note": control_miss_note(
                            cid, ep_id, pred_info["in_domain"], pred_info["max_tanimoto_train"]
                        ),
                    }
                )
            checks[ep_id] = {
                "expected_class": int(exp_cls),
                "predicted_probability": prob,
                "predicted_ic50_um": pred_info["predicted_ic50_um"],
                "excluded_matching_inchikey14_rows": pred_info["excluded_matching_inchikey14_rows"],
                "max_tanimoto_train": pred_info["max_tanimoto_train"],
                "in_domain": pred_info["in_domain"],
                "passed": bool(passed),
            }
        row_ctrl = stamp_row_provenance(
            {
                "control_id": cid,
                "name": ctrl["name"],
                "pubchem_cid": ctrl["pubchem_cid"],
                "inchikey": ctrl["inchikey"],
                "control_role": ctrl["control_role"],
                "endpoint_checks": checks,
                "all_expected_checks_passed": bool(all_passed),
            },
            source_id=f"CID:{ctrl['pubchem_cid']}|ChEMBL_OOS",
            evidence_tier="in_silico",
            endpoint_class="control_benchmark",
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        drug_control_results.append(row_ctrl)

    cannabinoid_benchmark_results: list[dict[str, Any]] = []
    for bm in cfg["cannabinoid_benchmarks"]:
        bid = bm["control_id"]
        row_bm = stamp_row_provenance(
            {
                "benchmark_id": bid,
                "name": bm["name"],
                "pubchem_cid": bm["pubchem_cid"],
                "inchikey": bm["inchikey"],
                "fda_label_cyp_efflux_flags": bm["fda_label_cyp_efflux_flags"],
                "endpoint_predictions": control_predictions[bid],
            },
            source_id=f"CID:{bm['pubchem_cid']}",
            evidence_tier="in_silico",
            endpoint_class="cannabinoid_benchmark",
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        cannabinoid_benchmark_results.append(row_bm)

    lead_records: list[dict[str, Any]] = []
    for c in candidates:
        cid = c["candidate_id"]
        cf = cand_feats[cid]
        eps = cand_predictions[cid]
        abcb1_p = eps["ABCB1_efflux_transporter"]["predicted_inhibition_probability"]
        abcg2_p = eps["ABCG2_efflux_transporter"]["predicted_inhibition_probability"]
        max_tr_p = round(max(abcb1_p, abcg2_p), 4)
        mean_tr_p = round((abcb1_p + abcg2_p) / 2.0, 4)

        bbb_heur = compute_bbb_physicochemical_heuristic(
            tpsa=float(cf["desc"][2]),
            hbd=float(cf["desc"][3]),
            mw=float(cf["desc"][0]),
            cns_mpo=float(c["cns_mpo"]),
        )
        cyp_probs = [
            eps["CYP3A4_inhibition"]["predicted_inhibition_probability"],
            eps["CYP2C9_inhibition"]["predicted_inhibition_probability"],
            eps["CYP2C19_inhibition"]["predicted_inhibition_probability"],
        ]
        max_cyp_p = round(max(cyp_probs), 4)
        mean_cyp_p = round(sum(cyp_probs) / 3.0, 4)
        high_cyp_count = sum(1 for p in cyp_probs if p >= 0.65)
        mod_cyp_count = sum(1 for p in cyp_probs if 0.35 <= p < 0.65)

        sims_all = [ep_obj["applicability_domain"]["max_tanimoto_train"] for ep_obj in eps.values()]
        in_dom_cnt = sum(1 for ep_obj in eps.values() if ep_obj["applicability_domain"]["in_domain"])
        ood_cnt = len(eps) - in_dom_cnt

        phys_map = {name: round(float(val), 4) for name, val in zip(DESC_NAMES, cf["desc"])}
        row_lead = stamp_row_provenance(
            {
                "candidate_id": cid,
                "parent_id": c["parent_id"],
                "inchikey": cf["inchikey"],
                "isomeric_smiles": c["isomeric_smiles"],
                "gbm_eligible": bool(c["gbm_eligible"]),
                "paad_eligible": bool(c["paad_eligible"]),
                "brca_eligible": bool(c["brca_eligible"]),
                "cns_mpo": float(c["cns_mpo"]),
                "physicochemical_descriptors": phys_map,
                "quantified_endpoints": eps,
                "applicability_domain_summary": {
                    "min_tanimoto_threshold": min_ad_tanimoto,
                    "in_domain_endpoint_count": int(in_dom_cnt),
                    "out_of_domain_endpoint_count": int(ood_cnt),
                    "total_endpoints": int(len(eps)),
                    "mean_max_tanimoto": round(sum(sims_all) / len(sims_all), 4),
                    "extrapolation_warning": ood_cnt > 0,
                },
                "transporter_inhibition_summary": {
                    "abcb1_inhibition_probability": abcb1_p,
                    "abcg2_inhibition_probability": abcg2_p,
                    "max_transporter_inhibition_probability": max_tr_p,
                    "mean_transporter_inhibition_probability": mean_tr_p,
                    "transporter_inhibition_tier": liability_tier(max_tr_p),
                    "assay_scope_note": "Predicted IC50 inhibition of ABCB1/ABCG2 (DDI perpetrator risk), NOT substrate efflux ratio; wet-lab MDCK-MDR1/Caco-2 BA/AB transport required.",
                },
                "bbb_physicochemical_efflux_heuristic": bbb_heur,
                "cyp_ddi_summary": {
                    "max_cyp_inhibition_probability": max_cyp_p,
                    "mean_cyp_inhibition_probability": mean_cyp_p,
                    "high_risk_cyp_count": int(high_cyp_count),
                    "moderate_risk_cyp_count": int(mod_cyp_count),
                    "overall_cyp_ddi_tier": liability_tier(max_cyp_p),
                },
                "secondary_qualitative_tier": {
                    "source": "data/curated/5e_gate3_evidence_package.json",
                    "cns_efflux_tpsa_hbd_flag": bool(c["cyp_efflux_safety_flags"]["cns_efflux_tpsa_hbd_flag"]),
                    "lipophilic_cyp3a4_2c9_screening_flag": bool(
                        c["cyp_efflux_safety_flags"]["lipophilic_cyp3a4_2c9_screening_flag"]
                    ),
                    "fda_cannabinoid_class_cyp_baseline": list(
                        c["cyp_efflux_safety_flags"]["fda_cannabinoid_class_cyp_baseline"]
                    ),
                },
            },
            source_id=f"{cid}|{c['parent_id']}",
            evidence_tier="in_silico",
            endpoint_class="adme_ddi_prediction",
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        lead_records.append(row_lead)

    out_pq = curated_dir / "g3a_cyp_efflux_predictions.parquet"
    pd.DataFrame(parquet_rows).to_parquet(out_pq, index=False, compression="snappy")

    digest_payload = {
        "endpoint_models": endpoint_models_summary,
        "drug_control_results": drug_control_results,
        "control_miss_disclosures": control_miss_disclosures,
        "lead_predictions": lead_records,
    }
    digest_sha = hashlib.sha256(
        json.dumps(digest_payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    ).hexdigest()

    out_json = curated_dir / "g3a_cyp_efflux_predictions.json"
    doc = {
        "schema_version": "1.0",
        "generated_utc": now_utc,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "training_data_license_lane": "share_alike_cc_by_sa_3_0",
        "evidence_tier": "in_silico",
        "scope_guardrail": "Preclinical in silico ADME/CYP/transporter-inhibition predictions only. Transporter models measure IC50 inhibition (NOT substrate efflux) and include explicit applicability-domain uncertainty.",
        "deterministic_seed": int(seed),
        "model_version": model_version,
        "feature_set": "Morgan_ECFP4_2048bit + 16_RDKit_2D_PhysChem_Descriptors",
        "training_parquet": "data/curated/g3a_cyp_efflux_training_datasets_cc_by_sa.parquet",
        "predictions_parquet": "data/curated/g3a_cyp_efflux_predictions.parquet",
        "endpoint_models": endpoint_models_summary,
        "drug_control_results": drug_control_results,
        "control_miss_disclosures": control_miss_disclosures,
        "cannabinoid_benchmark_results": cannabinoid_benchmark_results,
        "oncology_regimen_ddi_matrix": cfg["oncology_regimen_ddi_matrix"],
        "lead_predictions": lead_records,
        "deterministic_digest_sha256": digest_sha,
    }
    out_json.write_text(json.dumps(doc, indent=2, ensure_ascii=True) + "\n")
    return doc


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate 3 calibrated CYP450 and transporter-inhibition ML predictor")
    parser.add_argument("--curated-dir", type=Path, default=REPO_ROOT / "data" / "curated")
    parser.add_argument("--seed", type=int, default=20261208)
    args = parser.parse_args()
    doc = run_predictor(args.curated_dir, args.seed)
    ctrl_pass = sum(1 for c in doc["drug_control_results"] if c["all_expected_checks_passed"])
    print(
        f"G3A_PREDICTOR_OK endpoints={len(doc['endpoint_models'])} leads={len(doc['lead_predictions'])} "
        f"controls={ctrl_pass}/{len(doc['drug_control_results'])} misses={len(doc['control_miss_disclosures'])} "
        f"digest={doc['deterministic_digest_sha256'][:16]}"
    )


if __name__ == "__main__":
    main()

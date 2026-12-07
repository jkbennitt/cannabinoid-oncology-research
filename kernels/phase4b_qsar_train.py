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
import json
import os
import random
import sys
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from scipy import stats
from sklearn.base import BaseEstimator, RegressorMixin
from sklearn.ensemble import RandomForestRegressor
from sklearn.feature_selection import VarianceThreshold
from sklearn.linear_model import ElasticNet, LogisticRegression, Ridge
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    f1_score,
    mean_absolute_error,
    mean_squared_error,
    r2_score,
    roc_auc_score,
)
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

DETERMINISTIC_SEED = 20261206
Y_SCRAMBLE_SEEDS: tuple[int, ...] = (101, 102, 103, 104, 105)
ACTIVE_PCHEMBL_CUTOFF = 6.0
MIN_TANIMOTO_AD = 0.40

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, stamp_row_provenance, utc_now_iso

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

TARGET_ORDER: tuple[str, ...] = ("CNR2", "CNR1", "GPR55", "TRPV1")


class TanimotoKernelRidge(BaseEstimator, RegressorMixin):
    def __init__(self, alpha: float = 1.0) -> None:
        self.alpha = float(alpha)

    def fit(self, X: np.ndarray, y: np.ndarray) -> "TanimotoKernelRidge":
        X_arr = np.asarray(X, dtype=np.float64)
        y_arr = np.asarray(y, dtype=np.float64)
        self.X_fit_ = X_arr
        self.y_mean_ = float(np.mean(y_arr))
        self.row_sums_ = np.sum(X_arr * X_arr, axis=1)
        dot = X_arr @ X_arr.T
        denom = self.row_sums_[:, None] + self.row_sums_[None, :] - dot
        K = np.where(denom > 1e-12, dot / np.maximum(denom, 1e-12), 0.0)
        n = K.shape[0]
        K[np.diag_indices(n)] += self.alpha
        self.dual_coef_ = np.linalg.solve(K, y_arr - self.y_mean_)
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        X_arr = np.asarray(X, dtype=np.float64)
        test_sums = np.sum(X_arr * X_arr, axis=1)
        dot = X_arr @ self.X_fit_.T
        denom = test_sums[:, None] + self.row_sums_[None, :] - dot
        K = np.where(denom > 1e-12, dot / np.maximum(denom, 1e-12), 0.0)
        return np.clip(self.y_mean_ + K @ self.dual_coef_, 0.0, 15.0)


class TabularPreprocessor:
    def __init__(self, variance_threshold: float = 0.01, scale: bool = True) -> None:
        self.variance_threshold = variance_threshold
        self.scale = scale
        self.selector: VarianceThreshold | None = None
        self.scaler: StandardScaler | None = None
        self.col_means_: np.ndarray | None = None

    def fit_transform(self, X: np.ndarray) -> np.ndarray:
        X_arr = np.asarray(X, dtype=np.float64).copy()
        self.col_means_ = np.nanmean(X_arr, axis=0)
        self.col_means_ = np.where(np.isnan(self.col_means_), 0.0, self.col_means_)
        nan_mask = np.isnan(X_arr)
        if nan_mask.any():
            X_arr[nan_mask] = np.take(self.col_means_, np.where(nan_mask)[1])
        if self.variance_threshold > 0.0:
            self.selector = VarianceThreshold(threshold=self.variance_threshold)
            X_sel = self.selector.fit_transform(X_arr)
        else:
            self.selector = None
            X_sel = X_arr
        if self.scale:
            self.scaler = StandardScaler()
            return self.scaler.fit_transform(X_sel)
        self.scaler = None
        return X_sel

    def transform(self, X: np.ndarray) -> np.ndarray:
        X_arr = np.asarray(X, dtype=np.float64).copy()
        if self.col_means_ is not None:
            nan_mask = np.isnan(X_arr)
            if nan_mask.any():
                X_arr[nan_mask] = np.take(self.col_means_, np.where(nan_mask)[1])
        X_sel = self.selector.transform(X_arr) if self.selector is not None else X_arr
        if self.scaler is not None:
            return self.scaler.transform(X_sel)
        return X_sel


def seed_determinism(seed: int = DETERMINISTIC_SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)


def compute_morgan_2048_matrix(smiles_list: list[str]) -> np.ndarray:
    fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    mat = np.zeros((len(smiles_list), 2048), dtype=np.float32)
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi, sanitize=True)
        if mol is None:
            raise ValueError(f"Invalid SMILES in QSAR dataset: {smi}")
        arr = fp_gen.GetFingerprintAsNumPy(mol)
        mat[i, :] = arr
    return mat


def compute_regression_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, Any]:
    y_t = np.asarray(y_true, dtype=np.float64)
    y_p = np.asarray(y_pred, dtype=np.float64)
    if len(y_t) < 2:
        return {
            "n": int(len(y_t)),
            "r2": None,
            "rmse": None,
            "mae": None,
            "pearson_r": None,
            "spearman_rho": None,
        }
    r2 = float(r2_score(y_t, y_p))
    rmse = float(np.sqrt(mean_squared_error(y_t, y_p)))
    mae = float(mean_absolute_error(y_t, y_p))
    pr = float(stats.pearsonr(y_t, y_p).statistic) if np.std(y_p) > 1e-12 and np.std(y_t) > 1e-12 else 0.0
    sr = float(stats.spearmanr(y_t, y_p).statistic) if np.std(y_p) > 1e-12 and np.std(y_t) > 1e-12 else 0.0
    return {
        "n": int(len(y_t)),
        "r2": round(r2, 4),
        "rmse": round(rmse, 4),
        "mae": round(mae, 4),
        "pearson_r": round(pr, 4),
        "spearman_rho": round(sr, 4),
    }


def compute_ece(y_true_bin: np.ndarray, probs: np.ndarray, n_bins: int = 10) -> float:
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y_true_bin)
    for b0, b1 in zip(bins[:-1], bins[1:]):
        if b1 == 1.0:
            mask = (probs >= b0) & (probs <= b1)
        else:
            mask = (probs >= b0) & (probs < b1)
        if np.any(mask):
            acc = float(np.mean(y_true_bin[mask]))
            conf = float(np.mean(probs[mask]))
            ece += (np.sum(mask) / n) * abs(acc - conf)
    return float(ece)


def compute_classification_and_calibration(
    y_train_true: np.ndarray,
    y_train_cv_pred: np.ndarray,
    y_test_true: np.ndarray,
    y_test_pred: np.ndarray,
) -> dict[str, Any]:
    y_tr_bin = (y_train_true >= ACTIVE_PCHEMBL_CUTOFF).astype(int)
    y_te_bin = (y_test_true >= ACTIVE_PCHEMBL_CUTOFF).astype(int)

    calibrator = LogisticRegression(C=1.0, random_state=42, max_iter=1000)
    calibrator.fit(y_train_cv_pred.reshape(-1, 1), y_tr_bin)
    probs = calibrator.predict_proba(y_test_pred.reshape(-1, 1))[:, 1]
    preds_bin = (probs >= 0.5).astype(int)

    pos_count = int(y_te_bin.sum())
    neg_count = int(len(y_te_bin) - pos_count)
    roc_auc = float(roc_auc_score(y_te_bin, probs)) if pos_count > 0 and neg_count > 0 else None
    pr_auc = float(average_precision_score(y_te_bin, probs)) if pos_count > 0 else None
    f1 = float(f1_score(y_te_bin, preds_bin, zero_division=0))
    bal_acc = float(balanced_accuracy_score(y_te_bin, preds_bin)) if pos_count > 0 and neg_count > 0 else None
    brier = float(brier_score_loss(y_te_bin, probs))
    ece = compute_ece(y_te_bin, probs, n_bins=10)

    return {
        "threshold_pchembl": ACTIVE_PCHEMBL_CUTOFF,
        "threshold_nm": 1000.0,
        "calibration_method": "platt_sigmoid_fit_on_train_outer_cv",
        "test_positive_count": pos_count,
        "test_negative_count": neg_count,
        "roc_auc": round(roc_auc, 4) if roc_auc is not None else None,
        "pr_auc": round(pr_auc, 4) if pr_auc is not None else None,
        "f1": round(f1, 4),
        "balanced_accuracy": round(bal_acc, 4) if bal_acc is not None else None,
        "brier_score": round(brier, 4),
        "ece_10bin": round(ece, 4),
    }


def make_estimator(family: str, params: dict[str, Any]) -> Any:
    if family == "TanimotoKernelRidge":
        return TanimotoKernelRidge(alpha=params["alpha"])
    if family == "Ridge":
        return Ridge(alpha=params["alpha"])
    if family == "ElasticNet":
        return ElasticNet(alpha=params["alpha"], l1_ratio=params["l1_ratio"], max_iter=3000, tol=1e-3, random_state=42)
    if family == "SVR_RBF":
        return SVR(C=params["C"], epsilon=params["epsilon"])
    if family == "RandomForest":
        return RandomForestRegressor(
            n_estimators=150,
            max_depth=params["max_depth"],
            min_samples_leaf=params["min_samples_leaf"],
            max_features="sqrt",
            random_state=42,
            n_jobs=-1,
        )
    raise ValueError(f"Unknown model family: {family}")


def model_specs() -> list[dict[str, Any]]:
    return [
        {
            "key": "2D_PhysChem__Ridge",
            "feature_set": "2D_PhysChem",
            "family": "Ridge",
            "var_thresh": 0.0,
            "scale": True,
            "grid": [{"alpha": a} for a in (0.1, 1.0, 10.0, 100.0, 1000.0)],
        },
        {
            "key": "2D_PhysChem__ElasticNet",
            "feature_set": "2D_PhysChem",
            "family": "ElasticNet",
            "var_thresh": 0.0,
            "scale": True,
            "grid": [
                {"alpha": a, "l1_ratio": lr}
                for a in (0.005, 0.02, 0.1)
                for lr in (0.1, 0.5)
            ],
        },
        {
            "key": "2D_PhysChem__SVR_RBF",
            "feature_set": "2D_PhysChem",
            "family": "SVR_RBF",
            "var_thresh": 0.0,
            "scale": True,
            "grid": [{"C": c, "epsilon": 0.1} for c in (1.0, 5.0, 15.0)],
        },
        {
            "key": "Morgan_FP_2048__TanimotoKernelRidge",
            "feature_set": "Morgan_FP_2048",
            "family": "TanimotoKernelRidge",
            "var_thresh": 0.0,
            "scale": False,
            "grid": [{"alpha": a} for a in (0.05, 0.2, 0.5, 1.0, 3.0, 10.0)],
        },
        {
            "key": "Morgan_FP_2048__Ridge",
            "feature_set": "Morgan_FP_2048",
            "family": "Ridge",
            "var_thresh": 0.01,
            "scale": True,
            "grid": [{"alpha": a} for a in (10.0, 50.0, 200.0, 1000.0)],
        },
        {
            "key": "Morgan_FP_2048__ElasticNet",
            "feature_set": "Morgan_FP_2048",
            "family": "ElasticNet",
            "var_thresh": 0.01,
            "scale": True,
            "grid": [
                {"alpha": a, "l1_ratio": lr}
                for a in (0.01, 0.05, 0.2)
                for lr in (0.2, 0.5)
            ],
        },
        {
            "key": "Morgan_FP_2048__RandomForest",
            "feature_set": "Morgan_FP_2048",
            "family": "RandomForest",
            "var_thresh": 0.01,
            "scale": False,
            "grid": [
                {"max_depth": md, "min_samples_leaf": msl}
                for md in (16, None)
                for msl in (2, 5)
            ],
        },
        {
            "key": "Hybrid_2D_FP__Ridge",
            "feature_set": "Hybrid_2D_FP",
            "family": "Ridge",
            "var_thresh": 0.01,
            "scale": True,
            "grid": [{"alpha": a} for a in (10.0, 50.0, 200.0, 1000.0)],
        },
        {
            "key": "Hybrid_2D_FP__SVR_RBF",
            "feature_set": "Hybrid_2D_FP",
            "family": "SVR_RBF",
            "var_thresh": 0.02,
            "scale": True,
            "grid": [{"C": c, "epsilon": 0.1} for c in (2.0, 8.0)],
        },
    ]


def select_best_params_inner_cv(
    X_outer_tr: np.ndarray,
    y_outer_tr: np.ndarray,
    spec: dict[str, Any],
    n_inner: int = 3,
) -> dict[str, Any]:
    inner_kf = KFold(n_splits=n_inner, shuffle=True, random_state=42)
    splits = list(inner_kf.split(X_outer_tr))

    if spec["family"] == "TanimotoKernelRidge":
        row_sums = np.sum(X_outer_tr * X_outer_tr, axis=1)
        dot = X_outer_tr @ X_outer_tr.T
        denom = row_sums[:, None] + row_sums[None, :] - dot
        K_full = np.where(denom > 1e-12, dot / np.maximum(denom, 1e-12), 0.0)
        best_rmse = float("inf")
        best_params = spec["grid"][0]
        for params in spec["grid"]:
            preds = np.zeros(len(y_outer_tr), dtype=np.float64)
            alpha = params["alpha"]
            for in_tr, in_val in splits:
                y_in = y_outer_tr[in_tr]
                mu = float(np.mean(y_in))
                K_sub = K_full[np.ix_(in_tr, in_tr)].copy()
                K_sub[np.diag_indices(len(in_tr))] += alpha
                dual = np.linalg.solve(K_sub, y_in - mu)
                preds[in_val] = np.clip(mu + K_full[np.ix_(in_val, in_tr)] @ dual, 0.0, 15.0)
            rmse = float(np.sqrt(mean_squared_error(y_outer_tr, preds)))
            if rmse < best_rmse:
                best_rmse = rmse
                best_params = params
        return best_params

    best_rmse = float("inf")
    best_params = spec["grid"][0]
    for params in spec["grid"]:
        preds = np.zeros(len(y_outer_tr), dtype=np.float64)
        for in_tr, in_val in splits:
            prep = TabularPreprocessor(variance_threshold=spec["var_thresh"], scale=spec["scale"])
            X_in_tr = prep.fit_transform(X_outer_tr[in_tr])
            X_in_val = prep.transform(X_outer_tr[in_val])
            est = make_estimator(spec["family"], params)
            est.fit(X_in_tr, y_outer_tr[in_tr])
            preds[in_val] = np.clip(est.predict(X_in_val), 0.0, 15.0)
        rmse = float(np.sqrt(mean_squared_error(y_outer_tr, preds)))
        if rmse < best_rmse:
            best_rmse = rmse
            best_params = params
    return best_params


def evaluate_nested_cv_and_test(
    X_train_raw: np.ndarray,
    y_train: np.ndarray,
    X_test_raw: np.ndarray,
    y_test: np.ndarray,
    spec: dict[str, Any],
) -> dict[str, Any]:
    outer_kf = KFold(n_splits=5, shuffle=True, random_state=42)
    oof_preds = np.zeros(len(y_train), dtype=np.float64)
    chosen_params_per_fold: list[dict[str, Any]] = []

    for out_tr, out_val in outer_kf.split(X_train_raw):
        best_p = select_best_params_inner_cv(X_train_raw[out_tr], y_train[out_tr], spec, n_inner=3)
        chosen_params_per_fold.append(best_p)
        prep = TabularPreprocessor(variance_threshold=spec["var_thresh"], scale=spec["scale"])
        X_tr_s = prep.fit_transform(X_train_raw[out_tr])
        X_val_s = prep.transform(X_train_raw[out_val])
        est = make_estimator(spec["family"], best_p)
        est.fit(X_tr_s, y_train[out_tr])
        oof_preds[out_val] = np.clip(est.predict(X_val_s), 0.0, 15.0)

    final_params = select_best_params_inner_cv(X_train_raw, y_train, spec, n_inner=5)
    full_prep = TabularPreprocessor(variance_threshold=spec["var_thresh"], scale=spec["scale"])
    X_tr_full = full_prep.fit_transform(X_train_raw)
    X_te_full = full_prep.transform(X_test_raw)
    full_est = make_estimator(spec["family"], final_params)
    full_est.fit(X_tr_full, y_train)
    test_preds = np.clip(full_est.predict(X_te_full), 0.0, 15.0)

    return {
        "key": spec["key"],
        "feature_set": spec["feature_set"],
        "family": spec["family"],
        "nested_cv_metrics": compute_regression_metrics(y_train, oof_preds),
        "test_metrics": compute_regression_metrics(y_test, test_preds),
        "oof_preds": oof_preds,
        "test_preds": test_preds,
        "final_params": final_params,
        "fold_params": chosen_params_per_fold,
        "preprocessor": full_prep,
        "estimator": full_est,
    }


def compute_physical_attributions(
    X_2d_train: np.ndarray,
    y_train: np.ndarray,
    alpha: float,
) -> list[dict[str, Any]]:
    outer_kf = KFold(n_splits=5, shuffle=True, random_state=42)
    fold_coefs: list[np.ndarray] = []
    for out_tr, _ in outer_kf.split(X_2d_train):
        prep = TabularPreprocessor(variance_threshold=0.0, scale=True)
        X_s = prep.fit_transform(X_2d_train[out_tr])
        est = Ridge(alpha=alpha)
        est.fit(X_s, y_train[out_tr])
        fold_coefs.append(est.coef_)

    prep_full = TabularPreprocessor(variance_threshold=0.0, scale=True)
    X_full_s = prep_full.fit_transform(X_2d_train)
    est_full = Ridge(alpha=alpha)
    est_full.fit(X_full_s, y_train)
    coef_stack = np.vstack(fold_coefs)
    coef_stds = np.std(coef_stack, axis=0)

    rows = []
    for idx, name in enumerate(CANONICAL_2D_COLS):
        beta = float(est_full.coef_[idx])
        rows.append(
            {
                "descriptor": name,
                "standardized_beta": round(beta, 5),
                "cv_fold_std": round(float(coef_stds[idx]), 5),
                "abs_beta": round(abs(beta), 5),
                "direction": "increases_potency" if beta >= 0.0 else "decreases_potency",
            }
        )
    rows.sort(key=lambda r: -r["abs_beta"])
    for rank, r in enumerate(rows, start=1):
        r["rank"] = rank
    return rows


def run_y_scrambling_control(
    X_train_raw: np.ndarray,
    y_train: np.ndarray,
    X_test_raw: np.ndarray,
    y_test: np.ndarray,
    spec: dict[str, Any],
    fixed_params: dict[str, Any],
) -> dict[str, Any]:
    runs = []
    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    for seed in Y_SCRAMBLE_SEEDS:
        rng = np.random.default_rng(seed)
        y_perm = rng.permutation(y_train)
        oof = np.zeros(len(y_perm), dtype=np.float64)
        for tr_i, val_i in kf.split(X_train_raw):
            prep = TabularPreprocessor(variance_threshold=spec["var_thresh"], scale=spec["scale"])
            X_tr_s = prep.fit_transform(X_train_raw[tr_i])
            X_val_s = prep.transform(X_train_raw[val_i])
            est = make_estimator(spec["family"], fixed_params)
            est.fit(X_tr_s, y_perm[tr_i])
            oof[val_i] = np.clip(est.predict(X_val_s), 0.0, 15.0)
        full_prep = TabularPreprocessor(variance_threshold=spec["var_thresh"], scale=spec["scale"])
        X_tr_full = full_prep.fit_transform(X_train_raw)
        X_te_full = full_prep.transform(X_test_raw)
        full_est = make_estimator(spec["family"], fixed_params)
        full_est.fit(X_tr_full, y_perm)
        te_pred = np.clip(full_est.predict(X_te_full), 0.0, 15.0)
        cv_m = compute_regression_metrics(y_perm, oof)
        te_m = compute_regression_metrics(y_test, te_pred)
        runs.append(
            {
                "seed": seed,
                "scrambled_cv_r2": cv_m["r2"],
                "scrambled_test_r2": te_m["r2"],
                "scrambled_test_rmse": te_m["rmse"],
                "scrambled_test_spearman": te_m["spearman_rho"],
            }
        )
    test_r2s = [r["scrambled_test_r2"] for r in runs]
    cv_r2s = [r["scrambled_cv_r2"] for r in runs]
    spearmans = [abs(r["scrambled_test_spearman"]) for r in runs]
    mean_cv = float(np.mean(cv_r2s))
    mean_test = float(np.mean(test_r2s))
    max_test = float(np.max(test_r2s))
    passed = bool(mean_cv <= 0.05 and mean_test <= 0.05 and max_test <= 0.10)
    return {
        "n_permutations": len(runs),
        "mean_scrambled_cv_r2": round(mean_cv, 4),
        "mean_scrambled_test_r2": round(mean_test, 4),
        "max_scrambled_test_r2": round(max_test, 4),
        "mean_abs_scrambled_test_spearman": round(float(np.mean(spearmans)), 4),
        "negative_control_passed": passed,
        "runs": runs,
    }


def train_and_evaluate(scratch_dir: Path, curated_dir: Path) -> None:
    seed_determinism()
    df_all = pd.read_parquet(curated_dir / "4a_qsar_datasets.parquet")
    summary_4a = json.loads((curated_dir / "4a_qsar_dataset_summary.json").read_text(encoding="utf-8"))

    models_dir = scratch_dir / "models"
    skill_dir = scratch_dir / "skill_models"
    models_dir.mkdir(parents=True, exist_ok=True)

    model_cards: dict[str, Any] = {}
    holdout_frames: list[pd.DataFrame] = []
    test_pred_by_target_ik: dict[str, dict[str, float]] = {}

    for target_symbol in TARGET_ORDER:
        t_df = df_all[df_all["target_symbol"] == target_symbol].copy().reset_index(drop=True)
        train_df = t_df[t_df["split"] == "train"].copy().reset_index(drop=True)
        test_df = t_df[t_df["split"] == "test"].copy().reset_index(drop=True)

        max_tr_yr = int(train_df["document_year"].max())
        min_te_yr = int(test_df["document_year"].min())
        if max_tr_yr >= min_te_yr:
            raise AssertionError(f"Temporal overlap on {target_symbol}: {max_tr_yr} >= {min_te_yr}")
        if set(train_df["inchikey"]) & set(test_df["inchikey"]):
            raise AssertionError(f"InChIKey overlap on {target_symbol}")

        X_tr_2d = train_df[list(CANONICAL_2D_COLS)].to_numpy(dtype=np.float64)
        X_te_2d = test_df[list(CANONICAL_2D_COLS)].to_numpy(dtype=np.float64)
        X_tr_fp = compute_morgan_2048_matrix(train_df["SMILES"].tolist())
        X_te_fp = compute_morgan_2048_matrix(test_df["SMILES"].tolist())
        X_tr_hyb = np.hstack([X_tr_2d, X_tr_fp])
        X_te_hyb = np.hstack([X_te_2d, X_te_fp])

        y_tr = train_df["pchembl_value"].to_numpy(dtype=np.float64)
        y_te = test_df["pchembl_value"].to_numpy(dtype=np.float64)

        feat_map = {
            "2D_PhysChem": (X_tr_2d, X_te_2d),
            "Morgan_FP_2048": (X_tr_fp, X_te_fp),
            "Hybrid_2D_FP": (X_tr_hyb, X_te_hyb),
        }

        specs = model_specs()
        evals: dict[str, dict[str, Any]] = {}
        for spec in specs:
            X_tr_cur, X_te_cur = feat_map[spec["feature_set"]]
            res = evaluate_nested_cv_and_test(X_tr_cur, y_tr, X_te_cur, y_te, spec)
            evals[spec["key"]] = res
            print(
                f"[{target_symbol}] {spec['key']:36s} | "
                f"CV_R2={res['nested_cv_metrics']['r2']:+.4f} CV_RMSE={res['nested_cv_metrics']['rmse']:.4f} | "
                f"Test_R2={res['test_metrics']['r2']:+.4f} Test_RMSE={res['test_metrics']['rmse']:.4f} "
                f"Rho={res['test_metrics']['spearman_rho']:+.4f}",
                flush=True,
            )

        mean_val = float(np.mean(y_tr))
        y_te_mean_pred = np.full(len(y_te), mean_val, dtype=np.float64)
        y_tr_mean_pred = np.full(len(y_tr), mean_val, dtype=np.float64)
        mean_baseline = {
            "name": "trivial_mean_baseline",
            "train_mean_pchembl": round(mean_val, 4),
            "nested_cv_metrics": compute_regression_metrics(y_tr, y_tr_mean_pred),
            "test_metrics": compute_regression_metrics(y_te, y_te_mean_pred),
            "test_classification": {
                "threshold_pchembl": ACTIVE_PCHEMBL_CUTOFF,
                "majority_class_active": bool(np.mean(y_tr >= ACTIVE_PCHEMBL_CUTOFF) >= 0.5),
                "train_active_prevalence": round(float(np.mean(y_tr >= ACTIVE_PCHEMBL_CUTOFF)), 4),
                "roc_auc": 0.5,
                "balanced_accuracy": 0.5,
                "brier_score": round(
                    float(
                        brier_score_loss(
                            (y_te >= ACTIVE_PCHEMBL_CUTOFF).astype(int),
                            np.full(len(y_te), float(np.mean(y_tr >= ACTIVE_PCHEMBL_CUTOFF))),
                        )
                    ),
                    4,
                ),
            },
        }

        physchem_eval = evals["2D_PhysChem__Ridge"]
        physchem_baseline = {
            "name": "physchem_2d_ridge_baseline",
            "selected_params": physchem_eval["final_params"],
            "nested_cv_metrics": physchem_eval["nested_cv_metrics"],
            "test_metrics": physchem_eval["test_metrics"],
            "test_classification": compute_classification_and_calibration(
                y_tr, physchem_eval["oof_preds"], y_te, physchem_eval["test_preds"]
            ),
        }

        winner_key = min(evals.keys(), key=lambda k: evals[k]["nested_cv_metrics"]["rmse"])
        winner = evals[winner_key]
        winner_spec = next(s for s in specs if s["key"] == winner_key)

        in_ad_mask = test_df["in_applicability_domain"].to_numpy(dtype=bool)
        fp_ad_mask = test_df["fp_in_domain"].to_numpy(dtype=bool)
        ood_mask = ~in_ad_mask

        winner_test_all = winner["test_metrics"]
        winner_test_in_ad = compute_regression_metrics(y_te[in_ad_mask], winner["test_preds"][in_ad_mask])
        winner_test_fp_in_ad = compute_regression_metrics(y_te[fp_ad_mask], winner["test_preds"][fp_ad_mask])
        winner_test_ood = compute_regression_metrics(y_te[ood_mask], winner["test_preds"][ood_mask])
        winner_cls = compute_classification_and_calibration(
            y_tr, winner["oof_preds"], y_te, winner["test_preds"]
        )

        beats_mean = bool(
            winner_test_all["rmse"] < mean_baseline["test_metrics"]["rmse"]
            and winner_test_all["r2"] > mean_baseline["test_metrics"]["r2"]
        )
        beats_physchem = bool(
            winner_test_all["rmse"] < physchem_baseline["test_metrics"]["rmse"]
            and winner_test_all["r2"] > physchem_baseline["test_metrics"]["r2"]
        )

        X_tr_win, X_te_win = feat_map[winner_spec["feature_set"]]
        y_scramble = run_y_scrambling_control(
            X_tr_win,
            y_tr,
            X_te_win,
            y_te,
            winner_spec,
            winner["final_params"],
        )

        attributions = compute_physical_attributions(
            X_tr_2d,
            y_tr,
            alpha=float(physchem_eval["final_params"]["alpha"]),
        )

        skill_metrics_path = skill_dir / f"{target_symbol}_metrics.json"
        skill_tukey_path = skill_dir / f"{target_symbol}_tukey.csv"
        skill_summary = None
        if skill_metrics_path.exists():
            sm = json.loads(skill_metrics_path.read_text(encoding="utf-8"))
            tukey_rows = (
                [
                    {k: (None if pd.isna(v) else v) for k, v in rec.items()}
                    for rec in pd.read_csv(skill_tukey_path).to_dict(orient="records")
                ]
                if skill_tukey_path.exists()
                else []
            )
            skill_summary = {
                "best_model_512bit": sm["held_out_test"]["best_model"],
                "test_r2": sm["held_out_test"]["r2"],
                "test_rmse": sm["held_out_test"]["rmse"],
                "test_spearman_rho": sm["held_out_test"]["spearman_rho"],
                "tukey_hsd_tiers": tukey_rows,
            }

        caveats = []
        if not beats_mean or not beats_physchem:
            caveats.append(
                f"{target_symbol} winning CV architecture ({winner_key}) did NOT outperform both baselines on the "
                f"time-held-out test split (beats_mean={beats_mean}, beats_physchem={beats_physchem}; "
                f"test_r2={winner_test_all['r2']})."
            )
        if not y_scramble["negative_control_passed"]:
            caveats.append(
                f"{target_symbol} FAILED the tightened y-scrambling negative control "
                f"(mean_cv={y_scramble['mean_scrambled_cv_r2']}, mean_test={y_scramble['mean_scrambled_test_r2']}, "
                f"max_test={y_scramble['max_scrambled_test_r2']} > 0.10); model is DISQUALIFIED from scoring/ranking."
            )
        model_passed_gate = bool(beats_mean and beats_physchem and y_scramble["negative_control_passed"])
        model_validation_status = (
            "passed_for_prospective_scoring"
            if model_passed_gate
            else "failed_disqualified_do_not_use_for_ranking"
        )
        if winner_test_in_ad["n"] == 0:
            caveats.append(
                f"Zero {target_symbol} time-held-out test molecules fell inside the combined applicability domain "
                f"(0/{len(test_df)} with Tanimoto >= {MIN_TANIMOTO_AD}); predictions represent severe scaffold extrapolation."
            )
        elif winner_test_ood["n"] > 0 and winner_test_ood["r2"] is not None:
            caveats.append(
                f"Out-of-AD test molecules (n={winner_test_ood['n']}) show degraded performance "
                f"(R2={winner_test_ood['r2']}, RMSE={winner_test_ood['rmse']}) vs in-AD (n={winner_test_in_ad['n']}, "
                f"R2={winner_test_in_ad['r2']}, RMSE={winner_test_in_ad['rmse']})."
            )
        if target_symbol == "TRPV1":
            agr = summary_4a["trpv1_ki_ic50_assay_agreement"]
            caveats.append(
                f"TRPV1 mixes IC50_receptor (n=2474) and Ki (n=952); across {agr['n_paired_ki_ic50']} overlapping "
                f"compounds Ki vs IC50 agreement is r={agr['pearson_r']}, MAE={agr['mae_pchembl']} pChEMBL units."
            )
        if target_symbol == "GPR55":
            caveats.append(
                "GPR55 has small sample size (N_train=104, N_test=44), mixes EC50/IC50 receptor functional readouts, "
                "and 2023 test compounds share <0.40 Tanimoto similarity to <=2021 training leads."
            )
        caveats.append("All QSAR outputs are in_silico predictions and cannot substitute for experimental assay measurements.")

        benchmark_table = [
            {
                "model_key": k,
                "feature_set": v["feature_set"],
                "family": v["family"],
                "selected_params": v["final_params"],
                "nested_cv_train": v["nested_cv_metrics"],
                "held_out_test": v["test_metrics"],
            }
            for k, v in sorted(evals.items(), key=lambda item: item[1]["nested_cv_metrics"]["rmse"])
        ]

        cutoff_yr = int(t_df["time_cutoff_year"].iloc[0])
        train_post_cutoff_count = (
            int((train_df["latest_document_year"] > cutoff_yr).sum())
            if "latest_document_year" in train_df.columns
            else 0
        )
        card = {
            "target_symbol": target_symbol,
            "target_chembl_id": str(t_df["target_chembl_id"].iloc[0]),
            "evidence_tier": "in_silico",
            "endpoint_class": None,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "source_id": f"4a_qsar_datasets:{target_symbol}:cutoff_{max_tr_yr}",
            "split_protocol": {
                "method": "chronological_split_no_test_compound_leakage",
                "split_key": "earliest_document_year",
                "time_cutoff_year": cutoff_yr,
                "n_train": int(len(train_df)),
                "n_test": int(len(test_df)),
                "train_year_min": int(train_df["document_year"].min()),
                "train_year_max": max_tr_yr,
                "test_year_min": min_te_yr,
                "test_year_max": int(test_df["document_year"].max()),
                "no_test_compound_leakage": True,
                "zero_inchikey_overlap": True,
                "train_labels_with_post_cutoff_documents": train_post_cutoff_count,
                "train_label_temporal_note": (
                    "Each compound label is the median across all curated documents; train compounds with later follow-up "
                    "documents embed post-cutoff measurements, while no test compound appears in train."
                ),
            },
            "selection_criterion": "minimum_outer_5fold_nested_cv_rmse_on_train_only",
            "winning_model_key": winner_key,
            "winning_feature_set": winner_spec["feature_set"],
            "winning_family": winner_spec["family"],
            "winning_hyperparameters": winner["final_params"],
            "winning_nested_cv_train": winner["nested_cv_metrics"],
            "winning_held_out_test_all": winner_test_all,
            "winning_held_out_test_in_ad": winner_test_in_ad,
            "winning_held_out_test_fp_in_ad": winner_test_fp_in_ad,
            "winning_held_out_test_ood": winner_test_ood,
            "winning_held_out_classification": winner_cls,
            "applicability_domain": summary_4a["targets"][target_symbol]["applicability_domain"],
            "baselines": {
                "trivial_mean": mean_baseline,
                "physchem_2d": physchem_baseline,
            },
            "beats_mean_baseline": beats_mean,
            "beats_physchem_baseline": beats_physchem,
            "model_passed_gate": model_passed_gate,
            "model_validation_status": model_validation_status,
            "y_scrambling_negative_control": y_scramble,
            "physical_descriptor_attribution": attributions,
            "skill_congeneric_ml_benchmark": skill_summary,
            "nested_cv_benchmark_table": benchmark_table,
            "caveats": caveats,
        }
        stamp_row_provenance(
            card,
            source_id=card["source_id"],
            evidence_tier="in_silico",
            endpoint_class=None,
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        model_cards[target_symbol] = card

        pred_map = dict(zip(test_df["inchikey"].tolist(), winner["test_preds"].tolist()))
        test_pred_by_target_ik[target_symbol] = pred_map

        h_df = test_df[
            [
                "target_symbol",
                "molecule_chembl_id",
                "inchikey",
                "SMILES",
                "document_year",
                "assay_type",
                "pchembl_value",
                "active_le_1000nm",
                "max_tanimoto_to_train",
                "desc_leverage",
                "fp_in_domain",
                "desc_in_domain",
                "in_applicability_domain",
            ]
        ].copy()
        h_df = h_df.rename(columns={"pchembl_value": "observed_pchembl"})
        h_df["predicted_pchembl"] = np.round(winner["test_preds"], 4)
        h_df["abs_error"] = np.round(np.abs(h_df["observed_pchembl"] - h_df["predicted_pchembl"]), 4)
        h_df["mean_baseline_pred"] = round(mean_val, 4)
        h_df["physchem_2d_pred"] = np.round(physchem_eval["test_preds"], 4)
        h_df["model_key"] = winner_key

        stamped_h_rows = []
        for rec in h_df.to_dict(orient="records"):
            stamp_row_provenance(
                rec,
                source_id=f"{target_symbol}:{rec['molecule_chembl_id']}:{winner_key}",
                evidence_tier="in_silico",
                endpoint_class=None,
                license_lane=LICENSE_LANE_PERMISSIVE,
            )
            stamped_h_rows.append(rec)
        holdout_frames.append(pd.DataFrame(stamped_h_rows))

        X_all_win = np.vstack([X_tr_win, X_te_win])
        y_all = np.concatenate([y_tr, y_te])
        max_prep = TabularPreprocessor(variance_threshold=winner_spec["var_thresh"], scale=winner_spec["scale"])
        X_all_s = max_prep.fit_transform(X_all_win)
        max_est = make_estimator(winner_spec["family"], winner["final_params"])
        max_est.fit(X_all_s, y_all)

        X_all_2d = np.vstack([X_tr_2d, X_te_2d])
        mu_2d = np.mean(X_all_2d, axis=0)
        sd_2d = np.std(X_all_2d, axis=0)
        sd_2d = np.where(sd_2d < 1e-8, 1.0, sd_2d)
        Z_all_2d = (X_all_2d - mu_2d) / sd_2d
        X_aug_2d = np.hstack([np.ones((Z_all_2d.shape[0], 1), dtype=np.float64), Z_all_2d])
        p_dim = X_aug_2d.shape[1]
        h_star_all = float(3.0 * p_dim / X_aug_2d.shape[0])
        xtx_inv_all = np.linalg.inv(X_aug_2d.T @ X_aug_2d + 1e-6 * np.eye(p_dim, dtype=np.float64))

        fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        all_smiles = train_df["SMILES"].tolist() + test_df["SMILES"].tolist()
        all_fps = [fp_gen.GetFingerprint(Chem.MolFromSmiles(s, sanitize=True)) for s in all_smiles]

        bundle = {
            "target_symbol": target_symbol,
            "model_key": winner_key,
            "feature_set": winner_spec["feature_set"],
            "family": winner_spec["family"],
            "model": max_est,
            "preprocessor": max_prep,
            "time_split_model": winner["estimator"],
            "time_split_preprocessor": winner["preprocessor"],
            "is_p_scale": True,
            "training_range": [float(np.min(y_all)), float(np.max(y_all))],
            "canonical_2d_cols": list(CANONICAL_2D_COLS),
            "ad_reference": {
                "all_fps": all_fps,
                "min_tanimoto": MIN_TANIMOTO_AD,
                "mu_2d": mu_2d,
                "sd_2d": sd_2d,
                "xtx_inv_2d": xtx_inv_all,
                "h_star_2d": h_star_all,
            },
        }
        if "phase4b_qsar_train" not in sys.modules:
            sys.modules["phase4b_qsar_train"] = sys.modules[__name__]
        for cls in (TanimotoKernelRidge, TabularPreprocessor):
            if cls.__module__ == "__main__":
                cls.__module__ = "phase4b_qsar_train"
        joblib.dump(bundle, models_dir / f"{target_symbol}_production_bundle.joblib")

    cnr2_all = df_all[df_all["target_symbol"] == "CNR2"].set_index("inchikey")
    cnr1_all = df_all[df_all["target_symbol"] == "CNR1"].set_index("inchikey")
    paired_train_iks = sorted(
        ik
        for ik in (set(cnr2_all.index) & set(cnr1_all.index))
        if cnr2_all.loc[ik, "split"] == "train" and cnr1_all.loc[ik, "split"] == "train"
    )
    paired_test_iks = sorted(
        ik
        for ik in (set(cnr2_all.index) & set(cnr1_all.index))
        if cnr2_all.loc[ik, "split"] == "test" and cnr1_all.loc[ik, "split"] == "test"
    )
    obs_delta_train = np.array(
        [
            float(cnr2_all.loc[ik, "pchembl_value"]) - float(cnr1_all.loc[ik, "pchembl_value"])
            for ik in paired_train_iks
        ],
        dtype=np.float64,
    )
    obs_delta = np.array(
        [
            float(cnr2_all.loc[ik, "pchembl_value"]) - float(cnr1_all.loc[ik, "pchembl_value"])
            for ik in paired_test_iks
        ],
        dtype=np.float64,
    )
    pred_delta = np.array(
        [
            test_pred_by_target_ik["CNR2"][ik] - test_pred_by_target_ik["CNR1"][ik]
            for ik in paired_test_iks
        ],
        dtype=np.float64,
    )
    sel_true_bin = (obs_delta >= 1.0).astype(int)
    sel_roc_auc = (
        round(float(roc_auc_score(sel_true_bin, pred_delta)), 4)
        if 0 < sel_true_bin.sum() < len(sel_true_bin)
        else None
    )

    paired_mean_train = float(np.mean(obs_delta_train))
    paired_mean_pred = np.full(len(obs_delta), paired_mean_train, dtype=np.float64)
    paired_mean_metrics = compute_regression_metrics(obs_delta, paired_mean_pred)

    X_paired_tr_2d = cnr2_all.loc[paired_train_iks, list(CANONICAL_2D_COLS)].to_numpy(dtype=np.float64)
    X_paired_te_2d = cnr2_all.loc[paired_test_iks, list(CANONICAL_2D_COLS)].to_numpy(dtype=np.float64)
    paired_spec_2d = {
        "family": "Ridge",
        "var_thresh": 0.0,
        "scale": True,
        "grid": [{"alpha": a} for a in (0.1, 1.0, 10.0, 100.0, 1000.0)],
    }
    paired_2d_params = select_best_params_inner_cv(X_paired_tr_2d, obs_delta_train, paired_spec_2d, n_inner=5)
    paired_2d_prep = TabularPreprocessor(variance_threshold=0.0, scale=True)
    X_paired_tr_s = paired_2d_prep.fit_transform(X_paired_tr_2d)
    X_paired_te_s = paired_2d_prep.transform(X_paired_te_2d)
    paired_2d_est = Ridge(alpha=float(paired_2d_params["alpha"]))
    paired_2d_est.fit(X_paired_tr_s, obs_delta_train)
    paired_2d_pred = paired_2d_est.predict(X_paired_te_s)
    paired_2d_metrics = compute_regression_metrics(obs_delta, paired_2d_pred)
    paired_2d_auc = (
        round(float(roc_auc_score(sel_true_bin, paired_2d_pred)), 4)
        if 0 < sel_true_bin.sum() < len(sel_true_bin)
        else None
    )

    paired_reg = compute_regression_metrics(obs_delta, pred_delta)
    paired_beats_mean = bool(
        paired_reg["rmse"] < paired_mean_metrics["rmse"] and paired_reg["r2"] > paired_mean_metrics["r2"]
    )
    paired_beats_physchem = bool(
        paired_reg["rmse"] < paired_2d_metrics["rmse"] and paired_reg["r2"] > paired_2d_metrics["r2"]
    )

    paired_holdout_metrics = {
        "description": "Strict time-held-out paired CB2-over-CB1 selectivity (both CNR2 and CNR1 document_year > 2016)",
        "n_paired_train": int(len(paired_train_iks)),
        "n_paired_holdout": int(len(paired_test_iks)),
        "selective_ge_10x_count": int(sel_true_bin.sum()),
        "regression_metrics": paired_reg,
        "selective_ge_10x_roc_auc": sel_roc_auc,
        "baselines": {
            "trivial_mean": {
                "name": "paired_selectivity_trivial_mean",
                "train_mean_delta_pki": round(paired_mean_train, 4),
                "test_metrics": paired_mean_metrics,
                "selective_ge_10x_roc_auc": 0.5,
            },
            "physchem_2d": {
                "name": "paired_selectivity_physchem_2d_ridge",
                "selected_params": paired_2d_params,
                "test_metrics": paired_2d_metrics,
                "selective_ge_10x_roc_auc": paired_2d_auc,
            },
        },
        "beats_mean_baseline": paired_beats_mean,
        "beats_physchem_baseline": paired_beats_physchem,
        "evidence_tier": "in_silico",
    }

    all_holdout_df = pd.concat(holdout_frames, ignore_index=True)
    all_holdout_df.to_parquet(curated_dir / "4b_qsar_holdout_predictions.parquet", index=False)

    doc_4b = {
        "schema_version": "1.0",
        "generated_utc": utc_now_iso(),
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_silico",
        "deterministic_seed": DETERMINISTIC_SEED,
        "scope_guardrail": "In silico predictions only. Cannot establish clinical efficacy, treatment, or experimental potency.",
        "source_dataset": "data/curated/4a_qsar_datasets.parquet",
        "holdout_predictions_parquet": "data/curated/4b_qsar_holdout_predictions.parquet",
        "models": model_cards,
        "cb2_over_cb1_paired_holdout": paired_holdout_metrics,
    }
    (curated_dir / "4b_qsar_models_and_metrics.json").write_text(
        json.dumps(doc_4b, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"4B_QSAR_TRAINING_OK targets={len(model_cards)} "
        f"paired_holdout_n={len(paired_test_iks)} paired_rho={paired_holdout_metrics['regression_metrics']['spearman_rho']}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Train nested-CV QSAR models and evaluate chronological holdouts.")
    parser.add_argument("--scratch-dir", type=Path, required=True)
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()
    train_and_evaluate(args.scratch_dir, args.curated_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())

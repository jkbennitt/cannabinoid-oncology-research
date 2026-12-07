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
import math
import random
import subprocess
import sys
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator, rdMMPA
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D
from rdkit.Chem.Scaffolds import MurckoScaffold

DETERMINISTIC_SEED = 20261206
GPR55_MODEL_STATUS = "failed_disqualified_do_not_use_for_ranking"
MIN_ELIGIBILITY_DELTA_PKI = 1.0
DISPLAY_DELTA_PKI_PLACES = 1

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
KERNELS_DIR = REPO_ROOT / "kernels"
for p in (SCRIPTS_DIR, KERNELS_DIR):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from common_provenance import CURATED_DIR, LICENSE_LANE_PERMISSIVE, stamp_row_provenance, utc_now_iso

VENDOR_SKILLS_ROOT = REPO_ROOT / "kernels" / "vendor" / "chemistry" / "skills"
CHEM_CORE_SCRIPTS = VENDOR_SKILLS_ROOT / "cheminformatics_core" / "scripts"
PREDICT_POTENCY_SCRIPT = VENDOR_SKILLS_ROOT / "cheminformatics_ml" / "scripts" / "predict_potency.py"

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


def seed_determinism(seed: int = DETERMINISTIC_SEED) -> None:
    random.seed(seed)
    np.random.seed(seed)


def round_sigfigs(val: float, sig: int = 2) -> float:
    if val == 0.0 or not np.isfinite(val):
        return float(val)
    return float(f"{float(val):.{sig}g}")


def build_selectivity_uncertainty(paired_holdout_rmse: float) -> dict[str, Any]:
    cap = math.floor(3.0 * paired_holdout_rmse * 10.0) / 10.0
    return {
        "paired_holdout_rmse": round(paired_holdout_rmse, 4),
        "delta_pki_cap": cap,
        "tier_1x_rmse": round(paired_holdout_rmse, 1),
        "tier_2x_rmse": round(2.0 * paired_holdout_rmse, 1),
        "tier_3x_rmse": cap,
        "cap_rule": "floor(3 * paired_holdout_rmse * 10) / 10",
        "tier_rule": "round(k * paired_holdout_rmse, 1), k=1,2; tier_3 equals cap",
    }


def clamp_delta_pki(delta_pki: float, uncertainty: dict[str, Any]) -> float:
    cap = float(uncertainty["delta_pki_cap"])
    return min(max(float(delta_pki), -cap), cap)


def display_delta_pki(delta_pki: float) -> float:
    return round(float(delta_pki), DISPLAY_DELTA_PKI_PLACES)


def selectivity_tier(delta_pki: float, uncertainty: dict[str, Any]) -> str:
    if delta_pki >= float(uncertainty["tier_3x_rmse"]):
        return "predicted_selectivity_ge_3x_heldout_rmse"
    if delta_pki >= float(uncertainty["tier_2x_rmse"]):
        return "predicted_selectivity_ge_2x_heldout_rmse"
    if delta_pki >= float(uncertainty["tier_1x_rmse"]):
        return "predicted_selectivity_ge_1x_heldout_rmse"
    return "predicted_selectivity_below_1x_heldout_rmse"


def load_core_helpers() -> tuple[Any, Any, Any]:
    s = str(CHEM_CORE_SCRIPTS)
    if s not in sys.path:
        sys.path.insert(0, s)
    from descriptors import compute_standard_descriptors
    from filter_catalogs import get_filter_catalog
    from standardize_physiological_ionization import standardize_to_ph74

    return compute_standard_descriptors, get_filter_catalog, standardize_to_ph74


def pack_bits_hex(on_bits: list[int], n_words: int) -> str:
    n_bits = n_words * 64
    words = [0] * n_words
    for b in on_bits:
        idx = int(b) % n_bits
        words[idx // 64] |= 1 << (idx % 64)
    return "".join(f"{w:016x}" for w in words)


def single_cut_fragments(mol: Chem.Mol, min_core_heavies: int = 10) -> list[tuple[str, str]]:
    parent_ha = mol.GetNumHeavyAtoms()
    if parent_ha < min_core_heavies + 1:
        return []
    frags = rdMMPA.FragmentMol(mol, maxCuts=1, maxCutBonds=20)
    out: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for core, chains in frags:
        if core is not None or chains is None:
            continue
        parts = Chem.MolToSmiles(chains).split(".")
        if len(parts) != 2:
            continue
        m0 = Chem.MolFromSmiles(parts[0])
        m1 = Chem.MolFromSmiles(parts[1])
        if m0 is None or m1 is None:
            continue
        ha0, ha1 = m0.GetNumHeavyAtoms(), m1.GetNumHeavyAtoms()
        if ha0 >= ha1:
            core_smi, sub_smi, c_ha, s_ha = parts[0], parts[1], ha0, ha1
        else:
            core_smi, sub_smi, c_ha, s_ha = parts[1], parts[0], ha1, ha0
        if c_ha >= min_core_heavies and s_ha <= 12 and c_ha > s_ha and "[*:1]" in core_smi and "[*:1]" in sub_smi:
            key = (core_smi, sub_smi)
            if key not in seen:
                seen.add(key)
                out.append(key)
    return out


def recombine_core_and_rhs(core_smi: str, rhs_smi: str) -> Chem.Mol | None:
    if core_smi.count("[*:1]") != 1 or rhs_smi.count("[*:1]") != 1:
        return None
    core_mol = Chem.MolFromSmiles(core_smi)
    rhs_mol = Chem.MolFromSmiles(rhs_smi)
    if core_mol is None or rhs_mol is None:
        return None
    prod = Chem.molzip(core_mol, rhs_mol)
    if prod is None:
        return None
    if Chem.MolToSmiles(prod).count(".") > 0 or "*" in Chem.MolToSmiles(prod):
        return None
    status = Chem.SanitizeMol(prod, catchErrors=True)
    if status != Chem.SanitizeFlags.SANITIZE_NONE:
        return None
    return prod


def load_advancing_parents(curated_dir: Path) -> list[dict[str, Any]]:
    d3a = json.loads((curated_dir / "3a_compound_library.json").read_text(encoding="utf-8"))
    d3c = json.loads((curated_dir / "3c_admet_physchem.json").read_text(encoding="utf-8"))
    d3d = json.loads((curated_dir / "3d_synthesis_precedents.json").read_text(encoding="utf-8"))
    d3f = json.loads((curated_dir / "3f_gate2_filter_results.json").read_text(encoding="utf-8"))

    lib_by_id = {r["id"]: r for r in d3a["compounds"]}
    admet_named_by_id = {r["id"]: r for r in d3c["named_compounds_admet"]}
    admet_series_by_cid = {r["molecule_chembl_id"]: r for r in d3c["top_cb2_series_admet"]}
    synth_by_id = {r["target_id"]: r for r in d3d["synthesis_precedents"]}

    parents: list[dict[str, Any]] = []
    seen_ik: set[str] = set()

    for row in d3f["named_compound_decisions"]:
        if row["verdict"] != "advance":
            continue
        cid = row["compound_id"]
        ad = admet_named_by_id[cid]
        lib = lib_by_id[cid]
        syn = synth_by_id.get(cid, {})
        ik = str(row["inchikey"])
        if ik in seen_ik:
            continue
        seen_ik.add(ik)
        parents.append(
            {
                "parent_id": cid,
                "parent_name": row["name"],
                "parent_source_class": f"named_{row['tier']}",
                "parent_inchikey": ik,
                "parent_smiles": ad["isomeric_smiles"],
                "parent_cb2_ki_nm": row.get("cb2_median_nm"),
                "parent_cb1_ki_nm": row.get("cb1_median_nm"),
                "parent_selectivity": row.get("cb2_over_cb1_selectivity"),
                "parent_cns_mpo": float(row["cns_mpo"]),
                "parent_sa_score": float(row["sa_score"]),
                "parent_has_pubchem_vendors": bool(row.get("has_pubchem_chemical_vendors", False)),
                "parent_ord_hits": int(syn.get("ord_hit_count", 0)),
                "parent_patent_hits": int(syn.get("google_patents_hit_count", 0))
                + int(syn.get("pubchem_patent_xref_count", 0)),
                "parent_source_id": str(lib["source_id"]),
            }
        )

    for row in d3f["top_cb2_series_decisions"]:
        if row["verdict"] != "advance":
            continue
        cid = row["molecule_chembl_id"]
        ad = admet_series_by_cid[cid]
        syn = synth_by_id.get(cid, {})
        ik = str(row["inchikey"])
        if ik in seen_ik:
            continue
        seen_ik.add(ik)
        parents.append(
            {
                "parent_id": cid,
                "parent_name": cid,
                "parent_source_class": "chembl_top50_cb2_series",
                "parent_inchikey": ik,
                "parent_smiles": ad["isomeric_smiles"],
                "parent_cb2_ki_nm": row.get("cnr2_ki_nm"),
                "parent_cb1_ki_nm": row.get("cnr1_ki_nm"),
                "parent_selectivity": row.get("cb2_over_cb1_selectivity"),
                "parent_cns_mpo": float(row["cns_mpo"]),
                "parent_sa_score": float(row["sa_score"]),
                "parent_has_pubchem_vendors": False,
                "parent_ord_hits": int(syn.get("ord_hit_count", 0)),
                "parent_patent_hits": int(syn.get("google_patents_hit_count", 0))
                + int(syn.get("pubchem_patent_xref_count", 0)),
                "parent_source_id": str(row["source_id"]),
            }
        )

    return parents


def score_with_bundle(
    bundle: dict[str, Any],
    X_2d: np.ndarray,
    X_fp: np.ndarray,
    cand_fps: list[Any],
) -> dict[str, Any]:
    fset = bundle["feature_set"]
    if fset == "2D_PhysChem":
        X_raw = X_2d
    elif fset == "Morgan_FP_2048":
        X_raw = X_fp
    else:
        X_raw = np.hstack([X_2d, X_fp])

    X_s = bundle["preprocessor"].transform(X_raw)
    preds = np.clip(bundle["model"].predict(X_s), 0.0, 15.0)

    ad_ref = bundle["ad_reference"]
    train_fps = ad_ref["all_fps"]
    max_tanimoto = np.array(
        [max(DataStructs.BulkTanimotoSimilarity(fp, train_fps)) for fp in cand_fps],
        dtype=np.float64,
    )
    Z = (X_2d - ad_ref["mu_2d"]) / ad_ref["sd_2d"]
    X_aug = np.hstack([np.ones((Z.shape[0], 1), dtype=np.float64), Z])
    leverages = np.sum((X_aug @ ad_ref["xtx_inv_2d"]) * X_aug, axis=1)
    fp_in = max_tanimoto >= float(ad_ref["min_tanimoto"])
    desc_in = leverages <= float(ad_ref["h_star_2d"])
    in_ad = fp_in & desc_in

    lo, hi = bundle["training_range"]
    extrapolated = (preds < lo) | (preds > hi)

    return {
        "pred": preds,
        "max_tanimoto": max_tanimoto,
        "desc_leverage": leverages,
        "fp_in_ad": fp_in,
        "desc_in_ad": desc_in,
        "in_ad": in_ad,
        "extrapolated": extrapolated,
    }


def build_query_references(parents: list[dict[str, Any]]) -> list[dict[str, Any]]:
    fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    refs = []
    for p in parents:
        cb2 = p["parent_cb2_ki_nm"]
        sel = p["parent_selectivity"]
        is_named_cb2 = p["parent_id"] in {"jwh_133", "hu_308", "hu_910", "am1241", "gw405833", "b_caryophyllene"}
        is_potent_series = cb2 is not None and cb2 <= 25.0 and sel is not None and sel >= 50.0
        if not (is_named_cb2 or is_potent_series):
            continue
        mol = Chem.MolFromSmiles(p["parent_smiles"], sanitize=True)
        if mol is None:
            continue
        morgan_bits = list(fp_gen.GetFingerprint(mol).GetOnBits())
        pharm_bits = list(Generate.Gen2DFingerprint(mol, Gobbi_Pharm2D.factory).GetOnBits())
        refs.append(
            {
                "query_id": p["parent_id"],
                "query_name": p["parent_name"],
                "cns_mpo": p["parent_cns_mpo"],
                "cb2_ki_nm": cb2,
                "selectivity": sel,
                "morgan_fp_hex": pack_bits_hex(morgan_bits, 32),
                "pharmacophore_fp_hex": pack_bits_hex(pharm_bits, 4),
            }
        )
    return refs


def enumerate_and_score(scratch_dir: Path, curated_dir: Path) -> None:
    seed_determinism()
    compute_standard_descriptors, get_filter_catalog, standardize_to_ph74 = load_core_helpers()

    df_3b = pd.read_parquet(curated_dir / "3b_chembl_congeneric_series.parquet")
    known_inchikeys = set(df_3b["inchikey"].astype(str).tolist())
    d3a = json.loads((curated_dir / "3a_compound_library.json").read_text(encoding="utf-8"))
    known_inchikeys.update(str(r["inchikey"]) for r in d3a["compounds"])

    parents = load_advancing_parents(curated_dir)
    d4c = json.loads((curated_dir / "4c_selectivity_mmpa.json").read_text(encoding="utf-8"))
    d4b = json.loads((curated_dir / "4b_qsar_models_and_metrics.json").read_text(encoding="utf-8"))
    if d4b["models"]["GPR55"]["model_validation_status"] != GPR55_MODEL_STATUS:
        raise ValueError("GPR55 model status changed; review shortlist suppression before regeneration")
    uncertainty = build_selectivity_uncertainty(
        float(d4b["cb2_over_cb1_paired_holdout"]["regression_metrics"]["rmse"])
    )

    all_transforms = [
        t for t in d4c["all_recurring_transforms"] if t["mean_delta_selectivity_log"] >= 0.25
    ]
    exact_by_lhs: dict[str, list[dict[str, Any]]] = {}
    for t in all_transforms:
        exact_by_lhs.setdefault(t["lhs_r"], []).append(t)

    cns_rhs = []
    seen_rhs: set[str] = set()
    for t in d4c["top_cns_compatible_transforms"]:
        if t["rhs_r"] not in seen_rhs and t["rhs_heavy_atoms"] <= 10:
            seen_rhs.add(t["rhs_r"])
            cns_rhs.append(("cns_compatible", t))
    periph_rhs = []
    for t in d4c["top_peripheral_restricted_transforms"]:
        if t["rhs_r"] not in seen_rhs and t["rhs_heavy_atoms"] <= 10:
            seen_rhs.add(t["rhs_r"])
            periph_rhs.append(("peripheral_restricted", t))
    polar_rhs = []
    for t in sorted(all_transforms, key=lambda x: (-x["mean_delta_tpsa"], -x["mean_delta_selectivity_log"])):
        if t["mean_delta_tpsa"] > 5.0 and t["rhs_r"] not in seen_rhs and t["rhs_heavy_atoms"] <= 10:
            seen_rhs.add(t["rhs_r"])
            polar_rhs.append(("peripheral_polar_tpsa", t))
        if len(polar_rhs) >= 25:
            break

    curated_rhs_pool = cns_rhs + periph_rhs + polar_rhs

    seen_virtual_ik: dict[str, dict[str, Any]] = {}
    raw_attempts = 0
    excluded_known = 0
    duplicate_virtual = 0

    for parent in parents:
        p_mol = Chem.MolFromSmiles(parent["parent_smiles"], sanitize=True)
        if p_mol is None:
            raise ValueError(f"Invalid parent SMILES for {parent['parent_id']}")
        frags = single_cut_fragments(p_mol, min_core_heavies=10)
        if not frags:
            continue

        for core_smi, sub_smi in frags:
            for t in exact_by_lhs.get(sub_smi, []):
                raw_attempts += 1
                prod = recombine_core_and_rhs(core_smi, t["rhs_r"])
                if prod is None:
                    continue
                ik = Chem.MolToInchiKey(prod)
                if ik in known_inchikeys:
                    excluded_known += 1
                    continue
                if ik in seen_virtual_ik:
                    duplicate_virtual += 1
                    continue
                seen_virtual_ik[ik] = {
                    "inchikey": ik,
                    "isomeric_smiles": Chem.MolToSmiles(prod, isomericSmiles=True, canonical=True),
                    "mol": prod,
                    "parent": parent,
                    "transform": t,
                    "core_smiles": core_smi,
                    "replaced_lhs": sub_smi,
                    "generation_mode": "exact_mmpa_transform",
                    "regime_pool": ",".join(t["regimes"]),
                }

        for core_smi, sub_smi in frags[:4]:
            for pool_label, t in curated_rhs_pool:
                if t["rhs_r"] == sub_smi:
                    continue
                raw_attempts += 1
                prod = recombine_core_and_rhs(core_smi, t["rhs_r"])
                if prod is None:
                    continue
                ik = Chem.MolToInchiKey(prod)
                if ik in known_inchikeys:
                    excluded_known += 1
                    continue
                if ik in seen_virtual_ik:
                    duplicate_virtual += 1
                    continue
                seen_virtual_ik[ik] = {
                    "inchikey": ik,
                    "isomeric_smiles": Chem.MolToSmiles(prod, isomericSmiles=True, canonical=True),
                    "mol": prod,
                    "parent": parent,
                    "transform": t,
                    "core_smiles": core_smi,
                    "replaced_lhs": sub_smi,
                    "generation_mode": "curated_mmpa_rhs_recombination",
                    "regime_pool": pool_label,
                }

    pains_cat = get_filter_catalog(include_pains=True, include_brenk=False, include_nih=False)
    brenk_cat = get_filter_catalog(include_pains=False, include_brenk=True, include_nih=False)
    fp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    filtered_pains = 0
    filtered_sa = 0
    filtered_physchem = 0

    clean_candidates: list[dict[str, Any]] = []
    cand_fps: list[Any] = []
    cand_fp_mat: list[np.ndarray] = []

    sorted_iks = sorted(seen_virtual_ik.keys())
    for idx, ik in enumerate(sorted_iks):
        entry = seen_virtual_ik[ik]
        mol = entry["mol"]
        pains_matches = pains_cat.GetMatches(mol)
        if len(pains_matches) > 0:
            filtered_pains += 1
            continue
        desc = compute_standard_descriptors(mol, style="short", include_sa_score=True)
        sa_score = float(desc["SA_Score"])
        mw = float(desc["MW"])
        clogp = float(desc["cLogP"])
        if sa_score > 5.0:
            filtered_sa += 1
            continue
        if mw < 180.0 or mw > 650.0 or clogp < -0.5 or clogp > 6.5:
            filtered_physchem += 1
            continue

        brenk_matches = brenk_cat.GetMatches(mol)
        ph74_res = standardize_to_ph74(entry["isomeric_smiles"])
        ph74_charge = int(ph74_res.get("formal_charge", 0))
        ph74_class = str(ph74_res.get("ionization_class", "neutral"))
        murcko = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol), isomericSmiles=False, canonical=True)

        fp = fp_gen.GetFingerprint(mol)
        fp_arr = fp_gen.GetFingerprintAsNumPy(mol)
        morgan_hex = pack_bits_hex(list(fp.GetOnBits()), 32)
        pharm_bits = list(Generate.Gen2DFingerprint(mol, Gobbi_Pharm2D.factory).GetOnBits())
        pharm_hex = pack_bits_hex(pharm_bits, 4)

        parent = entry["parent"]
        t = entry["transform"]
        cand_id = f"vcan_{len(clean_candidates) + 1:05d}"

        row = {
            "candidate_id": cand_id,
            "inchikey": ik,
            "isomeric_smiles": entry["isomeric_smiles"],
            "murcko_scaffold_smiles": murcko,
            "is_virtual_analogue": True,
            "generation_mode": entry["generation_mode"],
            "regime_pool": entry["regime_pool"],
            "parent_id": parent["parent_id"],
            "parent_name": parent["parent_name"],
            "parent_source_class": parent["parent_source_class"],
            "parent_inchikey": parent["parent_inchikey"],
            "parent_has_pubchem_vendors": parent["parent_has_pubchem_vendors"],
            "parent_ord_hits": parent["parent_ord_hits"],
            "parent_patent_hits": parent["parent_patent_hits"],
            "mmpa_transform_id": t["transform_id"],
            "mmpa_transform": t["transform"],
            "mmpa_n_pairs": int(t["n_pairs"]),
            "mmpa_mean_delta_selectivity": float(t["mean_delta_selectivity_log"]),
            "core_smiles": entry["core_smiles"],
            "replaced_lhs": entry["replaced_lhs"],
            "added_rhs": t["rhs_r"],
            "cns_mpo": float(desc["CNS_MPO"]),
            "ph74_formal_charge": ph74_charge,
            "ph74_ionization_class": ph74_class,
            "pains_alerts": 0,
            "brenk_alerts": int(len(brenk_matches)),
            "morgan_fp_hex": morgan_hex,
            "pharmacophore_fp_hex": pharm_hex,
            "source_id": f"{parent['parent_source_id']}+{t['transform_id']}",
        }
        for col in CANONICAL_2D_COLS:
            row[col] = float(desc[col])

        clean_candidates.append(row)
        cand_fps.append(fp)
        cand_fp_mat.append(fp_arr)

    if not clean_candidates:
        raise RuntimeError("No clean virtual analogues survived med-chem filtering")

    cand_df = pd.DataFrame(clean_candidates)
    X_2d = cand_df[list(CANONICAL_2D_COLS)].to_numpy(dtype=np.float64)
    X_fp = np.vstack(cand_fp_mat).astype(np.float32)

    models_dir = scratch_dir / "models"
    scores: dict[str, dict[str, Any]] = {}
    for target in ("CNR2", "CNR1", "GPR55", "TRPV1"):
        bundle = joblib.load(models_dir / f"{target}_production_bundle.joblib")
        scores[target] = score_with_bundle(bundle, X_2d, X_fp, cand_fps)

    cand_df["pred_cnr2_pki"] = np.round(scores["CNR2"]["pred"], 4)
    cand_df["pred_cnr2_ki_nm"] = [
        round_sigfigs(10.0 ** (9.0 - float(v)), 2) for v in scores["CNR2"]["pred"]
    ]
    cand_df["pred_cnr1_pki"] = np.round(scores["CNR1"]["pred"], 4)
    cand_df["pred_cnr1_ki_nm"] = [
        round_sigfigs(10.0 ** (9.0 - float(v)), 2) for v in scores["CNR1"]["pred"]
    ]
    raw_delta_pki = [
        clamp_delta_pki(float(cb2) - float(cb1), uncertainty)
        for cb2, cb1 in zip(scores["CNR2"]["pred"], scores["CNR1"]["pred"], strict=True)
    ]
    display_delta_arr = [display_delta_pki(value) for value in raw_delta_pki]
    cand_df["pred_cb2_over_cb1_delta_pki_unrounded"] = raw_delta_pki
    cand_df["pred_cb2_over_cb1_delta_pki"] = display_delta_arr
    cand_df["pred_cb2_over_cb1_delta_pki_capped"] = True
    cand_df["pred_cb2_over_cb1_selectivity_tier"] = [
        selectivity_tier(float(d), uncertainty) for d in display_delta_arr
    ]
    cand_df["pred_gpr55_pactivity"] = np.round(scores["GPR55"]["pred"], 4)
    cand_df["pred_trpv1_pactivity"] = np.round(scores["TRPV1"]["pred"], 4)

    cand_df["cnr2_max_tanimoto"] = np.round(scores["CNR2"]["max_tanimoto"], 4)
    cand_df["cnr1_max_tanimoto"] = np.round(scores["CNR1"]["max_tanimoto"], 4)
    cand_df["gpr55_max_tanimoto"] = np.round(scores["GPR55"]["max_tanimoto"], 4)
    cand_df["trpv1_max_tanimoto"] = np.round(scores["TRPV1"]["max_tanimoto"], 4)
    cand_df["cnr2_desc_leverage"] = np.round(scores["CNR2"]["desc_leverage"], 6)
    cand_df["cnr2_in_ad"] = scores["CNR2"]["in_ad"]
    cand_df["cnr1_in_ad"] = scores["CNR1"]["in_ad"]
    cand_df["gpr55_in_ad"] = scores["GPR55"]["in_ad"]
    cand_df["trpv1_in_ad"] = scores["TRPV1"]["in_ad"]
    cand_df["in_applicability_domain"] = scores["CNR2"]["in_ad"] & scores["CNR1"]["in_ad"]
    cand_df["extrapolated_beyond_train"] = (
        scores["CNR2"]["extrapolated"] | scores["CNR1"]["extrapolated"]
    )

    skill_cnr2_bundle = scratch_dir / "skill_models" / "CNR2" / "pchembl_value_maxdata_model.joblib"
    skill_crosscheck_summary = {"executed": False}
    if skill_cnr2_bundle.exists():
        top_slice = cand_df.sort_values("pred_cb2_over_cb1_delta_pki", ascending=False).head(50)
        in_csv = scratch_dir / "skill_predict_input.csv"
        out_csv = scratch_dir / "skill_predict_output.csv"
        top_slice[["candidate_id", "isomeric_smiles"]].rename(
            columns={"isomeric_smiles": "SMILES"}
        ).to_csv(in_csv, index=False)
        subprocess.run(
            [
                "uv",
                "run",
                str(PREDICT_POTENCY_SCRIPT),
                "--model_path",
                str(skill_cnr2_bundle),
                "--input_csv",
                str(in_csv),
                "--smiles_col",
                "SMILES",
                "--id_col",
                "candidate_id",
                "--output_csv",
                str(out_csv),
                "--min_tanimoto",
                "0.40",
            ],
            cwd=REPO_ROOT,
            check=True,
        )
        skill_out = pd.read_csv(out_csv)
        pred_col = [c for c in skill_out.columns if c.startswith("Predicted_")][0]
        merged_cc = top_slice[["candidate_id", "pred_cnr2_pki"]].merge(
            skill_out[["candidate_id", pred_col]], on="candidate_id"
        )
        corr = float(merged_cc["pred_cnr2_pki"].corr(merged_cc[pred_col], method="spearman"))
        skill_crosscheck_summary = {
            "executed": True,
            "n_top_checked": int(len(merged_cc)),
            "spearman_corr_tanimoto_kr_vs_512bit_svr": round(corr, 4),
        }

    stamped_rows = []
    for rec in cand_df.to_dict(orient="records"):
        stamp_row_provenance(
            rec,
            source_id=rec["source_id"],
            evidence_tier="in_silico",
            endpoint_class=None,
            license_lane=LICENSE_LANE_PERMISSIVE,
        )
        stamped_rows.append(rec)

    final_df = pd.DataFrame(stamped_rows)
    final_df.to_parquet(curated_dir / "4d_enumerated_analogues.parquet", index=False)

    query_refs = build_query_references(parents)
    rust_candidates = []
    for rec in stamped_rows:
        rust_candidates.append(
            {
                "candidate_id": rec["candidate_id"],
                "inchikey": rec["inchikey"],
                "isomeric_smiles": rec["isomeric_smiles"],
                "murcko_scaffold_smiles": rec["murcko_scaffold_smiles"],
                "generation_mode": rec["generation_mode"],
                "parent_id": rec["parent_id"],
                "parent_name": rec["parent_name"],
                "parent_has_pubchem_vendors": rec["parent_has_pubchem_vendors"],
                "parent_ord_hits": rec["parent_ord_hits"],
                "parent_patent_hits": rec["parent_patent_hits"],
                "mmpa_transform_id": rec["mmpa_transform_id"],
                "mmpa_transform": rec["mmpa_transform"],
                "mmpa_n_pairs": rec["mmpa_n_pairs"],
                "mmpa_mean_delta_selectivity": rec["mmpa_mean_delta_selectivity"],
                "pred_cnr2_pki": rec["pred_cnr2_pki"],
                "pred_cnr2_ki_nm": rec["pred_cnr2_ki_nm"],
                "pred_cnr1_pki": rec["pred_cnr1_pki"],
                "pred_cnr1_ki_nm": rec["pred_cnr1_ki_nm"],
                "pred_cb2_over_cb1_delta_pki": rec["pred_cb2_over_cb1_delta_pki"],
                "pred_cb2_over_cb1_delta_pki_unrounded": rec["pred_cb2_over_cb1_delta_pki_unrounded"],
                "pred_cb2_over_cb1_selectivity_tier": rec["pred_cb2_over_cb1_selectivity_tier"],
                "pred_gpr55_pactivity": None,
                "pred_trpv1_pactivity": rec["pred_trpv1_pactivity"],
                "gpr55_in_ad": bool(rec["gpr55_in_ad"]),
                "in_applicability_domain": bool(rec["in_applicability_domain"]),
                "cnr2_max_tanimoto": rec["cnr2_max_tanimoto"],
                "cnr1_max_tanimoto": rec["cnr1_max_tanimoto"],
                "mw": rec["MW"],
                "clogp": rec["cLogP"],
                "tpsa": rec["TPSA"],
                "hbd": int(rec["HBD"]),
                "hba": int(rec["HBA"]),
                "rotb": int(rec["RotB"]),
                "cns_mpo": rec["cns_mpo"],
                "sa_score": rec["SA_Score"],
                "pains_alerts": int(rec["pains_alerts"]),
                "brenk_alerts": int(rec["brenk_alerts"]),
                "ph74_formal_charge": int(rec["ph74_formal_charge"]),
                "ph74_ionization_class": rec["ph74_ionization_class"],
                "morgan_fp_hex": rec["morgan_fp_hex"],
                "pharmacophore_fp_hex": rec["pharmacophore_fp_hex"],
                "source_id": rec["source_id"],
            }
        )

    rust_input = {
        "schema_version": "1.0",
        "generated_utc": utc_now_iso(),
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_silico",
        "selectivity_uncertainty": uncertainty,
        "gpr55_model_status": GPR55_MODEL_STATUS,
        "query_references": query_refs,
        "candidates": rust_candidates,
    }
    (scratch_dir / "rust_screen_input.json").write_text(
        json.dumps(rust_input, ensure_ascii=False),
        encoding="utf-8",
    )

    cns_eligible_approx = int(
        (
            final_df["in_applicability_domain"]
            & (final_df["cns_mpo"] >= 4.0)
            & (final_df["cLogP"] <= 4.5)
            & (final_df["TPSA"] <= 90.0)
            & (final_df["SA_Score"] <= 4.5)
            & (final_df["pred_cnr2_pki"] >= 7.0)
            & (final_df["pred_cb2_over_cb1_delta_pki_unrounded"] >= MIN_ELIGIBILITY_DELTA_PKI)
        ).sum()
    )
    periph_eligible_approx = int(
        (
            final_df["in_applicability_domain"]
            & (final_df["cns_mpo"] < 3.5)
            & (final_df["TPSA"] >= 70.0)
            & (final_df["SA_Score"] <= 4.5)
            & (final_df["pred_cnr2_pki"] >= 7.0)
            & (final_df["pred_cb2_over_cb1_delta_pki_unrounded"] >= MIN_ELIGIBILITY_DELTA_PKI)
        ).sum()
    )

    summary_4d = {
        "schema_version": "1.0",
        "generated_utc": utc_now_iso(),
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "evidence_tier": "in_silico",
        "deterministic_seed": DETERMINISTIC_SEED,
        "output_parquet": "data/curated/4d_enumerated_analogues.parquet",
        "funnel": {
            "advancing_parents_loaded": int(len(parents)),
            "curated_rhs_pool_size": int(len(curated_rhs_pool)),
            "raw_recombination_attempts": int(raw_attempts),
            "excluded_already_in_3a_or_3b": int(excluded_known),
            "deduplicated_virtual_inchikeys": int(duplicate_virtual),
            "unique_novel_virtual_structures": int(len(seen_virtual_ik)),
            "rejected_pains_alerts": int(filtered_pains),
            "rejected_sa_score_gt_5": int(filtered_sa),
            "rejected_physchem_bounds": int(filtered_physchem),
            "clean_virtual_analogues": int(len(final_df)),
        },
        "generation_mode_counts": final_df["generation_mode"].value_counts().to_dict(),
        "applicability_domain_counts": {
            "in_combined_cb2_cb1_ad": int(final_df["in_applicability_domain"].sum()),
            "out_of_combined_ad": int((~final_df["in_applicability_domain"]).sum()),
            "extrapolated_beyond_train": int(final_df["extrapolated_beyond_train"].sum()),
        },
        "context_precheck_eligible_counts": {
            "gbm_cns_eligible": cns_eligible_approx,
            "peripheral_brca_paad_eligible": periph_eligible_approx,
        },
        "descriptor_summary": {
            "sa_score_median": round(float(final_df["SA_Score"].median()), 3),
            "cns_mpo_median": round(float(final_df["cns_mpo"].median()), 3),
            "clogp_median": round(float(final_df["cLogP"].median()), 3),
            "tpsa_median": round(float(final_df["TPSA"].median()), 3),
        },
        "query_reference_count": int(len(query_refs)),
        "selectivity_uncertainty": uncertainty,
        "selectivity_tier_counts": final_df["pred_cb2_over_cb1_selectivity_tier"].value_counts().to_dict(),
        "gpr55_model_status": GPR55_MODEL_STATUS,
        "gpr55_prediction_suppressed_in_shortlist": True,
        "skill_predict_potency_crosscheck": skill_crosscheck_summary,
    }
    (curated_dir / "4d_enumeration_summary.json").write_text(
        json.dumps(summary_4d, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"4D_ENUMERATION_OK clean={len(final_df)} in_ad={int(final_df['in_applicability_domain'].sum())} "
        f"gbm_eligible={cns_eligible_approx} periph_eligible={periph_eligible_approx}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Enumerate and score virtual analogues from Gate-2 leads and MMPA transforms.")
    parser.add_argument("--scratch-dir", type=Path, required=True)
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()
    enumerate_and_score(args.scratch_dir, args.curated_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())

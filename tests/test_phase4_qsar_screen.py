from __future__ import annotations

import copy
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import common_provenance as cp
import verify_phase4_integrity as v4


class Phase4QsarScreeningIntegrityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.curated = REPO_ROOT / "data" / "curated"
        cls.progress, cls.loaded = v4.verify_phase4_manifest_and_progress(cls.curated)
        cls.dossier_text = (REPO_ROOT / "dossiers" / "phase4_qsar_screening.md").read_text(encoding="utf-8")

    def test_phase4_integrity_passes_end_to_end(self) -> None:
        v4.verify_phase4_baseline_unmodified(self.progress)
        v4.verify_model_cards(
            self.loaded["4a_qsar_dataset_summary.json"],
            self.loaded["4b_qsar_models_and_metrics.json"],
        )
        v4.verify_mmpa(self.loaded["4c_selectivity_mmpa.json"])
        v4.verify_shortlist(self.loaded["4e_rust_screened_shortlist.json"])
        v4.verify_dossier(
            self.loaded["4b_qsar_models_and_metrics.json"],
            self.loaded["4c_selectivity_mmpa.json"],
            self.loaded["4e_rust_screened_shortlist.json"],
            self.dossier_text,
        )

    def test_rejects_temporal_split_leakage(self) -> None:
        d4a = copy.deepcopy(self.loaded["4a_qsar_dataset_summary.json"])
        d4b = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        d4b["models"]["CNR2"]["split_protocol"]["train_year_max"] = 2017
        d4b["models"]["CNR2"]["provenance_sha256"] = cp.canonical_row_sha256(d4b["models"]["CNR2"])
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b)

    def test_recomputes_and_rejects_falsified_baseline_verdicts(self) -> None:
        d4a = copy.deepcopy(self.loaded["4a_qsar_dataset_summary.json"])
        d4b_flip_mean = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        d4b_flip_mean["models"]["GPR55"]["beats_mean_baseline"] = True
        d4b_flip_mean["models"]["GPR55"]["provenance_sha256"] = cp.canonical_row_sha256(
            d4b_flip_mean["models"]["GPR55"]
        )
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b_flip_mean)

        d4b_flip_2d = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        d4b_flip_2d["models"]["CNR2"]["beats_physchem_baseline"] = False
        d4b_flip_2d["models"]["CNR2"]["provenance_sha256"] = cp.canonical_row_sha256(
            d4b_flip_2d["models"]["CNR2"]
        )
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b_flip_2d)

    def test_rejects_missing_or_falsified_paired_selectivity_baselines(self) -> None:
        d4a = copy.deepcopy(self.loaded["4a_qsar_dataset_summary.json"])
        d4b_missing = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        del d4b_missing["cb2_over_cb1_paired_holdout"]["baselines"]["physchem_2d"]
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b_missing)

        d4b_bad_flag = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        d4b_bad_flag["cb2_over_cb1_paired_holdout"]["beats_mean_baseline"] = False
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b_bad_flag)

    def test_rejects_failed_y_scrambling_or_falsified_gate_status(self) -> None:
        d4a = copy.deepcopy(self.loaded["4a_qsar_dataset_summary.json"])
        d4b_gpr = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        d4b_gpr["models"]["GPR55"]["y_scrambling_negative_control"]["negative_control_passed"] = True
        d4b_gpr["models"]["GPR55"]["provenance_sha256"] = cp.canonical_row_sha256(d4b_gpr["models"]["GPR55"])
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b_gpr)

        d4b_ys = copy.deepcopy(self.loaded["4b_qsar_models_and_metrics.json"])
        d4b_ys["models"]["CNR2"]["y_scrambling_negative_control"]["mean_scrambled_test_r2"] = 0.75
        d4b_ys["models"]["CNR2"]["provenance_sha256"] = cp.canonical_row_sha256(d4b_ys["models"]["CNR2"])
        with self.assertRaises(AssertionError):
            v4.verify_model_cards(d4a, d4b_ys)

    def test_rejects_fold_point_estimate_high_sigfig_ki_or_nonzero_gpr55_weight(self) -> None:
        d4e_fold = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_fold["shortlist"][0]["pred_cb2_over_cb1_fold"] = 1000000.0
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_fold)

        d4e_sigfig = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_sigfig["shortlist"][0]["pred_cnr2_ki_nm"] = 0.2143
        d4e_sigfig["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_sigfig["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_sigfig)

        d4e_gpr = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_gpr["gpr55_scoring_weight"] = 0.10
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_gpr)

    def test_rejects_missing_peripheral_context_or_in_vitro_tier_on_predictions(self) -> None:
        d4e_ctx = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_ctx["context_summaries"] = [
            s for s in d4e_ctx["context_summaries"] if s["context"] != "TCGA-PAAD"
        ]
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_ctx)

        d4e_tier = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_tier["shortlist"][0]["evidence_tier"] = "in_vitro"
        d4e_tier["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_tier["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_tier)

    def test_rejects_noncommercial_license_lane(self) -> None:
        d4e_lane = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_lane["shortlist"][0]["license_lane"] = "non_commercial_exploratory"
        d4e_lane["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_lane["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_lane)


if __name__ == "__main__":
    unittest.main()

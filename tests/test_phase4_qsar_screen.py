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
        cls.paired_rmse = float(
            cls.loaded["4b_qsar_models_and_metrics.json"]["cb2_over_cb1_paired_holdout"]["regression_metrics"]["rmse"]
        )
        cls.dossier_text = (REPO_ROOT / "dossiers" / "phase4_qsar_screening.md").read_text(encoding="utf-8")

    def test_phase4_integrity_passes_end_to_end(self) -> None:
        v4.verify_phase4_baseline_unmodified(self.progress)
        v4.verify_model_cards(
            self.loaded["4a_qsar_dataset_summary.json"],
            self.loaded["4b_qsar_models_and_metrics.json"],
        )
        v4.verify_mmpa(self.loaded["4c_selectivity_mmpa.json"])
        v4.verify_shortlist(self.loaded["4e_rust_screened_shortlist.json"], self.paired_rmse)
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
            v4.verify_shortlist(d4e_fold, self.paired_rmse)

        d4e_sigfig = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_sigfig["shortlist"][0]["pred_cnr2_ki_nm"] = 0.2143
        d4e_sigfig["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_sigfig["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_sigfig, self.paired_rmse)

        d4e_gpr = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_gpr["gpr55_scoring_weight"] = 0.10
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_gpr, self.paired_rmse)

    def test_rejects_missing_peripheral_context_or_in_vitro_tier_on_predictions(self) -> None:
        d4e_ctx = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_ctx["context_summaries"] = [
            s for s in d4e_ctx["context_summaries"] if s["context"] != "TCGA-PAAD"
        ]
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_ctx, self.paired_rmse)

        d4e_tier = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_tier["shortlist"][0]["evidence_tier"] = "in_vitro"
        d4e_tier["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_tier["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_tier, self.paired_rmse)

    def test_rejects_noncommercial_license_lane(self) -> None:
        d4e_lane = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_lane["shortlist"][0]["license_lane"] = "non_commercial_exploratory"
        d4e_lane["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_lane["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_lane, self.paired_rmse)

    def test_delta_cap_and_error_scaled_tiers_recompute(self) -> None:
        d4e = self.loaded["4e_rust_screened_shortlist.json"]
        uncertainty = v4.build_selectivity_uncertainty(self.paired_rmse)
        self.assertEqual(uncertainty, d4e["selectivity_uncertainty"])
        self.assertAlmostEqual(uncertainty["delta_pki_cap"], 2.8)
        tiers = set()
        for row in d4e["shortlist"]:
            raw_delta = float(row["pred_cb2_over_cb1_delta_pki_unrounded"])
            delta = float(row["pred_cb2_over_cb1_delta_pki"])
            self.assertLessEqual(abs(raw_delta), uncertainty["delta_pki_cap"])
            self.assertLessEqual(abs(delta), uncertainty["delta_pki_cap"])
            self.assertEqual(delta, round(delta, 1))
            expected = v4.expected_selectivity_tier(raw_delta, uncertainty)
            self.assertEqual(row["pred_cb2_over_cb1_selectivity_tier"], expected)
            tiers.add(expected)
            self.assertIsNone(row["pred_gpr55_pactivity"])
        self.assertEqual(
            tiers,
            {
                "predicted_selectivity_ge_3x_heldout_rmse",
                "predicted_selectivity_ge_2x_heldout_rmse",
            },
        )

    def test_rejects_uncapped_delta_or_published_gpr55(self) -> None:
        d4e_delta = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_delta["shortlist"][0]["pred_cb2_over_cb1_delta_pki"] = 6.7
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_delta, self.paired_rmse)

        d4e_gpr = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_gpr["shortlist"][0]["pred_gpr55_pactivity"] = 6.2
        d4e_gpr["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_gpr["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_gpr, self.paired_rmse)

    def test_vendored_phase4_dependency_graph_is_hermetic(self) -> None:
        v4.verify_vendored_phase4_dependencies()
        vendor_py = list((REPO_ROOT / "kernels" / "vendor" / "chemistry" / "skills").rglob("*.py"))
        self.assertEqual(len(vendor_py), 12)
        for p in vendor_py:
            rel = p.relative_to(REPO_ROOT).as_posix()
            self.assertIn(rel, v4.VENDORED_ENGINE_SHA256)
            self.assertIn("Modified from upstream Chemistry plugin 1.0.2", p.read_text(encoding="utf-8"))
        for rel in (
            "kernels/phase4a_dataset_assembly.py",
            "kernels/phase4b_qsar_train.py",
            "kernels/phase4c_selectivity_mmpa.py",
            "kernels/phase4d_analogue_enumeration.py",
            "scripts/pipeline_4b_qsar_train.py",
        ):
            self.assertNotIn(".gemini", (REPO_ROOT / rel).read_text(encoding="utf-8"))

    def test_rejects_band_edge_tier_mismatch_and_4d_digest_or_score_drift(self) -> None:
        d4e_tier = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        for row in d4e_tier["shortlist"]:
            if abs(float(row["pred_cb2_over_cb1_delta_pki_unrounded"]) - 2.7841) < 0.01:
                row["pred_cb2_over_cb1_selectivity_tier"] = "predicted_selectivity_ge_3x_heldout_rmse"
                row["provenance_sha256"] = cp.canonical_row_sha256(row)
                break
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_tier, self.paired_rmse)

        d4e_4d_sha = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_4d_sha["input_4d_parquet_sha256"] = "0" * 64
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_4d_sha, self.paired_rmse)

        d4e_drift = copy.deepcopy(self.loaded["4e_rust_screened_shortlist.json"])
        d4e_drift["shortlist"][0]["gbm_context"]["composite_score"] = round(
            float(d4e_drift["shortlist"][0]["gbm_context"]["composite_score"]) + 0.0001,
            4,
        )
        d4e_drift["shortlist"][0]["provenance_sha256"] = cp.canonical_row_sha256(d4e_drift["shortlist"][0])
        with self.assertRaises(AssertionError):
            v4.verify_shortlist(d4e_drift, self.paired_rmse)

    def test_rejects_overclaimed_temporal_or_membership_dossier_claims(self) -> None:
        with self.assertRaises(AssertionError):
            v4.verify_dossier(
                self.loaded["4b_qsar_models_and_metrics.json"],
                self.loaded["4c_selectivity_mmpa.json"],
                self.loaded["4e_rust_screened_shortlist.json"],
                self.dossier_text.replace("no test-compound leakage", "zero temporal overlap"),
            )
        with self.assertRaises(AssertionError):
            v4.verify_dossier(
                self.loaded["4b_qsar_models_and_metrics.json"],
                self.loaded["4c_selectivity_mmpa.json"],
                self.loaded["4e_rust_screened_shortlist.json"],
                self.dossier_text.replace("cannot change eligibility", "cannot change shortlist membership"),
            )

    def test_mmpa_positive_control_sources_are_patents(self) -> None:
        pc = self.loaded["4c_selectivity_mmpa.json"]["positive_control"]
        docs = pc["source_documents"]
        self.assertEqual([d["doc_type"] for d in docs], ["PATENT", "PATENT"])
        self.assertEqual([d["patent_id"] for d in docs], ["US-11214548-B2", "US-9944606-B2"])
        self.assertIn("mirrored_patent_representative_values", pc["assay_format_caveat"])

    def test_cheminformatics_ml_license_has_no_process_note(self) -> None:
        text = (REPO_ROOT / ".licenses" / "cheminformatics_ml_LICENSE.txt").read_text(encoding="utf-8")
        self.assertFalse(text.startswith("Notified user"))
        self.assertIn("BSD 3-Clause License", text)


if __name__ == "__main__":
    unittest.main()

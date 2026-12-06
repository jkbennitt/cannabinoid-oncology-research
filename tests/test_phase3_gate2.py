from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import pipeline_3f_gate2_filter as p3f
import verify_gate2_integrity as v2


class Phase3Gate2IntegrityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.curated = REPO_ROOT / "data" / "curated"
        cls.progress, cls.loaded = v2.verify_phase3_provenance_and_manifest(cls.curated)

    def test_gate2_integrity_verifier_passes_end_to_end(self) -> None:
        v2.verify_scientific_controls_and_rules(self.loaded)
        gate2_md = (REPO_ROOT / "docs" / "gate_decisions" / "gate2.md").read_text(encoding="utf-8")
        dossier_md = (REPO_ROOT / "dossiers" / "gate2_specificity_filter.md").read_text(encoding="utf-8")
        v2.verify_gate2_decision_record(
            self.progress,
            self.loaded["3b_bioactivity_curated.json"],
            self.loaded["3f_gate2_filter_results.json"],
            self.loaded["3g_citation_audit_summary.json"],
            gate2_md,
            dossier_md,
        )

    def test_gate2_verdicts_recompute_from_rules_without_pinned_counts(self) -> None:
        d3b = self.loaded["3b_bioactivity_curated.json"]
        d3c = self.loaded["3c_admet_physchem.json"]
        d3f = self.loaded["3f_gate2_filter_results.json"]
        admet_by_id = {a["id"]: a for a in d3c["named_compounds_admet"]}
        self.assertNotIn("IC50_receptor", p3f.DIRECT_TARGET_ASSAYS)

        recomputed_row_verdicts: dict[str, str] = {}
        for row in d3b["named_target_measurements"]:
            if row["target_category"] != "pharmacodynamic" or not row["exact_measurement"]:
                continue
            verdict, _ = p3f.evaluate_gate2_row(
                assay_type=row["assay_type"],
                value_nm=float(row["value_nm"]),
                antagonist_or_ko_verified=False,
                normal_cell_selectivity_index=None,
                pains_alerts=admet_by_id[row["compound_id"]]["pains_alerts"],
            )
            recomputed_row_verdicts[row["record_id"]] = verdict
        for row in d3b["cellular_oncology_measurements"]:
            self.assertEqual(row["assay_type"], "IC50_cell")
            verdict, _ = p3f.evaluate_gate2_row(
                assay_type=row["assay_type"],
                value_nm=float(row["value_nm"]),
                antagonist_or_ko_verified=bool(row["antagonist_or_ko_verified"]),
                normal_cell_selectivity_index=row["normal_cell_selectivity_index"],
                pains_alerts=admet_by_id[row["compound_id"]]["pains_alerts"],
            )
            recomputed_row_verdicts[row["record_id"]] = verdict
        self.assertEqual(d3f["row_verdicts"], recomputed_row_verdicts)

    def test_gate2_cellular_si_branch_and_strict_assay_types(self) -> None:
        si_boundary_reject, _ = p3f.evaluate_gate2_row(
            assay_type="IC50_cell",
            value_nm=4500.0,
            antagonist_or_ko_verified=True,
            normal_cell_selectivity_index=3.0,
            pains_alerts=0,
        )
        self.assertEqual(si_boundary_reject, "reject")

        si_pass, _ = p3f.evaluate_gate2_row(
            assay_type="IC50_cell",
            value_nm=4500.0,
            antagonist_or_ko_verified=True,
            normal_cell_selectivity_index=3.01,
            pains_alerts=0,
        )
        self.assertEqual(si_pass, "pass")

        no_si_reject, _ = p3f.evaluate_gate2_row(
            assay_type="IC50_cell",
            value_nm=4500.0,
            antagonist_or_ko_verified=True,
            normal_cell_selectivity_index=None,
            pains_alerts=0,
        )
        self.assertEqual(no_si_reject, "reject")

        no_rescue_reject, _ = p3f.evaluate_gate2_row(
            assay_type="IC50_cell",
            value_nm=4500.0,
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=5.0,
            pains_alerts=0,
        )
        self.assertEqual(no_rescue_reject, "reject")

        ic50_rec_reject, _ = p3f.evaluate_gate2_row(
            assay_type="IC50_receptor",
            value_nm=445.0,
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=None,
            pains_alerts=0,
        )
        self.assertEqual(ic50_rec_reject, "reject")

        ec50_pass, _ = p3f.evaluate_gate2_row(
            assay_type="EC50_receptor",
            value_nm=1000.0,
            antagonist_or_ko_verified=False,
            normal_cell_selectivity_index=None,
            pains_alerts=0,
        )
        self.assertEqual(ec50_pass, "pass")

    def test_peripheral_decision_is_rule_derived_within_band_and_unlocked(self) -> None:
        g2 = self.progress["gates"]["gate2"]
        periph = g2["peripheral"]
        qcomp = g2["frozen_scores"]["peripheral_comparison"]
        recomputed = p3f.derive_peripheral_decision(qcomp["TCGA-PAAD"], qcomp["TCGA-BRCA"])
        self.assertEqual(g2["status"], "pending_maintainer_approval")
        self.assertEqual(periph["lock"], "unlocked_pending_maintainer_approval")
        self.assertIsNone(g2["decided_by"])
        self.assertEqual(periph["disposition"], recomputed["disposition"])
        self.assertEqual(periph["recommended_pick"], recomputed["recommended_pick"])
        self.assertTrue(periph["recommended_pick"] is None or periph["recommended_pick"] in periph["candidates"])
        self.assertEqual(periph["ddi_ici_differentiator_leader"], recomputed["ddi_ici_differentiator_leader"])
        self.assertEqual(g2["cns_lock"]["gdc_project"], "TCGA-GBM")
        self.assertEqual(g2["cns_lock"]["status"], "locked")

    def test_gate1_decision_record_remains_present_and_locked(self) -> None:
        g1 = self.progress["gates"]["gate1"]
        self.assertEqual(g1["gate_id"], "gate1")
        self.assertEqual(g1["status"], "passed_provisional")
        self.assertEqual(g1["cns_lock"]["gdc_project"], "TCGA-GBM")
        self.assertEqual(g1["peripheral"]["disposition"], "provisional_no_hard_lock")
        raw = json.loads((self.curated / "PROGRESS.json").read_text(encoding="utf-8"))
        self.assertEqual(raw["gates"]["gate1"], g1)


if __name__ == "__main__":
    unittest.main()

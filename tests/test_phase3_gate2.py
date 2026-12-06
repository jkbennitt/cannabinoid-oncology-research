from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import pipeline_3b_bioactivity as p3b
import pipeline_3f_gate2_filter as p3f
import verify_gate2_integrity as v2


def synthetic_metrics(**overrides):
    values = {
        "gate1_4comp_no_safety": 60.0,
        "gate1_5comp_with_safety": 60.0,
        "regimen_ddi_compatibility": 0.60,
        "bulk_tcga_rna_subscore": 0.70,
        "tcga_cnr2_p90_rsem": 10.0,
        "tcga_gpr55_med_rsem": 10.0,
        "tcga_trpv2_med_rsem": 200.0,
        "tcga_pparg_med_rsem": 100.0,
        "in_vivo_antagonist_rescue_library_count": 0,
        "in_vivo_antagonist_rescue_library_refs": [],
        "in_vivo_pathway_studies_count": 0,
        "in_vitro_rescue_studies_count": 0,
        "target_axes_evidenced": [],
        "count_interpretation": "curated_rows_only_not_systematic_review",
    }
    values.update(overrides)
    return values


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

    def test_peripheral_decision_recorded_within_band_no_lock(self) -> None:
        g2 = self.progress["gates"]["gate2"]
        periph = g2["peripheral"]
        qcomp = g2["frozen_scores"]["peripheral_comparison"]
        recomputed = p3f.derive_peripheral_decision(qcomp["TCGA-PAAD"], qcomp["TCGA-BRCA"])
        independent = v2.independently_derive_peripheral_decision(qcomp["TCGA-PAAD"], qcomp["TCGA-BRCA"])
        self.assertEqual(g2["status"], v2.GATE2_PASSED_WITHIN_BAND)
        self.assertIsInstance(g2["decided_by"], str)
        self.assertTrue(g2["decided_by"].strip())
        self.assertIsInstance(g2["decision_utc"], str)
        self.assertTrue(g2["decision_utc"].strip())
        self.assertEqual(periph["disposition"], v2.PERIPHERAL_NO_LOCK_CARRIED_JOINTLY)
        self.assertEqual(periph["lock"], v2.PERIPHERAL_UNLOCKED_BY_MAINTAINER)
        self.assertIsNone(periph["recommended_pick"])
        self.assertEqual(periph["carried_to"], v2.PERIPHERAL_CARRIED_TO)
        self.assertEqual(periph["carried_candidates"], list(v2.PERIPHERAL_CARRIED_CANDIDATES))
        self.assertEqual(periph["carried_candidates"], periph["candidates"])
        self.assertEqual(recomputed["disposition"], v2.RULE_WITHIN_BAND_DISPOSITION)
        self.assertIsNone(recomputed["recommended_pick"])
        self.assertEqual(independent["disposition"], recomputed["disposition"])
        self.assertIsNone(independent["recommended_pick"])
        self.assertEqual(periph["recommended_pick"], recomputed["recommended_pick"])
        for key in (
            "recommended_pick",
            "alternate",
            "ddi_ici_differentiator_leader",
            "gate1_4comp_and_invivo_rescue_leader",
            "gate1_4comp_leader",
            "gate1_5comp_leader",
            "bulk_rna_leader",
            "in_vivo_rescue_leader",
            "sensitivity_band_5comp_points",
        ):
            self.assertEqual(periph[key], independent[key])
        v2.verify_recommendation_rationale(
            qcomp["TCGA-PAAD"],
            qcomp["TCGA-BRCA"],
            g2["frozen_scores"]["recommendation_rationale"],
        )
        self.assertEqual(g2["cns_lock"]["gdc_project"], "TCGA-GBM")
        self.assertEqual(g2["cns_lock"]["status"], "locked")

    def test_peripheral_decision_independent_on_synthetic_boundaries(self) -> None:
        cases = [
            (
                synthetic_metrics(
                    gate1_4comp_no_safety=70.0,
                    gate1_5comp_with_safety=70.0,
                    regimen_ddi_compatibility=0.65,
                    bulk_tcga_rna_subscore=0.75,
                    in_vivo_antagonist_rescue_library_count=1,
                    in_vivo_antagonist_rescue_library_refs=["PMID:1"],
                ),
                synthetic_metrics(
                    gate1_4comp_no_safety=60.0,
                    gate1_5comp_with_safety=60.0,
                    regimen_ddi_compatibility=0.60,
                    bulk_tcga_rna_subscore=0.70,
                ),
                "recommended_pending_maintainer_approval",
                "TCGA-PAAD",
            ),
            (
                synthetic_metrics(
                    gate1_4comp_no_safety=60.0,
                    gate1_5comp_with_safety=60.0,
                    regimen_ddi_compatibility=0.60,
                    bulk_tcga_rna_subscore=0.70,
                ),
                synthetic_metrics(
                    gate1_4comp_no_safety=70.0,
                    gate1_5comp_with_safety=70.0,
                    regimen_ddi_compatibility=0.65,
                    bulk_tcga_rna_subscore=0.75,
                    in_vivo_antagonist_rescue_library_count=1,
                    in_vivo_antagonist_rescue_library_refs=["PMID:2"],
                ),
                "recommended_pending_maintainer_approval",
                "TCGA-BRCA",
            ),
            (
                synthetic_metrics(
                    gate1_4comp_no_safety=60.0,
                    gate1_5comp_with_safety=67.0,
                ),
                synthetic_metrics(
                    gate1_4comp_no_safety=65.0,
                    gate1_5comp_with_safety=65.0,
                ),
                "within_band_pending_maintainer_approval",
                None,
            ),
            (
                synthetic_metrics(),
                synthetic_metrics(),
                "within_band_pending_maintainer_approval",
                None,
            ),
        ]
        for paad, brca, expected_disposition, expected_pick in cases:
            generated = p3f.derive_peripheral_decision(paad, brca)
            independent = v2.independently_derive_peripheral_decision(paad, brca)
            for key in (
                "disposition",
                "recommended_pick",
                "alternate",
                "ddi_ici_differentiator_leader",
                "gate1_4comp_and_invivo_rescue_leader",
                "gate1_4comp_leader",
                "gate1_5comp_leader",
                "bulk_rna_leader",
                "in_vivo_rescue_leader",
                "sensitivity_band_5comp_points",
            ):
                self.assertEqual(generated[key], independent[key])
            self.assertEqual(generated["disposition"], expected_disposition)
            self.assertEqual(generated["recommended_pick"], expected_pick)
            v2.verify_recommendation_rationale(
                paad,
                brca,
                generated["recommendation_rationale"],
            )

    def test_recommendation_rationale_direction_flips_with_numbers(self) -> None:
        paad = synthetic_metrics(
            gate1_4comp_no_safety=70.0,
            gate1_5comp_with_safety=70.0,
            regimen_ddi_compatibility=0.55,
            bulk_tcga_rna_subscore=0.65,
        )
        brca = synthetic_metrics(
            gate1_4comp_no_safety=60.0,
            gate1_5comp_with_safety=60.0,
            regimen_ddi_compatibility=0.65,
            bulk_tcga_rna_subscore=0.75,
            in_vivo_antagonist_rescue_library_count=1,
            in_vivo_antagonist_rescue_library_refs=["PMID:2"],
        )
        rationale = p3f.derive_peripheral_decision(paad, brca)["recommendation_rationale"]
        self.assertIn("TCGA-PAAD leads Gate 1 4-component score", rationale)
        self.assertIn("TCGA-PAAD leads Gate 1 5-component safety-adjusted score", rationale)
        self.assertIn("TCGA-BRCA leads regimen DDI/ICI compatibility", rationale)
        self.assertIn("TCGA-BRCA leads bulk TCGA target RNA subscore", rationale)
        self.assertIn("TCGA-BRCA leads in-vivo antagonist-rescued library studies", rationale)
        self.assertNotIn("TCGA-PAAD leads on the real regimen DDI/ICI differentiator", rationale)
        v2.verify_recommendation_rationale(paad, brca, rationale)

    def test_pathway_source_definitions_match_review_corrections(self) -> None:
        d3b = self.loaded["3b_bioactivity_curated.json"]
        curated = {row["record_id"]: row for row in d3b["preclinical_pathway_evidence"]}
        source = {row["record_id"]: row for row in p3b.PRECLINICAL_PATHWAY_EVIDENCE}
        for record_id in (
            "paad_carracedo_2006_invitro_rescue",
            "brca_qamri_2009_invivo_cb2_rescue",
            "brca_perez_gomez_2015_her2_caveat",
        ):
            self.assertEqual(source[record_id]["model_summary"], curated[record_id]["model_summary"])
            self.assertEqual(source[record_id]["notes"], curated[record_id]["provenance"]["notes"])
            expected_endpoint = source[record_id].get("endpoint_class", "antitumor")
            self.assertEqual(curated[record_id]["endpoint_class"], expected_endpoint)
        self.assertTrue(source["paad_carracedo_2006_invitro_rescue"]["fulltext_verified"])
        self.assertTrue(source["brca_qamri_2009_invivo_cb2_rescue"]["fulltext_verified"])
        self.assertFalse(curated["brca_perez_gomez_2015_her2_caveat"]["include_in_antitumor_pathway_counts"])

    def test_cellular_branch_b_is_unexercised_in_curated_data(self) -> None:
        d3f = self.loaded["3f_gate2_filter_results.json"]
        evidence = d3f["cellular_rescue_si_evidence"]
        self.assertEqual(evidence["curated_cell_line_ic50_records"], 6)
        self.assertEqual(evidence["records_with_antagonist_or_ko_rescue"], 0)
        self.assertEqual(evidence["records_with_rescue_and_si_gt_3"], 0)
        self.assertEqual(evidence["records_passing_cellular_branch"], 0)
        self.assertFalse(evidence["branch_b_exercised"])
        self.assertEqual(evidence["advanceable_shortlist_basis"], "receptor_potency_only")
        gate2_md = (REPO_ROOT / "docs" / "gate_decisions" / "gate2.md").read_text(encoding="utf-8")
        dossier_md = (REPO_ROOT / "dossiers" / "gate2_specificity_filter.md").read_text(encoding="utf-8")
        for text in (gate2_md, dossier_md):
            self.assertIn("branch (b) is unexercised", text)
            self.assertIn("receptor-potency only", text)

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

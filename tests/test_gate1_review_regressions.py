from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CURATED = REPO_ROOT / "data" / "curated"
sys.path.insert(0, str(REPO_ROOT / "scripts"))

from verify_gate1_integrity import verify_gate1_decision_record
from pipeline_2e_gate1_score import (
    PERIPHERAL_PAIR,
    PERIPHERAL_STATUS_PROVISIONAL,
    REQUIRED_SENSITIVITY_CASES,
    SEPARATION_WITHIN_SENSITIVITY_BAND,
    SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
    build_ranking_document,
    peripheral_leaders_in_record,
    separation_from_leaders,
)


def load_json(name: str):
    return json.loads((CURATED / name).read_text(encoding="utf-8"))


class Gate1ReviewRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.literature = load_json("1c_literature_mechanisms_ici.json")
        cls.by_pmid = {row.get("pmid"): row for row in cls.literature}
        cls.ot = load_json("2a_opentargets_pancancer.json")
        cls.gate = load_json("2e_gate1_ranking_table.json")
        cls.citation_audit = load_json("1e_citation_audit_summary.json")

    def test_false_positive_and_indirect_records_are_excluded(self) -> None:
        for pmid in ("37062216", "38683724"):
            row = self.by_pmid[pmid]
            self.assertEqual(row["scope_status"], "out_of_scope")
            self.assertFalse(row["include_in_primary_score"])
        berberine = self.by_pmid["42613898"]
        self.assertEqual(berberine["scope_status"], "indirect_endocannabinoid")
        self.assertFalse(berberine["include_in_primary_score"])

    def test_tier_entity_and_multi_tumor_corrections(self) -> None:
        self.assertEqual(self.by_pmid["41233461"]["evidence_tier"], "in_vitro")
        self.assertEqual(self.by_pmid["33477420"]["primary_tumor"], "cns_other")
        self.assertEqual(
            set(self.by_pmid["36254639"]["tumor_attributions"]),
            {"pancreatic_cancer", "breast_cancer"},
        )
        self.assertEqual(
            set(self.by_pmid["36880938"]["tumor_attributions"]),
            {"pancreatic_cancer", "prostate_cancer"},
        )

    def test_preprint_policy(self) -> None:
        preprint = self.by_pmid["40766353"]
        self.assertEqual(preprint["peer_review_status"], "preprint")
        self.assertFalse(preprint["include_in_primary_score"])
        self.assertTrue(preprint["include_in_preprint_sensitivity"])
        for row in self.literature:
            if row["include_in_primary_score"]:
                self.assertEqual(row["peer_review_status"], "peer_reviewed")
                self.assertEqual(row["scope_status"], "direct_cannabinoid")

    def test_ici_interaction_is_not_antitumor_efficacy(self) -> None:
        for pmid in ("30670598", "32872248"):
            row = self.by_pmid[pmid]
            self.assertEqual(row["endpoint_class"], "ici_interaction")
            self.assertEqual(row["evidence_direction"], "interaction_only")
            self.assertFalse(row["include_in_primary_score"])
        interaction_dois = {"10.1634/theoncologist.2018-0383", "10.3390/cancers12092447"}
        for ref in self.citation_audit["references"]:
            if ref.get("doi", "").lower() in interaction_dois:
                self.assertEqual(ref["endpoint_class"], "ici_interaction")

    def test_direct_opentargets_sensitivity_is_present(self) -> None:
        for row in self.ot["pan_cancer_tumor_matrix"]:
            self.assertIn("direct_official_scores_by_gene", row)
            self.assertIn("direct_datatype_scores_by_gene", row)
            self.assertLessEqual(
                row["direct_sum_official_therapeutic_ot_score"],
                row["sum_official_therapeutic_ot_score"] + 1e-9,
            )

    def test_ferro_2018_is_concordant_target_validation(self) -> None:
        ferro = self.by_pmid["30061636"]
        rescue = self.by_pmid["36880938"]
        self.assertEqual(ferro["mechanistic_perturbation_class"], "concordant_target_validation")
        self.assertTrue(ferro["concordant_target_validation"])
        self.assertFalse(ferro["receptor_rescue_or_ko_verified"])
        self.assertEqual(rescue["mechanistic_perturbation_class"], "receptor_rescue_or_ko")
        self.assertTrue(rescue["receptor_rescue_or_ko_verified"])
        self.assertFalse(rescue["concordant_target_validation"])
        rescue_pmids = {
            row["pmid"] for row in self.literature if row["mechanistic_perturbation_class"] == "receptor_rescue_or_ko"
        }
        concordant_pmids = {
            row["pmid"]
            for row in self.literature
            if row["mechanistic_perturbation_class"] == "concordant_target_validation"
        }
        self.assertEqual(rescue_pmids, {"36880938"})
        self.assertEqual(concordant_pmids, {"30061636"})
        for row in self.literature:
            klass = row["mechanistic_perturbation_class"]
            self.assertEqual(row["receptor_rescue_or_ko_verified"], klass == "receptor_rescue_or_ko")
            self.assertEqual(row["concordant_target_validation"], klass == "concordant_target_validation")

    def test_recomputed_ranking_matches_record_and_keeps_gbm_first(self) -> None:
        recomputed = build_ranking_document(CURATED, self.gate["generated_utc"])
        self.assertEqual(json.loads(json.dumps(recomputed)), self.gate)
        rankings = {row["gdc_project"]: row for row in self.gate["rankings"]}
        self.assertEqual(rankings["TCGA-GBM"]["rank_4comp_no_safety"], 1)
        self.assertEqual(rankings["TCGA-GBM"]["rank_5comp_with_safety"], 1)
        decision = self.gate["gate1_decision"]
        self.assertEqual(decision["cns_lock"], {"gdc_project": "TCGA-GBM", "status": "locked"})
        peripheral = decision["peripheral"]
        self.assertEqual(peripheral["status"], PERIPHERAL_STATUS_PROVISIONAL)
        self.assertEqual(peripheral["separation"], SEPARATION_WITHIN_SENSITIVITY_BAND)
        self.assertEqual(
            separation_from_leaders(peripheral_leaders_in_record(self.gate)),
            SEPARATION_WITHIN_SENSITIVITY_BAND,
        )
        self.assertIn(peripheral["leader_4comp"], PERIPHERAL_PAIR)
        self.assertIn(peripheral["leader_5comp"], PERIPHERAL_PAIR)
        ordered = sorted(self.gate["rankings"], key=lambda row: row["rank_4comp_no_safety"])
        peripheral_rows = [row for row in ordered if row["compartment"] == "peripheral"]
        self.assertEqual(peripheral["working_pick"], peripheral_rows[0]["gdc_project"])
        self.assertEqual(peripheral["alternate"], peripheral_rows[1]["gdc_project"])
        self.assertNotIn("breast_with_tnbc_mondo_0005494_addon", self.gate["sensitivity_cases"])

    def test_sensitivity_cases_are_present_without_a_hardcoded_winner(self) -> None:
        cases = self.gate["sensitivity_cases"]
        for key in REQUIRED_SENSITIVITY_CASES:
            self.assertIn(key, cases)
        ferro = cases[SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD]
        self.assertEqual(ferro["pmid"], "30061636")
        self.assertEqual(ferro["classification"], "concordant_target_validation")
        self.assertFalse(ferro["rescue_bonus_applied"])
        self.assertTrue(ferro["applied_in_primary_score"])
        self.assertIn(ferro["peripheral_leader_4comp"], PERIPHERAL_PAIR)
        self.assertIn(ferro["peripheral_leader_5comp"], PERIPHERAL_PAIR)
        rankings = {row["gdc_project"]: row for row in self.gate["rankings"]}
        for proj in ("TCGA-GBM", "TCGA-BRCA", "TCGA-PAAD"):
            tracked = ferro["tracked_scores"][proj]
            self.assertEqual(tracked["score_4comp_no_safety"], rankings[proj]["gate1_score_4comp_no_safety"])
            self.assertEqual(tracked["score_5comp_with_safety"], rankings[proj]["gate1_score_5comp_with_safety"])
        for key in (
            "including_preprints",
            "direct_opentargets_only",
            "including_preprints_and_direct_opentargets",
            SENSITIVITY_FERRO_RESCUE_BONUS_WITHHELD,
        ):
            gbm = cases[key]["tracked_scores"]["TCGA-GBM"]
            self.assertEqual(gbm["rank_4comp_no_safety"], 1)
            self.assertEqual(gbm["rank_5comp_with_safety"], 1)
            self.assertIn(cases[key]["peripheral_leader_4comp"], PERIPHERAL_PAIR)
            self.assertIn(cases[key]["peripheral_leader_5comp"], PERIPHERAL_PAIR)
        break_even = cases["opentargets_weight_break_even"]
        self.assertEqual(break_even["peripheral_pair"], ["TCGA-BRCA", "TCGA-PAAD"])
        for scheme in ("four_component", "five_component"):
            self.assertIsInstance(break_even[scheme]["break_even_ot_weight"], float)
            self.assertIn(break_even[scheme]["leader_below_break_even"], PERIPHERAL_PAIR)
            self.assertIn(break_even[scheme]["leader_above_break_even"], PERIPHERAL_PAIR)

    def test_gate1_decision_record_matches_ranking(self) -> None:
        progress = load_json("PROGRESS.json")
        mirror = (REPO_ROOT / "docs" / "gate_decisions" / "gate1.md").read_text(encoding="utf-8")
        verify_gate1_decision_record(progress, self.gate, mirror)
        gate = progress["gates"]["gate1"]
        rankings = {row["gdc_project"]: row for row in self.gate["rankings"]}
        band = set(self.gate["sensitivity_cases"]["opentargets_weight_break_even"]["peripheral_pair"])
        self.assertEqual(set(gate["peripheral"]["candidates"]), band)
        self.assertEqual(gate["peripheral"]["disposition"], PERIPHERAL_STATUS_PROVISIONAL)
        self.assertEqual(rankings[gate["cns_lock"]["gdc_project"]]["rank_4comp_no_safety"], 1)
        self.assertEqual(rankings[gate["cns_lock"]["gdc_project"]]["rank_5comp_with_safety"], 1)
        for project, scores in gate["frozen_scores"]["cohorts"].items():
            row = rankings[project]
            self.assertEqual(scores["gate1_score_4comp_no_safety"], row["gate1_score_4comp_no_safety"])
            self.assertEqual(scores["gate1_score_5comp_with_safety"], row["gate1_score_5comp_with_safety"])


if __name__ == "__main__":
    unittest.main()

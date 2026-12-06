from __future__ import annotations

import json
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CURATED = REPO_ROOT / "data" / "curated"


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
        rows = {row["tumor_name"]: row for row in self.ot["pan_cancer_tumor_matrix"]}
        self.assertAlmostEqual(rows["breast carcinoma"]["direct_sum_official_therapeutic_ot_score"], 1.0241, places=4)
        self.assertAlmostEqual(
            rows["pancreatic ductal adenocarcinoma"]["direct_sum_official_therapeutic_ot_score"],
            0.5538,
            places=4,
        )
        for row in rows.values():
            self.assertIn("direct_official_scores_by_gene", row)
            self.assertIn("direct_datatype_scores_by_gene", row)

    def test_corrected_scores_and_gate_decision(self) -> None:
        rankings = {row["gdc_project"]: row for row in self.gate["rankings"]}
        self.assertEqual(rankings["TCGA-GBM"]["rank_4comp_no_safety"], 1)
        self.assertEqual(rankings["TCGA-PAAD"]["rank_4comp_no_safety"], 2)
        self.assertEqual(rankings["TCGA-BRCA"]["rank_4comp_no_safety"], 3)
        self.assertEqual(rankings["TCGA-PAAD"]["experimental_antitumor_lit_count"], 5)
        self.assertEqual(rankings["TCGA-BRCA"]["experimental_antitumor_lit_count"], 3)
        self.assertEqual(rankings["TCGA-GBM"]["experimental_antitumor_lit_count"], 14)
        self.assertEqual(rankings["TCGA-PAAD"]["gate1_score_4comp_no_safety"], 66.6)
        self.assertEqual(rankings["TCGA-BRCA"]["gate1_score_4comp_no_safety"], 66.3)
        decision = self.gate["gate1_decision"]
        self.assertEqual(decision["cns_lock"], {"gdc_project": "TCGA-GBM", "status": "locked"})
        self.assertEqual(decision["peripheral"]["status"], "provisional_no_hard_lock")
        self.assertEqual(decision["peripheral"]["working_pick"], "TCGA-PAAD")
        self.assertEqual(decision["peripheral"]["alternate"], "TCGA-BRCA")
        self.assertNotIn("breast_with_tnbc_mondo_0005494_addon", self.gate["sensitivity_cases"])

    def test_sensitivity_leaders_are_explicit(self) -> None:
        cases = self.gate["sensitivity_cases"]
        self.assertEqual(cases["including_preprints"]["peripheral_leader_4comp"], "TCGA-BRCA")
        self.assertEqual(cases["including_preprints"]["peripheral_leader_5comp"], "TCGA-PAAD")
        self.assertEqual(cases["direct_opentargets_only"]["peripheral_leader_4comp"], "TCGA-PAAD")
        self.assertEqual(cases["including_preprints_and_direct_opentargets"]["peripheral_leader_4comp"], "TCGA-PAAD")
        self.assertAlmostEqual(cases["opentargets_weight_break_even"]["four_component"]["break_even_ot_weight"], 0.2049)
        self.assertAlmostEqual(cases["opentargets_weight_break_even"]["five_component"]["break_even_ot_weight"], 0.1793)


if __name__ == "__main__":
    unittest.main()

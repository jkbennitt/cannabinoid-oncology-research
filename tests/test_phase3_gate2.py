from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import verify_gate2_integrity as v2


class Phase3Gate2IntegrityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.curated = REPO_ROOT / "data" / "curated"
        cls.progress, cls.loaded = v2.verify_phase3_provenance_and_manifest(cls.curated)

    def test_gate2_integrity_verifier_passes_end_to_end(self) -> None:
        v2.verify_scientific_controls(self.loaded)
        gate2_md = (REPO_ROOT / "docs" / "gate_decisions" / "gate2.md").read_text(encoding="utf-8")
        dossier_md = (REPO_ROOT / "dossiers" / "gate2_specificity_filter.md").read_text(encoding="utf-8")
        v2.verify_gate2_decision_record(
            self.progress,
            self.loaded["3f_gate2_filter_results.json"],
            self.loaded["3g_citation_audit_summary.json"],
            gate2_md,
            dossier_md,
        )

    def test_gate2_filter_advances_benchmarks_and_rejects_membrane_artifacts(self) -> None:
        d3f = self.loaded["3f_gate2_filter_results.json"]
        by_cid = {r["compound_id"]: r for r in d3f["named_compound_decisions"]}
        for expected_adv in ("d9_thc", "d8_thc", "cbd", "cbg", "thca_a", "jwh_133", "hu_308", "hu_910", "am1241", "gw405833"):
            self.assertEqual(by_cid[expected_adv]["verdict"], "advance", expected_adv)
        for expected_probe in ("sr141716a", "sr144528", "am630"):
            self.assertEqual(by_cid[expected_probe]["verdict"], "advance_reference_probe", expected_probe)
        for expected_disc in ("cbda", "cbga", "11_oh_d9_thc", "cannflavin_a", "cannflavin_b", "d_limonene"):
            self.assertEqual(by_cid[expected_disc]["verdict"], "discard", expected_disc)

    def test_peripheral_decision_remains_unlocked_for_maintainer(self) -> None:
        g2 = self.progress["gates"]["gate2"]
        self.assertEqual(g2["status"], "pending_maintainer_approval")
        self.assertEqual(g2["peripheral"]["disposition"], "recommended_pending_maintainer_approval")
        self.assertEqual(g2["peripheral"]["recommended_pick"], "TCGA-PAAD")
        self.assertEqual(g2["cns_lock"]["gdc_project"], "TCGA-GBM")
        self.assertEqual(g2["cns_lock"]["status"], "locked")
        self.assertIsNone(g2["decided_by"])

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

from __future__ import annotations

import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import check_no_comments as audit


class NoCommentsVendorExemptionTests(unittest.TestCase):
    def test_vendor_python_is_outside_the_first_party_scan(self) -> None:
        vendor = REPO_ROOT / "kernels" / "vendor"
        vendored = list(vendor.rglob("*.py"))
        self.assertGreater(len(vendored), 0)
        scanned = audit.iter_first_party_python_files()
        self.assertTrue(all(audit.is_vendored_third_party(path) for path in vendored))
        self.assertFalse(any(path.is_relative_to(vendor) for path in scanned))
        self.assertTrue(any(path.name == "phase4d_analogue_enumeration.py" for path in scanned))
        self.assertTrue(any(path.name == "check_no_comments.py" for path in scanned))

    def test_comment_scanner_still_flags_a_hash_comment(self) -> None:
        probe = REPO_ROOT / "scripts" / "_tmp_comment_probe.py"
        probe.write_text("value = 1\n# probe\n", encoding="utf-8")
        try:
            violations = audit.scan_python_file(probe)
        finally:
            probe.unlink()
        self.assertEqual(len(violations), 1)
        self.assertIn("Python comment prohibited", violations[0])

    def test_repository_audit_passes_with_vendor_excluded(self) -> None:
        self.assertEqual(audit.main(), 0)


if __name__ == "__main__":
    unittest.main()

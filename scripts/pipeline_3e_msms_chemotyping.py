#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    LICENSE_LANE_PERMISSIVE,
    REPO_ROOT,
    stamp_row_provenance,
    utc_now_iso,
)

SPECTRA_EXTENSIONS: tuple[str, ...] = (".mgf", ".mzml", ".msp", ".mzxml")


def discover_spectra_files(search_dirs: list[Path]) -> list[Path]:
    found: list[Path] = []
    for root in search_dirs:
        if not root.exists():
            continue
        for path in sorted(root.rglob("*")):
            if path.is_file() and path.suffix.lower() in SPECTRA_EXTENSIONS:
                found.append(path)
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description="Optional Phase 3 extract LC-MS/MS chemotyping status and precursor table.")
    parser.add_argument("--input-dir", type=Path, default=REPO_ROOT / "data" / "raw" / "msms")
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()

    now = utc_now_iso()
    spectra_files = discover_spectra_files([args.input_dir])
    lib = json.loads((args.output_dir / "3a_compound_library.json").read_text(encoding="utf-8"))["compounds"]

    precursor_reference: list[dict[str, Any]] = []
    for comp in lib:
        row = {
            "compound_id": comp["id"],
            "name": comp["name"],
            "tier": comp["tier"],
            "molecular_formula": comp["molecular_formula"],
            "inchikey": comp["inchikey"],
            "exact_monoisotopic_mass": comp["exact_monoisotopic_mass"],
            "theoretical_mh_plus_mz": comp["theoretical_mh_plus_mz"],
            "theoretical_mh_minus_mz": comp["theoretical_mh_minus_mz"],
            "adducts_supported": ["[M+H]+", "[M-H]-"],
            "provenance": {
                "source_db": "RDKit",
                "source_id": f"CID:{comp['pubchem_cid']}|{comp['inchikey']}",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "RDKit_BSD-3",
                "notes": "Theoretical monoisotopic precursor m/z table; no experimental MS2 spectra fabricated.",
            },
        }
        stamp_row_provenance(row, row["provenance"]["source_id"], "in_silico", None, LICENSE_LANE_PERMISSIVE)
        precursor_reference.append(row)

    status = "skipped_no_spectra_provided" if not spectra_files else "spectra_detected"
    doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "status": status,
        "spectra_input_dir": str(args.input_dir.relative_to(REPO_ROOT)) if args.input_dir.is_relative_to(REPO_ROOT) else str(args.input_dir),
        "spectra_files_detected": len(spectra_files),
        "spectra_files": [str(p) for p in spectra_files],
        "message": (
            "No experimental LC-MS/MS spectra provided; optional extract chemotyping skipped cleanly without fabricating spectra."
            if not spectra_files
            else f"Detected {len(spectra_files)} experimental MS2 spectrum file(s)."
        ),
        "configured_workflow_skills": [
            "spectrum-preprocessing",
            "gnps-spectral-search",
            "mona-spectral-search",
            "sirius",
            "metfrag",
            "magma",
        ],
        "theoretical_precursor_reference": precursor_reference,
    }
    (args.output_dir / "3e_msms_chemotyping.json").write_text(
        json.dumps(doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(f"STEP_3E_OK status={status} spectra={len(spectra_files)} ref_rows={len(precursor_reference)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

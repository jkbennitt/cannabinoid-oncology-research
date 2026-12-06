#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, REPO_ROOT, sha256_file, utc_now_iso
from verify_gate1_integrity import verify_gate1_decision_record

PHASE3_STEPS: tuple[str, ...] = (
    "3a_library_build",
    "3b_bioactivity_curation",
    "3c_admet_physchem",
    "3d_synthesis_precedents",
    "3e_msms_chemotyping",
    "3f_gate2_filter",
    "3g_gate2_dossier",
)

GATE1_BASELINE_COMMIT = "7b0ab651c7400a9a2ec949a433bc34d2d7205e33"


def write_manifest(curated_dir: Path = CURATED_DIR) -> None:
    lines: list[str] = []
    for path in sorted(curated_dir.iterdir()):
        if path.is_file() and path.name != "MANIFEST.sha256":
            lines.append(f"{sha256_file(path)}  {path.name}")
    (curated_dir / "MANIFEST.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")


def load_progress(curated_dir: Path = CURATED_DIR) -> dict[str, Any]:
    return json.loads((curated_dir / "PROGRESS.json").read_text(encoding="utf-8"))


def save_progress(progress: dict[str, Any], curated_dir: Path = CURATED_DIR) -> None:
    progress["updated_utc"] = utc_now_iso()
    (curated_dir / "PROGRESS.json").write_text(
        json.dumps(progress, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    write_manifest(curated_dir)


def verify_checkpoint(curated_dir: Path = CURATED_DIR) -> None:
    progress = load_progress(curated_dir)
    d2e = json.loads((curated_dir / "2e_gate1_ranking_table.json").read_text(encoding="utf-8"))
    mirror_text = (REPO_ROOT / "docs" / "gate_decisions" / "gate1.md").read_text(encoding="utf-8")
    verify_gate1_decision_record(progress, d2e, mirror_text)

    baseline_raw = subprocess.run(
        ["git", "show", f"{GATE1_BASELINE_COMMIT}:data/curated/PROGRESS.json"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    baseline_progress = json.loads(baseline_raw)
    if progress["gates"]["gate1"] != baseline_progress["gates"]["gate1"]:
        raise AssertionError("gates.gate1 mutated relative to Gate 1 baseline commit")
    for step_key, step_val in baseline_progress["steps"].items():
        if progress["steps"].get(step_key) != step_val:
            raise AssertionError(f"Phase 1-2 step {step_key} mutated relative to Gate 1 baseline")

    manifest_lines = (curated_dir / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines()
    manifest_map: dict[str, str] = {}
    for line in manifest_lines:
        if not line.strip():
            continue
        digest, name = line.split()
        actual = sha256_file(curated_dir / name)
        if actual != digest:
            raise AssertionError(f"MANIFEST.sha256 mismatch for {name}: {actual} != {digest}")
        manifest_map[name] = digest

    expected_names = {
        path.name
        for path in curated_dir.iterdir()
        if path.is_file() and path.name != "MANIFEST.sha256"
    }
    if set(manifest_map.keys()) != expected_names:
        missing = sorted(expected_names - set(manifest_map.keys()))
        extra = sorted(set(manifest_map.keys()) - expected_names)
        raise AssertionError(f"MANIFEST.sha256 coverage mismatch: missing={missing}, extra={extra}")

    for step_name, step in progress["steps"].items():
        for output in step["outputs"]:
            rel_path = output["path"]
            full_path = REPO_ROOT / rel_path
            if not full_path.exists():
                raise AssertionError(f"Missing output for {step_name}: {rel_path}")
            actual = sha256_file(full_path)
            if actual != output["sha256"]:
                raise AssertionError(f"PROGRESS.json hash mismatch for {rel_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Manage and verify Phase 3 PROGRESS.json and MANIFEST.sha256.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--init-phase3", action="store_true")
    group.add_argument("--complete", metavar="STEP_NAME")
    group.add_argument("--verify-only", action="store_true")
    parser.add_argument("--outputs", nargs="*", default=[])
    args = parser.parse_args()

    if args.init_phase3:
        progress = load_progress()
        steps = progress["steps"]
        changed = False
        for step_name in PHASE3_STEPS:
            if step_name not in steps:
                steps[step_name] = {"status": "pending", "outputs": []}
                changed = True
        if changed:
            save_progress(progress)
        else:
            write_manifest()
        verify_checkpoint()
        print("PHASE3_CHECKPOINT_INITIALIZED")
        return 0

    if args.complete:
        if args.complete not in PHASE3_STEPS:
            raise ValueError(f"Unknown Phase 3 step: {args.complete}")
        if not args.outputs:
            raise ValueError("--outputs must list at least one output path")
        progress = load_progress()
        output_entries = []
        for rel_path in args.outputs:
            full_path = REPO_ROOT / rel_path
            if not full_path.exists():
                raise FileNotFoundError(f"Output file does not exist: {rel_path}")
            output_entries.append({"path": rel_path, "sha256": sha256_file(full_path)})
        progress["steps"][args.complete] = {
            "status": "done",
            "completed_utc": utc_now_iso(),
            "outputs": output_entries,
        }
        save_progress(progress)
        verify_checkpoint()
        print(f"PHASE3_STEP_COMPLETED: {args.complete}")
        return 0

    verify_checkpoint()
    print("PHASE3_CHECKPOINT_VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from common_provenance import CURATED_DIR, REPO_ROOT


def run(scratch_dir: Path, curated_dir: Path = CURATED_DIR) -> None:
    cmd = [
        "uv",
        "run",
        str(REPO_ROOT / "kernels" / "phase4a_dataset_assembly.py"),
        "--scratch-dir",
        str(scratch_dir),
        "--curated-dir",
        str(curated_dir),
    ]
    subprocess.run(cmd, cwd=REPO_ROOT, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 4a QSAR dataset assembly.")
    parser.add_argument(
        "--scratch-dir",
        type=Path,
        required=True,
    )
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()
    run(args.scratch_dir, args.curated_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())

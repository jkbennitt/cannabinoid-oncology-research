#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

from common_provenance import CURATED_DIR, REPO_ROOT

TARGET_CUTOFFS: dict[str, int] = {
    "CNR2": 2016,
    "CNR1": 2016,
    "GPR55": 2021,
    "TRPV1": 2016,
}

PLUGINS_ROOT = Path(os.environ.get("AGY_PLUGINS_DIR", str(Path.home() / ".gemini" / "config" / "plugins")))
SKILL_ML_SCRIPT = (
    PLUGINS_ROOT / "chemistry" / "skills" / "cheminformatics_ml" / "scripts" / "congeneric_series_ml.py"
)


def run(scratch_dir: Path, curated_dir: Path = CURATED_DIR, run_skill_benchmark: bool = True) -> None:
    if run_skill_benchmark:
        datasets_dir = scratch_dir / "datasets"
        skill_dir = scratch_dir / "skill_models"
        skill_dir.mkdir(parents=True, exist_ok=True)
        for target, cutoff in TARGET_CUTOFFS.items():
            metrics_out = skill_dir / f"{target}_metrics.json"
            if metrics_out.exists():
                continue
            cmd_skill = [
                "uv",
                "run",
                str(SKILL_ML_SCRIPT),
                "--input_csv",
                str(datasets_dir / f"{target}.csv"),
                "--smiles_col",
                "SMILES",
                "--id_col",
                "molecule_chembl_id",
                "--target_col",
                "pchembl_value",
                "--split-method",
                "time",
                "--time-col",
                "document_year",
                "--time-cutoff",
                str(cutoff),
                "--skip_3d",
                "--fp_bits",
                "512",
                "--cv_strategy",
                "kfold",
                "--n_splits",
                "5",
                "--n-jobs",
                "-1",
                "--random_seed",
                "42",
                "--output_csv",
                str(skill_dir / f"{target}_bench.csv"),
                "--output_predictions",
                str(skill_dir / f"{target}_preds.csv"),
                "--output_metrics",
                str(metrics_out),
                "--output_tukey",
                str(skill_dir / f"{target}_tukey.csv"),
                "--model_dir",
                str(skill_dir / target),
            ]
            subprocess.run(cmd_skill, cwd=REPO_ROOT, check=True)

    cmd_kernel = [
        "uv",
        "run",
        str(REPO_ROOT / "kernels" / "phase4b_qsar_train.py"),
        "--scratch-dir",
        str(scratch_dir),
        "--curated-dir",
        str(curated_dir),
    ]
    subprocess.run(cmd_kernel, cwd=REPO_ROOT, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Phase 4b QSAR training and evaluation.")
    parser.add_argument("--scratch-dir", type=Path, required=True)
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--skip-skill-benchmark", action="store_true")
    args = parser.parse_args()
    run(args.scratch_dir, args.curated_dir, run_skill_benchmark=not args.skip_skill_benchmark)
    return 0


if __name__ == "__main__":
    sys.exit(main())

# Phase 4 Regeneration (4a–4f)

Phase 4a–e run from a clean checkout with no user-local plugin directory. The chemistry engine is vendored under `kernels/vendor/chemistry/` from the Antigravity Chemistry plugin `1.0.2` (Apache-2.0; provenance and modification notice in `kernels/vendor/VENDOR.md`; full license text in `.licenses/antigravity_chemistry_plugin_LICENSE.txt`). Each standalone entry point carries exact PEP 723 dependency pins.

## Requirements

- Rust toolchain used by the repository workspace (`cargo`)
- `uv` 0.12.x or later
- Network access for the first `uv run` dependency download; later runs use the uv cache

## Exact regeneration commands

Run from the repository root. `PHASE4_SCRATCH` may be any writable scratch directory; it is not committed.

```bash
export PHASE4_SCRATCH="${PHASE4_SCRATCH:-.scratch/phase4}"
mkdir -p "$PHASE4_SCRATCH"

cargo run -p cannabis-onc-cli -- run-kernel --stage 4a --scratch-dir "$PHASE4_SCRATCH" --curated-dir data/curated
cargo run -p cannabis-onc-cli -- run-kernel --stage 4b --scratch-dir "$PHASE4_SCRATCH" --curated-dir data/curated
cargo run -p cannabis-onc-cli -- run-kernel --stage 4c --scratch-dir "$PHASE4_SCRATCH" --curated-dir data/curated
cargo run -p cannabis-onc-cli -- run-kernel --stage 4d --scratch-dir "$PHASE4_SCRATCH" --curated-dir data/curated
cargo run -p cannabis-onc-cli -- run-kernel --stage 4e --scratch-dir "$PHASE4_SCRATCH" --curated-dir data/curated
cargo run -p cannabis-onc-cli -- render-dossier --phase 4 --curated-dir data/curated

cargo run -p cannabis-onc-cli -- checkpoint --phase 4 --complete 4a_qsar_dataset_assembly \
  --outputs data/curated/4a_qsar_datasets.parquet data/curated/4a_qsar_dataset_summary.json
cargo run -p cannabis-onc-cli -- checkpoint --phase 4 --complete 4b_qsar_training \
  --outputs data/curated/4b_qsar_models_and_metrics.json data/curated/4b_qsar_holdout_predictions.parquet
cargo run -p cannabis-onc-cli -- checkpoint --phase 4 --complete 4c_selectivity_mmpa \
  --outputs data/curated/4c_selectivity_mmpa.json data/curated/4c_selectivity_mmpa_pairs.parquet
cargo run -p cannabis-onc-cli -- checkpoint --phase 4 --complete 4d_analogue_enumeration \
  --outputs data/curated/4d_enumerated_analogues.parquet data/curated/4d_enumeration_summary.json
cargo run -p cannabis-onc-cli -- checkpoint --phase 4 --complete 4e_rust_simd_screening \
  --outputs data/curated/4e_rust_screened_shortlist.json data/curated/4e_rust_screened_shortlist.parquet
cargo run -p cannabis-onc-cli -- checkpoint --phase 4 --complete 4f_phase4_shortlist \
  --outputs dossiers/phase4_qsar_screening.md

cargo run -p cannabis-onc-cli -- verify-phase4
cargo run -p cannabis-onc-cli -- validate-phase4 \
  --models data/curated/4b_qsar_models_and_metrics.json \
  --shortlist data/curated/4e_rust_screened_shortlist.json
```

## Vendored entry points

- `kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/predict_potency.py` — Phase 4d independent potency cross-check
- `kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/congeneric_series_ml.py` — Phase 4b external skill benchmark
- `kernels/vendor/chemistry/skills/cheminformatics_ml/scripts/mmpa_sar_analysis.py` — Phase 4c single-cut Hussain–Rea MMPA
- `kernels/vendor/chemistry/skills/cheminformatics_core/scripts/` — descriptors, structural alerts, physiological ionization, synthetic accessibility
- `kernels/vendor/chemistry/skills/rdkit_general/scripts/` — shared compatibility and skill-path helpers

No external artifact or `~/.gemini` installation is required for Phase 4a–e.

# Phase 5 Regeneration Guide (5a–5f)

Phase 5 executes structural selectivity mapping, multi-core AutoDock Vina docking with conformational strain filtering, Boltz-2 (MIT) co-folding, OpenMM + OpenFF Sage molecular dynamics, ray-traced PyMOL rendering, and offline Rust Gate 3 evidence verification.

All pinned tool versions, binary SHA-256 digests, and license files are recorded in `data/config/phase5_tool_pins.json` and `.licenses/`.

## 1. Offline Verification (Zero Network, Zero GPU, Zero Python)

From any clean checkout, CI and contributors verify every Phase 5 digest, row hash, strain tier, structural score, per-context rank, native Rust 3D PLIF contact fingerprint, figure PNG integrity, and Gate 3 immutability guardrails in under 1 second:

```bash
cargo run --locked -p cannabis-onc-cli -- validate-phase5
cargo run --locked -p cannabis-onc-cli -- verify-phase5
cargo run --locked -p cannabis-onc-cli -- verify-all
```

## 2. Local Physics Toolchain Bootstrap (Untracked under `.scratch/phase5/`)

1. **AutoDock Vina `1.2.7` (`Apache-2.0`):** Download the native binary (`vina_1.2.7_mac_aarch64`, SHA-256 `823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1`, or `vina_1.2.7_linux_x86_64`) into `.scratch/phase5/tools/`.
2. **Isolated Physics Environment (`pixi`):** Create `.scratch/phase5/pixi-env` (`conda-forge` + `bioconda`) with:
   - `python=3.11`, `clustalo=1.2.4`, `foldseek=11.b853a93`, `openmm=8.6.1`, `pdbfixer=1.12.0`, `openff-toolkit=0.18.0`, `openmmforcefields=0.16.0`, `openbabel=3.2.1`, `rdkit=2026.3.5`, `ambertools`, `meeko=0.8.0`, `gemmi=0.7.5`, `numpy`, `pandas`, `pyarrow`, `scipy`.
3. **Boltz-2 (`2.2.1`, `MIT`) & PyMOL Open-Source (`3.2.0.3`):** Executed hermetically via `uvx --python 3.11 --from boltz==2.2.1 boltz` and `uv run kernels/phase5e_pymol_renders.py`.

## 3. Full End-to-End Regeneration Commands (5a–5f)

Run from the repository root (`PHASE5_PY=.scratch/phase5/pixi-env/.pixi/envs/default/bin/python`):

### Stage 5a — Receptor Ingest, Clustal Omega MSA & Foldseek Superposition
```bash
cargo run --locked -p cannabis-onc-cli -- ingest-phase5-structures
```

### Stage 5b — pH 7.4 Protonation, ETKDGv3 Conformers, Multi-Core Rust Vina Shards & Strain
```bash
"$PHASE5_PY" kernels/phase5b_protonate_and_prep.py
cargo run --locked -p cannabis-onc-cli -- plan-phase5-vina-shards
cargo run --locked -p cannabis-onc-cli -- run-phase5-vina-all \
  --exhaustiveness 12 --num-modes 9 --cpu-per-task 2 --max-parallel 5
"$PHASE5_PY" kernels/phase5b_pose_strain.py
cargo run --locked -p cannabis-onc-cli -- score-phase5-docking
```

### Stage 5c — Boltz-2 (MIT) Co-Folding & Native Rust 3D PLIF Cross-Check
```bash
"$PHASE5_PY" kernels/phase5c_boltz2_cofold.py \
  --accelerator gpu --use-msa-server \
  --recycling-steps 1 --sampling-steps 20 \
  --max-msa-seqs 64 --num-subsampled-msa 64
cargo run --locked -p cannabis-onc-cli -- score-phase5-cofolding
```
Use `--accelerator cpu` if no GPU/MPS device is available. To scale Boltz-2 across all 46 shortlist candidates × 3 receptors (138 complexes) on a cloud GPU, use the shard manifest `data/manifests/shards/phase5_boltz2_all46.json` via `notebooks/colab/run_gpu_shard.ipynb`.

### Stage 5d — OpenMM + OpenFF Sage Complex MD Stability
```bash
"$PHASE5_PY" kernels/phase5d_openmm_md.py --eq-ps 50 --prod-ps 500 --platform OpenCL
cargo run --locked -p cannabis-onc-cli -- score-phase5-md
```
Runs 50 ps equilibration + 500 ps production (`amber14-all.xml` + `openff-2.2.0.offxml` + `OBC2_Cutoff1.2nm`, `4 fs` HMR, `RDKit-MMFF94` fallback charges when AmberTools `am1bcc` is unavailable). To run 100 ns explicit POPC membrane MD follow-up on GPU shards, use `data/manifests/shards/phase5_openmm_popc.json` via `notebooks/colab/run_gpu_shard.ipynb`.

### Stage 5e — Ray-Traced PyMOL Figures
```bash
uv run kernels/phase5e_pymol_renders.py
```

### Stage 5f — Gate 3 Evidence Package, Dossier & Checkpoints
```bash
cargo run --locked -p cannabis-onc-cli -- build-phase5-gate3-package
cargo run --locked -p cannabis-onc-cli -- render-dossier --phase 5
cargo run --locked -p cannabis-onc-cli -- verify-phase5
```

## 4. Volunteer Shard Execution

- **CPU Vina Docking Shard (Zero Python):**
  ```bash
  cargo run --release -p cannabis-onc-cli -- shard run \
    --manifest data/manifests/shards/phase5_vina_CNR2_active_agonist.json \
    --receptors-dir .scratch/phase5/docking/receptors \
    --ligands-dir .scratch/phase5/docking/ligands \
    --output-dir .scratch/phase5/docking/bundles \
    --center-x 98.379 --center-y 109.559 --center-z 123.801 \
    --size-x 22.0 --size-y 22.0 --size-z 22.0
  ```
- **GPU Co-Folding / Explicit POPC MD Shards:** Open `notebooks/colab/run_gpu_shard.ipynb` on Google Colab or Kaggle with `data/manifests/shards/phase5_boltz2_all46.json` or `data/manifests/shards/phase5_openmm_popc.json`.

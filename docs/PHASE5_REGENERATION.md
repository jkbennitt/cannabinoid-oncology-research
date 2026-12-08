# Phase 5 Regeneration Guide (5a–5f)

Phase 5 executes structural selectivity mapping, multi-core AutoDock Vina docking with conformational strain filtering, Boltz-2 (MIT) co-folding, OpenMM + OpenFF Sage molecular dynamics, ray-traced PyMOL rendering, and offline Rust Gate 3 evidence verification.

All pinned tool versions, binary/model/MSA SHA-256 digests, and full upstream license texts are recorded in `data/config/phase5_tool_pins.json`, `kernels/phase5_env/pixi.toml`, `kernels/phase5_env/pixi.lock`, and `.licenses/`.

## 1. Offline Verification vs. Live Physics Reruns

From any clean checkout, CI runs **offline deterministic verification** (zero network, zero GPU, zero Python):

```bash
cargo run --locked -p cannabis-onc-cli -- validate-phase5
cargo run --locked -p cannabis-onc-cli -- verify-phase5
cargo run --locked -p cannabis-onc-cli -- verify-all
```

What the offline verifier checks directly from committed inputs without invoking external engines:
- **5a:** Recomputes MSA pairwise overlap identity from the committed `aligned_fasta`, recomputes all `5` Kabsch Cα RMSDs against the committed receptor PDBs, and recomputes `6PT0`/`5ZTY` pocket contact flags and minimum heavy-atom distances.
- **5b:** Reads every row and value of `5b_docking_poses.parquet` (`2,517` rows), verifies `delta_e_strain` arithmetic and JSON-to-Parquet consistency across all `46` shortlist candidates (including top-level-to-nested pose agreement), `5` positive controls, and `10` negative decoy comparisons, recomputes `5` redocked crystal heavy-atom RMSDs from `redocked_*.pdb`, and fail-closed recomputes CB2 active-pocket PLIFs and driver contacts for all `46/46` shortlist candidates from `docked_lig_CNR2_active_agonist__*.pdb`.
- **5c:** Recomputes all `14` receptor Cα RMSDs, `2` crystal control ligand RMSDs, `12` Vina-vs-Boltz ligand RMSDs, and `14` Rust 3D PLIF contact summaries directly from committed `cofold_*.pdb` files.
- **5d:** Recomputes `6` medoid PLIFs and initial-vs-medoid ligand displacements directly from committed `md_medoid_*.pdb` files.
- **Licenses & isolation:** Enforces every tool's upstream license file in `.licenses/`, committed `kernels/phase5_env/pixi.lock`, and zero direct `openbabel` (`GPL-2.0`) or `meeko` (`LGPL-2.1`) Python imports in `kernels/phase5*.py`.

Offline verification validates geometric, numerical, and digest consistency of committed artifacts; reproducing stochastic trajectories/poses from scratch requires running the external engines below.

## 2. Locked Physics Toolchain Bootstrap

1. **AutoDock Vina `1.2.7` (`Apache-2.0`):** Download `vina_1.2.7_mac_aarch64` (SHA-256 `823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1`) or `vina_1.2.7_linux_x86_64` into `.scratch/phase5/tools/`.
2. **Locked Pixi Environment (`kernels/phase5_env/pixi.toml` + `kernels/phase5_env/pixi.lock`):**
   ```bash
   pixi install --manifest-path kernels/phase5_env/pixi.toml --locked
   PHASE5_PY=kernels/phase5_env/.pixi/envs/default/bin/python
   ```
   Locked packages (`osx-arm64` & `linux-64`): `python=3.11.18`, `clustalo=1.2.4` (`GPL-2.0` subprocess), `foldseek=11.b853a93` (`GPL-3.0` subprocess), `gemmi=0.7.5` (`MPL-2.0`), `openmm=8.6.1` (`MIT/LGPL-3.0`), `pdbfixer=1.12` (`MIT`), `openff-toolkit=0.18.0` (`MIT`), `openmmforcefields=0.16.0` (`MIT`), `openbabel=3.2.1` (`GPL-2.0` CLI subprocess `obabel`), `rdkit=2026.03.5` (`BSD-3-Clause`), `meeko=0.8.0` (`LGPL-2.1` CLI subprocess `mk_prepare_ligand.py` / `mk_export.py`), `ambertools=26.0`, `numpy=2.4.6`, `pandas=3.1.2`, `pyarrow=26.0.1`, `scipy=1.17.1`.
3. **Boltz-2 (`2.2.1`, `MIT`) & PyMOL Open-Source (`3.2.0.3`):** Executed hermetically via `uvx --python 3.11 --from boltz==2.2.1 boltz` and `uv run kernels/phase5e_pymol_renders.py`.
   Pinned Boltz-2 cache artifacts (`data/config/phase5_tool_pins.json`):
   - `boltz2_conf.ckpt` SHA-256: `090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1`
   - `boltz2_aff.ckpt` SHA-256: `dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e`
   - `mols.tar` SHA-256: `39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7`
   - Reference MSA `.csv` SHA-256 pins (`CNR2`: `36848b...5e5c`, `CNR1`: `03ff0a...b196`, `GPR55`: `890284...cc71`).

## 3. Full End-to-End Regeneration Commands (5a–5f)

### Stage 5a — Receptor Ingest, Clustal Omega MSA & Foldseek Superposition
```bash
cargo run --locked -p cannabis-onc-cli -- ingest-phase5-structures
```

### Stage 5b — pH 7.4 Protonation, ETKDGv3 Conformers, Multi-Core Rust Vina Shards & Strain
`kernels/phase5b_protonate_and_prep.py` and `kernels/phase5b_pose_strain.py` invoke `obabel` (`GPL-2.0`), `mk_prepare_ligand.py` (`LGPL-2.1`), and `mk_export.py` (`LGPL-2.1`) strictly as isolated subprocess binaries (zero Python library imports):
```bash
"$PHASE5_PY" kernels/phase5b_protonate_and_prep.py
cargo run --locked -p cannabis-onc-cli -- plan-phase5-vina-shards
cargo run --locked -p cannabis-onc-cli -- run-phase5-vina-all \
  --exhaustiveness 12 --num-modes 9 --cpu-per-task 2 --max-parallel 5
"$PHASE5_PY" kernels/phase5b_pose_strain.py
cargo run --locked -p cannabis-onc-cli -- score-phase5-docking
```

### Stage 5c — Boltz-2 (MIT) Co-Folding & Native Rust 3D PLIF Cross-Check
Pinned reference MSAs (`data/curated/phase5_msa/{CNR2,CNR1,GPR55}.csv`) are committed in the repository and verified against `boltz2_msa_reference_sha256` before inference:
```bash
"$PHASE5_PY" kernels/phase5c_boltz2_cofold.py \
  --accelerator gpu --msa-dir data/curated/phase5_msa \
  --recycling-steps 1 --sampling-steps 20 \
  --max-msa-seqs 64 --num-subsampled-msa 64
cargo run --locked -p cannabis-onc-cli -- score-phase5-cofolding
```
To regenerate MSAs from remote MMseqs2 instead of using the committed offline CSVs, pass `--use-msa-server`. Use `--accelerator cpu` if no GPU/MPS device is available. To scale Boltz-2 across all `46` shortlist candidates × `3` receptors (`138` complexes) on a cloud GPU, use `data/manifests/shards/phase5_boltz2_all46.json` via `notebooks/colab/run_gpu_shard.ipynb`.

### Stage 5d — OpenMM + OpenFF Sage Complex MD Stability
```bash
"$PHASE5_PY" kernels/phase5d_openmm_md.py --eq-ps 50 --prod-ps 500 --platform OpenCL
cargo run --locked -p cannabis-onc-cli -- score-phase5-md
```
Executes `50 ps` equilibration + `500 ps` production (`amber14-all.xml` + `openff-2.2.0.offxml` + `OBC2_Cutoff1.2nm`, `4 fs` HMR, `RDKit-MMFF94` partial charges). To run `100 ns` explicit POPC bilayer MD follow-up on GPU shards, use `data/manifests/shards/phase5_openmm_popc.json` via `notebooks/colab/run_gpu_shard.ipynb`.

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

# Hermetic Physics & ML Kernels (`kernels/`)

This directory holds standalone `uv`-managed Python kernels invoked by `cannabis-onc` for validated C++/CUDA engines that should not be re-implemented from scratch:

- `rdkit_prep.py` *(Phase 3)*: Chiral standardization, pH 7.4 ionization, CNS MPO, PAINS/Brenk alerts, ETKDGv3 conformers.
- `qsar_mmpa.py` *(Phase 4)*: Nested-CV regularized QSAR with chronological splits and Matched Molecular Pair Analysis (MMPA).
- `boltz2_cofold.py` *(Phase 5)*: **Boltz-2 (MIT license)** 3D protein–ligand co-folding and PLIF extraction.
- `openmm_md.py` *(Phase 5)*: **OpenMM + OpenFF Sage** molecular dynamics stability verification.
- `pymol_render.py` *(Phase 5)*: Static ray-traced 3D pocket figures for collaborator dossiers and GitHub `README`.

All kernels accept explicit JSON/Parquet input paths and emit deterministic outputs with `inference_metadata.json` (`engine`, `license`, `seed`, `version`).

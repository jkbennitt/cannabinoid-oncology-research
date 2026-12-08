# Gate 3 Regeneration & Reproducibility Guide

Every Gate 3 curated dataset, predictive model, literature verification, synthetic attestation, and dossier can be deterministically regenerated and verified from the workspace root.

## 1. Pinned Compute Environment & Seeds

- **Primary Seed (`g3a` ML & CV):** `20261208` (`y_scramble_seeds: [201, 202, 203, 204, 205]`)
- **Pinned PEP 723 Python Stack (`data/config/gate3_tool_pins.json`):**
  `rdkit==2025.9.5`, `numpy==2.5.5`, `pandas==3.1.2`, `pyarrow==26.0.1`, `scipy==1.18.1`, `scikit-learn==1.9.1`, `joblib==1.6.0`
- **Phase 5 Baseline Commit (Immutable Reference):** `35ee9f311f5d45bad8724cbec035642d93d98bf0` (`phase5-2026-12-08`)
- **License Lane:** `permissive_core` (`Apache-2.0` code / `CC-BY 4.0` curated outputs). Zero GPL/LGPL Python imports.

## 2. Online Data Ingestion & Model Training Commands

```bash
# Stage g3a: Download ChEMBL human IC50 training sets and train Murcko-scaffold CV predictors
cargo run --locked -p cannabis-onc-cli -- ingest-gate3-cyp-efflux
cargo run --locked -p cannabis-onc-cli -- run-gate3-cyp-efflux

# Stage g3b: Verify cannabinoid x ICI literature (PubMed + CrossRef/OpenAlex) & mechanistic risk
cargo run --locked -p cannabis-onc-cli -- ingest-gate3-ici-literature

# Stage g3c: Validate RDKit routes + PubChem vendors/patents + ChEMBL docs + ORD v2 search
cargo run --locked -p cannabis-onc-cli -- ingest-gate3-synthesis
```

## 3. Offline Deterministic Assembly, Dossier Rendering & Verification

```bash
# Stage g3d: Assemble Gate 3 decision package and render dossier + pending decision mirror
cargo run --locked -p cannabis-onc-cli -- assemble-gate3
cargo run --locked -p cannabis-onc-cli -- render-gate3-dossier

# Full de-pinned Gate 3 + workspace verification
cargo run --locked -p cannabis-onc-cli -- verify-gate3
cargo run --locked -p cannabis-onc-cli -- verify-all
```

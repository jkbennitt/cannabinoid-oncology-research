# Open-Science Cannabinoid & Oncology Discovery Platform

> **Research & Preclinical Hypothesis Generation Only:** This repository is an open-science computational pharmacology, target-biology, and medicinal-chemistry platform. Outputs are **not** medical advice, clinical diagnoses, or treatment recommendations. All analyses explicitly separate **(1) direct antitumor mechanisms vs. supportive-care endpoints** and **(2) preclinical in vitro/animal models vs. human clinical trials**.

## Overview

This project combines a **Rust-First `Cargo` workspace** (Apache-2.0) with **hermetic `uv` physics/ML kernels** (RDKit, scikit-learn, AutoDock Vina, Boltz-2 MIT, OpenMM) to systematically evaluate cannabinoids, acidic precursors, active human metabolites, terpenes, cannflavins, and CB2-selective synthetic analogues across human oncology targets—producing **citation-audited, wet-lab-ready Preclinical Validation Dossiers** for academic and non-profit collaborators.

See the full 6-phase blueprint and quantitative Go/No-Go gates in [docs/RESEARCH_PLAN.md](docs/RESEARCH_PLAN.md).

## Architecture

- `crates/cannabis-onc-core`: Strongly-typed schemas (`Compound`, `BioactivityNm`, `Provenance`, Gate 1/2/3 verdicts) and compile-time `LicenseLane` separation (`PermissiveCore` vs. `NonCommercialExploratory`).
- `crates/cannabis-onc-ingest`: Async ingestion & Arrow/Parquet lake builders for public somatic oncology datasets (TCGA/GDC, cBioPortal, DepMap).
- `crates/cannabis-onc-compute`: Native C++ AutoDock Vina shard driver (zero Python required for CPU docking volunteers), SIMD similarity/pocket kernels, and SHA-256 shard verification.
- `crates/cannabis-onc-cli`: Unified cross-platform CLI (`cannabis-onc`).
- `kernels/`: Hermetic `uv`-managed physics & ML scripts (RDKit, QSAR/MMPA, Boltz-2, OpenMM, PyMOL).
- `exploratory_noncommercial/`: Strictly isolated directory for optional non-commercial-only exploratory analyses (e.g., AlphaGenome).

## Quick Start

```bash
# Build and run the Rust test suite
cargo test --workspace

# Inspect the CLI
cargo run -p cannabis-onc-cli -- --help

# Verify the example Phase 5 shard manifest
cargo run -p cannabis-onc-cli -- verify-manifest --manifest data/manifests/shards/example_shard.json
```

## Licensing

- **Code:** [Apache License 2.0](LICENSE) (includes explicit patent grant)
- **Original Curated Datasets & Dossiers:** [CC-BY 4.0](DATA_LICENSE.md) (with upstream source attribution)

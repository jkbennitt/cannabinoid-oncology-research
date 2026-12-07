# Open-Science Cannabinoid & Oncology Discovery Platform

> **Research & Preclinical Hypothesis Generation Only:** This repository is an open-science computational pharmacology, target-biology, and medicinal-chemistry platform. Outputs are **not** medical advice, clinical diagnoses, or treatment recommendations. All analyses explicitly separate **(1) direct antitumor mechanisms vs. supportive-care endpoints** and **(2) preclinical in vitro/animal models vs. human clinical trials**.

## Overview

This project combines a **Rust-First `Cargo` workspace** (Apache-2.0) with **hermetic `uv` physics/ML kernels** (RDKit, scikit-learn, AutoDock Vina, Boltz-2 MIT, OpenMM) to systematically evaluate cannabinoids, acidic precursors, active human metabolites, terpenes, cannflavins, and CB2-selective synthetic analogues across human oncology targets—producing **citation-audited, wet-lab-ready Preclinical Validation Dossiers** for academic and non-profit collaborators.

See the full 6-phase blueprint and quantitative Go/No-Go gates in [docs/RESEARCH_PLAN.md](docs/RESEARCH_PLAN.md).

## Architecture

- `crates/cannabis-onc-core`: Strongly-typed schemas (`Compound`, `BioactivityNm`, `Provenance`, Gate 1/2/3 verdicts), Gate 1/2/4 integrity verifiers, checkpointing, dossier rendering, `check-no-comments`, and compile-time `LicenseLane` separation (`PermissiveCore` vs. `NonCommercialExploratory`).
- `crates/cannabis-onc-ingest`: Async ingestion & curation for public biomedical APIs (Ensembl, UniProt, OLS4, ClinicalTrials.gov, PubMed/OpenAlex/EuropePMC/bioRxiv, openFDA, Open Targets, GTEx/HPA, Reactome/STRING/QuickGO, PubChem, ChEMBL, RCSB PDB, InterPro, TCGA/GDC, cBioPortal, DepMap).
- `crates/cannabis-onc-compute`: Native C++ AutoDock Vina shard driver (zero Python required for CPU docking volunteers), SIMD similarity/pocket kernels, and SHA-256 shard verification.
- `crates/cannabis-onc-cli`: Unified cross-platform CLI (`cannabis-onc`).
- `kernels/`: Hermetic `uv`-managed chemistry & ML scripts (RDKit, QSAR/MMPA, Boltz-2, OpenMM, PyMOL); tracked Python exists strictly under `kernels/`.
- `exploratory_noncommercial/`: Strictly isolated directory for optional non-commercial-only exploratory analyses (e.g., AlphaGenome).

## Quick Start

```bash
# Build and run the Rust test suite
cargo test --workspace --locked

# Enforce zero-comment policy and Rust-First boundary
cargo run --locked -p cannabis-onc-cli -- check-rust-first-boundary
cargo run --locked -p cannabis-onc-cli -- check-no-comments

# Verify Gate 1, Gate 2, Phase 4, and Phase 5 integrity (offline, deterministic)
cargo run --locked -p cannabis-onc-cli -- verify-gate1
cargo run --locked -p cannabis-onc-cli -- verify-gate2
cargo run --locked -p cannabis-onc-cli -- verify-phase4
cargo run --locked -p cannabis-onc-cli -- verify-phase5
cargo run --locked -p cannabis-onc-cli -- verify-all

# Inspect the CLI
cargo run --locked -p cannabis-onc-cli -- --help

# Verify the example Phase 5 shard manifest
cargo run --locked -p cannabis-onc-cli -- verify-manifest --manifest data/manifests/shards/example_shard.json
```

## Phase 5 — 3D Structural Selectivity, Docking, Boltz-2 Co-Folding & OpenMM MD (`in_silico`)

| Workstream | Pipeline Engine & Protocol | Key Verified Outputs (`evidence_tier: in_silico`) |
| --- | --- | --- |
| **5a Pocket Selectivity** | UniProt (`P34972` / `P21554` / `Q9Y2T6`), RCSB PDB, AlphaFold DB, Clustal Omega `1.2.4`, Foldseek `11.b853a93` | 40 orthosteric pocket columns; non-conserved CB2 selectivity drivers (`I110/L193/L96`, `L182/I267/N171`, `V261/L359/V242`) |
| **5b Docking & Strain** | pH 7.4 protonation, 25 ETKDGv3/MMFF94s conformers, 300 AutoDock Vina `1.2.7` dockings via native Rust shard driver | `5/5` crystal redocking controls PASS (`0.40–1.91 Å`); `10/10` decoy controls PASS (`+5.59` to `+9.02 kcal/mol`); `42/46` strain-qualified (`vcan_01482`, `vcan_00845`, `vcan_05934`, `vcan_02660`) |
| **5c Co-Folding & PLIF** | `Boltz-2 2.2.1` (`MIT`), MMseqs2 MSA server, native Rust 3D PLIF contacts (`14` complexes, `5` on orphan `GPR55`) | `CTRL_CB2_WIN55212_2` `0.844 Å` (`iptm=0.990`); `CTRL_GPR55_ML184` `1.176 Å` (`iptm=0.882`); `GPR55` kept at `gpr55_scoring_weight = 0.0` |
| **5d OpenMM MD** | `OpenMM 8.6.1` + `amber14-all.xml` + `OpenFF Sage 2.2.0` (`OBC2_Cutoff1.2nm`, `4 fs` HMR, `50 ps` eq + `500 ps` prod) | `6/6` trajectories stable (`mean_ligand_rmsd` `0.88–1.70 Å`, contact persistence `87.8–94.4%`); medoid PDBs committed |
| **5e–5f Gate 3 Evidence** | Ray-traced `PyMOL 3.2.0.3` figures, `5e_gate3_evidence_package.json`, [Phase 5 Gate 3 Dossier](dossiers/phase5_3d_physics_gate3_evidence.md) | `gate3_decision_status = pending_maintainer_review` (`recommended_pick: null`); offline CI verifier in [docs/PHASE5_REGENERATION.md](docs/PHASE5_REGENERATION.md) |

![CB2 vs CB1 vs GPR55 Orthosteric Pocket Selectivity](dossiers/figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png)

## Licensing

- **Code:** [Apache License 2.0](LICENSE) (includes explicit patent grant)
- **Original Curated Datasets & Dossiers:** [CC-BY 4.0](DATA_LICENSE.md) (with upstream source attribution)

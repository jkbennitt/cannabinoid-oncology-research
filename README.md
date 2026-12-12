# Open-Science Cannabinoid & Oncology Discovery Platform

> **Research & Preclinical Hypothesis Generation Only:** This repository is an open-science computational pharmacology, target-biology, and medicinal-chemistry platform. Outputs are **not** medical advice, clinical diagnoses, or treatment recommendations. All analyses explicitly separate **(1) direct antitumor mechanisms vs. supportive-care endpoints** and **(2) preclinical in vitro/animal models vs. human clinical trials**.

## Overview

This project combines a **Rust-First `Cargo` workspace** (Apache-2.0) with **hermetic `uv` physics/ML kernels** (RDKit, scikit-learn, AutoDock Vina, Boltz-2 MIT, OpenMM) to systematically evaluate cannabinoids, acidic precursors, active human metabolites, terpenes, cannflavins, and CB2-selective synthetic analogues across human oncology targets—producing **citation-audited, wet-lab-ready Preclinical Validation Dossiers** for academic and non-profit collaborators.

See the full 6-phase blueprint and quantitative Go/No-Go gates in [docs/RESEARCH_PLAN.md](docs/RESEARCH_PLAN.md).

## Donate Compute (Volunteer Quickstart)

Anyone can help run Phase 5 CPU docking and GPU co-folding/MD shards with **no Rust toolchain required**:
- **5-Minute Quickstart:** [docs/VOLUNTEER_QUICKSTART.md](docs/VOLUNTEER_QUICKSTART.md) (CPU binary download + Google Colab GPU track)
- **Prebuilt Binaries & Checksums:** [GitHub Releases](https://github.com/jkbennitt/cannabinoid-oncology-research/releases) on dated milestone tags (`gate*-*`, `phase*-*`, `launch-kit-*`; static Linux `musl`, macOS, Windows + `SHA-256SUMS`; see [docs/RELEASE_REPRODUCIBILITY.md](docs/RELEASE_REPRODUCIBILITY.md))
- **GPU Notebook (Free Colab/Kaggle):** [notebooks/colab/run_gpu_shard.ipynb](notebooks/colab/run_gpu_shard.ipynb)
- **Submission & License Rules:** [CONTRIBUTING.md](CONTRIBUTING.md) (maintainer-gated v1 acceptance; Phase 7 trust roadmap in [docs/PHASE7_TRUST_MODEL.md](docs/PHASE7_TRUST_MODEL.md))

```bash
# Check host tools, list shards, run the 1-task example shard, and verify the submission bundle
cannabis-onc shard doctor
cannabis-onc shard list
cannabis-onc shard run --manifest data/manifests/shards/example_shard.json
cannabis-onc verify-shard-results --bundle shard_output/example_shard_0001/result_bundle.json
```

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

# Verify Gate 1, Gate 2, Gate 3, Phase 4, and Phase 5 integrity (offline, deterministic)
cargo run --locked -p cannabis-onc-cli -- verify-gate1
cargo run --locked -p cannabis-onc-cli -- verify-gate2
cargo run --locked -p cannabis-onc-cli -- verify-gate3
cargo run --locked -p cannabis-onc-cli -- verify-phase4
cargo run --locked -p cannabis-onc-cli -- verify-phase5
cargo run --locked -p cannabis-onc-cli -- verify-all
cargo run --locked -p cannabis-onc-cli -- verify-shard-results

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

## Gate 3 — Oncology Safety & Synthesizability (`in_silico`, Confirmed by Maintainer)

| Workstream | Pipeline Engine & Protocol | Key Verified Outputs (`evidence_tier: in_silico`) |
| --- | --- | --- |
| **g3e Supplemental MD** | `OpenMM 8.6.1` (`AM1-BCC` + `OpenFF Sage 2.2.1` GBn2, 50 ps eq + 500 ps prod, seed `20261208`) for `vcan_00845` | `MD_G3_CB2_vcan_00845` passes strict C1 stability (`mean RMSD = 1.659 A`, `contact persistence = 0.9014`, `0` clashes) |
| **g3a CYP & Efflux ML** | Sigmoid-calibrated `scikit-learn 1.9.1` (`seed=20261208`, scaffold + `Tanimoto >= 0.50` cluster + post-2018 temporal CV) on `21,095` untruncated ChEMBL rows (`share_alike_cc_by_sa_3_0`) | Scaffold AUCs `0.7771–0.8271`, cluster AUCs `0.6585–0.7310` (`bleed = 0.0`), temporal AUCs `0.6481–0.7333`, scramble `0.4924–0.5067`; `11/15` drug controls (`34/38` checks); explicit AD penalty |
| **g3b ICI Literature** | NCBI PubMed `esummary` + CrossRef/OpenAlex verification (`25` citations including primary null cohorts `PMID:36535195` & `39704258`, reviews/guidelines `evidence_tier: null`) | `6` clinical (`4` harm, `2` primary null + `40184324` mixed/null), `12` preclinical `in_vivo`, `2` `in_vitro`, `5` `null`; heuristic polarity-caution index (`risk_model_type` labeled) |
| **g3c Route & Vendors** | `RDKit 2025.9.5` `ReactionFromSmarts` product execution (`kernels/gate3_route_validator.py`) + live PubChem PUG-View named vendors + deduplicated patents + ChEMBL + ORD v2 | `15/15` product-verified routes (`100%` named commercial building blocks, `0` `"PubChem"` vendor false positives); `2` Tier-2, `8` Tier-3, `5` Tier-4 blocked (`unassigned stereo`) |
| **g3d Decision Record** | Strict C1+C2+C3 gating (`C1 0.40 + C2a 0.20 + C2b 0.15 + C3 0.25`, `gpr55_scoring_weight = 0.0`), [Gate 3 Dossier](dossiers/gate3_oncology_safety_synthesizability.md), [Decision Record](docs/gate_decisions/gate3.md) | `status = passed_maintainer_approved` (`3/15` strictly eligible): CNS `vcan_05934` (`TCGA-GBM`) & Peripheral `vcan_00845` (`TCGA-PAAD` + `TCGA-BRCA` jointly), gated on Phase 6 entry wet-lab polarity/CYP/efflux assays + commercial comparators (`Sch-336`, CB2 reference); regen in [docs/GATE3_REGENERATION.md](docs/GATE3_REGENERATION.md) |

![CB2 vs CB1 vs GPR55 Orthosteric Pocket Selectivity](dossiers/figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png)

## Licensing

- **Code:** [Apache License 2.0](LICENSE) (includes explicit patent grant)
- **Original Curated Datasets & Dossiers:** [CC-BY 4.0](DATA_LICENSE.md) (with upstream source attribution)

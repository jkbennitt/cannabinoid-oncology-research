# Phase 7 Trust Model (Deferred Roadmap Stub)

## Current v1 Trust Boundary (Maintainer-Gated)

In v1, volunteer compute relies on **deterministic validation + maintainer gatekeeping**:

1. **Cryptographic & Schema Integrity (`verify-shard-results`):** CI enforces manifest SHA-256 matching, per-task input hashes (`ligand_smiles_sha256`, `receptor_pdbqt_sha256`, `ligand_pdbqt_sha256`, reference MSA/PDB hashes), pinned tool versions/SHA-256 digests, canonical docking boxes, PDBQT pose remark consistency, and physical/stochastic sanity bounds.
2. **Human Review & Merge Gate:** All submissions arrive as Pull Requests and are reviewed and merged solely by the repository maintainer (`@jkbennitt`) before any result feeds downstream curation.

## Deliberately Deferred to Phase 7

The following trustless and cross-hardware mechanisms are explicitly **out of scope for v1** and deferred to Phase 7:

- **Redundant Multi-Volunteer Quorum:** Dispatching identical shards to multiple independent volunteers and comparing pose/energy consensus distributions automatically.
- **Cross-Hardware Bit-Reproducibility & Drift Calibration:** Quantifying IEEE-754 / `libm` / CUDA driver variance across `x86_64`, `aarch64`, Apple Silicon, and diverse NVIDIA GPUs beyond the v1 stochastic envelope.
- **Cryptographic Contributor Attestations:** Hardware/CI-backed OIDC or Sigstore signing of result bundles tied to contributor identities.
- **Automated Shard Claim Leasing:** Server-backed or issue-bot shard locking, expiry, and automatic result aggregation into curated Parquet tables.

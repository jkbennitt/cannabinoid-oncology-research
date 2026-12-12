# Contributing to Open-Science Cannabinoid & Oncology Discovery

> **New Volunteer? Start Here:** Follow the 5-minute, zero-build [Volunteer Compute Quickstart](docs/VOLUNTEER_QUICKSTART.md) to run a CPU docking shard or a Google Colab GPU shard.

## 1. Scientific Scope & Guardrails (Mandatory)

1. **Research & Preclinical Hypothesis Generation Only:** Every computational output carries `evidence_tier: in_silico` and prioritizes wet-lab validation experiments. Do not make medical claims, patient-management claims, or clinical generalizations anywhere in docs, commit messages, or PR descriptions.
2. **Strict Separation of Endpoints & Models:** Always keep **(1) direct antitumor mechanisms vs. supportive-care endpoints** and **(2) preclinical in vitro/animal models vs. human clinical studies** clearly separated and labeled.
3. **No Gate or Scoring Changes in Compute PRs:** Volunteer shard PRs must **never** modify `data/curated/**`, `dossiers/**`, `docs/gate_decisions/**`, `data/manifests/shards/**`, or Gate scoring weights (`gpr55_scoring_weight` remains `0.0`).

## 2. License Lanes (`LicenseLane`)

All code and volunteer compute results stay strictly in the permissive open-science lane:

| Lane | Allowed Paths | License |
| --- | --- | --- |
| `permissive_core` (code) | `crates/`, `kernels/`, `notebooks/` | **Apache-2.0** ([LICENSE](LICENSE)) |
| `permissive_core` (data) | `data/curated/`, `data/manifests/`, `data/submissions/shards/`, `dossiers/` | **CC-BY 4.0** ([DATA_LICENSE.md](DATA_LICENSE.md)) |
| `share_alike_cc_by_sa_3_0` | `*_cc_by_sa.json`, `*_cc_by_sa.parquet` | **CC-BY-SA-3.0** (isolated; never mixed into `CC-BY 4.0` files) |
| `non_commercial_exploratory` | `exploratory_noncommercial/` | Non-commercial only (isolated; never feeds `permissive_core`) |

Third-party tools (`AutoDock Vina 1.2.7` `Apache-2.0`, `Boltz-2 2.2.1` `MIT`, `OpenMM 8.6.1` `MIT/LGPL-3.0`, etc.) retain full verbatim upstream texts in [.licenses/](.licenses/). Any new third-party dependency must ship its verbatim `LICENSE` text in `.licenses/`.

## 3. Volunteer Shard Result Submissions (v1 Maintainer-Gated)

1. **Claiming a shard:** Run `cannabis-onc shard list` to see available manifests and existing submissions. Check open PRs before starting a large shard so work is not duplicated.
2. **Where files go:** Place your run output strictly under:
   ```text
   data/submissions/shards/<shard_id>/<YYYYMMDD>_<github_handle>_<short_tag>/
     result_bundle.json
     poses/                  (for CPU Vina/Smina shards)
     structures/             (optional PDBs for GPU Boltz-2/OpenMM shards)
   ```
3. **Required provenance in `result_bundle.json` (`schema_version: "2.0"`):**
   - `manifest_sha256`, `bundle_blake3`, `provenance_sha256`
   - `license_lane: "permissive_core"`, `evidence_tier: "in_silico"`, `dry_run: false`
   - `tool_provenance` (`tool_name`, `tool_version`, `binary_sha256` or `weight_sha256s` / `force_fields`, `accelerator`, and run `parameters` matching canonical docking boxes)
   - Per-task `random_seed`, `input_hashes` (`ligand_smiles_sha256`, `receptor_pdbqt_sha256`/`ligand_pdbqt_sha256` or `msa_csv_sha256`/`receptor_pdb_sha256`), and output file hashes (`pose_pdbqt_sha256` / `artifact_sha256`).
   - Zero machine-local home-directory paths.
4. **Automated CI Check & Maintainer Review:** Every PR runs `cannabis-onc verify-shard-results` and `cannabis-onc verify-all`. Malformed, unpinned, hash-mismatched, or out-of-bounds submissions fail CI automatically. Acceptance in v1 is maintainer-gated (`@jkbennitt` reviews and merges). See [docs/PHASE7_TRUST_MODEL.md](docs/PHASE7_TRUST_MODEL.md) for the deferred Phase 7 trust roadmap.
5. **Open PR with Template:** Use [the Shard Result PR Template](.github/PULL_REQUEST_TEMPLATE/shard_result.md).

## 4. Code & Engineering Contributions

This repository enforces a **Rust-First** architecture and **Code-as-SSOT** (`no-comments` and `prove-it-works` in [AGENTS.md](AGENTS.md)):
- First-party Python is permitted **only** under `kernels/`.
- Zero comments (`//`, `///`, `/* */`, `#`) and zero lint/type suppressions (`#[allow(...)]`, `# noqa`, `# type: ignore`) in `crates/**/*.rs` and `kernels/**/*.py`.
- All PRs touching code must pass locally and in CI:
  ```bash
  cargo clippy --workspace --all-targets -- -D warnings
  cargo test --workspace --locked
  cargo run --locked -p cannabis-onc-cli -- check-rust-first-boundary
  cargo run --locked -p cannabis-onc-cli -- check-no-comments
  cargo run --locked -p cannabis-onc-cli -- verify-all
  cargo run --locked -p cannabis-onc-cli -- verify-shard-results
  ```

---
description: Enforces Lauren Tan (@poteto) pstack engineering discipline (no-comments, prove-it-works, unslop, fix-root-causes, TDD) and open-science hygiene across this repository.
---

# Repository Engineering Rules (Code Is the SSOT)

This repository firmly enforces the **`pstack` / Code-as-SSOT** engineering discipline (adapted from Lauren Tan / `@poteto`): **code, types, and behavioral tests are the Single Source of Truth (SSOT).**

## 1. Core Engineering Principles

1. **Zero Code Comments (`no-comments`):**
   - No narrative, phase-narration, restated-logic, or `TODO`/`FIXME` comments in `crates/**/*.rs` or `kernels/**/*.py`.
   - No lint or type suppression comments/attributes (`#[allow(...)]`, `# noqa`, `# type: ignore`, `# pyright: ignore`).
   - Express intent via domain types, named constants, explicit `clap` attributes (`#[command(about = "...")]`), and tests.
   - Sole machine-required exceptions: `#!/usr/bin/env ...` shebangs and PEP 723 `# /// script` headers in standalone `uv` scripts.
2. **Rust-First Boundary:**
   - All public API ingestion, data curation, scoring, gate evaluation, checkpointing, dossier rendering, verification, linting, and orchestration live in `crates/`.
   - Python is permitted **only** under `kernels/` strictly where C++/CUDA bindings require it (RDKit, scikit-learn, OpenMM, Boltz-2); tracked `.py` files anywhere outside `kernels/` fail CI (`cargo run -p cannabis-onc-cli -- check-rust-first-boundary`).
3. **Fix Root Causes (`fix-root-causes`):**
   - Never hide broken data, invalid chiral SMILES, unit mismatches, or API pagination errors behind silent `try/except: continue` fallbacks or workarounds. Diagnose and fix the root cause structurally.
4. **Test Behavior, Not Implementation (`tdd`):**
   - Write failing behavioral tests first for scientific invariants (Gate 2 artifact cutoffs, `uM`→`nM` normalization, chiral InChIKey fidelity, `PermissiveCore` license isolation, deterministic shard hashing).
5. **Prove It Works (`prove-it-works`):**
   - Never claim a code or science step is done without executed command output and phase-specific positive/negative controls.
6. **High-Signal Output (`unslop`):**
   - Keep `README.md`, PRs, and Wet-Lab Collaborator Dossiers concise, table-driven, provenance-backed, and free of AI filler or hype.

## 2. Workspace Skills (Activate Before Commit / PR)

- `.agents/skills/no-comments/SKILL.md` — mandatory pre-commit Comment Sicko audit (`cargo run -p cannabis-onc-cli -- check-no-comments` and `check-rust-first-boundary`).
- `.agents/skills/prove-it-works/SKILL.md` — engineering & scientific control verification checklist.
- `.agents/skills/unslop/SKILL.md` — prose and code tightness audit for public docs and dossiers.

## 3. Open-Science & License Isolation

- Keep all permissive open-science code and curated data (`crates/`, `kernels/`, `data/curated/`, `dossiers/`) strictly under `LicenseLane::PermissiveCore` (**Apache-2.0** code / **CC-BY 4.0** data).
- Keep ShareAlike upstream data (e.g., Human Protein Atlas and raw ChEMBL bioactivities, **CC-BY-SA-3.0**) isolated in dedicated `*_cc_by_sa.json` / `*_cc_by_sa.parquet` files with an explicit `share_alike_cc_by_sa_3_0` lane; never copy HPA/ChEMBL ShareAlike strings or raw rows into `CC-BY 4.0` dossiers or `permissive_core` files.
- Isolate optional non-commercial exploratory analyses (e.g., AlphaGenome, AlphaFold 3 weights) exclusively under `exploratory_noncommercial/`.
- Store full verbatim upstream `LICENSE` and `NOTICE` texts extracted directly from exact pinned wheels and upstream sources (including copyright lines, e.g., `pyarrow_NOTICE.txt`, `cc_by_sa_3_0_LICENSE.txt`, `cc_by_sa_4_0_LICENSE.txt`, NCBI terms) in `.licenses/` — never truncated texts, altered copyright headers, or one-line review notes — for **every** entry in `data/config/*_tool_pins.json`, including dual-licensed runtimes/platforms in use (e.g., OpenMM OpenCL `LGPL-3.0`) and prep helpers (`meeko` `LGPL-2.1`, `openbabel` `GPL-2.0`). Label each tool with an explicit `license_files` list and accurate per-tool `license_scope` (never a blanket `"Permissive"` label).
- Enforce **strict subprocess-only isolation** (`Command::new` / `subprocess.run`) for GPL/LGPL tools; never import `openbabel` or `meeko` directly in Python kernels, and verify zero forbidden imports statically in phase verifiers.
- Never commit `.env` secrets, personal DNA/23andMe files, copyrighted publisher PDFs, publisher-copyrighted abstract excerpts, or machine-local `/Users/...` paths in docs or PR bodies.

## 4. Gate Scoring & Scientific Audit Guardrails

1. **Rule/Data Separation:** Never widen a Gate decision rule in the same commit as curated data that needs the widening. Any rule change requires a documented scientific rationale in `docs/RESEARCH_PLAN.md` and an independent behavioral test fixture before applying it to repository data.
2. **De-Pinned Rule-Based & Geometry Verification:** Integrity verifiers (`cargo run -p cannabis-onc-cli -- verify-gate1`, `verify-gate2`, `verify-gate3`, `verify-phase4`, `verify-phase5`), Rust CLI validators, and regression tests must recompute verdicts, summary counts, cohort dispositions, baseline (`beats_*`), heuristic safety indices (ICI risk score/tier, physicochemical BBB scores), control `expected_class` cross-checks against config JSONs, negative-control/gate booleans, Parquet column values (never row counts/schemas alone), pinned scoring weights, `scope_guardrail` / `gpr55_role_note`, banned clinical/dosing/overstatement phrases (`mg/kg`, `i.p.`, `"calibrated"` without Platt/isotonic calibration, unsupported mechanistic claims), and 3D geometry (Kabsch Cα superpositions, redocked/co-fold RMSDs, pocket-aligned displacements, PLIFs) directly from raw inputs, tabular columns, and committed coordinate files — never trust stored booleans, pinned count tuples, or unverified summary floats. Guard verifiers and renderers against panics/NaNs (`.get()`/`.context()`, zero-norm guards in rigid-body solvers), clean stale output artifacts before writing new top-K sets, explicitly report verifier scope (`offline_*` vs. live engine reruns), fix CI history (`fetch-depth: 0`) rather than softening immutability checks, and use `1e-12` relative/absolute float tolerance (`math.isclose` / `is_close`) across `x86_64` vs. `arm64`.
3. **Assay-Type & Evidence-Tier Hygiene:** Never place receptor affinities/EC50s in cellular `IC50_cell` tables. Tag every pathway anchor with its true `evidence_tier` (`in_vitro` vs. `in_vivo`), distinguish loss-of-function inhibition from receptor agonism, keep non-library probe hits marked `library_compound_matched: false`, and never conflate separate experimental arms or rescue conditions.
4. **Within-Band Humility & Audit Reset:** Survey competing indications with symmetric inclusion criteria, scope subtype liabilities (e.g., `HER2+`) strictly to that subtype alongside conflicting model studies, and leave peripheral/gate picks unlocked (`recommended_pick: null` / `within_band_pending_maintainer_approval`) for maintainer approval when candidates fall inside the sensitivity band. If an audit invalidates evidence behind a prior gate approval and remediation materially alters scores, eligibility, or within-band cohorts, reset the gate to `pending_maintainer_review` (`recommended_pick: null`) until the maintainer explicitly re-confirms on the repaired package (and clearly explain why).
5. **Reproducible Pipelines, Environment Pinning & Canonical Row Hashing:** Commit all generating Rust code (`crates/`), hermetic compute kernels (`kernels/`), config tables (`data/config/*.json`), and lockfiles (`Cargo.lock`, `uv.lock`, and cross-platform `pixi.toml`/`pixi.lock` for physics/ML kernels) alongside every curated table (never leave generators only in scratch directories). Exact-pin PEP 723 script dependencies, pin SHA-256 digests for downloaded model weights and reference MSAs in `data/config/*_tool_pins.json`, and support deterministic offline inputs (e.g., `--msa-dir`) rather than relying solely on mutable remote servers. Compute `provenance_sha256` over canonical sorted-key row content (excluding the hash field itself), never only `source|id|timestamp`.
6. **Primary-Metadata Literature & Trial Hygiene:** Classify publication types via official PubMed `esummary` `pubtype` so reviews, editorials, meta-analyses, and errata carry `evidence_tier: null` and never count as experimental evidence; leave undetermined tiers `null` rather than inferring from titles alone; verify receptor-antagonist/KO rescue flags against full abstracts and record published errata. Collapse multi-part registrations of the same trial into one `study_group_id`, apply one written rule to multi-tumor basket trials, and always report an objective data-only ranking alongside any subjective safety/regimen-compatibility or indication-specific sensitivity case.
7. **Tri-State Execution, AD Honesty & Executed Chemistry Routes:** Represent unexecuted computational stages explicitly as `"not_run"` (never collapse `"not_run"` into `"fail"` via `.unwrap_or(false)`), and enforce every mandated gate bar (e.g., Boltz-2 + OpenMM MD pass for C1) as a true pass requirement rather than a score-only bonus. Distinguish transporter `IC50` inhibition (DDI perpetrator) from substrate efflux ratios (`BA/AB`), report probability calibration (Brier/ECE) + Tanimoto cluster/temporal CV + applicability-domain coverage/penalties, and disclose every control miss with its in-domain/OOD status. Verify synthetic routes by executing `ReactionFromSmarts` to exact product match with 100% consumption of named-vendor commercial building blocks (never SMILES-parse + heavy-atom count alone), and hard-block unassigned stereocenters (`tier_4_blocked_unassigned_stereo`).

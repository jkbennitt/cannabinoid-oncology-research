---
name: prove-it-works
description: >-
  Proof-of-work verification skill (adapted from Lauren Tan / @poteto's pstack)
  tuned for computational drug discovery. Requires executed command output,
  behavioral tests, and domain positive/negative controls before claiming any
  engineering or scientific phase is complete.
---

# `prove-it-works` — Engineering & Scientific Proof of Work

Never declare a code change, data pipeline, QSAR model, or 3D docking run "done" based on static inspection alone. Show executed verification evidence.

## 1. Engineering Verification (Mandatory for Code Changes)

1. Run `python3 scripts/check_no_comments.py` — must pass with 0 violations.
2. Run `cargo clippy --workspace --all-targets -- -D warnings` — must pass with 0 warnings.
3. Run `cargo test --workspace` — all unit and behavioral tests must pass.
4. For any shard manifest change, run `cargo run -p cannabis-onc-cli -- verify-manifest --manifest <path>` and record the deterministic SHA-256 digest.

## 2. Scientific Positive & Negative Controls (Mandatory per Research Phase)

- **Phase 1 (Literature & Clinical Audit):** Run `citation-checker` + `citation-check-viewer` on every claim entering a dossier; every row must have a verified `NCT` / `DOI` / `PMID` and explicit `Antitumor` vs. `Supportive` tag.
- **Phase 2 (Target Mapping):** Verify `Ensembl`, `UniProt`, `MONDO`/`EFO`, and `UBERON` IDs resolve cleanly; confirm baseline CNS (`CNR1`) vs. peripheral/immune (`CNR2`) expression matches known biology as a positive control.
- **Phase 3 (Chemistry & Bioactivity):** Verify chiral `InChIKey` fidelity (e.g., `(-)-trans-Δ9-THC` distinct from enantiomer), `nM` unit normalization, and Gate 2 rejection of known high-concentration (`>10 uM`) unverified cellular artifacts.
- **Phase 4 (QSAR & MMPA):** Report real nested-CV metrics on strict chronological splits (`max(train_date) < min(test_date)`); verify 100% labeled series coverage with zero silent row drops.
- **Phase 5 (3D Docking, Co-Folding & MD):**
  - **Mandatory redocking control:** Before trusting candidate cannabinoid docking scores on an experimental PDB structure (e.g., CB2 `6PT0`), redock the native co-crystal ligand and confirm heavy-atom RMSD `< 2.0 Å`.
  - Report bound conformational strain (`ΔE_strain`), engine name, license, and random seed in `inference_metadata.json`.
- **Phase 6 (Dossiers):** Confirm zero unverified citations, zero personal/secret files, and clean `PermissiveCore` license isolation.

## 3. Gate & Verifier Integrity Checklist

1. **Exercise every rule leg:** Write behavioral tests covering both pass and reject boundaries for every conditional branch in a gate evaluator (e.g., cellular `IC50_cell <= 5000 nM` with rescue at `SI = 3.0 -> reject`, `SI = 3.01 -> pass`, `SI = None -> reject`; unrescued `IC50_receptor -> reject`).
2. **Recompute, do not snapshot:** Integrity verifiers must recompute row verdicts, summary totals, and rule-derived dispositions from curated inputs and verify 100% agreement with the Rust CLI (`cargo run -p cannabis-onc-cli -- validate-phase3 ...`) instead of asserting static count tuples or fixed winner names.
3. **Cross-platform float tolerance:** Compare recomputed IEEE-754 floats with `math.isclose(..., rel_tol=1e-12, abs_tol=1e-12)` so macOS `arm64` and Linux `x86_64` `libm` 1-ULP differences do not cause false failures or masked drifts.
4. **Exact full-text citation coverage:** Report claim entailment explicitly as `"<supported> of <total> claims verified against full text, <no_fulltext> without full text"`, rather than raw dictionary dumps.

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

1. Run `cargo run -p cannabis-onc-cli -- check-rust-first-boundary` — must pass with 0 `.py` files tracked outside `kernels/`.
2. Run `cargo run -p cannabis-onc-cli -- check-no-comments` — must pass with 0 violations.
3. Run `cargo clippy --workspace --all-targets -- -D warnings` — must pass with 0 warnings.
4. Run `cargo test --workspace --locked` — all unit and behavioral tests must pass.
5. For any shard manifest change, run `cargo run -p cannabis-onc-cli -- verify-manifest --manifest <path>` and record the deterministic SHA-256 digest.
6. For pushes/PRs touching CI or verifiers, ensure `actions/checkout` keeps `fetch-depth: 0` when checks inspect historical commits, confirm remote GitHub Actions CI passes on the pushed `HEAD` SHA, and record the completed CI job URL on the PR once green.

## 2. Scientific Positive & Negative Controls (Mandatory per Research Phase)

- **Phase 1 (Literature & Clinical Audit):** Run `citation-checker` + `citation-check-viewer` on every claim entering a dossier; verify every row has a canonical `NCT` / `DOI` / `PMID`, an explicit `antitumor` vs. `supportive_care` tag, and a recomputed row-content `provenance_sha256`. Confirm via PubMed `esummary` `pubtype` that zero reviews/editorials/errata carry experimental `evidence_tier` values, audit every KO/rescue flag against full abstracts, verify multi-part trial deduplication (`study_group_id`) and uniform multi-tumor attribution, and confirm zero copyrighted abstract excerpts are committed.
- **Phase 2 (Target Mapping & Gate 1):** Verify primary `Ensembl`, `UniProt` (exact primary `geneName`, no synonym collisions like `FAAH`→`FA2H`), `MONDO`/`EFO`, and `UBERON` IDs resolve cleanly; confirm Open Targets scores come from direct `disease(efoId).associatedTargets(Bs: ...)` lookups (no target-side top-N truncation or text-mining substitutes); confirm baseline CNS (`CNR1`) vs. peripheral/immune (`CNR2`) and liver (`CYP3A4`) expression controls pass; verify zero HPA (`CC-BY-SA-3.0`) strings leak into `CC-BY-4.0` dossiers; and run cell-by-cell zero-drift verification between curated JSONs, scoring docs, and dossier tables.
- **Phase 3 (Chemistry & Bioactivity):** Verify chiral `InChIKey` fidelity (e.g., `(-)-trans-Δ9-THC` distinct from enantiomer), `nM` unit normalization, and Gate 2 rejection of known high-concentration (`>10 uM`) unverified cellular artifacts.
- **Phase 4 (QSAR & MMPA):**
  - Report nested-CV and held-out metrics on strict chronological splits (`max(train_date) < min(test_date)`, zero InChIKey overlap), verifying 100% labeled series coverage and running `trivial_mean` + `physchem_2d` Ridge baselines on both per-target models AND derived headline tasks (e.g., paired selectivity).
  - Enforce a joint pass gate: a model passes only if it beats **both** baselines AND passes the tightened `y`-scrambling control on both mean and worst permutation (`mean_cv <= 0.05`, `mean_test <= 0.05`, `max_test <= 0.10`); formally mark any failing target `failed_disqualified_do_not_use_for_ranking` and enforce `0.0` scoring weight.
  - Include negative regression tests for falsified baseline/gate flags, single-permutation scramble spikes, and disallowed point fold-ratios or high-sig-fig predictions.
- **Phase 5 (3D Docking, Co-Folding & MD):**
  - **Mandatory redocking & coordinate controls:** Commit native co-crystal redocked ligand PDBs (`redocked_*.pdb`) and verify heavy-atom RMSD `< 2.0 Å` directly from 3D coordinates (not stored floats). Recompute Kabsch Cα superpositions, co-fold Cα/ligand RMSDs, and pocket-Cα-aligned MD medoid displacements + PLIFs from committed PDBs.
  - **Parquet value & stale-artifact checks:** Read and cross-check every pose row/column in `5b_docking_poses.parquet` against JSON summaries (controls, decoys, shortlist), and clear stale `docked_*.pdb` outputs before writing refreshed top-K structures.
  - **Negative tamper suite:** Include automated tests proving the verifier rejects a same-row-count tampered Parquet, shifted `redocked_*.pdb` / `cofold_*.pdb` coordinates, missing `.licenses/*.txt` files for any pinned tool, direct `import openbabel` / `import meeko` in `kernels/phase5*.py`, and empty-array dossier inputs without panicking.
  - **Pinning & provenance:** Report bound conformational strain (`ΔE_strain`), engine name, per-tool license + isolation scope, weight/MSA SHA-256 pins, cross-platform `pixi.lock`, and random seed.
- **Gate 3 (Oncology Safety, Calibrated ADME/CYP ML & Synthesizability):**
  - **C1 (3D Stability):** Confirm every Gate 3-eligible lead has BOTH Boltz-2 co-fold AND OpenMM MD pass (`medoid_pdb_sha256`, recomputed PLIF, `evaluate_md_stability`), with `"not_run"` tracked distinctly from `"fail"`.
  - **C2a (CYP & Transporter ML):** Confirm untruncated ChEMBL training data (`fetched_rows >= total_count`) isolated in `share_alike_cc_by_sa_3_0`, explicit sigmoid/isotonic probability calibration (raw vs. calibrated Brier & ECE), Tanimoto `>= 0.50` cluster CV (`bleed <= 0.01`) + temporal split, separation of transporter `IC50` inhibition from physicochemical BBB heuristics, AD extrapolation penalty/warning, and config-verified drug control `expected_classes` with full miss disclosures.
  - **C2b (ICI Safety Literature):** Confirm balanced primary citation coverage (including null/negative clinical studies), endpoint-verified p-values, expanded Rule 6 non-primary exclusions (`Systematic Review`, `Scoping Review`, `Letter`, `Retracted Publication`), explicit heuristic risk labeling, and clean preclinical prose (zero dosing/efficacy claims).
  - **C3 (Routes & Availability):** Confirm RDKit `ReactionFromSmarts` step-by-step execution yields the exact target product consuming 100% of named-vendor commercial building blocks (rejecting `"PubChem"`/`"ChemIDplus"`), deduplicated patent counts separate from FTO, and hard Tier 4 blocking of unassigned stereocenters.
  - **Adversarial Re-Render Tamper Suite:** Include automated tests proving `validate-gate3` rejects tampered ICI risk scores, zeroed BBB heuristics, flipped control `expected_classes`, altered scoring weights, clinical guardrail phrases, promoted unassigned-stereo leads, fake `"PubChem"` vendors, and perturbed MD medoid PDBs — even after downstream decision packages and dossiers are re-assembled and re-rendered.
- **Phase 6 (Dossiers):** Confirm zero unverified citations, zero personal/secret files, and clean `PermissiveCore` license isolation.

## 3. Gate & Verifier Integrity Checklist

1. **Exercise every rule leg:** Write behavioral tests covering both pass and reject boundaries for every conditional branch in a gate evaluator (e.g., cellular `IC50_cell <= 5000 nM` with rescue at `SI = 3.0 -> reject`, `SI = 3.01 -> pass`, `SI = None -> reject`; unrescued `IC50_receptor -> reject`).
2. **Recompute, do not snapshot:** Integrity verifiers must recompute row verdicts, summary totals, rule-derived dispositions, baseline `beats_*` booleans, and negative-control/gate verdicts directly from curated inputs/raw metrics and verify 100% agreement with the Rust CLI (`validate-phase3`, `validate-phase4`, etc.) instead of asserting static count tuples, stored booleans, or fixed winner names.
3. **Cross-platform float tolerance:** Compare recomputed IEEE-754 floats with `math.isclose(..., rel_tol=1e-12, abs_tol=1e-12)` so macOS `arm64` and Linux `x86_64` `libm` 1-ULP differences do not cause false failures or masked drifts.
4. **Exact full-text citation coverage:** Report claim entailment explicitly as `"<supported> of <total> claims verified against full text, <no_fulltext> without full text"`, rather than raw dictionary dumps.

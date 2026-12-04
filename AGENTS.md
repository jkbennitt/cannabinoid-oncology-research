---
description: Enforces Lauren Tan (@poteto) pstack engineering discipline (no-comments, prove-it-works, unslop, fix-root-causes, TDD) and open-science hygiene across this repository.
---

# Repository Engineering Rules (Code Is the SSOT)

This repository firmly enforces the **`pstack` / Code-as-SSOT** engineering discipline (adapted from Lauren Tan / `@poteto`): **code, types, and behavioral tests are the Single Source of Truth (SSOT).**

## 1. Core Engineering Principles

1. **Zero Code Comments (`no-comments`):**
   - No narrative, phase-narration, restated-logic, or `TODO`/`FIXME` comments in `crates/**/*.rs`, `kernels/**/*.py`, or `scripts/**/*.py`.
   - No lint or type suppression comments/attributes (`#[allow(...)]`, `# noqa`, `# type: ignore`, `# pyright: ignore`).
   - Express intent via domain types, named constants, explicit `clap` attributes (`#[command(about = "...")]`), and tests.
   - Sole machine-required exceptions: `#!/usr/bin/env ...` shebangs and PEP 723 `# /// script` headers in standalone `uv` scripts.
2. **Fix Root Causes (`fix-root-causes`):**
   - Never hide broken data, invalid chiral SMILES, unit mismatches, or API pagination errors behind silent `try/except: continue` fallbacks or workarounds. Diagnose and fix the root cause structurally.
3. **Test Behavior, Not Implementation (`tdd`):**
   - Write failing behavioral tests first for scientific invariants (Gate 2 artifact cutoffs, `uM`→`nM` normalization, chiral InChIKey fidelity, `PermissiveCore` license isolation, deterministic shard hashing).
4. **Prove It Works (`prove-it-works`):**
   - Never claim a code or science step is done without executed command output and phase-specific positive/negative controls.
5. **High-Signal Output (`unslop`):**
   - Keep `README.md`, PRs, and Wet-Lab Collaborator Dossiers concise, table-driven, provenance-backed, and free of AI filler or hype.

## 2. Workspace Skills (Activate Before Commit / PR)

- `.agents/skills/no-comments/SKILL.md` — mandatory pre-commit Comment Sicko audit (`python3 scripts/check_no_comments.py`).
- `.agents/skills/prove-it-works/SKILL.md` — engineering & scientific control verification checklist.
- `.agents/skills/unslop/SKILL.md` — prose and code tightness audit for public docs and dossiers.

## 3. Open-Science & License Isolation

- Keep all permissive open-science code and curated data (`crates/`, `kernels/`, `data/curated/`, `dossiers/`) strictly under `LicenseLane::PermissiveCore` (**Apache-2.0** code / **CC-BY 4.0** data).
- Isolate optional non-commercial exploratory analyses (e.g., AlphaGenome, AlphaFold 3 weights) exclusively under `exploratory_noncommercial/`.
- Never commit `.env` secrets, personal DNA/23andMe files, or copyrighted publisher PDFs.

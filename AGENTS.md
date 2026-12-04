---
description: Enforces Lauren Tan (@poteto) no-comments / Code-as-SSOT discipline and open-science hygiene across this repository.
---

# Repository Engineering Rules (Code Is the SSOT)

This repository firmly enforces the **`no-comments`** discipline (inspired by Lauren Tan / `@poteto`'s `pstack` `/no-comments` skill): **in the age of AI coding, the code itself is the Single Source of Truth (SSOT).**

## 1. Zero Code Comments Policy (Strict)

- **No narrative, explanatory, section-header, or phase-narration comments** in source code (`crates/**/*.rs`, `kernels/**/*.py`). Do not restate what code does, narrate steps (`// Phase 1`, `# step 2`), or leave `TODO` / `FIXME` prose.
- **No lint, compiler, or type suppression comments** (`#[allow(...)]`, `# noqa`, `# type: ignore`, `# pylint: disable`). Never silence a warning or type error with a comment or attribute excuse—fix the underlying design, types, or test so the compiler and linter pass cleanly.
- **Encode intent in code, not prose:**
  - Use explicit, self-documenting type, enum, struct, function, and constant names.
  - Encode domain invariants in Rust's type system (e.g., `CuratedDataset<PermissiveCore>`, `LicenseLane`, `GateVerdict`) and automated tests (`#[cfg(test)]`, `pytest`).
  - Use explicit `clap` attributes (`#[command(about = "...")]`) instead of `///` doc comments in Rust CLI definitions.
- **Sole narrow exceptions (automated checks enforce these):**
  1. Machine-parsed tool directives strictly required by a runtime (specifically PEP 723 `# /// script` dependency blocks at the top of standalone `uv` Python kernels and `#!/usr/bin/env ...` shebangs).
  2. External protocol or upstream bug constraints that *cannot* be represented in types or tests—and only if no structural fix exists.
- **Mandatory pre-commit / pre-PR audit:** Before finishing any code change or opening a PR, activate and run the workspace `no-comments` skill (`.agents/skills/no-comments/SKILL.md`) to audit the full diff.

## 2. Open-Science & License Isolation

- Keep all permissive open-science code (`crates/`, `kernels/`, `data/curated/`) strictly free of non-commercial-only outputs (`LicenseLane::PermissiveCore` only).
- Isolate any optional non-commercial exploratory analyses (e.g., AlphaGenome, AlphaFold 3 weights) exclusively under `exploratory_noncommercial/`.
- Never commit `.env` secrets, personal DNA/23andMe files, or copyrighted publisher PDFs.

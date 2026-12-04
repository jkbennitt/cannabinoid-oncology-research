---
name: no-comments
description: >-
  Pre-review and pre-commit "Comment Sicko" audit (adapted from Lauren Tan / @poteto's
  pstack no-comments skill). Strips code comments, narrative slop, and lint/type
  suppressions so the code itself remains the Single Source of Truth (SSOT) and root
  causes are fixed structurally.
---

# `no-comments` — Pre-Review Code-as-SSOT Audit ("Comment Sicko")

Run this audit before committing code, completing an implementation phase, or opening a Pull Request.

## Core Philosophy

In AI-assisted engineering, comments are where agents hide hacks, stale assumptions, and silenced compiler/linter failures. **The code, types, and tests are the Single Source of Truth (SSOT).** If a block of code feels like it needs a comment to explain it, refactor the naming, types, or control flow instead.

## Audit Procedure

1. **Inspect the full diff (or all touched source files):**
   - Check every changed file under `crates/**/*.rs` and `kernels/**/*.py`.
   - Flag **every** comment (`//`, `///`, `//!`, `/* ... */`, `# ...`) and **every** suppression directive (`#[allow(...)]`, `# noqa`, `# type: ignore`, `# pyright: ignore`).

2. **Delete excuses and suppressions first:**
   - Remove all narrative comments, step/phase narrations, restated logic, commented-out code, and `TODO`/`FIXME` notes.
   - Remove all lint and type suppressions (`#[allow(...)]`, `# noqa`, `# type: ignore`).

3. **Run the compiler, linters, and tests to expose hidden root causes:**
   - Rust: `cargo test --workspace` and `cargo clippy --workspace --all-targets -- -D warnings`.
   - Python kernels: `uv run pytest` / `ruff check` (if configured).
   - When deleting a suppression or hack causes a failure, **fix the root cause structurally** (better types, clean ownership, proper error handling, real test coverage) rather than re-adding the suppression or comment.

4. **Refactor unclear logic instead of commenting it:**
   - Replace cryptic expressions with well-named helper functions, domain enums, or named constants (`MAX_CELLULAR_IC50_NM`, `MIN_NORMAL_CELL_SELECTIVITY_INDEX`).
   - In `clap` CLIs, use `#[command(about = "...")]` / `#[arg(help = "...")]` attributes instead of `///` doc comments.

5. **Preserve only verified machine-required directives:**
   - Keep only mandatory runtime-parsed headers: PEP 723 `# /// script` ... `# ///` blocks in standalone `uv` scripts and `#!/usr/bin/env ...` shebangs.
   - Only retain a human comment if it documents a verified external API/protocol quirk that genuinely cannot be encoded in types, constants, or tests—challenge every candidate ruthlessly.

6. **Verify with the automated repository check:**
   - Run the CI no-comments check before committing so the repo stays 100% comment-clean.

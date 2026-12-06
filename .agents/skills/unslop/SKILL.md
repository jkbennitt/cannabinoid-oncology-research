---
name: unslop
description: >-
  Anti-slop prose and code review skill (adapted from Lauren Tan / @poteto's pstack).
  Strips verbose filler, hype, redundant phrasing, and unnecessary abstractions from
  READMEs, PR descriptions, and Wet-Lab Collaborator Dossiers so scientific outputs
  stay crisp, falsifiable, and credible to academic oncology researchers.
---

# `unslop` — High-Signal Scientific Prose & Clean Code Audit

Run this pass on every `README.md`, Pull Request description, research summary, and Phase 6 Wet-Lab Collaborator Dossier before publishing.

## 1. Prose & Dossier Rules

- **Lead with the concrete claim or artifact:** Open PRs and dossiers with the exact target, compound, metric, and verdict—never throat-clearing introductions ("In today's rapidly evolving landscape...", "This groundbreaking study...").
- **Zero hype or clinical overreach:** Never use words like "cure", "breakthrough", "miracle", or "revolutionary". State exact effect sizes, concentrations (`nM`/`uM`), assay systems, and limitations.
- **Tables over paragraphs:** Present trials, target associations, `Ki`/`IC50` values, ADMET/CYP flags, and docking metrics in compact GFM tables with explicit provenance columns.
- **Explicit uncertainty:** If data is missing, inconclusive, or preclinical-only, state that in one plain sentence instead of hedging with filler.
- **Symmetric cohort comparisons & subtype scoping:** Never use curated paper-count imbalances (such as high-dose cytotoxicity discard counts per tumor type) as biological arguments, and scope subtype-specific liabilities (e.g., `HER2+` crosstalk) strictly to that subtype alongside conflicting model studies.
- **Plain-English audit metrics:** Format citation verification and full-text claim counts as crisp prose (`"48 of 96 claims verified against full text, 48 without full text"`), never raw serialized Python dictionaries.

## 2. Code & Structure Rules

- **Delete dead code and speculative abstractions:** Keep modules, traits, and helper wrappers strictly tied to real current use cases.
- **Data shapes first:** Define domain structs, enums, and constants cleanly at the top of each file so control flow reads linearly without explanatory prose.
- **Tight PRs:** Keep each commit/PR scoped to one phase step or crate capability with executed proof-of-work output attached.

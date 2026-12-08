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
- **Accurate clinical & DDI framing:** Label safety/DLT/MTD primary-endpoint oncology trials `"antitumor-intent"` (not `"antitumor efficacy"`), attach exact sample size and arm-imbalance caveats to Phase 1b survival figures (e.g., `n=21`, early placebo deaths), never extrapolate response-rate differences to PFS/OS survival, and frame DDI/PK findings as preclinical study-design constraints with cited standard-of-care regimens rather than patient-prescribing directives.
- **Tables over paragraphs:** Present trials, target associations, `Ki`/`IC50` values, ADMET/CYP flags, and docking metrics in compact GFM tables with explicit provenance columns.
- **Precision bounded by model error & explicit uncertainty:** Never print point fold-ratios (`pred_fold`) when propagated RMSE spans orders of magnitude (e.g., `~±1.4 log` / `~±25x`); use qualitative tiers + `ΔpKi` instead, round `in_silico` predicted `Ki`/`IC50` to **2 significant figures**, and state propagated error explicitly. If data is missing, inconclusive, or preclinical-only, state that in one plain sentence instead of hedging with filler.
- **Symmetric cohort comparisons & subtype scoping:** Never use curated paper-count imbalances (such as high-dose cytotoxicity discard counts per tumor type) as biological arguments, and scope subtype-specific liabilities (e.g., `HER2+` crosstalk) strictly to that subtype alongside conflicting model studies.
- **Cross-context & assay provenance disclosure:** State exact top-K shortlist overlap across parallel contexts (e.g., `14/20` between `BRCA` and `PAAD`) and mark composite scores as within-context only when shared targets carry `0.0` weight. Explicitly flag any positive control pairing mixed assay formats (e.g., HTRF vs. radioligand) or separate papers as a cross-assay comparison.
- **Plain-English audit metrics:** Format citation verification and full-text claim counts as crisp prose (`"48 of 96 claims verified against full text, 48 without full text"`), never raw serialized Python dictionaries.
- **3D physics & verifier scope honesty:** Explicitly surface cross-method disagreements (e.g., Boltz-2 vs. Vina ligand RMSD divergence and clashes on orphan targets) as non-confirmatory caveats, qualify short MD runs (e.g., 500 ps restrained MD = short-timescale pose-retention heuristic, not long-timescale stability), define mixed metric granularities inline (e.g., per-residue favorable PLIF contacts vs. per-atom-pair `< 2.2 Å` clashes), report per-tool `Isolation / Scope` license labels rather than blanket `"Permissive"` headers, and distinguish offline geometry/Parquet/digest verification from live physics-engine reruns.
- **Traceable citations & portable links:** Include an explicit `PMID`, `DOI`, or `NCT` identifier on every literature citation (`Pérez-Gómez et al. 2015, PMID: 25855725`), and use only repo-relative or public URLs in dossiers and PR bodies (never machine-local `/Users/...` paths).

## 2. Code & Structure Rules

- **Delete dead code and speculative abstractions:** Keep modules, traits, and helper wrappers strictly tied to real current use cases.
- **Data shapes first:** Define domain structs, enums, and constants cleanly at the top of each file so control flow reads linearly without explanatory prose.
- **Tight PRs:** Keep each commit/PR scoped to one phase step or crate capability with executed proof-of-work output attached.

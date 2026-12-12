## Volunteer Shard Result Submission

> **Research & Preclinical Hypothesis Generation Only (`evidence_tier: in_silico` | `license_lane: permissive_core`):** Submitted shard results are computational predictions for downstream research prioritization and do not establish biological activity, clinical efficacy, safety, or treatment protocols.

### 1. Shard & Submission Paths
- **Shard ID:** <!-- e.g. phase5_vina_CNR2_active_agonist -->
- **Manifest Path:** <!-- e.g. data/manifests/shards/example_shard.json -->
- **Manifest SHA-256 (`cannabis-onc verify-manifest`):**
- **Submission Folder:** <!-- e.g. data/submissions/shards/<shard_id>/<YYYYMMDD>_<handle>_<tag>/ -->

### 2. Compute Hardware & Pinned Tool Provenance
- **Compute Track:**
  - [ ] CPU (`auto_dock_vina` `1.2.7` / `smina`)
  - [ ] GPU (`boltz2_mit` `2.2.1` or `open_mm_sage` `8.6.1`)
- **Host OS / Architecture / GPU (if any):** <!-- e.g. linux-x86_64 / Colab Tesla T4 -->
- **Pinned Tool Version & Binary/Weight SHA-256 (`cannabis-onc shard doctor` or notebook output):**

### 3. Local Verification Output
Paste the output of `cannabis-onc verify-shard-results --bundle <submission_dir>/result_bundle.json`:

```text
SHARD_RESULTS_VERIFIED ...
```

### 4. License, Scope & Hygiene Checklist
- [ ] Submission contains only `result_bundle.json` and its `poses/` or `structures/` artifacts under `data/submissions/shards/<shard_id>/<submission_id>/` (zero modified `data/curated/`, `dossiers/`, or `docs/gate_decisions/` files).
- [ ] All outputs are contributed under `CC-BY 4.0` (`license_lane: permissive_core`) with `evidence_tier: in_silico`.
- [ ] Zero machine-local paths (`/Users/`, `/home/`, `C:\Users\`), secrets, personal DNA files, or paywalled PDFs are included.
- [ ] I understand v1 acceptance is maintainer-gated (`@jkbennitt` reviews CI verification and merges; trustless consensus is deferred to Phase 7).

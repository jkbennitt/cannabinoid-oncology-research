# Master Blueprint: Open-Science Cannabinoid & Oncology Discovery Platform

> [!IMPORTANT]
> **Scientific Scope & Research-Only Guardrails:** This platform is an open-science **computational pharmacology, target-biology, and medicinal-chemistry engine** built to generate falsifiable preclinical hypotheses and recruit wet-lab oncology collaborators. Computational predictions cannot establish clinical efficacy or replace oncology care, experimental toxicology, or regulated human trials. Every dataset and report in this pipeline strictly separates **(1) direct antitumor mechanisms vs. supportive/palliative care** and **(2) in vitro / animal preclinical findings vs. human clinical trial evidence**.

---

## 1. North-Star Mission

Build a **permissive, open-source (Apache-2.0 / CC-BY 4.0), reproducible computational drug-discovery repository** that combines 25 years of real-world cannabis chemotype/formulation domain knowledge with modern structural biology, cheminformatics, and machine learning to deliver **Wet-Lab-Ready Preclinical Validation Dossiers**:

1. **Human-Grounded Target Selection:** Identify which tumor types genuinely overexpress actionable cannabinoid/entourage targets relative to normal tissue.
2. **True Receptor Pharmacology (Zero Petri-Dish Artifacts):** Separate genuine sub-/low-micromolar receptor mechanisms (`CB2`, `GPR55`, `TRPV1`, `PPARG`, `FAAH`/`MGLL`) from high-concentration lipophilic membrane lysis ($>10\text{–}20\ \mu\text{M}$).
3. **Real-World Cannabis & Medicinal Chemistry:** Account for explicit stereochemistry, acidic precursors (`THCA`, `CBDA`, `CBGA`), active human hepatic metabolites (`11-OH-THC`, `7-OH-CBD`), terpenes (`β-caryophyllene`), cannflavins (`A/B/C`), and non-intoxicating **CB2-selective synthetic analogues**.
4. **Oncology Treatment Compatibility:** Screen upfront for chemotherapy/targeted-therapy `CYP450` and `P-gp/BCRP` drug interactions and **PD-1/PD-L1 checkpoint-immunotherapy blunting risks**.

---

## 2. System Architecture: Rust-First Spine + Hermetic Science Kernels

To achieve compile-time data integrity, blazing concurrency, and frictionless volunteer compute—without sacrificing 20+ years of validated C++/CUDA chemistry and neural co-folding engines—the repository uses a **Rust-First `Cargo` Workspace** paired with **hermetic `uv` physics/ML kernels** and **zero hardcoded local paths**:

```mermaid
flowchart LR
    subgraph AGY["Interactive Discovery & Audit (Antigravity 5 Science Plugins)"]
        SL["Scientific Literature\n+ Citation/Dataset Viewers"]
        GN["Genomics + Structural Bio\n+ 3D Mol* Sidecar"]
        CH["Chemistry + Mass Spec"]
    end

    subgraph RUST["Primary Repo Spine (Rust Cargo Workspace — Apache-2.0)"]
        CORE["cannabis-onc-core\nTyped Schemas, Chiral InChIKey,\nCompile-Time License & Provenance Guards"]
        ING["cannabis-onc-ingest\nAsync Tokio + Rate-Limited\nTCGA / cBioPortal / DepMap / Arrow Lake"]
        COMP["cannabis-onc-compute\nNative C++ Vina Driver,\nRayon/SIMD Screening & Shard Verifier"]
        CLI["cannabis-onc-cli\nSingle Cross-Platform Binary"]
    end

    subgraph KERN["Hermetic Physics & ML Kernels (Pinned uv.lock)"]
        RDK["RDKit + Open Babel\n(Chiral 3D Conformers, Protonation, MPO)"]
        QSAR["scikit-learn\n(Nested-CV QSAR & MMPA)"]
        GPU["Boltz-2 (MIT) + OpenMM/Sage\n(3D Co-Folding & Molecular Dynamics)"]
    end

    AGY --> CORE
    CLI --> ING --> CORE
    CLI --> COMP --> CORE
    CLI --> KERN --> CORE
```

### Why This Architecture Works
- **Compile-Time Guardrails in Rust (`cannabis-onc-core`):** Every record requires a typed `Provenance` struct (DOI/NCT/ChEMBL/PDB ID + SHA-256 hash) and a `LicenseLane` marker (`PermissiveCore` vs. `NonCommercialExploratory`), making it a **compiler error** to omit provenance or leak non-commercial outputs (like AlphaGenome or AF3 weights) into the open MIT/CC-BY dataset.
- **Zero-Python Volunteer Docking (`cannabis-onc-compute`):** Because `AutoDock Vina` / `smina` are native C++ binaries, the Rust binary drives multi-core receptor docking shards, pocket contact scoring, and SIMD Tanimoto screening across millions of virtual analogues with **no Python environment required**.
- **Validated Chemistry & GPU Co-Folding (`kernels/`):** Where battle-tested C++/CUDA parameterizations matter—RDKit ETKDGv3/MMFF94s, OpenFF Sage SMIRNOFF force fields (`OpenMM`), nested-CV QSAR, and `Boltz-2` co-folding—the Rust CLI invokes pinned `uv` kernels with deterministic seeds and strict JSON/Parquet contracts.

---

## 3. Six-Phase Research Funnel & Quantitative Go/No-Go Gates

```mermaid
flowchart TD
    P1["Phase 1: Pan-Cancer Clinical, Literature & DDI Audit"] --> G1{"Gate 1: Lock Top 2 Tumor Types\n(1 CNS + 1 Peripheral/Immune)"}
    P2["Phase 2: 16-Gene Target, GTEx/HPA & TCGA/DepMap Mapping"] --> G1
    G1 --> P3["Phase 3: 4-Tier Chiral Library, Metabolites, MS/MS & Precedents"]
    P3 --> G2{"Gate 2: Specificity & Artifact Filter\nKi/EC50 <= 1 uM or Antagonist-Verified\nCell IC50 <= 5 uM, SI > 3, PAINS-Clean"}
    G2 --> P4["Phase 4: Chronological QSAR, MMPA & Rust SIMD Screening"]
    G2 --> P5["Phase 5: Pocket MSA/Foldseek, Vina Docking, Boltz-2 & OpenMM"]
    P4 --> G3{"Gate 3: Oncology Safety & Synthesizability\nCYP/Efflux + Immunotherapy Check + ORD Route"}
    P5 --> G3
    G3 --> P6["Phase 6: Citation-Audited Wet-Lab Collaborator Dossiers\n+ Public Release & Skill Distillation"]
```

### Phase 1 — Pan-Cancer Clinical, Literature & Drug-Interaction Audit
- **Ontology Standardization (`embl-ebi-ols`, `map-uberon`, `ensembl-database`):** Canonicalize all tumor (`MONDO`/`EFO`), tissue (`UBERON`/`CL`), and gene/protein (`Ensembl`/`UniProt`) IDs upfront.
- **Clinical Trials (`clinical-trials-database`):** Pull all ClinicalTrials.gov oncology studies involving cannabinoids, strictly separated into **Antitumor Efficacy** vs. **Supportive Care** endpoints.
- **Literature Extraction & Claim Audit (`pubmed-database`, `literature-search-openalex`, `literature-search-europepmc`, `literature-search-biorxiv`, `paper-finder`, `paper-processing`, `dataset-curator`, `curated-dataset-viewer`, `citation-checker`, `citation-check-viewer`):** Fan out parallel subagents (`run-workflow`) to extract quantitative potency, cell lines, matched normal controls, receptor-antagonist rescue, and **checkpoint-immunotherapy interaction studies**, with bounding-box PDF provenance and mandatory citation verification.
- **FDA & CYP Safety Baseline (`openfda-database`):** Audit approved cannabinoid labels (`Epidiolex`, `Marinol`, `Syndros`, `Cesamet`) and FAERS events for `CYP2C9`, `CYP2C19`, `CYP3A4`, `UGT`, and `P-gp/BCRP` drug-drug interactions relevant to oncology regimens.

### Phase 2 — Human Target, Tissue & Somatic Tumor Mapping
- **16-Gene Standardized Panel:**
  - *Receptors & Channels:* `CNR1` (CB1), `CNR2` (CB2), `GPR55`, `GPR18`, `GPR119`, `TRPV1`, `TRPV2`, `TRPA1`, `TRPM8`, `PPARG`
  - *Enzymes & Transporters/CYPs:* `FAAH`, `MGLL`, `ABCB1` (P-gp), `ABCG2` (BCRP), `CYP2C9`, `CYP2C19`, `CYP3A4`
- **Target Evidence & Pathways (`opentargets-database`, `gtex-database`, `human-protein-atlas-database`, `quickgo-database`, `reactome-database`, `string-database`):** Map target tractability, safety liabilities, normal CNS-vs-peripheral RNA/protein expression, and downstream signaling networks (apoptosis, ER-stress/autophagy `TRIB3/AKT/mTOR`, angiogenesis, immune infiltration).
- **Somatic Tumor Bridge (`cannabis-onc-ingest`):** Async Rust ingestion of public **TCGA/GDC**, **cBioPortal**, and **DepMap/PRISM** datasets to compare tumor vs. matched-normal target expression and cancer cell-line dependencies.
- **Exploratory Non-Commercial Genomics (`alphagenome-variant-impact-score`, `alphagenome-single-variant-analysis`, `encode-ccres-database`, `gnomad-database`, `clinvar-database`):** Regulatory/enhancer architecture and germline pharmacogenomics (`CYP2C9*2/*3`, `CNR2`, `FAAH`), strictly isolated in `exploratory_noncommercial/`.

> **Gate 1 Decision:** Rank all surveyed tumor types using Phase 1–2 evidence and lock **at most 2 primary indications** for deep modeling: **1 CNS indication** (e.g., glioblastoma, where blood–brain barrier penetration `CNS MPO ≥ 4` is desired) and **1 peripheral solid tumor** (where brain-impairing CB1 activity can be avoided via peripherally restricted or CB2/GPR55-selective leads).

---

### Phase 3 — Stereochemical Compound Library, Metabolites & Extract Chemotyping
- **4-Tier Stereochemically Explicit Library (Chiral SMILES & InChIKeys):**
  1. **Neutral phytocannabinoids:** $(-)\text{-trans-}\Delta^9\text{-THC}$, $\Delta^8\text{-THC}$, CBD, CBG, CBC, CBN, $\Delta^9\text{-THCV}$, CBDV
  2. **Acidic precursors & active human Phase I metabolites:** `THCA-A`, `CBDA`, `CBGA` + **`11-OH-Δ9-THC`, `11-COOH-Δ9-THC`, `7-OH-CBD`, `7-COOH-CBD`** (essential for modeling real systemic/oral exposure)
  3. **Terpenes & cannabis prenylated flavonoids:** $(E)\text{-}\beta\text{-caryophyllene}$ (selective CB2 agonist), $\alpha\text{-humulene}$, D-limonene, linalool, $\alpha\text{-pinene}$, **Cannflavin A, B, C**
  4. **CB2-selective synthetic benchmarks & ChEMBL series:** JWH-133, HU-308, HU-910, AM1241, GW405833, reference antagonists (SR141716A, SR144528, AM630), plus curated ChEMBL `CNR2`/`CNR1`/`GPR55`/`TRPV1` congeneric series
- **Curation, ADMET & Synthesis Precedents (`pubchem-database`, `chembl-database`, `rdkit-general`, `cheminformatics-core`, `cheminformatics-doc2mol`, `cheminformatics-reactions`):** Normalize bioactivities to `nM`, compute pH 7.4 ionization (anionic `THCA`/`CBDA` vs. neutral cannabinoids), `CNS MPO`, PAINS/Brenk alerts, commercial building-block availability, patent scaffold extractions, and Open Reaction Database (ORD)/patent synthesis & decarboxylation schemes.
- **Optional Extract LC-MS/MS Chemotyping (`Mass Spectrometry` plugin):** Annotate minor cannabinoids/cannflavins/terpenes from experimental MS2 spectra via `spectrum-preprocessing`, `gnps-spectral-search`, `mona-spectral-search`, `sirius`, `metfrag`, and `magma`.

> **Gate 2 Decision:** Discard non-specific lipophilic membrane-lysis artifacts ($>10\text{–}20\ \mu\text{M}$). Advance only compounds/series with **$K_i / \text{EC}_{50} \le 1\ \mu\text{M}$** at a human target (or cell-line $\text{IC}_{50} \le 5\ \mu\text{M}$ backed by antagonist/knockout rescue and normal-cell selectivity index $> 3$) and zero unmitigated PAINS alerts.

---

### Phase 4 — Predictive QSAR, MMPA & Ultra-Fast Rust Virtual Screening
- **Regularized QSAR & MMPA (`cheminformatics-ml`):** Train nested-CV QSAR models across 100% of curated series using strict chronological publication/patent splits (`--time-cutoff`), physical descriptor attribution, and **Matched Molecular Pair Analysis (MMPA)** to identify exact R-group edits that maximize **CB2-over-CB1 selectivity** while tuning `cLogP` and `CNS MPO`.
- **Multi-Million Analogue Screening (`cannabis-onc-compute`):** Score enumerated synthetically accessible libraries in Rust (`rayon` + SIMD Morgan/pharmacophore kernels) to shortlist top candidates for 3D physics.

---

### Phase 5 — Pocket Selectivity Alignment, Docking, Co-Folding & Dynamics
- **Pocket Conservation & Selectivity Mapping (`uniprot-database`, `pdb-database`, `alphafold-database-fetch-and-analyze`, `interpro-database`, `protein-sequence-msa`, `foldseek-structural-search`):** Align agonist- vs. antagonist-bound 3D pockets across **CB2 vs. CB1 vs. GPR55** to pinpoint non-conserved residues driving CB2 selectivity without CB1 psychoactivity.
- **Protonation, Vina Docking & Strain (`cheminformatics-physics` + Rust Vina Driver):** Protonate receptors and ligands at pH 7.4, generate ETKDGv3 conformers, run multi-core **AutoDock Vina / smina** docking, and filter out high-strain poses ($\Delta E_{\text{strain}}$).
- **AI Co-Folding & OpenMM MD (`cheminformatics-cofolding`, `cheminformatics-physics`):** Run **Boltz-2 (`--engine boltz2`, MIT license)** co-folding—especially for orphan receptors like **`GPR55`**—compute 3D **PLIF** interaction fingerprints, and validate top complex stability with **OpenMM + OpenFF Sage** molecular dynamics.
- **Interactive & Static 3D Visualization (`biomolecular-structure-viewer`, `pymol`):** Inspect complexes interactively in the Mol* sidecar and export ray-traced PyMOL pocket figures for the GitHub `README` and collaborator briefs.

> **Gate 3 Decision:** Advance only leads with stable low-strain 3D binding modes, quantified CYP/efflux and checkpoint-immunotherapy safety flags, and attested synthetic/semi-synthetic routes or commercial availability.

---

### Phase 6 — Citation-Audited Wet-Lab Dossiers, Skill Release & Living Watch
- **Collaborator-Ready Wet-Lab Dossiers (`generative_ui`, `citation-checker`, `citation-check-viewer`):** Publish 1–2 concise **Preclinical Validation Briefs** specifying exact tumor cell lines, matched non-malignant controls, receptor-antagonist/CRISPR-KO controls, and standard-of-care synergy/antagonism experiments—100% verified in `citation-check-viewer`.
- **Reusable Skill Packaging (`workflow-skill-creator`):** Distill the validated pipeline into a shareable `SKILL.md` inside the repo so anyone can re-run it on additional targets or cancer indications.
- **Optional Living Literature Watch (`automation`):** Monthly scheduled scan of ClinicalTrials.gov, PubMed, and bioRxiv for newly published cannabinoid oncology trials.

---

## 4. Public GitHub Repo Structure & Crowdsourced Compute

```text
cannabinoid-oncology-research/
├── Cargo.toml                         # Rust workspace root (Apache-2.0 License)
├── pyproject.toml & uv.lock           # Hermetic Python physics/ML kernels
├── Makefile                           # One-command stages: audit, targets, curate, qsar, dock, cofold, verify
├── LICENSE & DATA_LICENSE.md          # Apache-2.0 (code) + CC-BY 4.0 (curated open datasets)
├── .gitignore                         # Blocks .env, personal files, copyrighted PDFs, raw weights
├── crates/
│   ├── cannabis-onc-core/             # Typed schemas, ChiralInChIKey, Provenance, LicenseLane typestate
│   ├── cannabis-onc-ingest/           # Async Tokio TCGA/cBioPortal/DepMap + Arrow/Parquet lake
│   ├── cannabis-onc-compute/          # Native Vina driver, SIMD virtual screener, SHA-256 shard verifier
│   └── cannabis-onc-cli/              # `cannabis-onc` unified CLI binary
├── kernels/                           # Hermetic uv scripts (RDKit, QSAR/MMPA, Boltz-2, OpenMM, PyMOL)
├── exploratory_noncommercial/         # Strictly isolated AlphaGenome / non-commercial analyses
├── data/
│   ├── curated/                       # Provenance-tracked Parquet/JSON tables + MANIFEST.sha256
│   └── manifests/shards/              # Self-contained 15–30 min CPU/GPU work units
├── notebooks/colab/                   # One-click Google Colab / Kaggle GPU runner for Boltz-2 & OpenMM shards
├── .github/workflows/                 # `cargo test` + `cannabis-onc verify-shard` PR gatekeeper
└── dossiers/                          # Citation-audited Wet-Lab Collaborator Briefs & 3D renders
```

- **Two Frictionless Volunteer Tracks:**
  1. **CPU Docking Volunteers (Zero Python):** Download the prebuilt `cannabis-onc` Rust binary + `vina`, run `cannabis-onc shard run --id shard_0042`, and open a PR.
  2. **GPU Co-Folding / MD Volunteers (Free Cloud GPUs):** Open `notebooks/colab/run_gpu_shard.ipynb` on Google Colab or Kaggle, run one Boltz-2 / OpenMM shard, and submit the signed output bundle via PR for automatic CI verification.
- **Strict Public Hygiene:** Personal 23andMe / DNA files stay in their separate private local folder and **never** touch this repo; `.env` secrets and paywalled PDFs are blocked by `.gitignore` and CI.

---

## 5. Verified Local Environment & Day-1 Launch Checklist

### Host Readiness (Verified on Your Mac)
- **Apple Silicon Toolchains Ready:** `rustc 1.98.1`, `cargo 1.98.1`, and `uv 0.12.17` (`aarch64-apple-darwin`) are already installed.
- **All 5 Science Plugins Installed:** `Scientific Literature`, `Genomics`, `Chemistry`, `Structural Biology`, and `Mass Spectrometry`.
- **Credentials:** `ALPHAGENOME_API_KEY` is configured in `~/.env`. *(Optional free keys to add before Phase 1 for higher rate limits: `FDA_API_KEY` from https://open.fda.gov/apis/authentication/ and `NCBI_API_KEY` from https://www.ncbi.nlm.nih.gov/account/settings/.)*

### Day-1 Launch Sequence (Once Main Chat Finishes)
1. Open a fresh chat pointing to this blueprint (consider `/boost` or `/goal` for multi-phase execution) and share your preferred GitHub repo name.
- **Workspace Path:** `/Users/jkb/Projects/cannabinoid-oncology-research`
- **Code Quality & SSOT Policy:** Enforced via `AGENTS.md`, `.agents/skills/no-comments/SKILL.md`, and `cargo run -p cannabis-onc-cli -- check-no-comments` / `check-rust-first-boundary` in CI (Lauren Tan / `@poteto` `no-comments` discipline: zero inline/suppression comments; code, types, and tests are the SSOT).
3. Execute **Phases 1 & 2** in parallel (`ClinicalTrials.gov` + `PubMed/OpenAlex` + `openFDA` + `Open Targets` + `GTEx/HPA` + Rust `TCGA/DepMap` ingester) and review **Gate 1** together to lock the top 2 tumor types.

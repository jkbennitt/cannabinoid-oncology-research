use anyhow::{Context, Result, bail};
use cannabis_onc_compute::{
    CofoldRawRecord, ComputeEngine, DockingAssemblyInput, DockingBox, DockingRunConfig,
    GPR55_MODEL_STATUS, MdRawRecord, MmapFpStore2048, MorganFp2048, PopcountBaldiIndex,
    PoseStrainRecord, ShardManifest, ShardTask, Structure3D, VirtualScreenInput,
    VirtualScreenReport, assemble_cofolding_report, assemble_docking_rankings,
    assemble_gate3_decision_package, assemble_md_stability_report, build_gate3_evidence_package,
    compute_shortlist_digest, default_vina_cache_dir, discover_cpu_binary, host_platform_key,
    load_and_verify_manifest, max_tanimoto_pruned, plan_docking_shards_from_shortlist,
    popcount_words, query_binary_version, recompute_candidate_context_scores,
    render_gate3_decision_mirror, render_gate3_dossier, render_phase5_dossier,
    resolve_docking_box_for_manifest, round1, round_sigfigs_2, run_cpu_docking_shard,
    save_shard_bundle, save_shard_manifest, screen_virtual_library, seal_shard_bundle,
    selectivity_tier, sha256_file_hex, tanimoto_popcount_simd, tanimoto_scalar,
    tanimoto_simd_chunks, validate_gate3_offline, validate_phase5_offline,
    verify_all_shard_submissions, verify_gate3_integrity, verify_phase5_integrity,
    verify_shard_bundle, verify_shard_submission,
};
use cannabis_onc_core::{
    BioactivityNm, CORE_TARGET_PANEL, Compound, CuratedDataset, EvidenceTier, GateVerdict,
    LicenseLane, Phase5Context, PredictedDataset, Provenance, checkpoint, evaluate_gate2, gate1,
    gate2, merkle_cache, no_comments, phase4, provenance, tabular,
};
use cannabis_onc_ingest::{
    gate3_cyp_efflux::{ingest_gate3_cyp_efflux_training_datasets, run_gate3_cyp_efflux_kernel},
    gate3_ici_literature::ingest_gate3_ici_literature,
    gate3_synthesis::ingest_gate3_synthesis,
    phase1_clinical_trials::run_phase1_clinical_trials,
    phase1_literature::run_phase1_literature,
    phase1_ontologies::run_phase1_ontologies,
    phase1_openfda::run_phase1_openfda,
    phase2_gtex_hpa::run_phase2_gtex_hpa,
    phase2_opentargets::run_phase2_opentargets,
    phase2_pathways_ppi::run_phase2_pathways_ppi,
    phase3_admet::{is_valid_cas_mod10, run_phase3_admet},
    phase3_bioactivity::run_phase3_bioactivity,
    phase3_library::run_phase3_library,
    phase3_msms::run_phase3_msms,
    phase3_synthesis::run_phase3_synthesis,
    phase5_structures::{StructureFetchConfig, run_phase5_structure_ingest},
    run_somatic_bridge,
};
use clap::{Parser, Subcommand};
use rayon::prelude::*;
use serde::Deserialize;
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "cannabis-onc",
    version,
    about = "Open-science Rust CLI for cannabinoid oncology target biology, artifact gating, and Phase 5 compute shards (Apache-2.0)."
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    #[command(about = "Print the standardized cannabinoid and oncology ADME target panel.")]
    Targets,
    #[command(about = "Validate a Phase 5 compute shard manifest and print its SHA-256 digest.")]
    VerifyManifest {
        #[arg(long)]
        manifest: PathBuf,
    },
    #[command(about = "Run a Gate 2 lipophilic-artifact and specificity check on a measurement.")]
    Gate2Check {
        #[arg(long)]
        compound: String,
        #[arg(long)]
        target: String,
        #[arg(long, default_value = "Ki")]
        assay_type: String,
        #[arg(long)]
        value_nm: f64,
        #[arg(long, default_value_t = false)]
        antagonist_verified: bool,
        #[arg(long)]
        selectivity_index: Option<f64>,
        #[arg(long, default_value_t = 0)]
        pains_alerts: u32,
    },
    #[command(about = "Fetch pan-cancer TCGA/cBioPortal/CCLE somatic signals and NCI GDC metadata for the 17-gene panel.")]
    IngestSomatic {
        #[arg(long, default_value = "data/curated/2d_somatic_tcga_cbioportal.json")]
        output: PathBuf,
    },
    #[command(about = "Validate Phase 3 curated library provenance, PermissiveCore lane, and Gate 2 verdicts.")]
    ValidatePhase3 {
        #[arg(long, default_value = "data/curated/3a_compound_library.json")]
        library: PathBuf,
        #[arg(long, default_value = "data/curated/3b_bioactivity_curated.json")]
        bioactivity: PathBuf,
        #[arg(long, default_value = "data/curated/3f_gate2_filter_results.json")]
        gate2: PathBuf,
    },
    #[command(about = "Run parallel rayon + SIMD Morgan/pharmacophore virtual screening and multi-context Phase 5 ranking.")]
    ScreenPhase4 {
        #[arg(long)]
        input: PathBuf,
        #[arg(long, default_value = "data/curated/4d_enumerated_analogues.parquet")]
        input_4d_parquet: PathBuf,
        #[arg(long, default_value = "data/curated/4d_enumeration_summary.json")]
        input_4d_summary: PathBuf,
        #[arg(long, default_value = "data/curated/4e_rust_screened_shortlist.json")]
        output: PathBuf,
        #[arg(long, default_value_t = 20)]
        top_per_context: usize,
        #[arg(long, default_value_t = 3)]
        max_per_parent: usize,
        #[arg(long, default_value_t = 20261206)]
        seed: u64,
    },
    #[command(about = "Validate Phase 4 QSAR model cards, negative controls, PermissiveCore isolation, and multi-context shortlist.")]
    ValidatePhase4 {
        #[arg(long, default_value = "data/curated/4b_qsar_models_and_metrics.json")]
        models: PathBuf,
        #[arg(long, default_value = "data/curated/4e_rust_screened_shortlist.json")]
        shortlist: PathBuf,
        #[arg(long, default_value = "data/curated/4d_enumerated_analogues.parquet")]
        input_4d_parquet: PathBuf,
        #[arg(long, default_value = "data/curated/4d_enumeration_summary.json")]
        input_4d_summary: PathBuf,
    },
    #[command(about = "Enforce zero comments and zero lint suppressions across Rust crates and first-party kernels.")]
    CheckNoComments {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Enforce Rust-First boundary (fail if any tracked .py file lives outside kernels/).")]
    CheckRustFirstBoundary {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Verify Gate 1 scientific integrity, row hashes, recomputed rankings, sensitivity cases, and dossier parity.")]
    VerifyGate1 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Verify Gate 2 scientific integrity, biological controls, recomputed verdicts, and dossier parity.")]
    VerifyGate2 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Verify Phase 4 QSAR, MMPA, vendored pins, Rust shortlist, and dossier integrity.")]
    VerifyPhase4 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Manage and verify Phase 3 or Phase 4 PROGRESS.json and MANIFEST.sha256 checkpoints.")]
    Checkpoint {
        #[arg(long)]
        phase: u8,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long, default_value_t = false)]
        init: bool,
        #[arg(long)]
        start: Option<String>,
        #[arg(long)]
        complete: Option<String>,
        #[arg(long, default_value_t = false)]
        verify_only: bool,
        #[arg(long, num_args = 0..)]
        outputs: Vec<String>,
    },
    #[command(about = "Compute reproducible Gate 1 rankings (4-component primary + 5-component safety sensitivity).")]
    ScoreGate1 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long, default_value = "data/curated/2e_gate1_ranking_table.json")]
        output: PathBuf,
        #[arg(long)]
        generated_utc: Option<String>,
    },
    #[command(about = "Execute Gate 2 specificity/artifact filter across Phase 3 compounds and series.")]
    FilterGate2 {
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long, default_value = "data/curated/3f_gate2_filter_results.json")]
        output: PathBuf,
        #[arg(long)]
        generated_utc: Option<String>,
    },
    #[command(about = "Build Gate 2 decision record and render docs/gate_decisions/gate2.md.")]
    RecordGate2 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long, default_value = "docs/gate_decisions/gate2.md")]
        mirror_path: PathBuf,
        #[arg(long)]
        source_commit: Option<String>,
        #[arg(long)]
        generated_utc: Option<String>,
        #[arg(long, default_value_t = false)]
        skip_progress_write: bool,
    },
    #[command(about = "Render Gate 2 (phase 3) or QSAR screening (phase 4) markdown dossier.")]
    RenderDossier {
        #[arg(long)]
        phase: u8,
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long)]
        output: Option<PathBuf>,
    },
    #[command(about = "Run Phase 4 hermetic uv chemistry/ML kernel stages (4a-4d) or Rust SIMD screen + Parquet export (4e).")]
    RunKernel {
        #[arg(long)]
        stage: String,
        #[arg(long)]
        scratch_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value_t = false)]
        skip_skill_benchmark: bool,
        #[arg(long, default_value_t = 20)]
        top_per_context: usize,
        #[arg(long, default_value_t = 3)]
        max_per_parent: usize,
        #[arg(long, default_value_t = 20261206)]
        seed: u64,
        #[arg(long)]
        merkle_cache: Option<PathBuf>,
    },
    #[command(about = "Manage binary mmap 2048-bit Morgan fingerprint indexes (.cnfp).")]
    FpIndex {
        #[command(subcommand)]
        action: FpIndexCommands,
    },
    #[command(about = "Content-addressed BLAKE3 Merkle pipeline cache operations.")]
    Cache {
        #[command(subcommand)]
        action: CacheCommands,
    },
    #[command(about = "Plan, execute, and verify pure-native Phase 5 CPU docking shards (Vina/Smina).")]
    Shard {
        #[command(subcommand)]
        action: ShardCommands,
    },
    #[command(about = "Inspect Parquet row counts and Arrow schema natively in Rust.")]
    ParquetInfo {
        #[arg(long)]
        path: PathBuf,
    },
    #[command(about = "Phase 1a: Standardize 17 core human targets and MONDO/EFO/UBERON/CL ontologies.")]
    IngestOntologies {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 1b: Fetch, filter, and classify ClinicalTrials.gov cannabinoid oncology studies.")]
    IngestTrials {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 1c: Curate and audit mechanistic/ICI literature metadata without abstract prose.")]
    IngestLiterature {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long)]
        pubtypes_json: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 1d: Curate openFDA SPL labels and FAERS oncology DDI probes.")]
    IngestOpenfda {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 2a: Fetch direct Open Targets GraphQL disease-target associations and tractability.")]
    IngestOpentargets {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long)]
        drug_cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
    },
    #[command(about = "Phase 2b: Curate GTEx v2 (permissive_core) and HPA (isolated CC-BY-SA-3.0) tissue expression.")]
    IngestGtexHpa {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
    },
    #[command(about = "Phase 2c: Curate Reactome, STRING (taxon 9606), and QuickGO (ECO:0000269) annotations.")]
    IngestPathways {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
    },
    #[command(about = "Phase 3a: Build stereochemical 4-tier compound library and target pocket context.")]
    IngestLibrary {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 3b: Curate human ChEMBL bioactivities, congeneric series Parquet, and cellular/pathway evidence.")]
    IngestBioactivity {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 3c: Compute RDKit ADMET, pH 7.4 ionization, CNS MPO, PAINS/Brenk, and PubChem CAS/vendors.")]
    IngestAdmet {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long)]
        grid_html: Option<PathBuf>,
    },
    #[command(about = "Phase 3d: Verify cannabinoid acid decarboxylation stoichiometry and collect synthesis precedents.")]
    IngestSynthesis {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = ".gemini/plugins")]
        plugins_dir: PathBuf,
    },
    #[command(about = "Phase 3e: Optional extract LC-MS/MS chemotyping status and precursor m/z table.")]
    IngestMsms {
        #[arg(long, default_value = "data/raw/msms")]
        input_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Phase 5a: Fetch CB2/CB1/GPR55 structures, run Clustal Omega + Foldseek, and build pocket selectivity map.")]
    IngestPhase5Structures {
        #[arg(long, default_value = ".scratch/phase5/structures_raw")]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated/phase5_structures")]
        structures_out_dir: PathBuf,
        #[arg(long, default_value = "data/curated/5a_pocket_selectivity_map.json")]
        output_json: PathBuf,
        #[arg(long, default_value = "kernels/phase5_env/.pixi/envs/default/bin/clustalo")]
        clustalo_bin: PathBuf,
        #[arg(long, default_value = "kernels/phase5_env/.pixi/envs/default/bin/foldseek")]
        foldseek_bin: PathBuf,
    },
    #[command(about = "Phase 5b: Plan deterministic multi-receptor Vina docking shards across shortlist and controls.")]
    PlanPhase5VinaShards {
        #[arg(long, default_value = ".scratch/phase5/docking/prep_summary.json")]
        prep_summary: PathBuf,
        #[arg(long, default_value = "data/manifests/shards")]
        output_dir: PathBuf,
        #[arg(long, default_value_t = 20261207)]
        seed: u64,
    },
    #[command(about = "Phase 5b: Run all 5 Phase 5 receptor docking shards via native Rust Vina driver and verify bundles.")]
    RunPhase5VinaAll {
        #[arg(long, default_value = "data/curated/5a_pocket_selectivity_map.json")]
        pocket_map: PathBuf,
        #[arg(long, default_value = "data/manifests/shards")]
        manifests_dir: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/docking/receptors")]
        receptors_dir: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/docking/ligands")]
        ligands_dir: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/docking/bundles")]
        bundles_dir: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/tools/vina_1.2.7_mac_aarch64")]
        binary: PathBuf,
        #[arg(long, default_value_t = 12)]
        exhaustiveness: u32,
        #[arg(long, default_value_t = 9)]
        num_modes: u32,
        #[arg(long, default_value_t = 2)]
        cpu_per_task: u32,
        #[arg(long, default_value_t = 5)]
        max_parallel: usize,
    },
    #[command(about = "Phase 5b: Score Vina docking poses, strain, PLIF, and selectivity rankings into curated artifacts.")]
    ScorePhase5Docking {
        #[arg(long, default_value = "data/curated/4e_rust_screened_shortlist.json")]
        shortlist: PathBuf,
        #[arg(long, default_value = "data/curated/5a_pocket_selectivity_map.json")]
        pocket_map: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/docking/strain_results.json")]
        strain_json: PathBuf,
        #[arg(long, default_value = "data/curated/phase5_structures")]
        structures_dir: PathBuf,
        #[arg(long, default_value = "data/curated/5b_docking_rankings.json")]
        output_json: PathBuf,
        #[arg(long, default_value = "data/curated/5b_docking_poses.parquet")]
        output_parquet: PathBuf,
    },
    #[command(about = "Phase 5c: Assemble Boltz-2 MIT co-folding report with native Rust 3D PLIF cross-check.")]
    ScorePhase5Cofolding {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = "data/curated/5a_pocket_selectivity_map.json")]
        pocket_map: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/cofold/cofold_raw.json")]
        cofold_raw: PathBuf,
        #[arg(long, default_value = "data/curated/5c_cofolding_plif.json")]
        output_json: PathBuf,
    },
    #[command(about = "Phase 5d: Assemble OpenMM + OpenFF Sage MD stability report with medoid PLIF verification.")]
    ScorePhase5Md {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = "data/curated/5a_pocket_selectivity_map.json")]
        pocket_map: PathBuf,
        #[arg(long, default_value = ".scratch/phase5/md/md_raw.json")]
        md_raw: PathBuf,
        #[arg(long, default_value = "data/curated/5d_md_stability.json")]
        output_json: PathBuf,
    },
    #[command(about = "Phase 5f: Build Gate 3 evidence package JSON from Phase 1-5 curated artifacts (no decision flip).")]
    BuildPhase5Gate3Package {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Offline validator for Phase 5 curated artifacts, PLIF recomputation, and Gate 3 guardrails.")]
    ValidatePhase5 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Full Phase 5 offline integrity, manifest, checkpoint, and dossier verifier.")]
    VerifyPhase5 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Run all integrity, boundary, comment, validator, and manifest checks concurrently.")]
    VerifyAll {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Verify submitted volunteer shard result bundles against manifests, pins, and stochastic bounds.")]
    VerifyShardResults {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long)]
        submissions_dir: Option<PathBuf>,
        #[arg(long)]
        bundle: Option<PathBuf>,
        #[arg(long)]
        manifest: Option<PathBuf>,
    },
    #[command(about = "Run reproducible compute, canonical hashing, CAS validation, and verify-all benchmarks.")]
    Bench {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Gate 3a: Ingest ChEMBL human CYP3A4/2C9/2C19 and ABCB1/ABCG2 IC50 training datasets into Parquet.")]
    IngestGate3CypEfflux {
        #[arg(long, default_value = ".scratch/gate3_cache/cyp_efflux")]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Gate 3a: Run calibrated Murcko-scaffold CV CYP450/efflux ML predictors and score Gate 3 leads.")]
    RunGate3CypEfflux {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long, default_value = "data/curated")]
        curated_dir: PathBuf,
        #[arg(long, default_value_t = 20261208)]
        seed: u64,
    },
    #[command(about = "Gate 3b: Ingest and citation-verify cannabinoid x ICI literature and per-lead mechanistic risk.")]
    IngestGate3IciLiterature {
        #[arg(long, default_value = ".scratch/gate3_cache/ici_lit")]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Gate 3c: Attest synthetic routes, ORD/patent hits, and PubChem commercial vendors for Gate 3 leads.")]
    IngestGate3Synthesis {
        #[arg(long, default_value = ".scratch/gate3_cache/synthesis")]
        cache_dir: PathBuf,
        #[arg(long, default_value = "data/curated")]
        output_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Gate 3d: Assemble unified Gate 3 decision package from 5b-5e and g3a-g3c outputs.")]
    AssembleGate3 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Gate 3d: Deterministically render Gate 3 dossier and pending maintainer decision scaffold.")]
    RenderGate3Dossier {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Offline validator for Gate 3 CYP/efflux Parquet, ICI literature Rule 6, synthesis tiers, and scores.")]
    ValidateGate3 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Full Gate 3 offline integrity, manifest, checkpoint, dossier parity, and immutability verifier.")]
    VerifyGate3 {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
}

#[derive(Subcommand)]
enum FpIndexCommands {
    #[command(about = "Build a BLAKE3-verified mmap .cnfp index directly from a Parquet fingerprint column.")]
    Build {
        #[arg(long)]
        input_parquet: PathBuf,
        #[arg(long)]
        output: PathBuf,
        #[arg(long, default_value = "morgan_fp_hex")]
        column: String,
    },
    #[command(about = "Query an mmap .cnfp index by nearest neighbor or Swamidass-Baldi Tanimoto threshold.")]
    Query {
        #[arg(long)]
        index: PathBuf,
        #[arg(long)]
        fp_hex: String,
        #[arg(long)]
        threshold: Option<f64>,
        #[arg(long, default_value_t = true)]
        verify_checksum: bool,
    },
}

#[derive(Subcommand)]
enum CacheCommands {
    #[command(about = "Compute canonical BLAKE3 stage key for inputs and parameters.")]
    Key {
        #[arg(long)]
        stage: String,
        #[arg(long = "input")]
        inputs: Vec<String>,
        #[arg(long = "param")]
        params: Vec<String>,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Check Merkle cache for valid precomputed stage outputs.")]
    Check {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long)]
        stage: String,
        #[arg(long = "input")]
        inputs: Vec<String>,
        #[arg(long = "param")]
        params: Vec<String>,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Record stage outputs under a content-addressed BLAKE3 key.")]
    Record {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long)]
        stage: String,
        #[arg(long = "input")]
        inputs: Vec<String>,
        #[arg(long = "output")]
        outputs: Vec<String>,
        #[arg(long = "param")]
        params: Vec<String>,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Verify all cached DAG entries against current inputs and outputs on disk.")]
    VerifyDag {
        #[arg(long)]
        cache_dir: PathBuf,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
}

#[derive(Subcommand)]
enum ShardCommands {
    #[command(about = "Partition a Phase 4 shortlist JSON into deterministic Phase 5 compute shards.")]
    Plan {
        #[arg(long, default_value = "data/curated/4e_rust_screened_shortlist.json")]
        shortlist: PathBuf,
        #[arg(long, default_value = "auto_dock_vina")]
        engine: String,
        #[arg(long)]
        receptor_symbol: String,
        #[arg(long)]
        receptor_structure: String,
        #[arg(long, default_value_t = 16)]
        tasks_per_shard: usize,
        #[arg(long, default_value_t = 20261207)]
        seed: u64,
        #[arg(long)]
        output_dir: PathBuf,
    },
    #[command(about = "Run a Phase 5 CPU docking shard natively via Vina/Smina without Python.")]
    Run {
        #[arg(long)]
        manifest: PathBuf,
        #[arg(long)]
        receptors_dir: Option<PathBuf>,
        #[arg(long)]
        ligands_dir: Option<PathBuf>,
        #[arg(long)]
        output_dir: Option<PathBuf>,
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long)]
        binary: Option<PathBuf>,
        #[arg(long)]
        center_x: Option<f64>,
        #[arg(long)]
        center_y: Option<f64>,
        #[arg(long)]
        center_z: Option<f64>,
        #[arg(long)]
        size_x: Option<f64>,
        #[arg(long)]
        size_y: Option<f64>,
        #[arg(long)]
        size_z: Option<f64>,
        #[arg(long, default_value_t = 8)]
        exhaustiveness: u32,
        #[arg(long, default_value_t = 9)]
        num_modes: u32,
        #[arg(long, default_value_t = 3.0)]
        energy_range: f64,
        #[arg(long, default_value_t = 1)]
        cpu_per_task: u32,
        #[arg(long, default_value_t = 4)]
        max_parallel: usize,
        #[arg(long, default_value_t = false)]
        dry_run: bool,
    },
    #[command(about = "Verify a signed Phase 5 docking shard bundle against its manifest.")]
    VerifyBundle {
        #[arg(long)]
        manifest: PathBuf,
        #[arg(long)]
        bundle: PathBuf,
    },
    #[command(about = "List available CPU/GPU volunteer compute shards and submission status.")]
    List {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Check host platform, pinned AutoDock Vina binary, and shard input readiness.")]
    Doctor {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long)]
        binary: Option<PathBuf>,
    },
    #[command(about = "Download and SHA-256 verify the pinned official AutoDock Vina 1.2.7 (Apache-2.0) binary.")]
    FetchVina {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
        #[arg(long)]
        dest: Option<PathBuf>,
    },
    #[command(about = "Compute bundle_blake3 and canonical provenance_sha256 on a newly assembled GPU shard result bundle.")]
    Seal {
        #[arg(long)]
        bundle: PathBuf,
    },
}

#[derive(Deserialize)]
struct LibraryDoc {
    compounds: Vec<Compound>,
}

#[derive(Deserialize)]
struct BioactivityRecordDoc {
    record_id: String,
    target_category: Option<String>,
    exact_measurement: Option<bool>,
    #[serde(flatten)]
    measurement: BioactivityNm,
}

#[derive(Deserialize)]
struct BioactivityDoc {
    named_target_measurements: Vec<BioactivityRecordDoc>,
    cellular_oncology_measurements: Vec<BioactivityRecordDoc>,
}

#[derive(Deserialize)]
struct Gate2ResultsDoc {
    row_verdicts: HashMap<String, String>,
}

#[derive(Deserialize)]
struct SplitProtocolDoc {
    method: String,
    n_test: usize,
    train_year_max: i64,
    test_year_min: i64,
    no_test_compound_leakage: bool,
    zero_inchikey_overlap: bool,
}

#[derive(Deserialize)]
struct YScrambleDoc {
    mean_scrambled_cv_r2: f64,
    mean_scrambled_test_r2: f64,
    max_scrambled_test_r2: f64,
    negative_control_passed: bool,
}

#[derive(Deserialize)]
struct AdStatsDoc {
    test_total: usize,
}

#[derive(Deserialize)]
struct RegMetricsDoc {
    r2: f64,
    rmse: f64,
}

#[derive(Deserialize)]
struct BaselineDoc {
    test_metrics: RegMetricsDoc,
}

#[derive(Deserialize)]
struct ModelBaselinesDoc {
    trivial_mean: BaselineDoc,
    physchem_2d: BaselineDoc,
}

#[derive(Deserialize)]
struct ModelCardDoc {
    evidence_tier: EvidenceTier,
    license_lane: LicenseLane,
    split_protocol: SplitProtocolDoc,
    applicability_domain: AdStatsDoc,
    winning_held_out_test_all: RegMetricsDoc,
    baselines: ModelBaselinesDoc,
    beats_mean_baseline: bool,
    beats_physchem_baseline: bool,
    model_passed_gate: bool,
    model_validation_status: String,
    y_scrambling_negative_control: YScrambleDoc,
}

#[derive(Deserialize)]
struct PairedHoldoutDoc {
    regression_metrics: RegMetricsDoc,
    baselines: ModelBaselinesDoc,
    beats_mean_baseline: bool,
    beats_physchem_baseline: bool,
}

#[derive(Deserialize)]
struct Phase4ModelsDoc {
    license_lane: LicenseLane,
    evidence_tier: EvidenceTier,
    models: HashMap<String, ModelCardDoc>,
    cb2_over_cb1_paired_holdout: PairedHoldoutDoc,
}

fn run_screen_phase4(
    input_path: &PathBuf,
    input_4d_parquet_path: &PathBuf,
    input_4d_summary_path: &PathBuf,
    output_path: &PathBuf,
    top_per_context: usize,
    max_per_parent: usize,
    seed: u64,
) -> Result<()> {
    let raw = fs::read_to_string(input_path)
        .with_context(|| format!("Failed to read {}", input_path.display()))?;
    let input: VirtualScreenInput = serde_json::from_str(&raw)
        .with_context(|| format!("Failed to parse {}", input_path.display()))?;
    let parquet_sha = sha256_file_hex(input_4d_parquet_path)?;
    let summary_sha = sha256_file_hex(input_4d_summary_path)?;
    let report = screen_virtual_library(
        &input,
        seed,
        top_per_context,
        max_per_parent,
        parquet_sha,
        summary_sha,
    )?;
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent)?;
    }
    let json_text = serde_json::to_string_pretty(&report)?;
    fs::write(output_path, format!("{json_text}\n"))
        .with_context(|| format!("Failed to write {}", output_path.display()))?;
    println!(
        "PHASE4_SCREEN_OK screened={} shortlist={} elapsed_ms={} throughput={:.1}/s digest={}",
        report.total_screened,
        report.shortlist.len(),
        report.elapsed_ms,
        report.throughput_compounds_per_sec,
        report.deterministic_digest_sha256
    );
    Ok(())
}

fn run_validate_phase4(
    models_path: &PathBuf,
    shortlist_path: &PathBuf,
    input_4d_parquet_path: &PathBuf,
    input_4d_summary_path: &PathBuf,
) -> Result<()> {
    let m_raw = fs::read_to_string(models_path)
        .with_context(|| format!("Failed to read {}", models_path.display()))?;
    let m_doc: Phase4ModelsDoc = serde_json::from_str(&m_raw)
        .with_context(|| format!("Failed to parse {}", models_path.display()))?;

    if m_doc.license_lane != LicenseLane::PermissiveCore {
        bail!("Phase 4 models doc must use permissive_core license_lane");
    }
    if m_doc.evidence_tier != EvidenceTier::InSilico {
        bail!("Phase 4 models doc must carry evidence_tier = in_silico");
    }
    for target in ["CNR2", "CNR1", "GPR55", "TRPV1"] {
        let card = m_doc
            .models
            .get(target)
            .with_context(|| format!("Missing QSAR model card for {target}"))?;
        if card.license_lane != LicenseLane::PermissiveCore {
            bail!("Model card {target} violates PermissiveCore license lane");
        }
        if card.evidence_tier != EvidenceTier::InSilico {
            bail!("Model card {target} must carry evidence_tier = in_silico");
        }
        if !card.split_protocol.no_test_compound_leakage
            || !card.split_protocol.zero_inchikey_overlap
            || card.split_protocol.train_year_max >= card.split_protocol.test_year_min
            || card.split_protocol.method != "chronological_split_no_test_compound_leakage"
        {
            bail!("Chronological split leakage or invalid split_protocol in model card {target}");
        }
        if card.applicability_domain.test_total != card.split_protocol.n_test {
            bail!("Applicability domain test_total mismatch in model card {target}");
        }

        let recomputed_beats_mean = card.winning_held_out_test_all.rmse
            < card.baselines.trivial_mean.test_metrics.rmse
            && card.winning_held_out_test_all.r2 > card.baselines.trivial_mean.test_metrics.r2;
        if recomputed_beats_mean != card.beats_mean_baseline {
            bail!("Recomputed beats_mean_baseline mismatch on {target}");
        }
        let recomputed_beats_2d = card.winning_held_out_test_all.rmse
            < card.baselines.physchem_2d.test_metrics.rmse
            && card.winning_held_out_test_all.r2 > card.baselines.physchem_2d.test_metrics.r2;
        if recomputed_beats_2d != card.beats_physchem_baseline {
            bail!("Recomputed beats_physchem_baseline mismatch on {target}");
        }

        let ys = &card.y_scrambling_negative_control;
        let recomputed_neg_ctrl = ys.mean_scrambled_cv_r2 <= 0.05
            && ys.mean_scrambled_test_r2 <= 0.05
            && ys.max_scrambled_test_r2 <= 0.10;
        if recomputed_neg_ctrl != ys.negative_control_passed {
            bail!("Recomputed negative_control_passed mismatch on {target}");
        }
        let recomputed_gate = recomputed_beats_mean && recomputed_beats_2d && recomputed_neg_ctrl;
        if recomputed_gate != card.model_passed_gate {
            bail!("Recomputed model_passed_gate mismatch on {target}");
        }
        if matches!(target, "CNR2" | "CNR1" | "TRPV1") && !recomputed_gate {
            bail!("Primary target {target} failed Phase 4 model gate");
        }
        if !recomputed_gate
            && card.model_validation_status != "failed_disqualified_do_not_use_for_ranking"
        {
            bail!("Failed model {target} must be marked failed_disqualified_do_not_use_for_ranking");
        }
    }

    let paired = &m_doc.cb2_over_cb1_paired_holdout;
    let p_beats_mean = paired.regression_metrics.rmse < paired.baselines.trivial_mean.test_metrics.rmse
        && paired.regression_metrics.r2 > paired.baselines.trivial_mean.test_metrics.r2;
    let p_beats_2d = paired.regression_metrics.rmse < paired.baselines.physchem_2d.test_metrics.rmse
        && paired.regression_metrics.r2 > paired.baselines.physchem_2d.test_metrics.r2;
    if p_beats_mean != paired.beats_mean_baseline || p_beats_2d != paired.beats_physchem_baseline {
        bail!("Paired selectivity baseline verdict mismatch");
    }

    let s_raw = fs::read_to_string(shortlist_path)
        .with_context(|| format!("Failed to read {}", shortlist_path.display()))?;
    let report: VirtualScreenReport = serde_json::from_str(&s_raw)
        .with_context(|| format!("Failed to parse {}", shortlist_path.display()))?;

    if report.license_lane != LicenseLane::PermissiveCore {
        bail!("Shortlist report must use permissive_core license_lane");
    }
    if report.evidence_tier != EvidenceTier::InSilico {
        bail!("Shortlist report must carry evidence_tier = in_silico");
    }
    if report.gpr55_scoring_weight != 0.0 {
        bail!("Shortlist report must enforce gpr55_scoring_weight = 0.0");
    }
    if report.gpr55_model_status != GPR55_MODEL_STATUS {
        bail!("Shortlist report must mark GPR55 as failed_disqualified_do_not_use_for_ranking");
    }
    report.selectivity_uncertainty.validate()?;
    if (report.selectivity_uncertainty.paired_holdout_rmse
        - paired.regression_metrics.rmse)
        .abs()
        > 1e-12
    {
        bail!("Shortlist selectivity uncertainty RMSE does not match the paired holdout model card");
    }

    let actual_4d_parquet_sha = sha256_file_hex(input_4d_parquet_path)?;
    let actual_4d_summary_sha = sha256_file_hex(input_4d_summary_path)?;
    if report.input_4d_parquet_sha256 != actual_4d_parquet_sha {
        bail!(
            "Shortlist input_4d_parquet_sha256 mismatch: expected {actual_4d_parquet_sha}, got {}",
            report.input_4d_parquet_sha256
        );
    }
    if report.input_4d_summary_sha256 != actual_4d_summary_sha {
        bail!(
            "Shortlist input_4d_summary_sha256 mismatch: expected {actual_4d_summary_sha}, got {}",
            report.input_4d_summary_sha256
        );
    }

    let expected_digest = compute_shortlist_digest(
        report.seed,
        &actual_4d_parquet_sha,
        &actual_4d_summary_sha,
        &report.shortlist,
    );
    if expected_digest != report.deterministic_digest_sha256 {
        bail!(
            "Shortlist deterministic_digest_sha256 mismatch: expected {expected_digest}, got {}",
            report.deterministic_digest_sha256
        );
    }

    for ctx in [
        Phase5Context::GbmCns,
        Phase5Context::BrcaPeripheral,
        Phase5Context::PaadPeripheral,
    ] {
        let sum = report
            .context_summaries
            .iter()
            .find(|s| s.context == ctx)
            .with_context(|| format!("Missing context summary for {ctx:?}"))?;
        if sum.shortlisted_count == 0 {
            bail!("Context {ctx:?} has zero shortlisted candidates");
        }
    }

    let mut predicted = PredictedDataset::new_permissive();
    for cand in report.shortlist {
        if cand.pred_gpr55_pactivity.is_some() {
            bail!(
                "Candidate {} must not publish a disqualified GPR55 prediction",
                cand.candidate_id
            );
        }
        let raw_delta = cand.pred_cb2_over_cb1_delta_pki_unrounded;
        if !raw_delta.is_finite()
            || raw_delta.abs() > report.selectivity_uncertainty.delta_pki_cap + 1e-12
        {
            bail!(
                "Candidate {} unrounded delta_pki exceeds the held-out-error cap",
                cand.candidate_id
            );
        }
        if cand.pred_cb2_over_cb1_delta_pki.abs()
            > report.selectivity_uncertainty.delta_pki_cap + 1e-12
            || (cand.pred_cb2_over_cb1_delta_pki - round1(cand.pred_cb2_over_cb1_delta_pki))
                .abs()
                > 1e-12
        {
            bail!(
                "Candidate {} delta_pki must be capped and rounded to one decimal place",
                cand.candidate_id
            );
        }
        if (cand.pred_cb2_over_cb1_delta_pki - raw_delta).abs() > 0.05 + 1e-9 {
            bail!(
                "Candidate {} display delta_pki does not match 1-decimal rounding of unrounded value",
                cand.candidate_id
            );
        }
        let expected_tier = selectivity_tier(raw_delta, &report.selectivity_uncertainty);
        if cand.pred_cb2_over_cb1_selectivity_tier != expected_tier {
            bail!(
                "Candidate {} selectivity tier mismatch: {} != {expected_tier}",
                cand.candidate_id,
                cand.pred_cb2_over_cb1_selectivity_tier
            );
        }
        let (re_gbm, re_brca, re_paad) =
            recompute_candidate_context_scores(&cand, &report.selectivity_uncertainty);
        if (re_gbm - cand.gbm_context.composite_score).abs() > 1e-12
            || (re_brca - cand.brca_context.composite_score).abs() > 1e-12
            || (re_paad - cand.paad_context.composite_score).abs() > 1e-12
        {
            bail!(
                "Candidate {} composite score does not match published unrounded inputs",
                cand.candidate_id
            );
        }
        if (cand.pred_cnr2_ki_nm - round_sigfigs_2(cand.pred_cnr2_ki_nm)).abs() > 1e-12
            || (cand.pred_cnr1_ki_nm - round_sigfigs_2(cand.pred_cnr1_ki_nm)).abs() > 1e-12
        {
            bail!(
                "Candidate {} predicted Ki is not rounded to 2 significant figures",
                cand.candidate_id
            );
        }
        predicted.push(cand)?;
    }

    println!(
        "PHASE4_RUST_VALIDATED models={} shortlist={} digest={}",
        m_doc.models.len(),
        predicted.records().len(),
        report.deterministic_digest_sha256
    );
    Ok(())
}

fn verdict_label(verdict: &GateVerdict) -> &'static str {
    match verdict {
        GateVerdict::Pass => "pass",
        GateVerdict::Reject { .. } => "reject",
    }
}

fn run_validate_phase3(library_path: &PathBuf, bio_path: &PathBuf, gate2_path: &PathBuf) -> Result<()> {
    let lib_raw = fs::read_to_string(library_path)
        .with_context(|| format!("Failed to read {}", library_path.display()))?;
    let lib_doc: LibraryDoc = serde_json::from_str(&lib_raw)
        .with_context(|| format!("Failed to parse {}", library_path.display()))?;

    let mut permissive_dataset = CuratedDataset::new_permissive();
    for compound in lib_doc.compounds {
        permissive_dataset.push(compound)?;
    }

    let bio_raw = fs::read_to_string(bio_path)
        .with_context(|| format!("Failed to read {}", bio_path.display()))?;
    let bio_doc: BioactivityDoc = serde_json::from_str(&bio_raw)
        .with_context(|| format!("Failed to parse {}", bio_path.display()))?;

    let gate2_raw = fs::read_to_string(gate2_path)
        .with_context(|| format!("Failed to read {}", gate2_path.display()))?;
    let gate2_doc: Gate2ResultsDoc = serde_json::from_str(&gate2_raw)
        .with_context(|| format!("Failed to parse {}", gate2_path.display()))?;

    let mut checked_rows = 0usize;
    let mut pass_rows = 0usize;
    let mut reject_rows = 0usize;

    for row in bio_doc
        .named_target_measurements
        .iter()
        .chain(bio_doc.cellular_oncology_measurements.iter())
    {
        row.measurement.provenance.validate()?;
        if row.measurement.provenance.license_lane != LicenseLane::PermissiveCore {
            bail!(
                "LicenseLane violation in bioactivity record {}",
                row.record_id
            );
        }
        if let Some(expected) = gate2_doc.row_verdicts.get(&row.record_id) {
            if row.target_category.as_deref() == Some("adme_ddi") {
                bail!("ADME-only record {} must not enter efficacy Gate 2 verdicts", row.record_id);
            }
            if row.exact_measurement == Some(false) {
                bail!("Censored/flagged record {} must not be scored as an exact Gate 2 pass", row.record_id);
            }
            let verdict = evaluate_gate2(&row.measurement);
            let actual = verdict_label(&verdict);
            if actual != expected {
                bail!(
                    "Gate 2 verdict mismatch for {}: rust={} vs json={}",
                    row.record_id,
                    actual,
                    expected
                );
            }
            if actual == "pass" {
                pass_rows += 1;
            } else {
                reject_rows += 1;
            }
            checked_rows += 1;
        }
    }

    if checked_rows != gate2_doc.row_verdicts.len() {
        bail!(
            "Checked {} Gate 2 rows but expected {} from {}",
            checked_rows,
            gate2_doc.row_verdicts.len(),
            gate2_path.display()
        );
    }

    println!(
        "PHASE3_RUST_VALIDATED compounds={} gate2_rows={} pass={} reject={}",
        permissive_dataset.records().len(),
        checked_rows,
        pass_rows,
        reject_rows
    );
    Ok(())
}

struct KernelRunArgs<'a> {
    stage: &'a str,
    scratch_dir: &'a PathBuf,
    curated_dir: &'a PathBuf,
    repo_root: &'a PathBuf,
    skip_skill_benchmark: bool,
    top_per_context: usize,
    max_per_parent: usize,
    seed: u64,
    merkle_cache: Option<&'a PathBuf>,
}

fn run_uv_command(repo_root: &PathBuf, args: &[&str]) -> Result<()> {
    let status = Command::new("uv")
        .arg("run")
        .args(args)
        .current_dir(repo_root)
        .status()
        .with_context(|| format!("failed to invoke uv run {args:?}"))?;
    if !status.success() {
        bail!("uv run {args:?} exited with status {status}");
    }
    Ok(())
}

fn run_phase4_kernel(args: &KernelRunArgs<'_>) -> Result<()> {
    let kernels_dir = args.repo_root.join("kernels");
    let scratch_str = args.scratch_dir.to_string_lossy().to_string();
    let curated_str = args.curated_dir.to_string_lossy().to_string();
    match args.stage {
        "4a" => {
            let script = kernels_dir.join("phase4a_dataset_assembly.py");
            run_uv_command(
                args.repo_root,
                &[
                    &script.to_string_lossy(),
                    "--scratch-dir",
                    &scratch_str,
                    "--curated-dir",
                    &curated_str,
                ],
            )?;
        }
        "4b" => {
            if !args.skip_skill_benchmark {
                let skill_dir = args.scratch_dir.join("skill_models");
                fs::create_dir_all(&skill_dir)?;
                let skill_ml = kernels_dir
                    .join("vendor")
                    .join("chemistry")
                    .join("skills")
                    .join("cheminformatics_ml")
                    .join("scripts")
                    .join("congeneric_series_ml.py");
                for (target, cutoff) in [("CNR2", "2016"), ("CNR1", "2016"), ("GPR55", "2021"), ("TRPV1", "2016")] {
                    let metrics_out = skill_dir.join(format!("{target}_metrics.json"));
                    if metrics_out.exists() {
                        continue;
                    }
                    let in_csv = args.scratch_dir.join(format!("{target}.csv"));
                    let out_csv = skill_dir.join(format!("{target}_bench.csv"));
                    let preds = skill_dir.join(format!("{target}_preds.csv"));
                    let tukey = skill_dir.join(format!("{target}_tukey.csv"));
                    let model_dir = skill_dir.join(target);
                    run_uv_command(
                        args.repo_root,
                        &[
                            &skill_ml.to_string_lossy(),
                            "--input_csv",
                            &in_csv.to_string_lossy(),
                            "--smiles_col",
                            "SMILES",
                            "--id_col",
                            "molecule_chembl_id",
                            "--target_col",
                            "pchembl_value",
                            "--split-method",
                            "time",
                            "--time-col",
                            "document_year",
                            "--time-cutoff",
                            cutoff,
                            "--skip_3d",
                            "--fp_bits",
                            "512",
                            "--cv_strategy",
                            "kfold",
                            "--n_splits",
                            "5",
                            "--n-jobs",
                            "-1",
                            "--random_seed",
                            "42",
                            "--output_csv",
                            &out_csv.to_string_lossy(),
                            "--output_predictions",
                            &preds.to_string_lossy(),
                            "--output_metrics",
                            &metrics_out.to_string_lossy(),
                            "--output_tukey",
                            &tukey.to_string_lossy(),
                            "--model_dir",
                            &model_dir.to_string_lossy(),
                        ],
                    )?;
                }
            }
            let script = kernels_dir.join("phase4b_qsar_train.py");
            run_uv_command(
                args.repo_root,
                &[
                    &script.to_string_lossy(),
                    "--scratch-dir",
                    &scratch_str,
                    "--curated-dir",
                    &curated_str,
                ],
            )?;
        }
        "4c" => {
            let script = kernels_dir.join("phase4c_selectivity_mmpa.py");
            run_uv_command(
                args.repo_root,
                &[
                    &script.to_string_lossy(),
                    "--scratch-dir",
                    &scratch_str,
                    "--curated-dir",
                    &curated_str,
                ],
            )?;
        }
        "4d" => {
            let script = kernels_dir.join("phase4d_analogue_enumeration.py");
            run_uv_command(
                args.repo_root,
                &[
                    &script.to_string_lossy(),
                    "--scratch-dir",
                    &scratch_str,
                    "--curated-dir",
                    &curated_str,
                ],
            )?;
        }
        "4e" => {
            let input_json = args.scratch_dir.join("rust_screen_input.json");
            let input_4d_parquet = args.curated_dir.join("4d_enumerated_analogues.parquet");
            let input_4d_summary = args.curated_dir.join("4d_enumeration_summary.json");
            let out_json = args.curated_dir.join("4e_rust_screened_shortlist.json");
            let out_parquet = args.curated_dir.join("4e_rust_screened_shortlist.parquet");

            let merkle_inputs = vec![
                ("screen_input".to_string(), input_json.to_string_lossy().to_string()),
                ("analogues_parquet".to_string(), input_4d_parquet.to_string_lossy().to_string()),
                ("enum_summary".to_string(), input_4d_summary.to_string_lossy().to_string()),
            ];
            let mut merkle_params = BTreeMap::new();
            merkle_params.insert("top_per_context".to_string(), args.top_per_context.to_string());
            merkle_params.insert("max_per_parent".to_string(), args.max_per_parent.to_string());
            merkle_params.insert("seed".to_string(), args.seed.to_string());
            let merkle_outputs = vec![
                out_json.to_string_lossy().to_string(),
                out_parquet.to_string_lossy().to_string(),
            ];

            if let Some(cache_dir) = args.merkle_cache {
                let store = merkle_cache::MerkleCacheStore::new(cache_dir.to_path_buf());
                let (stage_key, _) = merkle_cache::compute_stage_key(
                    "4e_screen",
                    args.repo_root,
                    &merkle_inputs,
                    &merkle_params,
                )?;
                if let merkle_cache::CacheLookup::Hit(_) = store.lookup(&stage_key, args.repo_root)? {
                    println!("MERKLE_CACHE_HIT stage=4e key={stage_key}");
                    return Ok(());
                }
            }

            run_screen_phase4(
                &input_json,
                &input_4d_parquet,
                &input_4d_summary,
                &out_json,
                args.top_per_context,
                args.max_per_parent,
                args.seed,
            )?;

            let mut doc: Value = serde_json::from_str(&fs::read_to_string(&out_json)?)?;
            let mut flat_rows: Vec<Value> = Vec::new();
            for row in doc["shortlist"]
                .as_array_mut()
                .context("missing shortlist array")?
            {
                let obj = row.as_object_mut().context("shortlist row must be object")?;
                let src_id = obj["source_id"].as_str().unwrap_or("").to_string();
                provenance::stamp_row_provenance(
                    obj,
                    &src_id,
                    Some("in_silico"),
                    None,
                    provenance::LICENSE_LANE_PERMISSIVE,
                );
                let mut flat = Map::new();
                for k in [
                    "candidate_id",
                    "inchikey",
                    "isomeric_smiles",
                    "murcko_scaffold_smiles",
                    "generation_mode",
                    "parent_id",
                    "parent_name",
                    "parent_has_pubchem_vendors",
                    "parent_ord_hits",
                    "parent_patent_hits",
                    "mmpa_transform_id",
                    "mmpa_transform",
                    "pred_cnr2_pki",
                    "pred_cnr2_ki_nm",
                    "pred_cnr1_pki",
                    "pred_cnr1_ki_nm",
                    "pred_cb2_over_cb1_delta_pki_unrounded",
                    "pred_cb2_over_cb1_delta_pki",
                    "pred_cb2_over_cb1_selectivity_tier",
                    "pred_gpr55_pactivity",
                    "pred_trpv1_pactivity",
                    "gpr55_in_ad",
                    "in_applicability_domain",
                    "mw",
                    "clogp",
                    "tpsa",
                    "cns_mpo",
                    "sa_score",
                    "pains_alerts",
                    "morgan_tanimoto_max",
                    "morgan_best_query_id",
                    "pharmacophore_tanimoto_max",
                    "source_id",
                    "evidence_tier",
                    "endpoint_class",
                    "license_lane",
                    "provenance_sha256",
                ] {
                    flat.insert(k.to_string(), obj[k].clone());
                }
                for (prefix, ctx_key) in [("gbm", "gbm_context"), ("brca", "brca_context"), ("paad", "paad_context")] {
                    flat.insert(format!("{prefix}_eligible"), obj[ctx_key]["eligible"].clone());
                    flat.insert(format!("{prefix}_score"), obj[ctx_key]["composite_score"].clone());
                    flat.insert(format!("{prefix}_rank"), obj[ctx_key]["rank"].clone());
                }
                flat_rows.push(Value::Object(flat));
            }
            fs::write(&out_json, format!("{}\n", serde_json::to_string_pretty(&doc)?))?;

            tabular::write_json_records_to_parquet(&flat_rows, &out_parquet, false)?;

            run_validate_phase4(
                &args.curated_dir.join("4b_qsar_models_and_metrics.json"),
                &out_json,
                &input_4d_parquet,
                &input_4d_summary,
            )?;

            if let Some(cache_dir) = args.merkle_cache {
                let store = merkle_cache::MerkleCacheStore::new(cache_dir.to_path_buf());
                let entry = store.build_and_record(
                    "4e_screen",
                    args.repo_root,
                    &merkle_inputs,
                    merkle_params,
                    &merkle_outputs,
                )?;
                println!("MERKLE_CACHE_RECORDED stage=4e key={}", entry.stage_key_blake3);
            }
        }
        other => bail!("unsupported Phase 4 kernel stage {other:?}; expected 4a..4e"),
    }
    Ok(())
}

#[tokio::main]
async fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Targets => {
            println!("Standardized Human Target Panel ({} genes):", CORE_TARGET_PANEL.len());
            for (symbol, desc) in CORE_TARGET_PANEL {
                println!("  {symbol:<8} — {desc}");
            }
        }
        Commands::VerifyManifest { manifest } => {
            let (parsed, sha) = load_and_verify_manifest(&manifest)?;
            println!(
                "VERIFIED shard={} engine={:?} lane={:?} tasks={} sha256={}",
                parsed.shard_id,
                parsed.engine,
                parsed.license_lane,
                parsed.tasks.len(),
                sha
            );
        }
        Commands::Gate2Check {
            compound,
            target,
            assay_type,
            value_nm,
            antagonist_verified,
            selectivity_index,
            pains_alerts,
        } => {
            let record = BioactivityNm {
                compound_id: compound,
                target_symbol: target,
                assay_type,
                value_nm,
                antagonist_or_ko_verified: antagonist_verified,
                normal_cell_selectivity_index: selectivity_index,
                pains_alerts,
                provenance: Provenance {
                    source_db: "CLI".to_string(),
                    source_id: "manual-check".to_string(),
                    retrieved_utc: "2026-12-04T00:00:00Z".to_string(),
                    license_lane: LicenseLane::PermissiveCore,
                    upstream_license: "Apache-2.0".to_string(),
                    notes: None,
                },
            };
            let verdict = evaluate_gate2(&record);
            println!("{}", serde_json::to_string_pretty(&verdict)?);
        }
        Commands::IngestSomatic { output } => {
            let (path, digest, rows) = run_somatic_bridge(&output).await?;
            println!(
                "SOMATIC_INGEST_OK rows={} output={} sha256={}",
                rows,
                path.display(),
                digest
            );
        }
        Commands::ValidatePhase3 {
            library,
            bioactivity,
            gate2,
        } => {
            run_validate_phase3(&library, &bioactivity, &gate2)?;
        }
        Commands::ScreenPhase4 {
            input,
            input_4d_parquet,
            input_4d_summary,
            output,
            top_per_context,
            max_per_parent,
            seed,
        } => {
            run_screen_phase4(
                &input,
                &input_4d_parquet,
                &input_4d_summary,
                &output,
                top_per_context,
                max_per_parent,
                seed,
            )?;
        }
        Commands::ValidatePhase4 {
            models,
            shortlist,
            input_4d_parquet,
            input_4d_summary,
        } => {
            run_validate_phase4(&models, &shortlist, &input_4d_parquet, &input_4d_summary)?;
        }
        Commands::CheckNoComments { repo_root } => {
            let violations = no_comments::check_no_comments(&repo_root)?;
            if !violations.is_empty() {
                eprintln!("NO-COMMENTS AUDIT FAILED:");
                for v in &violations {
                    eprintln!("  - {v}");
                }
                bail!("{} comment or suppression violations found", violations.len());
            }
            println!(
                "NO-COMMENTS AUDIT PASSED: 0 comments and 0 lint suppressions in first-party Rust and Python files."
            );
        }
        Commands::CheckRustFirstBoundary { repo_root } => {
            let violations = no_comments::check_rust_first_boundary(&repo_root)?;
            if !violations.is_empty() {
                eprintln!("RUST-FIRST BOUNDARY FAILED (tracked Python outside kernels/):");
                for v in &violations {
                    eprintln!("  - {v}");
                }
                bail!(
                    "{} tracked Python files found outside kernels/",
                    violations.len()
                );
            }
            println!(
                "RUST_FIRST_BOUNDARY_PASSED: 0 Python files tracked outside kernels/."
            );
        }
        Commands::VerifyGate1 { repo_root } => {
            gate1::verify_gate1_integrity(&repo_root)?;
            println!(
                "GATE1_INTEGRITY_VERIFIED: row hashes, recomputed ranking, review regressions, provisional within-band decision, Gate 1 decision record, sensitivity cases, manifest/provenance hashes, and display-rounded agreement across JSON, dossier, GATE1_SCORING.md, and docs/gate_decisions/gate1.md."
            );
        }
        Commands::VerifyGate2 { repo_root } => {
            gate2::verify_gate2_integrity(&repo_root)?;
            println!("GATE2_INTEGRITY_VERIFIED");
        }
        Commands::VerifyPhase4 { repo_root } => {
            phase4::verify_phase4_integrity(&repo_root)?;
            println!(
                "PHASE4_INTEGRITY_VERIFIED: manifest/PROGRESS hashes, untouched Gate 1/2 records, temporal splits, recomputed target & paired-selectivity baselines, AD, tightened y-scrambling gate, MMPA provenance, zero-weight GPR55 3-context Rust shortlist, vendored engine sha256 pins, and Phase 4 dossier verified."
            );
        }
        Commands::Checkpoint {
            phase,
            repo_root,
            curated_dir,
            init,
            start,
            complete,
            verify_only,
            outputs,
        } => {
            let mode_count =
                usize::from(init) + usize::from(start.is_some()) + usize::from(complete.is_some()) + usize::from(verify_only);
            if mode_count != 1 {
                bail!("Specify exactly one of --init, --start, --complete, or --verify-only");
            }
            if init {
                checkpoint::init_phase(&repo_root, &curated_dir, phase)?;
                println!("PHASE{phase}_CHECKPOINT_INITIALIZED");
            } else if let Some(step) = start {
                checkpoint::start_step(&repo_root, &curated_dir, phase, &step)?;
                println!("PHASE{phase}_STEP_STARTED: {step}");
            } else if let Some(step) = complete {
                checkpoint::complete_step(&repo_root, &curated_dir, phase, &step, &outputs)?;
                println!("PHASE{phase}_STEP_COMPLETED: {step}");
            } else {
                checkpoint::verify_phase_checkpoint(&repo_root, &curated_dir, phase)?;
                println!("PHASE{phase}_CHECKPOINT_VERIFIED");
            }
        }
        Commands::ScoreGate1 {
            repo_root,
            curated_dir,
            output,
            generated_utc,
        } => {
            let stamp = generated_utc.unwrap_or_else(provenance::utc_now_iso);
            let doc = gate1::build_ranking_document(&repo_root, &curated_dir, &stamp)?;
            if let Some(parent) = output.parent() {
                fs::create_dir_all(parent)?;
            }
            fs::write(&output, format!("{}\n", serde_json::to_string_pretty(&doc)?))?;
            println!("GATE1_SCORING_WRITTEN path={}", output.display());
        }
        Commands::FilterGate2 {
            curated_dir,
            output,
            generated_utc,
        } => {
            let stamp = generated_utc.unwrap_or_else(provenance::utc_now_iso);
            let doc = gate2::build_gate2_results(&curated_dir, &stamp)?;
            if let Some(parent) = output.parent() {
                fs::create_dir_all(parent)?;
            }
            fs::write(&output, format!("{}\n", serde_json::to_string_pretty(&doc)?))?;
            println!("STEP_3F_OK output={}", output.display());
        }
        Commands::RecordGate2 {
            repo_root,
            curated_dir,
            mirror_path,
            source_commit,
            generated_utc,
            skip_progress_write,
        } => {
            let d3f: Value = serde_json::from_str(&fs::read_to_string(
                curated_dir.join("3f_gate2_filter_results.json"),
            )?)?;
            let d3g: Value = serde_json::from_str(&fs::read_to_string(
                curated_dir.join("3g_citation_audit_summary.json"),
            )?)?;
            let gate2_rec = gate2::build_gate2_record(
                &repo_root,
                &d3f,
                source_commit.as_deref(),
                generated_utc.as_deref(),
            );
            if !skip_progress_write {
                let progress_path = curated_dir.join("PROGRESS.json");
                let mut progress: Value =
                    serde_json::from_str(&fs::read_to_string(&progress_path)?)?;
                progress["gates"]["gate2"] = gate2_rec.clone();
                progress["updated_utc"] = json!(provenance::utc_now_iso());
                fs::write(
                    &progress_path,
                    format!("{}\n", serde_json::to_string_pretty(&progress)?),
                )?;
            }
            if let Some(parent) = mirror_path.parent() {
                fs::create_dir_all(parent)?;
            }
            let md = gate2::render_gate2_markdown(&gate2_rec, &d3g);
            fs::write(&mirror_path, md)?;
            println!("GATE2_RECORD_WRITTEN: {}", mirror_path.display());
        }
        Commands::RenderDossier {
            phase,
            curated_dir,
            output,
        } => {
            let (text, default_path) = match phase {
                3 => (
                    gate2::build_gate2_dossier(&curated_dir)?,
                    PathBuf::from("dossiers/gate2_specificity_filter.md"),
                ),
                4 => (
                    phase4::build_phase4_dossier(&curated_dir)?,
                    PathBuf::from("dossiers/phase4_qsar_screening.md"),
                ),
                5 => {
                    let root = curated_dir
                        .parent()
                        .and_then(|p| p.parent())
                        .unwrap_or_else(|| Path::new("."));
                    (
                        render_phase5_dossier(root)?,
                        PathBuf::from("dossiers/phase5_3d_physics_gate3_evidence.md"),
                    )
                }
                _ => bail!("unsupported dossier phase {phase}; expected 3, 4, or 5"),
            };
            let out_path = output.unwrap_or(default_path);
            if let Some(parent) = out_path.parent() {
                fs::create_dir_all(parent)?;
            }
            fs::write(&out_path, &text)?;
            println!("DOSSIER_WRITTEN path={} bytes={}", out_path.display(), text.len());
        }
        Commands::RunKernel {
            stage,
            scratch_dir,
            curated_dir,
            repo_root,
            skip_skill_benchmark,
            top_per_context,
            max_per_parent,
            seed,
            merkle_cache,
        } => {
            run_phase4_kernel(&KernelRunArgs {
                stage: &stage,
                scratch_dir: &scratch_dir,
                curated_dir: &curated_dir,
                repo_root: &repo_root,
                skip_skill_benchmark,
                top_per_context,
                max_per_parent,
                seed,
                merkle_cache: merkle_cache.as_ref(),
            })?;
        }
        Commands::FpIndex { action } => match action {
            FpIndexCommands::Build {
                input_parquet,
                output,
                column,
            } => {
                let batches = tabular::read_parquet_batches(&input_parquet)?;
                let hex_fps = tabular::extract_string_column(&batches, &column)?;
                let parsed: Vec<([u64; 32], u32)> = hex_fps
                    .par_iter()
                    .map(|h| -> Result<([u64; 32], u32)> {
                        let m = MorganFp2048::from_hex(h)?;
                        Ok((m.0, popcount_words(&m.0)))
                    })
                    .collect::<Result<Vec<_>>>()?;
                let blake = MmapFpStore2048::write_from_fps(&output, &parsed)?;
                println!(
                    "FP_INDEX_BUILT records={} output={} blake3={}",
                    parsed.len(),
                    output.display(),
                    blake
                );
            }
            FpIndexCommands::Query {
                index,
                fp_hex,
                threshold,
                verify_checksum,
            } => {
                let store = MmapFpStore2048::open(&index, verify_checksum)?;
                let q = MorganFp2048::from_hex(&fp_hex)?;
                let q_pop = popcount_words(&q.0);
                if let Some(min_t) = threshold {
                    let hits = store.search_threshold(&q.0, q_pop, min_t);
                    println!("{}", serde_json::to_string_pretty(&json!({
                        "index_records": store.len(),
                        "threshold": min_t,
                        "hit_count": hits.len(),
                        "hits": hits.into_iter().take(50).map(|(idx, sim)| json!({"index": idx, "tanimoto": sim})).collect::<Vec<_>>(),
                    }))?);
                } else {
                    let (best_sim, best_idx) = store.max_tanimoto(&q.0, q_pop);
                    println!("{}", serde_json::to_string_pretty(&json!({
                        "index_records": store.len(),
                        "nearest_index": best_idx,
                        "max_tanimoto": best_sim,
                    }))?);
                }
            }
        },
        Commands::Cache { action } => match action {
            CacheCommands::Key {
                stage,
                inputs,
                params,
                repo_root,
            } => {
                let in_specs = parse_kv_list(&inputs, "input");
                let param_map = parse_kv_map(&params)?;
                let (key, refs) =
                    merkle_cache::compute_stage_key(&stage, &repo_root, &in_specs, &param_map)?;
                println!("{}", serde_json::to_string_pretty(&json!({
                    "stage": stage,
                    "stage_key_blake3": key,
                    "inputs": refs,
                    "params": param_map,
                }))?);
            }
            CacheCommands::Check {
                cache_dir,
                stage,
                inputs,
                params,
                repo_root,
            } => {
                let store = merkle_cache::MerkleCacheStore::new(cache_dir);
                let in_specs = parse_kv_list(&inputs, "input");
                let param_map = parse_kv_map(&params)?;
                let (key, _) =
                    merkle_cache::compute_stage_key(&stage, &repo_root, &in_specs, &param_map)?;
                match store.lookup(&key, &repo_root)? {
                    merkle_cache::CacheLookup::Hit(entry) => {
                        println!("CACHE_HIT stage={} key={} outputs={}", stage, key, entry.outputs.len());
                    }
                    merkle_cache::CacheLookup::Miss { reason } => {
                        println!("CACHE_MISS stage={} key={} reason={}", stage, key, reason);
                    }
                }
            }
            CacheCommands::Record {
                cache_dir,
                stage,
                inputs,
                outputs,
                params,
                repo_root,
            } => {
                let store = merkle_cache::MerkleCacheStore::new(cache_dir);
                let in_specs = parse_kv_list(&inputs, "input");
                let param_map = parse_kv_map(&params)?;
                let entry = store.build_and_record(
                    &stage,
                    &repo_root,
                    &in_specs,
                    param_map,
                    &outputs,
                )?;
                println!("CACHE_RECORDED stage={} key={} outputs={}", stage, entry.stage_key_blake3, entry.outputs.len());
            }
            CacheCommands::VerifyDag {
                cache_dir,
                repo_root,
            } => {
                let store = merkle_cache::MerkleCacheStore::new(cache_dir);
                let statuses = store.verify_dag(&repo_root)?;
                let invalid: Vec<_> = statuses.iter().filter(|s| !s.valid).collect();
                println!("{}", serde_json::to_string_pretty(&statuses)?);
                if !invalid.is_empty() {
                    bail!("{} Merkle cache entries failed verification", invalid.len());
                }
            }
        },
        Commands::Shard { action } => match action {
            ShardCommands::Plan {
                shortlist,
                engine,
                receptor_symbol,
                receptor_structure,
                tasks_per_shard,
                seed,
                output_dir,
            } => {
                let eng = parse_compute_engine(&engine)?;
                let shards = plan_docking_shards_from_shortlist(
                    &shortlist,
                    eng,
                    &receptor_symbol,
                    &receptor_structure,
                    tasks_per_shard,
                    seed,
                )?;
                let mut total_tasks = 0usize;
                for shard in &shards {
                    let path = output_dir.join(format!("{}.json", shard.shard_id));
                    save_shard_manifest(shard, &path)?;
                    total_tasks += shard.tasks.len();
                }
                println!(
                    "SHARDS_PLANNED shards={} total_tasks={} output_dir={}",
                    shards.len(),
                    total_tasks,
                    output_dir.display()
                );
            }
            ShardCommands::Run {
                manifest,
                receptors_dir,
                ligands_dir,
                output_dir,
                repo_root,
                binary,
                center_x,
                center_y,
                center_z,
                size_x,
                size_y,
                size_z,
                exhaustiveness,
                num_modes,
                energy_range,
                cpu_per_task,
                max_parallel,
                dry_run,
            } => {
                let (loaded_manifest, _) = load_and_verify_manifest(&manifest)?;
                let box_spec = match (center_x, center_y, center_z) {
                    (Some(cx), Some(cy), Some(cz)) => DockingBox {
                        center_x: cx,
                        center_y: cy,
                        center_z: cz,
                        size_x: size_x.unwrap_or(22.0),
                        size_y: size_y.unwrap_or(22.0),
                        size_z: size_z.unwrap_or(22.0),
                    },
                    (None, None, None) => {
                        let (_key, mut resolved) =
                            resolve_docking_box_for_manifest(&repo_root, &loaded_manifest)?;
                        if let Some(sx) = size_x {
                            resolved.size_x = sx;
                        }
                        if let Some(sy) = size_y {
                            resolved.size_y = sy;
                        }
                        if let Some(sz) = size_z {
                            resolved.size_z = sz;
                        }
                        resolved
                    }
                    _ => bail!(
                        "provide all three of --center-x, --center-y, --center-z, or omit all three to auto-resolve from 5a_pocket_selectivity_map.json"
                    ),
                };
                let resolved_receptors = receptors_dir.unwrap_or_else(|| {
                    repo_root
                        .join("data")
                        .join("manifests")
                        .join("inputs")
                        .join("receptors")
                });
                let resolved_ligands = ligands_dir.unwrap_or_else(|| {
                    repo_root
                        .join("data")
                        .join("manifests")
                        .join("inputs")
                        .join("ligands")
                });
                let resolved_output = output_dir.unwrap_or_else(|| {
                    PathBuf::from("shard_output").join(&loaded_manifest.shard_id)
                });
                let manifest_rel = normalize_manifest_relpath(&repo_root, &manifest);
                let cfg = DockingRunConfig {
                    binary_path: binary,
                    box_spec,
                    exhaustiveness,
                    num_modes,
                    energy_range,
                    cpu_per_task,
                    max_parallel_tasks: max_parallel,
                    dry_run,
                    portable_output: true,
                    manifest_relpath: manifest_rel,
                    cli_version: env!("CARGO_PKG_VERSION").to_string(),
                };
                let bundle = run_cpu_docking_shard(
                    &manifest,
                    &resolved_receptors,
                    &resolved_ligands,
                    &resolved_output,
                    &cfg,
                )?;
                let bundle_path = resolved_output.join("result_bundle.json");
                save_shard_bundle(&bundle, &bundle_path)?;
                println!(
                    "SHARD_RUN_OK shard={} tasks={} dry_run={} blake3={} bundle={}",
                    bundle.shard_id,
                    bundle.results.len(),
                    bundle.dry_run,
                    bundle.bundle_blake3,
                    bundle_path.display()
                );
            }
            ShardCommands::VerifyBundle { manifest, bundle } => {
                verify_shard_bundle(&manifest, &bundle)?;
                println!(
                    "SHARD_BUNDLE_VERIFIED manifest={} bundle={}",
                    manifest.display(),
                    bundle.display()
                );
            }
            ShardCommands::List { repo_root } => {
                run_shard_list(&repo_root)?;
            }
            ShardCommands::Doctor { repo_root, binary } => {
                run_shard_doctor(&repo_root, binary.as_deref())?;
            }
            ShardCommands::FetchVina { repo_root, dest } => {
                run_shard_fetch_vina(&repo_root, dest.as_deref()).await?;
            }
            ShardCommands::Seal { bundle } => {
                let sealed = seal_shard_bundle(&bundle)?;
                println!(
                    "SHARD_BUNDLE_SEALED shard={} blake3={} provenance_sha256={}",
                    sealed.shard_id, sealed.bundle_blake3, sealed.provenance_sha256
                );
            }
        },
        Commands::ParquetInfo { path } => {
            let (rows, schema) = tabular::parquet_metadata_summary(&path)?;
            println!("{}", serde_json::to_string_pretty(&json!({
                "path": path.display().to_string(),
                "num_rows": rows,
                "num_columns": schema.len(),
                "columns": schema.into_iter().map(|(name, dtype)| json!({"name": name, "arrow_type": dtype})).collect::<Vec<_>>(),
            }))?);
        }
        Commands::IngestOntologies {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let res = run_phase1_ontologies(&repo_root, &cache_dir, &output_dir).await?;
            println!(
                "1a complete: {} targets, {} tumors, {} tissues/cells",
                res.targets, res.tumors, res.tissues_and_cells
            );
        }
        Commands::IngestTrials {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let res = run_phase1_clinical_trials(&repo_root, &cache_dir, &output_dir).await?;
            println!(
                "1b complete: {} trials | {} antitumor-intent NCTs ({} distinct study groups, {} with safety/DLT/MTD primary endpoints)",
                res.total_trials,
                res.antitumor_count,
                res.distinct_antitumor_groups,
                res.safety_primary_count
            );
        }
        Commands::IngestLiterature {
            cache_dir,
            pubtypes_json,
            output_dir,
            repo_root,
        } => {
            let res = run_phase1_literature(&repo_root, &cache_dir, &pubtypes_json, &output_dir)
                .await?;
            println!(
                "1c complete: {} total | {} primary-scored | rescue={} | concordant={}",
                res.total_records, res.primary_scored, res.rescue_count, res.concordant_count
            );
        }
        Commands::IngestOpenfda {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let res = run_phase1_openfda(&repo_root, &cache_dir, &output_dir).await?;
            println!(
                "1d complete: {} labels, {} drug summaries, {} co-exposure probes",
                res.labels, res.drug_summaries, res.probes
            );
        }
        Commands::IngestOpentargets {
            cache_dir,
            drug_cache_dir,
            output_dir,
        } => {
            let res =
                run_phase2_opentargets(&cache_dir, &drug_cache_dir, &output_dir).await?;
            println!(
                "2a complete: {} targets, {} tumors with official untruncated Open Targets scores",
                res.targets, res.tumors
            );
        }
        Commands::IngestGtexHpa {
            cache_dir,
            output_dir,
        } => {
            let res = run_phase2_gtex_hpa(&cache_dir, &output_dir).await?;
            println!(
                "2b complete: {} GTEx permissive_core rows, {} HPA CC-BY-SA-3.0 rows isolated",
                res.gtex_rows, res.hpa_rows
            );
        }
        Commands::IngestPathways {
            cache_dir,
            output_dir,
        } => {
            let res = run_phase2_pathways_ppi(&cache_dir, &output_dir).await?;
            println!(
                "2c complete: {} QuickGO target entries (reactome all17={}, ther12={})",
                res.quickgo_targets, res.reactome_all17, res.reactome_ther12
            );
        }
        Commands::IngestLibrary {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let res = run_phase3_library(&repo_root, &cache_dir, &output_dir).await?;
            println!(
                "STEP_3A_OK compounds={} targets={} controls_passed={}",
                res.compound_count, res.target_count, res.controls_passed
            );
        }
        Commands::IngestBioactivity {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let res = run_phase3_bioactivity(&repo_root, &cache_dir, &output_dir).await?;
            println!(
                "STEP_3B_OK named_targets={} cellular={} series_rows={} series_unique={} cb2_sel_scaffolds={}",
                res.named_targets,
                res.cellular,
                res.series_rows,
                res.series_unique,
                res.cb2_sel_scaffolds
            );
        }
        Commands::IngestAdmet {
            cache_dir,
            output_dir,
            repo_root,
            grid_html,
        } => {
            let res =
                run_phase3_admet(&repo_root, &cache_dir, &output_dir, grid_html.as_deref())
                    .await?;
            println!(
                "STEP_3C_OK named={} series_admet={} mpo_ge_4={} pains_clean={} vendors={}",
                res.named, res.series_admet, res.mpo_ge_4, res.pains_clean, res.vendors
            );
        }
        Commands::IngestSynthesis {
            cache_dir,
            output_dir,
            repo_root,
            plugins_dir,
        } => {
            let res =
                run_phase3_synthesis(&repo_root, &cache_dir, &output_dir, &plugins_dir).await?;
            println!(
                "STEP_3D_OK decarb_conserved={} targets={} ord_hits={} patent_hits={}",
                res.decarb_conserved,
                res.targets_evaluated,
                res.targets_with_ord,
                res.targets_with_patents
            );
        }
        Commands::IngestMsms {
            input_dir,
            output_dir,
            repo_root,
        } => {
            let res = run_phase3_msms(&repo_root, &input_dir, &output_dir)?;
            println!(
                "STEP_3E_OK status={} spectra={} ref_rows={}",
                res.status, res.spectra_count, res.ref_rows
            );
        }
        Commands::IngestPhase5Structures {
            cache_dir,
            structures_out_dir,
            output_json,
            clustalo_bin,
            foldseek_bin,
        } => {
            let cfg = StructureFetchConfig {
                cache_dir,
                structures_out_dir,
                output_json,
                clustalo_bin,
                foldseek_bin,
            };
            let out_path = run_phase5_structure_ingest(&cfg).await?;
            println!("STEP_5A_OK output={}", out_path.display());
        }
        Commands::PlanPhase5VinaShards {
            prep_summary,
            output_dir,
            seed,
        } => {
            run_plan_phase5_vina_shards(&prep_summary, &output_dir, seed)?;
        }
        Commands::RunPhase5VinaAll {
            pocket_map,
            manifests_dir,
            receptors_dir,
            ligands_dir,
            bundles_dir,
            binary,
            exhaustiveness,
            num_modes,
            cpu_per_task,
            max_parallel,
        } => {
            run_phase5_vina_all(&Phase5VinaAllArgs {
                pocket_map: &pocket_map,
                manifests_dir: &manifests_dir,
                receptors_dir: &receptors_dir,
                ligands_dir: &ligands_dir,
                bundles_dir: &bundles_dir,
                binary: &binary,
                exhaustiveness,
                num_modes,
                cpu_per_task,
                max_parallel,
            })?;
        }
        Commands::ScorePhase5Docking {
            shortlist,
            pocket_map,
            strain_json,
            structures_dir,
            output_json,
            output_parquet,
        } => {
            run_score_phase5_docking(
                &shortlist,
                &pocket_map,
                &strain_json,
                &structures_dir,
                &output_json,
                &output_parquet,
            )?;
        }
        Commands::ScorePhase5Cofolding {
            repo_root,
            pocket_map,
            cofold_raw,
            output_json,
        } => {
            run_score_phase5_cofolding(&repo_root, &pocket_map, &cofold_raw, &output_json)?;
        }
        Commands::ScorePhase5Md {
            repo_root,
            pocket_map,
            md_raw,
            output_json,
        } => {
            run_score_phase5_md(&repo_root, &pocket_map, &md_raw, &output_json)?;
        }
        Commands::BuildPhase5Gate3Package { repo_root } => {
            let pkg = build_gate3_evidence_package(&repo_root)?;
            println!(
                "PHASE5F_GATE3_PACKAGE_OK candidates={} digest={}",
                pkg["lead_gate3_evidence_candidates"]
                    .as_array()
                    .map(|a| a.len())
                    .unwrap_or(0),
                pkg["deterministic_digest_sha256"].as_str().unwrap_or("")
            );
        }
        Commands::ValidatePhase5 { repo_root } => {
            let summary = validate_phase5_offline(&repo_root)?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
        }
        Commands::VerifyPhase5 { repo_root } => {
            let summary = verify_phase5_integrity(&repo_root)?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
        }
        Commands::VerifyAll { repo_root } => {
            let ms = run_verify_all(&repo_root)?;
            println!("VERIFY_ALL_PASSED checks=11 elapsed_ms={ms:.2}");
        }
        Commands::VerifyShardResults {
            repo_root,
            submissions_dir,
            bundle,
            manifest,
        } => {
            if let Some(bundle_path) = bundle {
                let summary =
                    verify_shard_submission(&repo_root, &bundle_path, manifest.as_deref())?;
                println!("{}", serde_json::to_string_pretty(&summary)?);
                println!(
                    "SHARD_RESULTS_VERIFIED bundles=1 tasks={} shard={}",
                    summary.task_count, summary.shard_id
                );
            } else {
                let report =
                    verify_all_shard_submissions(&repo_root, submissions_dir.as_deref())?;
                println!("{}", serde_json::to_string_pretty(&report)?);
                println!(
                    "SHARD_RESULTS_VERIFIED bundles={} tasks={}",
                    report.verified_bundles, report.verified_tasks
                );
            }
        }
        Commands::Bench { repo_root } => {
            let report = run_bench(&repo_root)?;
            println!("{}", serde_json::to_string_pretty(&report)?);
        }
        Commands::IngestGate3CypEfflux {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let (total, counts) =
                ingest_gate3_cyp_efflux_training_datasets(&repo_root, &cache_dir, &output_dir)
                    .await?;
            println!(
                "G3A_TRAINING_INGEST_OK total_rows={total} counts={}",
                serde_json::to_string(&counts)?
            );
        }
        Commands::RunGate3CypEfflux {
            repo_root,
            curated_dir,
            seed,
        } => {
            let out = run_gate3_cyp_efflux_kernel(&repo_root, &curated_dir, seed)?;
            print!("{out}");
        }
        Commands::IngestGate3IciLiterature {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let (recs, leads) =
                ingest_gate3_ici_literature(&repo_root, &cache_dir, &output_dir).await?;
            println!("G3B_ICI_INGEST_OK citations={recs} leads={leads}");
        }
        Commands::IngestGate3Synthesis {
            cache_dir,
            output_dir,
            repo_root,
        } => {
            let (leads, tiers) =
                ingest_gate3_synthesis(&repo_root, &cache_dir, &output_dir).await?;
            println!(
                "G3C_SYNTHESIS_OK leads={leads} tiers={}",
                serde_json::to_string(&tiers)?
            );
        }
        Commands::AssembleGate3 { repo_root } => {
            let pkg = assemble_gate3_decision_package(&repo_root)?;
            println!(
                "G3D_GATE3_PACKAGE_OK candidates={} proposed_cns={} proposed_periph={} digest={}",
                pkg["summary"]["total_candidates_evaluated"].as_u64().unwrap_or(0),
                pkg["proposal_awaiting_maintainer"]["proposed_cns_pick"].as_str().unwrap_or(""),
                pkg["proposal_awaiting_maintainer"]["proposed_peripheral_pick"].as_str().unwrap_or(""),
                pkg["deterministic_digest_sha256"].as_str().unwrap_or("")
            );
        }
        Commands::RenderGate3Dossier { repo_root } => {
            let dossier = render_gate3_dossier(&repo_root)?;
            let mirror = render_gate3_decision_mirror(&repo_root)?;
            fs::write(
                repo_root
                    .join("dossiers")
                    .join("gate3_oncology_safety_synthesizability.md"),
                &dossier,
            )?;
            fs::create_dir_all(repo_root.join("docs").join("gate_decisions"))?;
            fs::write(
                repo_root
                    .join("docs")
                    .join("gate_decisions")
                    .join("gate3.md"),
                &mirror,
            )?;
            println!(
                "G3D_RENDER_OK dossier_bytes={} mirror_bytes={}",
                dossier.len(),
                mirror.len()
            );
        }
        Commands::ValidateGate3 { repo_root } => {
            let summary = validate_gate3_offline(&repo_root)?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
        }
        Commands::VerifyGate3 { repo_root } => {
            let summary = verify_gate3_integrity(&repo_root)?;
            println!("{}", serde_json::to_string_pretty(&summary)?);
        }
    }
    Ok(())
}

fn run_verify_all(repo_root: &Path) -> Result<f64> {
    let t0 = Instant::now();
    std::thread::scope(|scope| -> Result<()> {
        let h_boundary = scope.spawn(|| -> Result<()> {
            let v = no_comments::check_rust_first_boundary(repo_root)?;
            if !v.is_empty() {
                bail!("tracked Python outside kernels/: {v:?}");
            }
            Ok(())
        });
        let h_comments = scope.spawn(|| -> Result<()> {
            let v = no_comments::check_no_comments(repo_root)?;
            if !v.is_empty() {
                bail!("no-comments violations: {v:?}");
            }
            Ok(())
        });
        let h_g1 = scope.spawn(|| gate1::verify_gate1_integrity(repo_root));
        let h_g2 = scope.spawn(|| gate2::verify_gate2_integrity(repo_root));
        let h_p4 = scope.spawn(|| phase4::verify_phase4_integrity(repo_root));
        let h_p5 = scope.spawn(|| verify_phase5_integrity(repo_root).map(|_| ()));
        let h_g3 = scope.spawn(|| verify_gate3_integrity(repo_root).map(|_| ()));
        let h_v3 = scope.spawn(|| -> Result<()> {
            let c = repo_root.join("data").join("curated");
            run_validate_phase3(
                &c.join("3a_compound_library.json"),
                &c.join("3b_bioactivity_curated.json"),
                &c.join("3f_gate2_filter_results.json"),
            )
        });
        let h_v4 = scope.spawn(|| -> Result<()> {
            let c = repo_root.join("data").join("curated");
            run_validate_phase4(
                &c.join("4b_qsar_models_and_metrics.json"),
                &c.join("4e_rust_screened_shortlist.json"),
                &c.join("4d_enumerated_analogues.parquet"),
                &c.join("4d_enumeration_summary.json"),
            )
        });
        let h_man = scope.spawn(|| -> Result<()> {
            let shards_dir = repo_root.join("data").join("manifests").join("shards");
            for entry in fs::read_dir(&shards_dir)? {
                let p = entry?.path();
                if p.extension().and_then(|s| s.to_str()) == Some("json") {
                    let _ = load_and_verify_manifest(&p)?;
                }
            }
            Ok(())
        });
        let h_sub = scope.spawn(|| verify_all_shard_submissions(repo_root, None).map(|_| ()));

        h_boundary.join().expect("boundary thread")?;
        h_comments.join().expect("comments thread")?;
        h_g1.join().expect("gate1 thread")?;
        h_g2.join().expect("gate2 thread")?;
        h_p4.join().expect("phase4 thread")?;
        h_p5.join().expect("phase5 thread")?;
        h_g3.join().expect("gate3 thread")?;
        h_v3.join().expect("validate3 thread")?;
        h_v4.join().expect("validate4 thread")?;
        h_man.join().expect("manifest thread")?;
        h_sub.join().expect("shard submissions thread")?;
        Ok(())
    })?;
    Ok(t0.elapsed().as_secs_f64() * 1000.0)
}

fn lcg_next(state: &mut u64) -> u64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    *state
}

fn gen_sparse_fps(seed: u64, count: usize, bits_per_fp: usize) -> Vec<([u64; 32], u32)> {
    let mut state = seed;
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let mut w = [0u64; 32];
        for _ in 0..bits_per_fp {
            let bit = (lcg_next(&mut state) >> 32) as usize % 2048;
            w[bit / 64] |= 1u64 << (bit % 64);
        }
        let pop = popcount_words(&w);
        out.push((w, pop));
    }
    out
}

fn gen_dense_fps(seed: u64, count: usize) -> Vec<([u64; 32], u32)> {
    let mut state = seed;
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let mut w = [0u64; 32];
        for slot in &mut w {
            *slot = lcg_next(&mut state);
        }
        let pop = popcount_words(&w);
        out.push((w, pop));
    }
    out
}

fn run_bench(repo_root: &Path) -> Result<Value> {
    let sparse_cands = gen_sparse_fps(20261207, 4000, 64);
    let sparse_queries = gen_sparse_fps(9911, 200, 64);
    let dense_cands = gen_dense_fps(20261207, 2000);
    let dense_queries = gen_dense_fps(9911, 100);

    let pairs_sparse = sparse_cands.len() * sparse_queries.len();
    let pairs_dense = dense_cands.len() * dense_queries.len();

    let t0 = Instant::now();
    let mut chk_scalar = 0.0f64;
    for (ca, _) in &dense_cands {
        for (qb, _) in &dense_queries {
            chk_scalar += tanimoto_scalar(ca, qb);
        }
    }
    black_box(chk_scalar);
    let dt_scalar = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let mut chk_simd = 0.0f64;
    for (ca, _) in &dense_cands {
        for (qb, _) in &dense_queries {
            chk_simd += tanimoto_simd_chunks(ca, qb);
        }
    }
    black_box(chk_simd);
    let dt_simd = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let mut chk_pop = 0.0f64;
    for (ca, pa) in &dense_cands {
        for (qb, pb) in &dense_queries {
            chk_pop += tanimoto_popcount_simd(ca, *pa, qb, *pb);
        }
    }
    black_box(chk_pop);
    let dt_pop = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let chk_pruned_1t: f64 = sparse_cands
        .iter()
        .map(|(ca, pa)| max_tanimoto_pruned(ca, *pa, &sparse_queries).0)
        .sum();
    black_box(chk_pruned_1t);
    let dt_pruned_1t = t3.elapsed().as_secs_f64();

    let t4 = Instant::now();
    let chk_pruned_par: f64 = sparse_cands
        .par_iter()
        .map(|(ca, pa)| max_tanimoto_pruned(ca, *pa, &sparse_queries).0)
        .sum();
    black_box(chk_pruned_par);
    let dt_pruned_par = t4.elapsed().as_secs_f64();

    let bio_path = repo_root
        .join("data")
        .join("curated")
        .join("3b_bioactivity_curated.json");
    let bio_val: Value = serde_json::from_str(&fs::read_to_string(&bio_path)?)?;
    let mut row_objs: Vec<&Map<String, Value>> = Vec::new();
    for key in [
        "compound_target_summaries",
        "named_target_measurements",
        "cellular_oncology_measurements",
        "preclinical_pathway_evidence",
    ] {
        if let Some(arr) = bio_val[key].as_array() {
            for r in arr {
                if let Some(obj) = r.as_object() {
                    row_objs.push(obj);
                }
            }
        }
    }
    let sha_reps = 20usize;
    let t5 = Instant::now();
    let mut sha_ok = 0usize;
    for _ in 0..sha_reps {
        for obj in &row_objs {
            sha_ok += provenance::canonical_row_sha256(obj).len();
        }
    }
    black_box(sha_ok);
    let dt_sha_1t = t5.elapsed().as_secs_f64();

    let t6 = Instant::now();
    let sha_par_sum: usize = (0..sha_reps)
        .into_par_iter()
        .map(|_| {
            row_objs
                .par_iter()
                .map(|obj| provenance::canonical_row_sha256(obj).len())
                .sum::<usize>()
        })
        .sum();
    black_box(sha_par_sum);
    let dt_sha_par = t6.elapsed().as_secs_f64();

    let cas_samples = ["13956-29-1", "1972-08-3", "25654-31-3", "not-cas", "13956-29-9"];
    let cas_iters = 500_000usize;
    let t7 = Instant::now();
    let mut cas_hits = 0usize;
    for _ in 0..cas_iters {
        for s in cas_samples {
            if is_valid_cas_mod10(black_box(s)) {
                cas_hits += 1;
            }
        }
    }
    black_box(cas_hits);
    let dt_cas = t7.elapsed().as_secs_f64();

    let verify_all_ms = run_verify_all(repo_root)?;

    let bench_tmp = tempfile::tempdir()?;
    let tmp_dir = bench_tmp.path();

    let p4d_path = repo_root
        .join("data")
        .join("curated")
        .join("4d_enumerated_analogues.parquet");
    let t_pq_r0 = Instant::now();
    let p4d_batches = tabular::read_parquet_batches(&p4d_path)?;
    let p4d_hex_fps = tabular::extract_string_column(&p4d_batches, "morgan_fp_hex")?;
    let parquet_read_7019_ms = t_pq_r0.elapsed().as_secs_f64() * 1000.0;

    let arrow_ipc_path = tmp_dir.join("4d_roundtrip.arrow");
    let t_ipc = Instant::now();
    tabular::write_arrow_ipc_file(&p4d_batches, &arrow_ipc_path)?;
    let _ipc_back = tabular::read_arrow_ipc_file(&arrow_ipc_path)?;
    let arrow_ipc_roundtrip_7019_ms = t_ipc.elapsed().as_secs_f64() * 1000.0;

    let parquet_out_path = tmp_dir.join("4d_rewrite.parquet");
    let t_pq_w = Instant::now();
    tabular::write_record_batches_to_parquet(&p4d_batches, &parquet_out_path)?;
    let parquet_write_7019_ms = t_pq_w.elapsed().as_secs_f64() * 1000.0;

    let real_7019_fps: Vec<([u64; 32], u32)> = p4d_hex_fps
        .par_iter()
        .map(|h| -> Result<([u64; 32], u32)> {
            let m = MorganFp2048::from_hex(h)?;
            Ok((m.0, popcount_words(&m.0)))
        })
        .collect::<Result<Vec<_>>>()?;

    let cnfp_7019_path = tmp_dir.join("4d_real.cnfp");
    let t_cnfp_build = Instant::now();
    let _ = MmapFpStore2048::write_from_fps(&cnfp_7019_path, &real_7019_fps)?;
    let cnfp_build_7019_ms = t_cnfp_build.elapsed().as_secs_f64() * 1000.0;

    let t_mmap_chk = Instant::now();
    let store_7019 = MmapFpStore2048::open(&cnfp_7019_path, true)?;
    let mmap_open_verified_7019_ms = t_mmap_chk.elapsed().as_secs_f64() * 1000.0;

    let t_mmap_fast = Instant::now();
    let _store_fast = MmapFpStore2048::open(&cnfp_7019_path, false)?;
    let mmap_open_fast_7019_ms = t_mmap_fast.elapsed().as_secs_f64() * 1000.0;

    let real_queries: Vec<([u64; 32], u32)> = real_7019_fps.iter().take(200).copied().collect();
    let pairs_7019 = real_7019_fps.len() * real_queries.len();
    let baldi_7019 = PopcountBaldiIndex::<32>::build(&real_7019_fps);

    let t_nn_lin = Instant::now();
    let lin_chk: f64 = real_queries
        .par_iter()
        .map(|(q, qp)| max_tanimoto_pruned(q, *qp, &real_7019_fps).0)
        .sum();
    black_box(lin_chk);
    let nn_7019_linear_rayon_ms = t_nn_lin.elapsed().as_secs_f64() * 1000.0;

    let t_nn_idx = Instant::now();
    let idx_chk: f64 = real_queries
        .par_iter()
        .map(|(q, qp)| baldi_7019.max_tanimoto(q, *qp).0)
        .sum();
    black_box(idx_chk);
    let nn_7019_baldi_index_rayon_ms = t_nn_idx.elapsed().as_secs_f64() * 1000.0;

    let t_nn_mmap = Instant::now();
    let mmap_chk: f64 = real_queries
        .par_iter()
        .map(|(q, qp)| store_7019.max_tanimoto(q, *qp).0)
        .sum();
    black_box(mmap_chk);
    let nn_7019_mmap_rayon_ms = t_nn_mmap.elapsed().as_secs_f64() * 1000.0;

    let fps_100k = gen_sparse_fps(20261207, 100_000, 64);
    let queries_200 = gen_sparse_fps(9911, 200, 64);
    let pairs_100k = fps_100k.len() * queries_200.len();
    let cnfp_100k_path = tmp_dir.join("100k_sparse.cnfp");

    let t_100k_build = Instant::now();
    let _ = MmapFpStore2048::write_from_fps(&cnfp_100k_path, &fps_100k)?;
    let cnfp_build_100k_ms = t_100k_build.elapsed().as_secs_f64() * 1000.0;

    let store_100k = MmapFpStore2048::open(&cnfp_100k_path, true)?;

    let t_th_1t = Instant::now();
    let th_1t_hits: usize = queries_200
        .iter()
        .map(|(q, qp)| store_100k.search_threshold(q, *qp, 0.7).len())
        .sum();
    black_box(th_1t_hits);
    let dt_th_1t = t_th_1t.elapsed().as_secs_f64();

    let t_th_par = Instant::now();
    let th_par_hits: usize = store_100k
        .batch_search_threshold(&queries_200, 0.7)
        .iter()
        .map(Vec::len)
        .sum();
    black_box(th_par_hits);
    let dt_th_par = t_th_par.elapsed().as_secs_f64();

    let t_100k_nn_par = Instant::now();
    let nn_100k_sum: f64 = queries_200
        .par_iter()
        .map(|(q, qp)| store_100k.max_tanimoto(q, *qp).0)
        .sum();
    black_box(nn_100k_sum);
    let dt_100k_nn_par = t_100k_nn_par.elapsed().as_secs_f64();

    let merkle_dir = tmp_dir.join("merkle_cache");
    let m_store = merkle_cache::MerkleCacheStore::new(merkle_dir);
    let m_inputs = vec![
        (
            "analogues".to_string(),
            "data/curated/4d_enumerated_analogues.parquet".to_string(),
        ),
        (
            "summary".to_string(),
            "data/curated/4d_enumeration_summary.json".to_string(),
        ),
        (
            "models".to_string(),
            "data/curated/4b_qsar_models_and_metrics.json".to_string(),
        ),
    ];
    let mut m_params = BTreeMap::new();
    m_params.insert("seed".to_string(), "20261206".to_string());
    let m_outputs = vec!["data/curated/4e_rust_screened_shortlist.json".to_string()];

    let t_merkle_cold = Instant::now();
    let m_entry = m_store.build_and_record(
        "bench_stage_4e",
        repo_root,
        &m_inputs,
        m_params.clone(),
        &m_outputs,
    )?;
    let merkle_cold_record_ms = t_merkle_cold.elapsed().as_secs_f64() * 1000.0;

    let t_merkle_warm = Instant::now();
    let (m_key, _) =
        merkle_cache::compute_stage_key("bench_stage_4e", repo_root, &m_inputs, &m_params)?;
    let m_hit = m_store.lookup(&m_key, repo_root)?;
    let merkle_warm_lookup_ms = t_merkle_warm.elapsed().as_secs_f64() * 1000.0;
    assert!(matches!(m_hit, merkle_cache::CacheLookup::Hit(_)));
    assert_eq!(m_key, m_entry.stage_key_blake3);

    let shortlist_path = repo_root
        .join("data")
        .join("curated")
        .join("4e_rust_screened_shortlist.json");
    let shard_dir = tmp_dir.join("shards");
    let t_shard = Instant::now();
    let planned = plan_docking_shards_from_shortlist(
        &shortlist_path,
        ComputeEngine::AutoDockVina,
        "CNR2",
        "6PT0",
        16,
        20261207,
    )?;
    let shard_manifest_path = shard_dir.join("shard_0001.json");
    save_shard_manifest(&planned[0], &shard_manifest_path)?;
    let cfg = DockingRunConfig {
        binary_path: None,
        box_spec: DockingBox {
            center_x: 112.4,
            center_y: 94.1,
            center_z: 103.8,
            size_x: 22.0,
            size_y: 22.0,
            size_z: 22.0,
        },
        exhaustiveness: 8,
        num_modes: 9,
        energy_range: 3.0,
        cpu_per_task: 1,
        max_parallel_tasks: 4,
        dry_run: true,
        portable_output: false,
        manifest_relpath: None,
        cli_version: env!("CARGO_PKG_VERSION").to_string(),
    };
    let bundle = run_cpu_docking_shard(
        &shard_manifest_path,
        &shard_dir.join("receptors"),
        &shard_dir.join("ligands"),
        &shard_dir.join("out"),
        &cfg,
    )?;
    let bundle_path = shard_dir.join("bundle_0001.json");
    save_shard_bundle(&bundle, &bundle_path)?;
    verify_shard_bundle(&shard_manifest_path, &bundle_path)?;
    let docking_plan_dryrun_verify_ms = t_shard.elapsed().as_secs_f64() * 1000.0;

    let total_sha_rows = row_objs.len() * sha_reps;
    let total_cas = cas_iters * cas_samples.len();

    Ok(json!({
        "tanimoto_2048b": {
            "scalar_1t_mcmp_s": (pairs_dense as f64 / dt_scalar / 1e6 * 100.0).round() / 100.0,
            "simd_chunks_1t_mcmp_s": (pairs_dense as f64 / dt_simd / 1e6 * 100.0).round() / 100.0,
            "popcount_simd_1t_mcmp_s": (pairs_dense as f64 / dt_pop / 1e6 * 100.0).round() / 100.0,
            "baldi_pruned_sparse_1t_effective_mcmp_s": (pairs_sparse as f64 / dt_pruned_1t / 1e6 * 100.0).round() / 100.0,
            "baldi_pruned_sparse_rayon_effective_mcmp_s": (pairs_sparse as f64 / dt_pruned_par / 1e6 * 100.0).round() / 100.0,
        },
        "tabular_parquet_arrow": {
            "rows": p4d_hex_fps.len(),
            "parquet_read_7019_ms": (parquet_read_7019_ms * 100.0).round() / 100.0,
            "parquet_write_7019_ms": (parquet_write_7019_ms * 100.0).round() / 100.0,
            "arrow_ipc_roundtrip_7019_ms": (arrow_ipc_roundtrip_7019_ms * 100.0).round() / 100.0,
        },
        "fp_index_2048b": {
            "real_7019_x_200_pairs": pairs_7019,
            "cnfp_build_7019_ms": (cnfp_build_7019_ms * 100.0).round() / 100.0,
            "mmap_open_verified_7019_ms": (mmap_open_verified_7019_ms * 100.0).round() / 100.0,
            "mmap_open_fast_7019_ms": (mmap_open_fast_7019_ms * 100.0).round() / 100.0,
            "nn_7019_linear_rayon_ms": (nn_7019_linear_rayon_ms * 100.0).round() / 100.0,
            "nn_7019_baldi_index_rayon_ms": (nn_7019_baldi_index_rayon_ms * 100.0).round() / 100.0,
            "nn_7019_mmap_rayon_ms": (nn_7019_mmap_rayon_ms * 100.0).round() / 100.0,
            "sparse_100k_x_200_pairs": pairs_100k,
            "cnfp_build_100k_ms": (cnfp_build_100k_ms * 100.0).round() / 100.0,
            "mmap_100k_thresh07_1t_ms": (dt_th_1t * 1000.0 * 100.0).round() / 100.0,
            "mmap_100k_thresh07_1t_mcmp_s": (pairs_100k as f64 / dt_th_1t / 1e6 * 100.0).round() / 100.0,
            "mmap_100k_thresh07_rayon_ms": (dt_th_par * 1000.0 * 100.0).round() / 100.0,
            "mmap_100k_thresh07_rayon_mcmp_s": (pairs_100k as f64 / dt_th_par / 1e6 * 100.0).round() / 100.0,
            "mmap_100k_nn_rayon_ms": (dt_100k_nn_par * 1000.0 * 100.0).round() / 100.0,
            "mmap_100k_nn_rayon_mcmp_s": (pairs_100k as f64 / dt_100k_nn_par / 1e6 * 100.0).round() / 100.0,
        },
        "merkle_cache_blake3": {
            "cold_record_ms": (merkle_cold_record_ms * 100.0).round() / 100.0,
            "warm_lookup_ms": (merkle_warm_lookup_ms * 100.0).round() / 100.0,
        },
        "docking_shard_driver": {
            "planned_shards": planned.len(),
            "plan_dryrun_verify_ms": (docking_plan_dryrun_verify_ms * 100.0).round() / 100.0,
        },
        "canonical_row_sha256": {
            "rows_per_pass": row_objs.len(),
            "total_hashed": total_sha_rows,
            "rows_per_sec_1t": (total_sha_rows as f64 / dt_sha_1t).round(),
            "rows_per_sec_rayon": (total_sha_rows as f64 / dt_sha_par).round(),
            "ms_per_pass_1t": (dt_sha_1t * 1000.0 / sha_reps as f64 * 100.0).round() / 100.0,
            "ms_per_pass_rayon": (dt_sha_par * 1000.0 / sha_reps as f64 * 100.0).round() / 100.0,
        },
        "cas_mod10_validation": {
            "total_checks": total_cas,
            "m_checks_per_sec": (total_cas as f64 / dt_cas / 1e6 * 100.0).round() / 100.0,
        },
        "verify_all_ms": (verify_all_ms * 100.0).round() / 100.0,
    }))
}

fn parse_kv_list(items: &[String], default_role: &str) -> Vec<(String, String)> {
    items
        .iter()
        .map(|s| match s.split_once('=') {
            Some((role, path)) => (role.to_string(), path.to_string()),
            None => (default_role.to_string(), s.clone()),
        })
        .collect()
}

fn parse_kv_map(items: &[String]) -> Result<BTreeMap<String, String>> {
    let mut map = BTreeMap::new();
    for s in items {
        let (k, v) = s
            .split_once('=')
            .with_context(|| format!("expected KEY=VALUE format for --param, got '{s}'"))?;
        map.insert(k.to_string(), v.to_string());
    }
    Ok(map)
}

fn parse_compute_engine(raw: &str) -> Result<ComputeEngine> {
    match raw {
        "auto_dock_vina" | "vina" => Ok(ComputeEngine::AutoDockVina),
        "smina" => Ok(ComputeEngine::Smina),
        "boltz2_mit" | "boltz2" => Ok(ComputeEngine::Boltz2Mit),
        "open_mm_sage" | "openmm" => Ok(ComputeEngine::OpenMmSage),
        other => bail!(
            "unsupported compute engine '{other}'; expected auto_dock_vina|smina|boltz2_mit|open_mm_sage"
        ),
    }
}

struct Phase5VinaAllArgs<'a> {
    pocket_map: &'a Path,
    manifests_dir: &'a Path,
    receptors_dir: &'a Path,
    ligands_dir: &'a Path,
    bundles_dir: &'a Path,
    binary: &'a Path,
    exhaustiveness: u32,
    num_modes: u32,
    cpu_per_task: u32,
    max_parallel: usize,
}

const PHASE5_PRIMARY_RECEPTORS: &[(&str, &str, &str)] = &[
    ("CNR2_active_agonist", "CNR2", "6PT0"),
    ("CNR2_inactive_antagonist", "CNR2", "5ZTY"),
    ("CNR1_active_agonist", "CNR1", "5XRA"),
    ("CNR1_inactive_antagonist", "CNR1", "5TGZ"),
    ("GPR55_active_agonist", "GPR55", "9GE2"),
];

fn aa1_to_aa3(aa: char) -> Option<&'static str> {
    match aa.to_ascii_uppercase() {
        'A' => Some("ALA"),
        'R' => Some("ARG"),
        'N' => Some("ASN"),
        'D' => Some("ASP"),
        'C' => Some("CYS"),
        'Q' => Some("GLN"),
        'E' => Some("GLU"),
        'G' => Some("GLY"),
        'H' => Some("HIS"),
        'I' => Some("ILE"),
        'L' => Some("LEU"),
        'K' => Some("LYS"),
        'M' => Some("MET"),
        'F' => Some("PHE"),
        'P' => Some("PRO"),
        'S' => Some("SER"),
        'T' => Some("THR"),
        'W' => Some("TRP"),
        'Y' => Some("TYR"),
        'V' => Some("VAL"),
        _ => None,
    }
}

fn label1_to_label3(label1: &str) -> Option<String> {
    let mut chars = label1.chars();
    let aa1 = chars.next()?;
    let rest: String = chars.collect();
    let aa3 = aa1_to_aa3(aa1)?;
    Some(format!("{aa3}{rest}"))
}

fn run_plan_phase5_vina_shards(prep_summary: &Path, output_dir: &Path, seed: u64) -> Result<()> {
    let raw = fs::read_to_string(prep_summary)
        .with_context(|| format!("reading {}", prep_summary.display()))?;
    let doc: Value = serde_json::from_str(&raw)?;
    let ligands = doc["ligands"]
        .as_object()
        .context("prep_summary ligands must be object")?;
    let mut lig_ids: Vec<String> = ligands.keys().cloned().collect();
    lig_ids.sort();
    fs::create_dir_all(output_dir)?;

    for (rec_idx, &(rec_key, rec_sym, pdb_id)) in PHASE5_PRIMARY_RECEPTORS.iter().enumerate() {
        let mut tasks = Vec::with_capacity(lig_ids.len());
        for (lig_idx, lid) in lig_ids.iter().enumerate() {
            let smi = ligands[lid]["protonated_smiles_ph74"]
                .as_str()
                .unwrap_or("")
                .to_string();
            tasks.push(ShardTask {
                task_id: format!("{rec_key}__{lid}"),
                receptor_symbol: rec_sym.to_string(),
                receptor_pdb_or_af: pdb_id.to_string(),
                ligand_id: lid.clone(),
                ligand_isomeric_smiles: smi,
                random_seed: seed + (rec_idx as u64) * 10_000 + lig_idx as u64,
            });
        }
        let manifest = ShardManifest {
            shard_id: rec_key.to_string(),
            engine: ComputeEngine::AutoDockVina,
            license_lane: LicenseLane::PermissiveCore,
            tasks,
        };
        let out_path = output_dir.join(format!("phase5_vina_{rec_key}.json"));
        save_shard_manifest(&manifest, &out_path)?;
        println!(
            "PLANNED_VINA_SHARD receptor={} tasks={} path={}",
            rec_key,
            manifest.tasks.len(),
            out_path.display()
        );
    }
    Ok(())
}

fn run_phase5_vina_all(args: &Phase5VinaAllArgs<'_>) -> Result<()> {
    let raw = fs::read_to_string(args.pocket_map)
        .with_context(|| format!("reading {}", args.pocket_map.display()))?;
    let map_doc: Value = serde_json::from_str(&raw)?;
    let boxes = map_doc["docking_boxes"]
        .as_object()
        .context("5a_pocket_selectivity_map.json missing docking_boxes")?;
    fs::create_dir_all(args.bundles_dir)?;

    for &(rec_key, _sym, _pdb_id) in PHASE5_PRIMARY_RECEPTORS {
        let b = boxes
            .get(rec_key)
            .with_context(|| format!("missing docking box for {rec_key}"))?;
        let box_spec: DockingBox = serde_json::from_value(b.clone())?;
        box_spec.validate()?;
        let manifest_path = args.manifests_dir.join(format!("phase5_vina_{rec_key}.json"));
        let pose_out_dir = args.bundles_dir.join(format!("poses_{rec_key}"));
        let cfg = DockingRunConfig {
            binary_path: Some(args.binary.to_path_buf()),
            box_spec,
            exhaustiveness: args.exhaustiveness,
            num_modes: args.num_modes,
            energy_range: 3.0,
            cpu_per_task: args.cpu_per_task,
            max_parallel_tasks: args.max_parallel,
            dry_run: false,
            portable_output: false,
            manifest_relpath: None,
            cli_version: env!("CARGO_PKG_VERSION").to_string(),
        };
        let bundle = run_cpu_docking_shard(
            &manifest_path,
            args.receptors_dir,
            args.ligands_dir,
            &pose_out_dir,
            &cfg,
        )?;
        let bundle_path = args.bundles_dir.join(format!("{rec_key}_bundle.json"));
        save_shard_bundle(&bundle, &bundle_path)?;
        verify_shard_bundle(&manifest_path, &bundle_path)?;
        println!(
            "VINA_SHARD_DONE receptor={} tasks={} blake3={}",
            rec_key,
            bundle.results.len(),
            bundle.bundle_blake3
        );
    }
    Ok(())
}

fn run_score_phase5_docking(
    shortlist_path: &Path,
    pocket_map_path: &Path,
    strain_json_path: &Path,
    structures_dir: &Path,
    output_json: &Path,
    output_parquet: &Path,
) -> Result<()> {
    let s_raw = fs::read_to_string(shortlist_path)?;
    let shortlist: VirtualScreenReport = serde_json::from_str(&s_raw)?;
    let p_raw = fs::read_to_string(pocket_map_path)?;
    let p_doc: Value = serde_json::from_str(&p_raw)?;
    let st_raw = fs::read_to_string(strain_json_path)?;
    let mut poses: Vec<PoseStrainRecord> = serde_json::from_str(&st_raw)?;

    let mut cb2_drivers = std::collections::BTreeSet::new();
    if let Some(cols) = p_doc["pocket_selectivity_columns"].as_array() {
        for c in cols {
            if c["conservation_class"].as_str() == Some("cb2_cb1_selectivity_driver")
                && let Some(lbl1) = c["cb2_label"].as_str()
                && let Some(lbl3) = label1_to_label3(lbl1)
            {
                cb2_drivers.insert(lbl3);
            }
        }
    }

    let mut receptor_structures = BTreeMap::new();
    for &(rec_key, sym, pdb_id) in PHASE5_PRIMARY_RECEPTORS {
        let state = rec_key.strip_prefix(&format!("{sym}_")).unwrap_or(rec_key);
        let rec_pdb = structures_dir.join(format!("{pdb_id}_{sym}_{state}_receptor.pdb"));
        let txt = fs::read_to_string(&rec_pdb)
            .with_context(|| format!("reading receptor {}", rec_pdb.display()))?;
        receptor_structures.insert(rec_key.to_string(), Structure3D::parse_pdb(&txt)?);
    }

    let mut pose_structures = BTreeMap::new();
    for p in &poses {
        if let Some(rel) = &p.pose_pdb_relpath
            && let Ok(txt) = fs::read_to_string(rel)
            && let Ok(parsed) = Structure3D::parse_pdb(&txt)
        {
            pose_structures.insert((p.receptor_key.clone(), p.ligand_id.clone(), p.mode), parsed);
        }
    }

    let controls_meta = vec![
        ("CNR2_active_agonist".to_string(), "6PT0".to_string(), "CTRL_6PT0_WI5".to_string(), "WIN 55,212-2".to_string()),
        ("CNR2_inactive_antagonist".to_string(), "5ZTY".to_string(), "CTRL_5ZTY_9JU".to_string(), "AM10257".to_string()),
        ("CNR1_active_agonist".to_string(), "5XRA".to_string(), "CTRL_5XRA_8D3".to_string(), "AM11542".to_string()),
        ("CNR1_inactive_antagonist".to_string(), "5TGZ".to_string(), "CTRL_5TGZ_ZDG".to_string(), "AM6538".to_string()),
        ("GPR55_active_agonist".to_string(), "9GE2".to_string(), "CTRL_9GE2_A1IKH".to_string(), "ML184".to_string()),
    ];
    let decoy_ids = vec![
        ("DECOY_D_GLUCOSE".to_string(), "D-glucose".to_string()),
        ("DECOY_UREA".to_string(), "Urea".to_string()),
    ];
    let benchmark_ids = vec![
        ("BENCH_JWH133".to_string(), "JWH-133".to_string()),
        ("BENCH_HU308".to_string(), "HU-308".to_string()),
        ("BENCH_D9THC".to_string(), "(-)-trans-delta9-THC".to_string()),
        ("BENCH_CBD".to_string(), "(-)-CBD".to_string()),
        ("BENCH_BCP".to_string(), "(E)-beta-caryophyllene".to_string()),
        ("BENCH_SR144528".to_string(), "SR144528".to_string()),
        ("BENCH_SR141716A".to_string(), "SR141716A".to_string()),
    ];

    let now_utc = provenance::utc_now_iso();
    let report = assemble_docking_rankings(&DockingAssemblyInput {
        shortlist: &shortlist,
        poses: &poses,
        receptor_structures: &receptor_structures,
        pose_structures: &pose_structures,
        cb2_driver_labels: &cb2_drivers,
        controls_meta: &controls_meta,
        decoy_ids: &decoy_ids,
        benchmark_ids: &benchmark_ids,
        generated_utc: &now_utc,
    })?;

    let mut top_keep: std::collections::BTreeSet<(String, String, u32)> =
        std::collections::BTreeSet::new();
    let mut gbm_cands: Vec<_> = report
        .candidates
        .iter()
        .filter(|c| c.gbm_structural_rank.is_some())
        .collect();
    gbm_cands.sort_by_key(|c| c.gbm_structural_rank);
    let mut brca_cands: Vec<_> = report
        .candidates
        .iter()
        .filter(|c| c.brca_structural_rank.is_some())
        .collect();
    brca_cands.sort_by_key(|c| c.brca_structural_rank);
    let mut paad_cands: Vec<_> = report
        .candidates
        .iter()
        .filter(|c| c.paad_structural_rank.is_some())
        .collect();
    paad_cands.sort_by_key(|c| c.paad_structural_rank);
    for c in gbm_cands
        .into_iter()
        .take(5)
        .chain(brca_cands.into_iter().take(5))
        .chain(paad_cands.into_iter().take(5))
    {
        for (rk, rp) in &c.receptor_poses {
            top_keep.insert((rk.clone(), c.candidate_id.clone(), rp.selected_mode));
        }
    }
    for entry in fs::read_dir(structures_dir)? {
        let p = entry?.path();
        if let Some(name) = p.file_name().and_then(|s| s.to_str())
            && (name.starts_with("docked_")
                || name.starts_with("docked_lig_")
                || name.starts_with("redocked_"))
            && name.ends_with(".pdb")
        {
            fs::remove_file(&p)?;
        }
    }
    for c in &report.candidates {
        if let Some(rp) = c.receptor_poses.get("CNR2_active_agonist")
            && let Some(lig_struct) = pose_structures.get(&(
                "CNR2_active_agonist".to_string(),
                c.candidate_id.clone(),
                rp.selected_mode,
            ))
        {
            let mut lig_only = lig_struct.clone();
            for a in &mut lig_only.atoms {
                a.record_kind = "HETATM".to_string();
                a.chain_id = "L".to_string();
                a.res_name = "LIG".to_string();
                a.res_seq = 1;
            }
            let out_pdb = structures_dir.join(format!("docked_lig_CNR2_active_agonist__{}.pdb", c.candidate_id));
            fs::write(&out_pdb, lig_only.to_pdb_string())?;
        }
    }
    for pc in &report.positive_controls {
        if let Some(best_mode) = poses
            .iter()
            .filter(|p| {
                p.receptor_key == pc.receptor_key
                    && p.ligand_id == pc.ligand_id
                    && p.heavy_atom_rmsd_vs_crystal.is_some()
            })
            .min_by(|a, b| {
                a.heavy_atom_rmsd_vs_crystal
                    .unwrap_or(f64::INFINITY)
                    .total_cmp(&b.heavy_atom_rmsd_vs_crystal.unwrap_or(f64::INFINITY))
            })
            .map(|p| p.mode)
            && let Some(lig_struct) = pose_structures.get(&(
                pc.receptor_key.clone(),
                pc.ligand_id.clone(),
                best_mode,
            ))
        {
            let mut lig_only = lig_struct.clone();
            for a in &mut lig_only.atoms {
                a.record_kind = "HETATM".to_string();
                a.chain_id = "L".to_string();
                a.res_name = "LIG".to_string();
                a.res_seq = 1;
            }
            let out_pdb = structures_dir.join(format!("redocked_{}__{}.pdb", pc.receptor_key, pc.ligand_id));
            fs::write(&out_pdb, lig_only.to_pdb_string())?;
        }
    }
    for (rk, cid, mode) in top_keep {
        if let Some(lig_struct) = pose_structures.get(&(rk.clone(), cid.clone(), mode)) {
            let rec_struct = &receptor_structures[&rk];
            let mut combined = rec_struct.clone();
            for mut a in lig_struct.atoms.clone() {
                a.record_kind = "HETATM".to_string();
                a.chain_id = "L".to_string();
                a.res_name = "LIG".to_string();
                a.res_seq = 1;
                combined.atoms.push(a);
            }
            let out_pdb = structures_dir.join(format!("docked_{rk}__{cid}.pdb"));
            fs::write(&out_pdb, combined.to_pdb_string())?;
        }
    }

    for p in &mut poses {
        p.pose_pdb_relpath = None;
    }
    let pq_vals: Vec<Value> = poses
        .iter()
        .map(serde_json::to_value)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    tabular::write_json_records_to_parquet(&pq_vals, output_parquet, false)?;

    fs::write(output_json, format!("{}\n", serde_json::to_string_pretty(&report)?))?;
    println!(
        "PHASE5B_DOCKING_SCORED candidates={} strain_qualified={} pos_ctrl_pass={}/{} neg_ctrl_pass={}/{} digest={}",
        report.total_shortlist_candidates,
        report.strain_qualified_cb2_active_count,
        report.positive_controls.iter().filter(|c| c.passed).count(),
        report.positive_controls.len(),
        report.negative_controls.iter().filter(|c| c.passed).count(),
        report.negative_controls.len(),
        report.deterministic_digest_sha256
    );
    Ok(())
}

fn load_cb2_driver_set(pocket_map_path: &Path) -> Result<std::collections::BTreeSet<String>> {
    let p_raw = fs::read_to_string(pocket_map_path)?;
    let p_doc: Value = serde_json::from_str(&p_raw)?;
    let mut cb2_drivers = std::collections::BTreeSet::new();
    if let Some(cols) = p_doc["pocket_selectivity_columns"].as_array() {
        for c in cols {
            if c["conservation_class"].as_str() == Some("cb2_cb1_selectivity_driver")
                && let Some(lbl1) = c["cb2_label"].as_str()
                && let Some(lbl3) = label1_to_label3(lbl1)
            {
                cb2_drivers.insert(lbl3);
            }
        }
    }
    Ok(cb2_drivers)
}

fn run_score_phase5_cofolding(
    repo_root: &Path,
    pocket_map_path: &Path,
    cofold_raw_path: &Path,
    output_json: &Path,
) -> Result<()> {
    let drivers = load_cb2_driver_set(pocket_map_path)?;
    let raw_txt = fs::read_to_string(cofold_raw_path)?;
    let raw_recs: Vec<CofoldRawRecord> = serde_json::from_str(&raw_txt)?;
    let report = assemble_cofolding_report(
        repo_root,
        &raw_recs,
        &drivers,
        &provenance::utc_now_iso(),
    )?;
    fs::write(output_json, format!("{}\n", serde_json::to_string_pretty(&report)?))?;
    println!(
        "PHASE5C_COFOLDING_SCORED complexes={} gpr55={} pos_ok={} digest={}",
        report.total_complexes,
        report.gpr55_complex_count,
        report.positive_controls_passed,
        report.deterministic_digest_sha256
    );
    Ok(())
}

fn run_score_phase5_md(
    repo_root: &Path,
    pocket_map_path: &Path,
    md_raw_path: &Path,
    output_json: &Path,
) -> Result<()> {
    let drivers = load_cb2_driver_set(pocket_map_path)?;
    let raw_txt = fs::read_to_string(md_raw_path)?;
    let raw_recs: Vec<MdRawRecord> = serde_json::from_str(&raw_txt)?;
    let report = assemble_md_stability_report(
        repo_root,
        &raw_recs,
        &drivers,
        &provenance::utc_now_iso(),
    )?;
    fs::write(output_json, format!("{}\n", serde_json::to_string_pretty(&report)?))?;
    println!(
        "PHASE5D_MD_SCORED trajectories={} stable={} pos_ok={} digest={}",
        report.total_complexes,
        report.stable_complex_count,
        report.positive_control_stable,
        report.deterministic_digest_sha256
    );
    Ok(())
}

fn normalize_manifest_relpath(repo_root: &Path, manifest: &Path) -> Option<String> {
    if manifest.is_relative() {
        let s = manifest.to_string_lossy().replace('\\', "/");
        return Some(s.trim_start_matches("./").to_string());
    }
    let abs_root = fs::canonicalize(repo_root).ok()?;
    let abs_man = fs::canonicalize(manifest).ok()?;
    abs_man
        .strip_prefix(&abs_root)
        .ok()
        .map(|p| p.to_string_lossy().replace('\\', "/"))
}

fn count_existing_shard_submissions(repo_root: &Path, shard_id: &str) -> usize {
    let dir = repo_root
        .join("data")
        .join("submissions")
        .join("shards")
        .join(shard_id);
    let Ok(entries) = fs::read_dir(&dir) else {
        return 0;
    };
    entries
        .filter_map(|e| e.ok().map(|x| x.path()))
        .filter(|p| p.is_dir() && p.join("result_bundle.json").is_file())
        .count()
}

fn inputs_ready_for_manifest(repo_root: &Path, manifest: &ShardManifest) -> bool {
    if !matches!(
        manifest.engine,
        ComputeEngine::AutoDockVina | ComputeEngine::Smina
    ) {
        return false;
    }
    let inputs_dir = repo_root.join("data").join("manifests").join("inputs");
    manifest.tasks.iter().all(|t| {
        inputs_dir
            .join("receptors")
            .join(format!("{}.pdbqt", t.receptor_pdb_or_af))
            .is_file()
            && inputs_dir
                .join("ligands")
                .join(format!("{}.pdbqt", t.ligand_id))
                .is_file()
    })
}

fn run_shard_list(repo_root: &Path) -> Result<()> {
    let shards_dir = repo_root.join("data").join("manifests").join("shards");
    let mut paths: Vec<PathBuf> = fs::read_dir(&shards_dir)
        .with_context(|| format!("reading {}", shards_dir.display()))?
        .filter_map(|e| e.ok().map(|x| x.path()))
        .filter(|p| p.extension().and_then(|s| s.to_str()) == Some("json"))
        .collect();
    paths.sort();

    println!(
        "{:<36}  {:<15}  {:<18}  {:>5}  {:<12}  {:>4}  INPUTS",
        "MANIFEST", "ENGINE", "TRACK", "TASKS", "SHA256_12", "SUBS"
    );
    for path in paths {
        let fname = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("unknown");
        let (manifest, digest) = load_and_verify_manifest(&path)?;
        let (engine_label, track_label) = match manifest.engine {
            ComputeEngine::AutoDockVina => ("auto_dock_vina", "CPU (Vina)"),
            ComputeEngine::Smina => ("smina", "CPU (Smina)"),
            ComputeEngine::Boltz2Mit => ("boltz2_mit", "GPU (Colab/CUDA)"),
            ComputeEngine::OpenMmSage => ("open_mm_sage", "GPU (Colab/CUDA)"),
        };
        let subs = count_existing_shard_submissions(repo_root, &manifest.shard_id);
        let ready = if matches!(
            manifest.engine,
            ComputeEngine::AutoDockVina | ComputeEngine::Smina
        ) {
            if inputs_ready_for_manifest(repo_root, &manifest) {
                "ready"
            } else {
                "prep_needed"
            }
        } else {
            "colab_gpu"
        };
        println!(
            "{:<36}  {:<15}  {:<18}  {:>5}  {:<12}  {:>4}  {}",
            fname,
            engine_label,
            track_label,
            manifest.tasks.len(),
            &digest[..12],
            subs,
            ready
        );
    }
    println!();
    println!("Quick smoke shard (CPU): cannabis-onc shard run --manifest data/manifests/shards/example_shard.json");
    println!("GPU shards (Colab/Kaggle): open notebooks/colab/run_gpu_shard.ipynb");
    Ok(())
}

fn builtin_vina_pin_for_platform(platform: &str) -> Result<(&'static str, &'static str, u64, &'static str)> {
    match platform {
        "linux-x86_64" => Ok((
            "vina_1.2.7_linux_x86_64",
            "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64",
            4056088,
            "f31f774f723bba7bbe6e9d1c47577020eea9a8da16424284c043d22593570644",
        )),
        "linux-aarch64" => Ok((
            "vina_1.2.7_linux_aarch64",
            "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_aarch64",
            4414616,
            "d30c18a7d5f6f8ea9146e1cbc0aa7ade0bbb105b54ece08b4e5a7fa53edb6c62",
        )),
        "macos-x86_64" => Ok((
            "vina_1.2.7_mac_x86_64",
            "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_mac_x86_64",
            1215392,
            "9f44ccbb163223613283a75d0be53235d9e63f4da08292cb7196144f9838b7f9",
        )),
        "macos-aarch64" => Ok((
            "vina_1.2.7_mac_aarch64",
            "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_mac_aarch64",
            1171704,
            "823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1",
        )),
        "windows-x86_64" => Ok((
            "vina_1.2.7_win.exe",
            "https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_win.exe",
            1233920,
            "e0c4b2715e0c1a74f6e92d0f3be0328ac97542eafbc111e6b1efad897a73cce5",
        )),
        other => bail!(
            "no prebuilt AutoDock Vina 1.2.7 pin for platform '{other}'; install AutoDock Vina 1.2.7 manually and pass --binary <path>"
        ),
    }
}

fn resolve_pinned_vina_entry(
    repo_root: &Path,
    platform: &str,
) -> Result<(String, String, u64, String)> {
    let pins_path = repo_root
        .join("data")
        .join("config")
        .join("volunteer_shard_pins.json");
    if pins_path.is_file() {
        let raw = fs::read_to_string(&pins_path)?;
        let doc: Value = serde_json::from_str(&raw)?;
        if let Some(entry) = doc["vina_platforms"].get(platform) {
            let asset_name = entry["asset_name"]
                .as_str()
                .context("missing vina_platforms asset_name")?
                .to_string();
            let url = entry["url"]
                .as_str()
                .context("missing vina_platforms url")?
                .to_string();
            let size_bytes = entry["size_bytes"]
                .as_u64()
                .context("missing vina_platforms size_bytes")?;
            let sha256 = entry["sha256"]
                .as_str()
                .context("missing vina_platforms sha256")?
                .to_string();
            return Ok((asset_name, url, size_bytes, sha256));
        }
    }
    let (asset_name, url, size_bytes, sha256) = builtin_vina_pin_for_platform(platform)?;
    Ok((
        asset_name.to_string(),
        url.to_string(),
        size_bytes,
        sha256.to_string(),
    ))
}

fn run_shard_doctor(repo_root: &Path, explicit_binary: Option<&Path>) -> Result<()> {
    let platform = host_platform_key();
    println!("platform: {platform}");
    println!("cannabis_onc_version: {}", env!("CARGO_PKG_VERSION"));

    let expected_vina_sha = resolve_pinned_vina_entry(repo_root, &platform)
        .ok()
        .map(|(_, _, _, sha)| sha);

    let vina_ok = match discover_cpu_binary(explicit_binary, ComputeEngine::AutoDockVina) {
        Ok(exe) => {
            let (ver, raw_ver) = query_binary_version(&exe)?;
            let sha = sha256_file_hex(&exe)?;
            let pin_status = match expected_vina_sha.as_deref() {
                Some(exp) if exp == sha => "PIN_MATCH",
                Some(exp) => {
                    println!(
                        "vina_warning: binary SHA-256 {} differs from pinned Vina 1.2.7 SHA-256 {}",
                        sha, exp
                    );
                    "PIN_MISMATCH"
                }
                None => "NO_PLATFORM_PIN",
            };
            println!(
                "vina_status: FOUND version={ver} ({raw_ver}) path={} sha256={sha} pin={pin_status}",
                exe.display()
            );
            ver == "1.2.7" && pin_status == "PIN_MATCH"
        }
        Err(err) => {
            println!("vina_status: MISSING ({err})");
            false
        }
    };

    let example_manifest = repo_root
        .join("data")
        .join("manifests")
        .join("shards")
        .join("example_shard.json");
    let inputs_ok = if example_manifest.is_file() {
        let (manifest, digest) = load_and_verify_manifest(&example_manifest)?;
        let ready = inputs_ready_for_manifest(repo_root, &manifest);
        println!(
            "example_shard: manifest={} sha256={} inputs_ready={}",
            example_manifest.display(),
            digest,
            ready
        );
        ready
    } else {
        println!(
            "example_shard: NOT_FOUND (pass --repo-root <path-to-repo> when running outside repo)"
        );
        false
    };

    if vina_ok && inputs_ok {
        println!("DOCTOR_READY: run `cannabis-onc shard run --manifest data/manifests/shards/example_shard.json`");
    } else if !vina_ok {
        println!("DOCTOR_ACTION_REQUIRED: run `cannabis-onc shard fetch-vina` (or unpack the bundled release archive)");
    } else {
        println!("DOCTOR_ACTION_REQUIRED: run inside repository root or pass --repo-root <path>");
    }
    Ok(())
}

async fn run_shard_fetch_vina(repo_root: &Path, dest: Option<&Path>) -> Result<()> {
    let platform = host_platform_key();
    let (asset_name, url, expected_size, expected_sha) =
        resolve_pinned_vina_entry(repo_root, &platform)?;

    let out_path = match dest {
        Some(p) if p.is_dir() => {
            let fname = if cfg!(windows) { "vina.exe" } else { "vina" };
            p.join(fname)
        }
        Some(p) => p.to_path_buf(),
        None => {
            let cache_dir = default_vina_cache_dir()
                .context("cannot determine cache directory; pass --dest <path>")?;
            let fname = if cfg!(windows) { "vina.exe" } else { "vina" };
            cache_dir.join(fname)
        }
    };
    let parent = out_path
        .parent()
        .context("destination path must have parent directory")?;
    fs::create_dir_all(parent)?;

    println!("Downloading pinned AutoDock Vina 1.2.7 ({asset_name}, Apache-2.0)...");
    let client = reqwest::Client::builder()
        .user_agent(concat!("cannabis-onc/", env!("CARGO_PKG_VERSION")))
        .build()?;
    let resp = client
        .get(&url)
        .send()
        .await
        .with_context(|| format!("downloading {url}"))?
        .error_for_status()
        .with_context(|| format!("HTTP error downloading {url}"))?;
    let bytes = resp.bytes().await?;
    if bytes.len() as u64 != expected_size {
        bail!(
            "downloaded Vina size {} != expected {} bytes",
            bytes.len(),
            expected_size
        );
    }

    let mut hasher = Sha256::new();
    hasher.update(&bytes);
    let actual_sha = hex::encode(hasher.finalize());
    if actual_sha != expected_sha {
        bail!("downloaded Vina SHA-256 mismatch: {actual_sha} != {expected_sha}");
    }

    let tmp_path = out_path.with_extension("download.tmp");
    fs::write(&tmp_path, &bytes)?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mut perms = fs::metadata(&tmp_path)?.permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&tmp_path, perms)?;
    }
    fs::rename(&tmp_path, &out_path)?;
    println!(
        "VINA_FETCH_OK path={} size_bytes={} sha256={}",
        out_path.display(),
        bytes.len(),
        actual_sha
    );
    Ok(())
}

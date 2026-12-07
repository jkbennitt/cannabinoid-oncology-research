use anyhow::{Context, Result, bail};
use cannabis_onc_compute::{
    GPR55_MODEL_STATUS, VirtualScreenInput, VirtualScreenReport, compute_shortlist_digest,
    load_and_verify_manifest, max_tanimoto_pruned, popcount_words,
    recompute_candidate_context_scores, round1, round_sigfigs_2, screen_virtual_library,
    selectivity_tier, sha256_file_hex, tanimoto_popcount_simd, tanimoto_scalar,
    tanimoto_simd_chunks,
};
use cannabis_onc_core::{
    BioactivityNm, CORE_TARGET_PANEL, Compound, CuratedDataset, EvidenceTier, GateVerdict,
    LicenseLane, Phase5Context, PredictedDataset, Provenance, checkpoint, evaluate_gate2, gate1,
    gate2, no_comments, phase4, provenance,
};
use cannabis_onc_ingest::{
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
    run_somatic_bridge,
};
use clap::{Parser, Subcommand};
use rayon::prelude::*;
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::collections::HashMap;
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
    #[command(about = "Run all integrity, boundary, comment, validator, and manifest checks concurrently.")]
    VerifyAll {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
    },
    #[command(about = "Run reproducible compute, canonical hashing, CAS validation, and verify-all benchmarks.")]
    Bench {
        #[arg(long, default_value = ".")]
        repo_root: PathBuf,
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

            let flat_json = args.scratch_dir.join("4e_flat_rows.json");
            fs::write(&flat_json, serde_json::to_string(&flat_rows)?)?;
            let pq_script = kernels_dir.join("phase3_rdkit_admet.py");
            run_uv_command(
                args.repo_root,
                &[
                    &pq_script.to_string_lossy(),
                    "export-parquet",
                    "--input-json",
                    &flat_json.to_string_lossy(),
                    "--output-parquet",
                    &out_parquet.to_string_lossy(),
                ],
            )?;

            run_validate_phase4(
                &args.curated_dir.join("4b_qsar_models_and_metrics.json"),
                &out_json,
                &input_4d_parquet,
                &input_4d_summary,
            )?;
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
                _ => bail!("unsupported dossier phase {phase}; expected 3 or 4"),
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
            })?;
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
        Commands::VerifyAll { repo_root } => {
            let ms = run_verify_all(&repo_root)?;
            println!("VERIFY_ALL_PASSED checks=8 elapsed_ms={ms:.2}");
        }
        Commands::Bench { repo_root } => {
            let report = run_bench(&repo_root)?;
            println!("{}", serde_json::to_string_pretty(&report)?);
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

        h_boundary.join().expect("boundary thread")?;
        h_comments.join().expect("comments thread")?;
        h_g1.join().expect("gate1 thread")?;
        h_g2.join().expect("gate2 thread")?;
        h_p4.join().expect("phase4 thread")?;
        h_v3.join().expect("validate3 thread")?;
        h_v4.join().expect("validate4 thread")?;
        h_man.join().expect("manifest thread")?;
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

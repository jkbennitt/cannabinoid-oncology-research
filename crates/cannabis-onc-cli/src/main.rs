use anyhow::{Context, Result, bail};
use cannabis_onc_compute::load_and_verify_manifest;
use cannabis_onc_core::{
    BioactivityNm, CORE_TARGET_PANEL, Compound, CuratedDataset, GateVerdict, LicenseLane,
    Provenance, evaluate_gate2,
};
use cannabis_onc_ingest::run_somatic_bridge;
use clap::{Parser, Subcommand};
use serde::Deserialize;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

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
    }
    Ok(())
}

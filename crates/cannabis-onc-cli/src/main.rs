use anyhow::Result;
use cannabis_onc_compute::load_and_verify_manifest;
use cannabis_onc_core::{
    BioactivityNm, CORE_TARGET_PANEL, LicenseLane, Provenance, evaluate_gate2,
};
use cannabis_onc_ingest::run_somatic_bridge;
use clap::{Parser, Subcommand};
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
    }
    Ok(())
}

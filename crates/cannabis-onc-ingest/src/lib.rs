pub mod gate3_cyp_efflux;
pub mod gate3_ici_literature;
pub mod gate3_synthesis;
pub mod http;
pub mod phase1_clinical_trials;
pub mod phase1_literature;
pub mod phase1_ontologies;
pub mod phase1_openfda;
pub mod phase2_gtex_hpa;
pub mod phase2_opentargets;
pub mod phase2_pathways_ppi;
pub mod phase3_admet;
pub mod phase3_bioactivity;
pub mod phase3_library;
pub mod phase3_msms;
pub mod phase3_synthesis;
pub mod phase5_structures;

use anyhow::{Context, Result, bail};
use cannabis_onc_core::{CORE_TARGET_PANEL, LicenseLane, Provenance};
use chrono::Utc;
use reqwest::Client;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Duration;
use tokio::time::sleep;

pub const CBIOPORTAL_API_BASE: &str = "https://www.cbioportal.org/api";
pub const GDC_API_BASE: &str = "https://api.gdc.cancer.gov";
pub const REQUEST_PACING_MS: u64 = 120;
pub const EXPRESSED_RSEM_THRESHOLD: f64 = 10.0;
pub const HIGH_EXPRESSION_ZSCORE_THRESHOLD: f64 = 1.5;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExternalOncologySource {
    TcgaGdc,
    CBioPortal,
    DepMapPrism,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct IngestPlan {
    pub source: ExternalOncologySource,
    pub target_genes: Vec<String>,
    pub output_dir: String,
}

impl IngestPlan {
    pub fn default_panel_plan(source: ExternalOncologySource, output_dir: impl Into<String>) -> Self {
        let target_genes = CORE_TARGET_PANEL
            .iter()
            .map(|(sym, _)| (*sym).to_string())
            .collect();
        Self {
            source,
            target_genes,
            output_dir: output_dir.into(),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CohortSpec {
    pub study_id: &'static str,
    pub gdc_project: &'static str,
    pub tumor_label: &'static str,
    pub compartment: &'static str,
    pub matched_gtex_tissue: &'static str,
}

pub const TCGA_PANCANCER_COHORTS: &[CohortSpec] = &[
    CohortSpec {
        study_id: "gbm_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-GBM",
        tumor_label: "glioblastoma",
        compartment: "cns",
        matched_gtex_tissue: "Brain_Cortex",
    },
    CohortSpec {
        study_id: "lgg_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-LGG",
        tumor_label: "astrocytoma",
        compartment: "cns",
        matched_gtex_tissue: "Brain_Cortex",
    },
    CohortSpec {
        study_id: "brca_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-BRCA",
        tumor_label: "breast carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Breast_Mammary_Tissue",
    },
    CohortSpec {
        study_id: "paad_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-PAAD",
        tumor_label: "pancreatic ductal adenocarcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Pancreas",
    },
    CohortSpec {
        study_id: "coadread_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-COAD",
        tumor_label: "colorectal carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Colon_Transverse",
    },
    CohortSpec {
        study_id: "luad_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-LUAD",
        tumor_label: "non-small cell lung carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Lung",
    },
    CohortSpec {
        study_id: "skcm_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-SKCM",
        tumor_label: "melanoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Skin_Sun_Exposed_Lower_leg",
    },
    CohortSpec {
        study_id: "prad_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-PRAD",
        tumor_label: "prostate carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Prostate",
    },
    CohortSpec {
        study_id: "lihc_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-LIHC",
        tumor_label: "hepatocellular carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Liver",
    },
    CohortSpec {
        study_id: "kirc_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-KIRC",
        tumor_label: "clear cell renal cell carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Kidney_Cortex",
    },
    CohortSpec {
        study_id: "ov_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-OV",
        tumor_label: "ovarian carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Ovary",
    },
    CohortSpec {
        study_id: "laml_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-LAML",
        tumor_label: "acute myeloid leukemia",
        compartment: "hematologic_immune",
        matched_gtex_tissue: "Whole_Blood",
    },
    CohortSpec {
        study_id: "dlbc_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-DLBC",
        tumor_label: "diffuse large B-cell lymphoma",
        compartment: "hematologic_immune",
        matched_gtex_tissue: "Spleen",
    },
    CohortSpec {
        study_id: "hnsc_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-HNSC",
        tumor_label: "head and neck squamous cell carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Esophagus_Mucosa",
    },
    CohortSpec {
        study_id: "blca_tcga_pan_can_atlas_2018",
        gdc_project: "TCGA-BLCA",
        tumor_label: "urothelial carcinoma",
        compartment: "peripheral",
        matched_gtex_tissue: "Bladder",
    },
];

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResolvedGeneId {
    pub symbol: String,
    pub entrez_gene_id: i64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GdcStatusResponse {
    pub data_release: String,
    pub status: String,
    pub tag: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CohortGeneSignal {
    pub study_id: String,
    pub gdc_project: String,
    pub tumor_label: String,
    pub compartment: String,
    pub matched_gtex_tissue: String,
    pub symbol: String,
    pub entrez_gene_id: i64,
    pub mrna_sample_count: usize,
    pub median_rsem: f64,
    pub p75_rsem: f64,
    pub p90_rsem: f64,
    pub mean_log2_rsem_plus1: f64,
    pub expressed_fraction_rsem_ge_10: f64,
    pub high_expr_fraction_z_gt_1_5: f64,
    pub cna_sample_count: usize,
    pub amp_fraction: f64,
    pub gain_fraction: f64,
    pub homdel_fraction: f64,
    pub mutated_sample_count: usize,
    pub mutation_fraction: f64,
    pub source_id: String,
    pub evidence_tier: String,
    pub endpoint_class: Option<String>,
    pub license_lane: LicenseLane,
    pub provenance_sha256: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CcleTopCellLine {
    pub sample_id: String,
    pub cancer_type: String,
    pub expression_value: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CcleGeneLineageSummary {
    pub symbol: String,
    pub total_cell_lines: usize,
    pub median_expr_by_cancer_type: BTreeMap<String, f64>,
    pub top_expressing_cell_lines: Vec<CcleTopCellLine>,
    pub source_id: String,
    pub evidence_tier: String,
    pub endpoint_class: Option<String>,
    pub license_lane: LicenseLane,
    pub provenance_sha256: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SomaticBridgeReport {
    pub schema_version: String,
    pub generated_utc: String,
    pub license_lane: LicenseLane,
    pub gdc_status: GdcStatusResponse,
    pub resolved_genes: Vec<ResolvedGeneId>,
    pub tcga_cohort_signals: Vec<CohortGeneSignal>,
    pub ccle_cell_line_signals: Vec<CcleGeneLineageSummary>,
    pub provenance: Provenance,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct CBioGeneResp {
    entrez_gene_id: i64,
    hugo_gene_symbol: String,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct MolecularDataFilter {
    entrez_gene_ids: Vec<i64>,
    sample_list_id: String,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct MolecularDataPoint {
    entrez_gene_id: i64,
    sample_id: String,
    value: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct MutationPoint {
    entrez_gene_id: i64,
    sample_id: String,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct ClinicalDataPoint {
    sample_id: String,
    clinical_attribute_id: String,
    value: String,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
struct SampleListResp {
    sample_ids: Vec<String>,
}

pub fn round4(val: f64) -> f64 {
    (val * 10_000.0).round() / 10_000.0
}

pub fn percentile_sorted(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx_f = (sorted.len() - 1) as f64 * p.clamp(0.0, 1.0);
    let lo = idx_f.floor() as usize;
    let hi = idx_f.ceil() as usize;
    if lo == hi {
        sorted[lo]
    } else {
        let frac = idx_f - lo as f64;
        sorted[lo] * (1.0 - frac) + sorted[hi] * frac
    }
}

pub struct RsemSummary {
    pub sample_count: usize,
    pub median_rsem: f64,
    pub p75_rsem: f64,
    pub p90_rsem: f64,
    pub mean_log2_rsem_plus1: f64,
    pub expressed_fraction_rsem_ge_10: f64,
}

pub fn summarize_rsem(values: &[f64]) -> RsemSummary {
    if values.is_empty() {
        return RsemSummary {
            sample_count: 0,
            median_rsem: 0.0,
            p75_rsem: 0.0,
            p90_rsem: 0.0,
            mean_log2_rsem_plus1: 0.0,
            expressed_fraction_rsem_ge_10: 0.0,
        };
    }
    let mut sorted: Vec<f64> = values
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .collect();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let n = sorted.len();
    if n == 0 {
        return RsemSummary {
            sample_count: 0,
            median_rsem: 0.0,
            p75_rsem: 0.0,
            p90_rsem: 0.0,
            mean_log2_rsem_plus1: 0.0,
            expressed_fraction_rsem_ge_10: 0.0,
        };
    }
    let mean_log2 = sorted.iter().map(|v| (v.max(0.0) + 1.0).log2()).sum::<f64>() / n as f64;
    let expr_cnt = sorted.iter().filter(|&&v| v >= EXPRESSED_RSEM_THRESHOLD).count();
    RsemSummary {
        sample_count: n,
        median_rsem: round4(percentile_sorted(&sorted, 0.50)),
        p75_rsem: round4(percentile_sorted(&sorted, 0.75)),
        p90_rsem: round4(percentile_sorted(&sorted, 0.90)),
        mean_log2_rsem_plus1: round4(mean_log2),
        expressed_fraction_rsem_ge_10: round4(expr_cnt as f64 / n as f64),
    }
}

pub struct GisticSummary {
    pub sample_count: usize,
    pub amp_fraction: f64,
    pub gain_fraction: f64,
    pub homdel_fraction: f64,
}

pub fn summarize_gistic(values: &[f64]) -> GisticSummary {
    let finite: Vec<i32> = values
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .map(|v| v.round() as i32)
        .collect();
    let n = finite.len();
    if n == 0 {
        return GisticSummary {
            sample_count: 0,
            amp_fraction: 0.0,
            gain_fraction: 0.0,
            homdel_fraction: 0.0,
        };
    }
    let amp = finite.iter().filter(|&&v| v == 2).count();
    let gain = finite.iter().filter(|&&v| v == 1).count();
    let homdel = finite.iter().filter(|&&v| v == -2).count();
    GisticSummary {
        sample_count: n,
        amp_fraction: round4(amp as f64 / n as f64),
        gain_fraction: round4(gain as f64 / n as f64),
        homdel_fraction: round4(homdel as f64 / n as f64),
    }
}

pub fn sha256_bytes(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    hex::encode(hasher.finalize())
}

pub fn content_sha256_json<T: Serialize>(value: &T) -> Result<String> {
    let mut obj = serde_json::to_value(value)?;
    if let Some(map) = obj.as_object_mut() {
        map.remove("provenance_sha256");
    }
    let canonical = serde_json::to_string(&obj)?;
    Ok(sha256_bytes(canonical.as_bytes()))
}

fn build_client() -> Result<Client> {
    Client::builder()
        .timeout(Duration::from_secs(45))
        .user_agent("cannabinoid-oncology-research/0.1.0 (Apache-2.0)")
        .build()
        .context("failed to build HTTP client")
}

async fn fetch_gdc_status(client: &Client) -> Result<GdcStatusResponse> {
    let url = format!("{GDC_API_BASE}/status");
    let resp = client
        .get(&url)
        .send()
        .await
        .with_context(|| format!("GDC status GET failed: {url}"))?;
    if !resp.status().is_success() {
        bail!("GDC status HTTP {}", resp.status());
    }
    resp.json::<GdcStatusResponse>()
        .await
        .context("failed to decode GDC status JSON")
}

async fn resolve_cbioportal_genes(client: &Client) -> Result<Vec<ResolvedGeneId>> {
    let mut resolved = Vec::with_capacity(CORE_TARGET_PANEL.len());
    for (sym, _) in CORE_TARGET_PANEL {
        let url = format!("{CBIOPORTAL_API_BASE}/genes/{sym}");
        let resp = client
            .get(&url)
            .send()
            .await
            .with_context(|| format!("cBioPortal gene lookup failed for {sym}"))?;
        if !resp.status().is_success() {
            bail!("cBioPortal gene lookup HTTP {} for {sym}", resp.status());
        }
        let gene: CBioGeneResp = resp
            .json()
            .await
            .with_context(|| format!("failed to parse gene JSON for {sym}"))?;
        resolved.push(ResolvedGeneId {
            symbol: gene.hugo_gene_symbol,
            entrez_gene_id: gene.entrez_gene_id,
        });
        sleep(Duration::from_millis(REQUEST_PACING_MS)).await;
    }
    Ok(resolved)
}

async fn fetch_molecular_points(
    client: &Client,
    profile_id: &str,
    sample_list_id: &str,
    entrez_ids: &[i64],
) -> Result<Vec<MolecularDataPoint>> {
    let url = format!("{CBIOPORTAL_API_BASE}/molecular-profiles/{profile_id}/molecular-data/fetch");
    let body = MolecularDataFilter {
        entrez_gene_ids: entrez_ids.to_vec(),
        sample_list_id: sample_list_id.to_string(),
    };
    let resp = client
        .post(&url)
        .json(&body)
        .send()
        .await
        .with_context(|| format!("POST failed for {profile_id}"))?;
    if !resp.status().is_success() {
        return Ok(Vec::new());
    }
    let pts = resp
        .json::<Vec<MolecularDataPoint>>()
        .await
        .with_context(|| format!("decode failed for {profile_id}"))?;
    Ok(pts)
}

async fn fetch_mutation_points(
    client: &Client,
    profile_id: &str,
    sample_list_id: &str,
    entrez_ids: &[i64],
) -> Result<Vec<MutationPoint>> {
    let url = format!("{CBIOPORTAL_API_BASE}/molecular-profiles/{profile_id}/mutations/fetch");
    let body = MolecularDataFilter {
        entrez_gene_ids: entrez_ids.to_vec(),
        sample_list_id: sample_list_id.to_string(),
    };
    let resp = client
        .post(&url)
        .json(&body)
        .send()
        .await
        .with_context(|| format!("POST mutations failed for {profile_id}"))?;
    if !resp.status().is_success() {
        return Ok(Vec::new());
    }
    let pts = resp
        .json::<Vec<MutationPoint>>()
        .await
        .with_context(|| format!("decode mutations failed for {profile_id}"))?;
    Ok(pts)
}

async fn fetch_sample_list_count(client: &Client, sample_list_id: &str) -> Result<usize> {
    let url = format!("{CBIOPORTAL_API_BASE}/sample-lists/{sample_list_id}");
    let resp = client
        .get(&url)
        .send()
        .await
        .with_context(|| format!("GET sample list failed for {sample_list_id}"))?;
    if !resp.status().is_success() {
        return Ok(0);
    }
    let list: SampleListResp = resp
        .json()
        .await
        .with_context(|| format!("decode sample list failed for {sample_list_id}"))?;
    Ok(list.sample_ids.len())
}

async fn fetch_ccle_signals(
    client: &Client,
    genes: &[ResolvedGeneId],
) -> Result<Vec<CcleGeneLineageSummary>> {
    let entrez_ids: Vec<i64> = genes.iter().map(|g| g.entrez_gene_id).collect();
    let clin_url = format!(
        "{CBIOPORTAL_API_BASE}/studies/ccle_broad_2019/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY&pageSize=100000"
    );
    let clin_resp = client
        .get(&clin_url)
        .send()
        .await
        .context("CCLE clinical data GET failed")?;
    let mut sample_to_cancer: HashMap<String, String> = HashMap::new();
    if clin_resp.status().is_success() {
        let clin_rows: Vec<ClinicalDataPoint> = clin_resp
            .json()
            .await
            .context("failed to decode CCLE clinical data")?;
        for row in clin_rows {
            if row.clinical_attribute_id == "CANCER_TYPE" {
                sample_to_cancer.insert(row.sample_id, row.value);
            }
        }
    }
    sleep(Duration::from_millis(REQUEST_PACING_MS)).await;

    let expr_pts = fetch_molecular_points(
        client,
        "ccle_broad_2019_rna_seq_mrna",
        "ccle_broad_2019_rna_seq_mrna",
        &entrez_ids,
    )
    .await?;

    let mut by_gene: HashMap<i64, Vec<(String, f64)>> = HashMap::new();
    for pt in expr_pts {
        if let Some(val) = pt.value
            && val.is_finite()
        {
            by_gene
                .entry(pt.entrez_gene_id)
                .or_default()
                .push((pt.sample_id, val));
        }
    }

    let mut out = Vec::with_capacity(genes.len());
    for g in genes {
        let entries = by_gene.remove(&g.entrez_gene_id).unwrap_or_default();
        let total = entries.len();
        let mut by_cancer: BTreeMap<String, Vec<f64>> = BTreeMap::new();
        let mut ranked: Vec<CcleTopCellLine> = Vec::with_capacity(total);
        for (sid, val) in entries {
            let ct = sample_to_cancer
                .get(&sid)
                .cloned()
                .unwrap_or_else(|| "Unknown".to_string());
            by_cancer.entry(ct.clone()).or_default().push(val);
            ranked.push(CcleTopCellLine {
                sample_id: sid,
                cancer_type: ct,
                expression_value: round4(val),
            });
        }
        let mut median_map = BTreeMap::new();
        for (ct, mut vals) in by_cancer {
            if vals.len() >= 5 {
                vals.sort_by(|a, b| a.total_cmp(b));
                median_map.insert(ct, round4(percentile_sorted(&vals, 0.50)));
            }
        }
        ranked.sort_by(|a, b| b.expression_value.total_cmp(&a.expression_value));
        ranked.truncate(10);
        let source_id = format!("ccle_broad_2019:{}", g.symbol);
        let mut entry = CcleGeneLineageSummary {
            symbol: g.symbol.clone(),
            total_cell_lines: total,
            median_expr_by_cancer_type: median_map,
            top_expressing_cell_lines: ranked,
            source_id,
            evidence_tier: "in_vitro".to_string(),
            endpoint_class: None,
            license_lane: LicenseLane::PermissiveCore,
            provenance_sha256: String::new(),
        };
        entry.provenance_sha256 = content_sha256_json(&entry)?;
        out.push(entry);
    }
    Ok(out)
}

pub async fn run_somatic_bridge(output_path: &Path) -> Result<(PathBuf, String, usize)> {
    let client = build_client()?;
    let gdc_status = fetch_gdc_status(&client).await?;
    let genes = resolve_cbioportal_genes(&client).await?;
    let entrez_ids: Vec<i64> = genes.iter().map(|g| g.entrez_gene_id).collect();
    let source_db = "cBioPortal_TCGA_PanCancerAtlas_2018+CCLE_2019+NCI_GDC";
    let now_utc = Utc::now().format("%Y-%m-%dT%H:%M:%SZ").to_string();

    let mut cohort_signals = Vec::with_capacity(TCGA_PANCANCER_COHORTS.len() * genes.len());
    for cohort in TCGA_PANCANCER_COHORTS {
        let mrna_profile = format!("{}_rna_seq_v2_mrna", cohort.study_id);
        let zscore_profile = format!("{}_rna_seq_v2_mrna_median_all_sample_Zscores", cohort.study_id);
        let gistic_profile = format!("{}_gistic", cohort.study_id);
        let mut_profile = format!("{}_mutations", cohort.study_id);
        let seq_sample_list = format!("{}_sequenced", cohort.study_id);

        let mrna_pts =
            fetch_molecular_points(&client, &mrna_profile, &mrna_profile, &entrez_ids).await?;
        sleep(Duration::from_millis(REQUEST_PACING_MS)).await;

        let z_pts =
            fetch_molecular_points(&client, &zscore_profile, &mrna_profile, &entrez_ids).await?;
        sleep(Duration::from_millis(REQUEST_PACING_MS)).await;

        let cna_list = format!("{}_cna", cohort.study_id);
        let gistic_pts =
            fetch_molecular_points(&client, &gistic_profile, &cna_list, &entrez_ids).await?;
        sleep(Duration::from_millis(REQUEST_PACING_MS)).await;

        let mut_pts =
            fetch_mutation_points(&client, &mut_profile, &seq_sample_list, &entrez_ids).await?;
        let seq_sample_total = fetch_sample_list_count(&client, &seq_sample_list).await?;
        sleep(Duration::from_millis(REQUEST_PACING_MS)).await;

        let mut mrna_by_gene: HashMap<i64, Vec<f64>> = HashMap::new();
        for p in mrna_pts {
            if let Some(v) = p.value {
                mrna_by_gene.entry(p.entrez_gene_id).or_default().push(v);
            }
        }
        let mut z_by_gene: HashMap<i64, Vec<f64>> = HashMap::new();
        for p in z_pts {
            if let Some(v) = p.value {
                z_by_gene.entry(p.entrez_gene_id).or_default().push(v);
            }
        }
        let mut cna_by_gene: HashMap<i64, Vec<f64>> = HashMap::new();
        for p in gistic_pts {
            if let Some(v) = p.value {
                cna_by_gene.entry(p.entrez_gene_id).or_default().push(v);
            }
        }
        let mut mut_samples_by_gene: HashMap<i64, HashSet<String>> = HashMap::new();
        for m in mut_pts {
            mut_samples_by_gene
                .entry(m.entrez_gene_id)
                .or_default()
                .insert(m.sample_id);
        }

        for g in &genes {
            let rsem = summarize_rsem(
                mrna_by_gene
                    .get(&g.entrez_gene_id)
                    .map(Vec::as_slice)
                    .unwrap_or(&[]),
            );
            let zvals = z_by_gene
                .get(&g.entrez_gene_id)
                .map(Vec::as_slice)
                .unwrap_or(&[]);
            let z_finite: Vec<f64> = zvals.iter().copied().filter(|v| v.is_finite()).collect();
            let high_z_frac = if z_finite.is_empty() {
                0.0
            } else {
                let hi = z_finite
                    .iter()
                    .filter(|&&v| v >= HIGH_EXPRESSION_ZSCORE_THRESHOLD)
                    .count();
                round4(hi as f64 / z_finite.len() as f64)
            };
            let gistic = summarize_gistic(
                cna_by_gene
                    .get(&g.entrez_gene_id)
                    .map(Vec::as_slice)
                    .unwrap_or(&[]),
            );
            let mut_cnt = mut_samples_by_gene
                .get(&g.entrez_gene_id)
                .map(HashSet::len)
                .unwrap_or(0);
            let mut_frac = if seq_sample_total > 0 {
                round4(mut_cnt as f64 / seq_sample_total as f64)
            } else {
                0.0
            };

            let source_id = format!("{}:{}", cohort.study_id, g.symbol);
            let mut signal = CohortGeneSignal {
                study_id: cohort.study_id.to_string(),
                gdc_project: cohort.gdc_project.to_string(),
                tumor_label: cohort.tumor_label.to_string(),
                compartment: cohort.compartment.to_string(),
                matched_gtex_tissue: cohort.matched_gtex_tissue.to_string(),
                symbol: g.symbol.clone(),
                entrez_gene_id: g.entrez_gene_id,
                mrna_sample_count: rsem.sample_count,
                median_rsem: rsem.median_rsem,
                p75_rsem: rsem.p75_rsem,
                p90_rsem: rsem.p90_rsem,
                mean_log2_rsem_plus1: rsem.mean_log2_rsem_plus1,
                expressed_fraction_rsem_ge_10: rsem.expressed_fraction_rsem_ge_10,
                high_expr_fraction_z_gt_1_5: high_z_frac,
                cna_sample_count: gistic.sample_count,
                amp_fraction: gistic.amp_fraction,
                gain_fraction: gistic.gain_fraction,
                homdel_fraction: gistic.homdel_fraction,
                mutated_sample_count: mut_cnt,
                mutation_fraction: mut_frac,
                source_id,
                evidence_tier: "clinical".to_string(),
                endpoint_class: None,
                license_lane: LicenseLane::PermissiveCore,
                provenance_sha256: String::new(),
            };
            signal.provenance_sha256 = content_sha256_json(&signal)?;
            cohort_signals.push(signal);
        }
    }

    let ccle_signals = fetch_ccle_signals(&client, &genes).await?;
    let provenance = Provenance {
        source_db: source_db.to_string(),
        source_id: format!("15_TCGA_cohorts+CCLE|GDC_{}", gdc_status.tag),
        retrieved_utc: now_utc.clone(),
        license_lane: LicenseLane::PermissiveCore,
        upstream_license: "TCGA_Open_Access/CC0_Public_Domain".to_string(),
        notes: Some(
            "Pan-cancer tumor RSEM expression, GISTIC CNA, somatic mutations, and CCLE cell-line expression for the 17-gene cannabinoid oncology panel."
                .to_string(),
        ),
    };
    provenance.validate()?;

    let row_count = cohort_signals.len();
    let report = SomaticBridgeReport {
        schema_version: "1.0".to_string(),
        generated_utc: now_utc,
        license_lane: LicenseLane::PermissiveCore,
        gdc_status,
        resolved_genes: genes,
        tcga_cohort_signals: cohort_signals,
        ccle_cell_line_signals: ccle_signals,
        provenance,
    };

    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent)?;
    }
    let payload = format!("{}\n", serde_json::to_string_pretty(&report)?);
    let digest = sha256_bytes(payload.as_bytes());
    fs::write(output_path, &payload)
        .with_context(|| format!("failed to write {}", output_path.display()))?;

    let sha_path = output_path.with_extension("sha256");
    let fname = output_path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("2d_somatic_tcga_cbioportal.json");
    fs::write(&sha_path, format!("{digest}  {fname}\n"))
        .with_context(|| format!("failed to write {}", sha_path.display()))?;

    Ok((output_path.to_path_buf(), digest, row_count))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_panel_covers_all_17_genes() {
        let plan = IngestPlan::default_panel_plan(ExternalOncologySource::CBioPortal, "data/curated");
        assert_eq!(plan.target_genes.len(), 17);
        assert!(plan.target_genes.contains(&"CNR1".to_string()));
        assert!(plan.target_genes.contains(&"CNR2".to_string()));
        assert!(plan.target_genes.contains(&"CYP3A4".to_string()));
    }

    #[test]
    fn summarize_rsem_handles_quantiles_and_expression_threshold() {
        let vals = vec![0.0, 5.0, 10.0, 20.0, 100.0];
        let s = summarize_rsem(&vals);
        assert_eq!(s.sample_count, 5);
        assert_eq!(s.median_rsem, 10.0);
        assert_eq!(s.p75_rsem, 20.0);
        assert_eq!(s.expressed_fraction_rsem_ge_10, 0.6);
        assert!(s.mean_log2_rsem_plus1 > 2.5);
    }

    #[test]
    fn summarize_gistic_computes_exact_cna_fractions() {
        let vals = vec![-2.0, -1.0, 0.0, 1.0, 2.0, 2.0, 0.0, 0.0];
        let g = summarize_gistic(&vals);
        assert_eq!(g.sample_count, 8);
        assert_eq!(g.amp_fraction, 0.25);
        assert_eq!(g.gain_fraction, 0.125);
        assert_eq!(g.homdel_fraction, 0.125);
    }

    #[test]
    fn sha256_bytes_is_deterministic() {
        let a = sha256_bytes(b"cannabinoid-oncology-research");
        let b = sha256_bytes(b"cannabinoid-oncology-research");
        assert_eq!(a, b);
        assert_eq!(a.len(), 64);
    }
}

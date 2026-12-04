use serde::{Deserialize, Serialize};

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
        let target_genes = cannabis_onc_core::CORE_TARGET_PANEL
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

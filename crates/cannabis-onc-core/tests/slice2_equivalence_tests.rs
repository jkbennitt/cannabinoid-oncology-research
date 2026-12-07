use cannabis_onc_core::checkpoint::{verify_phase3_checkpoint, verify_phase4_checkpoint};
use cannabis_onc_core::gate1::{assert_values_close, build_ranking_document};
use cannabis_onc_core::gate2::{
    build_gate2_dossier, build_gate2_results, render_gate2_markdown,
};
use cannabis_onc_core::phase4::build_phase4_dossier;
use serde_json::Value;
use std::fs;
use std::path::{Path, PathBuf};

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

#[test]
fn gate1_scoring_reproduces_committed_2e_json() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let committed: Value =
        serde_json::from_str(&fs::read_to_string(curated.join("2e_gate1_ranking_table.json")).unwrap())
            .unwrap();
    let recomputed =
        build_ranking_document(&root, &curated, committed["generated_utc"].as_str().unwrap())
            .unwrap();
    assert_values_close(&recomputed, &committed, "2e").unwrap();
}

#[test]
fn gate2_filter_reproduces_committed_3f_json() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let committed: Value =
        serde_json::from_str(&fs::read_to_string(curated.join("3f_gate2_filter_results.json")).unwrap())
            .unwrap();
    let recomputed =
        build_gate2_results(&curated, committed["generated_utc"].as_str().unwrap()).unwrap();
    assert_values_close(&recomputed, &committed, "3f").unwrap();
}

#[test]
fn gate2_record_markdown_matches_committed_gate2_md_byte_for_byte() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let progress: Value =
        serde_json::from_str(&fs::read_to_string(curated.join("PROGRESS.json")).unwrap()).unwrap();
    let d3g: Value = serde_json::from_str(
        &fs::read_to_string(curated.join("3g_citation_audit_summary.json")).unwrap(),
    )
    .unwrap();
    let rendered = render_gate2_markdown(&progress["gates"]["gate2"], &d3g);
    let committed = fs::read_to_string(root.join("docs").join("gate_decisions").join("gate2.md"))
        .unwrap();
    assert_eq!(rendered, committed);
}

#[test]
fn gate2_dossier_matches_committed_markdown_byte_for_byte() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let rendered = build_gate2_dossier(&curated).unwrap();
    let committed =
        fs::read_to_string(root.join("dossiers").join("gate2_specificity_filter.md")).unwrap();
    assert_eq!(rendered, committed);
}

#[test]
fn phase4_dossier_matches_committed_markdown_byte_for_byte() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let rendered = build_phase4_dossier(&curated).unwrap();
    let committed =
        fs::read_to_string(root.join("dossiers").join("phase4_qsar_screening.md")).unwrap();
    assert_eq!(rendered, committed);
}

#[test]
fn phase3_and_phase4_checkpoints_verify_cleanly() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    verify_phase3_checkpoint(&root, &curated).unwrap();
    verify_phase4_checkpoint(&root, &curated).unwrap();
}

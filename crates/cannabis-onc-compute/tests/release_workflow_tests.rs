use serde_json::Value;
use std::fs;
use std::path::PathBuf;

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
}

fn read_release_workflow() -> String {
    let path = workspace_root()
        .join(".github")
        .join("workflows")
        .join("release.yml");
    fs::read_to_string(&path).expect("failed to read .github/workflows/release.yml")
}

#[test]
fn release_workflow_triggers_match_dated_tag_convention() {
    let yml = read_release_workflow();
    for pattern in ["\"gate*-*\"", "\"phase*-*\"", "\"launch-kit-*\""] {
        assert!(
            yml.contains(pattern),
            "release.yml missing dated tag pattern {pattern}"
        );
    }
    assert!(yml.contains("workflow_dispatch:"));
    assert!(yml.contains("upload_to_release:"));
    assert!(yml.contains("pull_request:"));
    assert!(!yml.contains("\"v*\""), "dead v* trigger must be removed");
    assert!(
        !yml.contains("refs/tags/v"),
        "hardcoded refs/tags/v prefix must be removed"
    );
}

#[test]
fn release_workflow_attaches_idempotently_without_clobbering_notes() {
    let yml = read_release_workflow();
    assert!(yml.contains("gh release view"));
    assert!(yml.contains("gh release upload"));
    assert!(yml.contains("--clobber"));
    assert!(yml.contains("gh release create"));
    assert!(yml.contains(".draft == true"));
    assert!(
        !yml.contains("--generate-notes"),
        "release.yml must never pass --generate-notes and overwrite curated notes"
    );
    for (idx, line) in yml.lines().enumerate() {
        assert!(
            !line.trim_start().starts_with('#'),
            "release.yml line {} must stay comment-free",
            idx + 1
        );
    }
}

#[test]
fn release_workflow_preserves_five_targets_and_vina_pins() {
    let yml = read_release_workflow();
    let targets = [
        "x86_64-unknown-linux-musl",
        "aarch64-unknown-linux-musl",
        "aarch64-apple-darwin",
        "x86_64-apple-darwin",
        "x86_64-pc-windows-msvc",
    ];
    for target in targets {
        assert!(yml.contains(target), "release.yml missing target {target}");
    }

    let pins_path = workspace_root()
        .join("data")
        .join("config")
        .join("volunteer_shard_pins.json");
    let raw = fs::read_to_string(&pins_path).expect("failed to read volunteer_shard_pins.json");
    let pins: Value = serde_json::from_str(&raw).expect("invalid JSON in volunteer_shard_pins.json");
    let platforms = pins["vina_platforms"]
        .as_object()
        .expect("missing vina_platforms map");
    assert_eq!(platforms.len(), 5);
    for (platform, entry) in platforms {
        let asset_name = entry["asset_name"]
            .as_str()
            .unwrap_or_else(|| panic!("missing asset_name for {platform}"));
        let sha256 = entry["sha256"]
            .as_str()
            .unwrap_or_else(|| panic!("missing sha256 for {platform}"));
        assert!(
            yml.contains(asset_name),
            "release.yml missing Vina asset {asset_name}"
        );
        assert!(
            yml.contains(sha256),
            "release.yml missing Vina sha256 {sha256}"
        );
    }
}

#[test]
fn release_docs_match_dated_tag_convention() {
    let doc_path = workspace_root()
        .join("docs")
        .join("RELEASE_REPRODUCIBILITY.md");
    let doc = fs::read_to_string(&doc_path).expect("failed to read RELEASE_REPRODUCIBILITY.md");
    for required in [
        "gate*-*",
        "phase*-*",
        "launch-kit-*",
        "--clobber",
        "upload_to_release",
    ] {
        assert!(
            doc.contains(required),
            "RELEASE_REPRODUCIBILITY.md missing {required}"
        );
    }
    assert!(
        !doc.contains("(v*)"),
        "RELEASE_REPRODUCIBILITY.md still documents removed (v*) trigger"
    );
}


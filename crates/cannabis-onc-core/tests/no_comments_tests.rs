use cannabis_onc_core::no_comments::{
    check_no_comments, check_rust_first_boundary, is_vendored_third_party,
    iter_first_party_python_files, scan_python_source, scan_rust_source,
};
use std::path::{Path, PathBuf};
use std::process::Command;
use tempfile::TempDir;

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .parent()
        .unwrap()
        .to_path_buf()
}

#[test]
fn vendor_python_is_outside_the_first_party_scan() {
    let root = repo_root();
    let vendor = root.join("kernels").join("vendor");
    assert!(vendor.exists());
    let mut vendor_py = Vec::new();
    fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
        for entry in std::fs::read_dir(dir).unwrap() {
            let p = entry.unwrap().path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().and_then(|s| s.to_str()) == Some("py") {
                out.push(p);
            }
        }
    }
    walk(&vendor, &mut vendor_py);
    assert!(!vendor_py.is_empty());
    let scanned = iter_first_party_python_files(&root).unwrap();
    assert!(vendor_py.iter().all(|p| is_vendored_third_party(&root, p)));
    let canon_vendor = std::fs::canonicalize(&vendor).unwrap();
    assert!(
        !scanned
            .iter()
            .any(|p| std::fs::canonicalize(p).unwrap().starts_with(&canon_vendor))
    );
    assert!(
        scanned
            .iter()
            .any(|p| p.file_name().and_then(|s| s.to_str()) == Some("phase4d_analogue_enumeration.py"))
    );
}

#[test]
fn comment_scanner_flags_python_hash_comments_and_allows_pep723() {
    let violations = scan_python_source("probe.py", "value = 1\n# probe\n");
    assert_eq!(violations.len(), 1);
    assert!(violations[0].contains("Python comment prohibited"));

    let pep723 = "#!/usr/bin/env python3\n# /// script\n# requires-python = \">=3.11\"\n# ///\nx = \"# not a comment\"\n";
    let clean = scan_python_source("clean.py", pep723);
    assert!(clean.is_empty(), "unexpected violations: {clean:?}");
}

#[test]
fn comment_scanner_flags_rust_comments_and_allow_suppressions() {
    let slash_slash = concat!("fn f() {\n    let x = 1; ", "/", "/ inline\n}\n");
    let v1 = scan_rust_source("a.rs", slash_slash);
    assert_eq!(v1.len(), 1);
    assert!(v1[0].contains("inline Rust comment prohibited"));

    let block = concat!("fn f() {\n    ", "/*", " block ", "*/", "\n}\n");
    let v2 = scan_rust_source("b.rs", block);
    assert_eq!(v2.len(), 1);
    assert!(v2[0].contains("block Rust comment prohibited"));

    let allow_attr = concat!("#[", "allow(dead_code)]\nfn f() {}\n");
    let v3 = scan_rust_source("c.rs", allow_attr);
    assert_eq!(v3.len(), 1);
    assert!(v3[0].contains("suppression prohibited"));

    let string_with_slashes = "fn f() -> &'static str {\n    \"https://example.org\"\n}\n";
    assert!(scan_rust_source("d.rs", string_with_slashes).is_empty());
}

#[test]
fn repository_audit_passes_with_vendor_excluded() {
    let root = repo_root();
    let violations = check_no_comments(&root).unwrap();
    assert!(violations.is_empty(), "violations found: {violations:?}");
}

#[test]
fn rust_first_boundary_enforces_kernels_only_python() {
    let root = repo_root();
    let repo_violations = check_rust_first_boundary(&root).unwrap();
    assert!(
        repo_violations.is_empty(),
        "Python files outside kernels/: {repo_violations:?}"
    );

    let tmp = TempDir::new().unwrap();
    let init = Command::new("git")
        .args(["init"])
        .current_dir(tmp.path())
        .output()
        .unwrap();
    assert!(init.status.success());

    std::fs::create_dir_all(tmp.path().join("kernels")).unwrap();
    std::fs::write(tmp.path().join("kernels/ok.py"), "x = 1\n").unwrap();
    let add_ok = Command::new("git")
        .args(["add", "kernels/ok.py"])
        .current_dir(tmp.path())
        .output()
        .unwrap();
    assert!(add_ok.status.success());
    assert!(check_rust_first_boundary(tmp.path()).unwrap().is_empty());

    std::fs::create_dir_all(tmp.path().join("scripts")).unwrap();
    std::fs::write(tmp.path().join("scripts/rogue.py"), "x = 2\n").unwrap();
    let add_rogue = Command::new("git")
        .args(["add", "scripts/rogue.py"])
        .current_dir(tmp.path())
        .output()
        .unwrap();
    assert!(add_rogue.status.success());
    let violations = check_rust_first_boundary(tmp.path()).unwrap();
    assert_eq!(violations, vec!["scripts/rogue.py".to_string()]);
}

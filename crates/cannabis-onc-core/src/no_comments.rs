use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use regex::Regex;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::LazyLock;

static ALLOW_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"#!?\s*\[\s*allow\s*\(").unwrap());

pub fn is_vendored_third_party(repo_root: &Path, path: &Path) -> bool {
    let vendor_root = repo_root.join("kernels").join("vendor");
    let Ok(canon_vendor) = fs::canonicalize(&vendor_root) else {
        return false;
    };
    let Ok(canon_path) = fs::canonicalize(path) else {
        return false;
    };
    canon_path.starts_with(&canon_vendor)
}

fn collect_files_recursive(dir: &Path, ext: &str, out: &mut Vec<PathBuf>) -> Result<()> {
    if !dir.exists() {
        return Ok(());
    }
    let mut entries: Vec<PathBuf> = fs::read_dir(dir)
        .with_context(|| format!("failed to read directory {}", dir.display()))?
        .filter_map(|e| e.ok().map(|entry| entry.path()))
        .collect();
    entries.sort();
    for path in entries {
        if path.is_dir() {
            if let Some(name) = path.file_name().and_then(|s| s.to_str())
                && matches!(name, ".pixi" | ".venv" | "__pycache__" | "target")
            {
                continue;
            }
            collect_files_recursive(&path, ext, out)?;
        } else if path.extension().and_then(|s| s.to_str()) == Some(ext) {
            out.push(path);
        }
    }
    Ok(())
}

pub fn iter_first_party_python_files(repo_root: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    for dir_name in ["kernels", "scripts"] {
        let dir = repo_root.join(dir_name);
        if !dir.exists() {
            continue;
        }
        let mut found = Vec::new();
        collect_files_recursive(&dir, "py", &mut found)?;
        for py_file in found {
            if dir_name == "kernels" && is_vendored_third_party(repo_root, &py_file) {
                continue;
            }
            files.push(py_file);
        }
    }
    Ok(files)
}

fn rel_display(repo_root: &Path, path: &Path) -> String {
    let abs_root = fs::canonicalize(repo_root).unwrap_or_else(|_| repo_root.to_path_buf());
    let abs_path = fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    abs_path
        .strip_prefix(&abs_root)
        .unwrap_or(path)
        .to_string_lossy()
        .replace('\\', "/")
}

pub fn scan_rust_source(rel_path: &str, text: &str) -> Vec<String> {
    let mut violations = Vec::new();
    let bytes = text.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    let mut line = 1usize;
    let mut in_string = false;
    let mut in_char = false;
    let mut raw_hashes: Option<usize> = None;
    let mut code_only = String::with_capacity(n);

    while i < n {
        let ch = bytes[i];
        let nxt = if i + 1 < n { bytes[i + 1] } else { 0 };

        if ch == b'\n' {
            line += 1;
            code_only.push('\n');
            i += 1;
            continue;
        }

        if let Some(hashes) = raw_hashes {
            if ch == b'"' && i + 1 + hashes <= n && bytes[i + 1..i + 1 + hashes].iter().all(|&b| b == b'#') {
                i += 1 + hashes;
                raw_hashes = None;
            } else {
                i += 1;
            }
            continue;
        }

        if in_string {
            if ch == b'\\' {
                if i + 1 < n && bytes[i + 1] == b'\n' {
                    line += 1;
                    code_only.push('\n');
                }
                i += 2.min(n - i);
                continue;
            }
            if ch == b'"' {
                in_string = false;
            }
            i += 1;
            continue;
        }

        if in_char {
            if ch == b'\\' {
                i += 2.min(n - i);
                continue;
            }
            if ch == b'\'' {
                in_char = false;
            }
            i += 1;
            continue;
        }

        if ch == b'r' && (nxt == b'"' || nxt == b'#') {
            let mut j = i + 1;
            while j < n && bytes[j] == b'#' {
                j += 1;
            }
            if j < n && bytes[j] == b'"' {
                raw_hashes = Some(j - (i + 1));
                i = j + 1;
                continue;
            }
        }

        if ch == b'"' {
            in_string = true;
            i += 1;
            continue;
        }

        if ch == b'\'' && i + 2 < n && (bytes[i + 2] == b'\'' || (bytes[i + 1] == b'\\' && i + 3 < n)) {
            in_char = true;
            i += 1;
            continue;
        }

        if ch == b'/' && nxt == b'/' {
            violations.push(format!("{rel_path}:{line}: inline Rust comment prohibited"));
            while i < n && bytes[i] != b'\n' {
                i += 1;
            }
            continue;
        }

        if ch == b'/' && nxt == b'*' {
            violations.push(format!("{rel_path}:{line}: block Rust comment prohibited"));
            i += 2;
            while i + 1 < n && !(bytes[i] == b'*' && bytes[i + 1] == b'/') {
                if bytes[i] == b'\n' {
                    line += 1;
                    code_only.push('\n');
                }
                i += 1;
            }
            i = (i + 2).min(n);
            continue;
        }

        if ch.is_ascii() {
            code_only.push(ch as char);
        }
        i += 1;
    }

    for (idx, raw_line) in code_only.lines().enumerate() {
        if ALLOW_RE.is_match(raw_line) {
            violations.push(format!(
                "{rel_path}:{}: #[allow(...)] suppression prohibited",
                idx + 1
            ));
        }
    }

    violations
}

pub fn scan_rust_file(repo_root: &Path, path: &Path) -> Result<Vec<String>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read Rust file {}", path.display()))?;
    Ok(scan_rust_source(&rel_display(repo_root, path), &text))
}

pub fn scan_python_source(rel_path: &str, text: &str) -> Vec<String> {
    let mut violations = Vec::new();
    let bytes = text.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    let mut line = 1usize;
    let mut in_pep723_block = false;
    let mut active_quote: Option<(u8, usize, bool)> = None;

    while i < n {
        let ch = bytes[i];
        if let Some((qchar, qlen, is_raw)) = active_quote {
            if ch == b'\n' {
                line += 1;
                if qlen == 1 {
                    active_quote = None;
                }
                i += 1;
                continue;
            }
            if !is_raw && ch == b'\\' {
                if i + 1 < n && bytes[i + 1] == b'\n' {
                    line += 1;
                }
                i += 2.min(n - i);
                continue;
            }
            if ch == qchar {
                if qlen == 3 {
                    if i + 2 < n && bytes[i + 1] == qchar && bytes[i + 2] == qchar {
                        active_quote = None;
                        i += 3;
                        continue;
                    }
                } else {
                    active_quote = None;
                    i += 1;
                    continue;
                }
            }
            i += 1;
            continue;
        }

        if ch == b'\n' {
            line += 1;
            i += 1;
            continue;
        }

        if ch.is_ascii_alphabetic() {
            let mut j = i;
            let mut is_raw = false;
            let mut valid_prefix = true;
            while j < n && bytes[j].is_ascii_alphabetic() && j - i < 2 {
                let lower = bytes[j].to_ascii_lowercase();
                if !matches!(lower, b'r' | b'f' | b'b' | b'u') {
                    valid_prefix = false;
                    break;
                }
                if lower == b'r' {
                    is_raw = true;
                }
                j += 1;
            }
            if valid_prefix && j < n && (bytes[j] == b'\'' || bytes[j] == b'"') {
                let qchar = bytes[j];
                let qlen = if j + 2 < n && bytes[j + 1] == qchar && bytes[j + 2] == qchar {
                    3
                } else {
                    1
                };
                active_quote = Some((qchar, qlen, is_raw));
                i = j + qlen;
                continue;
            }
        }

        if ch == b'\'' || ch == b'"' {
            let qlen = if i + 2 < n && bytes[i + 1] == ch && bytes[i + 2] == ch {
                3
            } else {
                1
            };
            active_quote = Some((ch, qlen, false));
            i += qlen;
            continue;
        }

        if ch == b'#' {
            let start = i;
            while i < n && bytes[i] != b'\n' {
                i += 1;
            }
            let raw_comment = String::from_utf8_lossy(&bytes[start..i]);
            let content = raw_comment.trim();
            if line == 1 && content.starts_with("#!") {
                continue;
            }
            if content == "# /// script" {
                in_pep723_block = true;
                continue;
            }
            if in_pep723_block {
                if content == "# ///" {
                    in_pep723_block = false;
                }
                continue;
            }
            violations.push(format!(
                "{rel_path}:{line}: Python comment prohibited ({content})"
            ));
            continue;
        }

        i += 1;
    }

    violations
}

pub fn scan_python_file(repo_root: &Path, path: &Path) -> Result<Vec<String>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("failed to read Python file {}", path.display()))?;
    Ok(scan_python_source(&rel_display(repo_root, path), &text))
}

pub fn check_no_comments(repo_root: &Path) -> Result<Vec<String>> {
    let crates_dir = repo_root.join("crates");
    let mut rs_files = Vec::new();
    collect_files_recursive(&crates_dir, "rs", &mut rs_files)?;
    let py_files = iter_first_party_python_files(repo_root)?;

    let (rs_res, py_res) = rayon::join(
        || -> Result<Vec<Vec<String>>> {
            rs_files
                .par_iter()
                .map(|f| scan_rust_file(repo_root, f))
                .collect()
        },
        || -> Result<Vec<Vec<String>>> {
            py_files
                .par_iter()
                .map(|f| scan_python_file(repo_root, f))
                .collect()
        },
    );
    let mut violations: Vec<String> = rs_res?.into_iter().chain(py_res?).flatten().collect();
    violations.sort();
    Ok(violations)
}

pub fn check_rust_first_boundary(repo_root: &Path) -> Result<Vec<String>> {
    let out = Command::new("git")
        .args(["ls-files", "*.py"])
        .current_dir(repo_root)
        .output()
        .context("failed to execute git ls-files *.py")?;
    if !out.status.success() {
        bail!(
            "git ls-files *.py failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
    let stdout = String::from_utf8_lossy(&out.stdout);
    let mut violations = Vec::new();
    for line in stdout.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if !trimmed.starts_with("kernels/") {
            violations.push(trimmed.to_string());
        }
    }
    Ok(violations)
}

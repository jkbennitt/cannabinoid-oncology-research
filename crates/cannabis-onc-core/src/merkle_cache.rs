use crate::provenance::utc_now_iso;
use anyhow::{Context, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::Read as _;
use std::path::{Path, PathBuf};

const MERKLE_DOMAIN_TAG: &[u8] = b"cannabis-onc-merkle-v1\0";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StageInputRef {
    pub role: String,
    pub path: String,
    pub blake3: String,
    pub byte_len: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StageOutputRef {
    pub path: String,
    pub blake3: String,
    pub byte_len: u64,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MerkleCacheEntry {
    pub schema_version: String,
    pub stage_name: String,
    pub stage_key_blake3: String,
    pub created_utc: String,
    pub inputs: Vec<StageInputRef>,
    pub params: BTreeMap<String, String>,
    pub outputs: Vec<StageOutputRef>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CacheLookup {
    Hit(MerkleCacheEntry),
    Miss { reason: String },
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MerkleDagStatus {
    pub stage_name: String,
    pub stage_key_blake3: String,
    pub valid: bool,
    pub reason: Option<String>,
}

pub fn blake3_file(path: &Path) -> Result<(String, u64)> {
    let mut file = File::open(path)
        .with_context(|| format!("opening file for blake3 {}", path.display()))?;
    let mut hasher = blake3::Hasher::new();
    let mut buf = [0u8; 65536];
    let mut total_bytes = 0u64;
    loop {
        let n = file
            .read(&mut buf)
            .with_context(|| format!("reading file for blake3 {}", path.display()))?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
        total_bytes += n as u64;
    }
    Ok((hasher.finalize().to_hex().to_string(), total_bytes))
}

fn resolve_rel_path(repo_root: &Path, path_str: &str) -> PathBuf {
    let p = Path::new(path_str);
    if p.is_absolute() {
        p.to_path_buf()
    } else {
        repo_root.join(p)
    }
}

fn feed_len_prefixed(hasher: &mut blake3::Hasher, s: &str) {
    hasher.update(&(s.len() as u64).to_le_bytes());
    hasher.update(s.as_bytes());
}

fn hash_stage_key_from_refs(
    stage_name: &str,
    inputs: &[StageInputRef],
    params: &BTreeMap<String, String>,
) -> String {
    let mut hasher = blake3::Hasher::new();
    hasher.update(MERKLE_DOMAIN_TAG);
    feed_len_prefixed(&mut hasher, stage_name);
    hasher.update(&(inputs.len() as u64).to_le_bytes());
    for inp in inputs {
        feed_len_prefixed(&mut hasher, &inp.role);
        feed_len_prefixed(&mut hasher, &inp.path);
        feed_len_prefixed(&mut hasher, &inp.blake3);
        hasher.update(&inp.byte_len.to_le_bytes());
    }
    hasher.update(&(params.len() as u64).to_le_bytes());
    for (k, v) in params {
        feed_len_prefixed(&mut hasher, k);
        feed_len_prefixed(&mut hasher, v);
    }
    hasher.finalize().to_hex().to_string()
}

pub fn compute_stage_key(
    stage_name: &str,
    repo_root: &Path,
    input_specs: &[(String, String)],
    params: &BTreeMap<String, String>,
) -> Result<(String, Vec<StageInputRef>)> {
    let mut refs: Vec<StageInputRef> = input_specs
        .par_iter()
        .map(|(role, rel_path)| -> Result<StageInputRef> {
            let abs = resolve_rel_path(repo_root, rel_path);
            let (digest, byte_len) = blake3_file(&abs)
                .with_context(|| format!("hashing Merkle input '{role}' at {}", abs.display()))?;
            Ok(StageInputRef {
                role: role.clone(),
                path: rel_path.clone(),
                blake3: digest,
                byte_len,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    refs.sort_by(|a, b| a.role.cmp(&b.role).then_with(|| a.path.cmp(&b.path)));
    let key = hash_stage_key_from_refs(stage_name, &refs, params);
    Ok((key, refs))
}

#[derive(Debug, Clone)]
pub struct MerkleCacheStore {
    cache_dir: PathBuf,
}

impl MerkleCacheStore {
    pub fn new(cache_dir: PathBuf) -> Self {
        Self { cache_dir }
    }

    pub fn cache_dir(&self) -> &Path {
        &self.cache_dir
    }

    pub fn entry_path(&self, stage_key: &str) -> PathBuf {
        self.cache_dir.join(format!("{stage_key}.json"))
    }

    pub fn lookup(&self, stage_key: &str, repo_root: &Path) -> Result<CacheLookup> {
        let path = self.entry_path(stage_key);
        if !path.exists() {
            return Ok(CacheLookup::Miss {
                reason: format!("cache entry {} not found", path.display()),
            });
        }
        let raw = fs::read_to_string(&path)
            .with_context(|| format!("reading Merkle cache entry {}", path.display()))?;
        let entry: MerkleCacheEntry = match serde_json::from_str(&raw) {
            Ok(e) => e,
            Err(err) => {
                return Ok(CacheLookup::Miss {
                    reason: format!("corrupt cache entry JSON: {err}"),
                });
            }
        };
        if entry.stage_key_blake3 != stage_key {
            return Ok(CacheLookup::Miss {
                reason: "stored stage_key_blake3 does not match requested key".to_string(),
            });
        }

        let checks: Vec<Option<String>> = entry
            .outputs
            .par_iter()
            .map(|out_ref| {
                let abs = resolve_rel_path(repo_root, &out_ref.path);
                if !abs.exists() {
                    return Some(format!("missing output {}", out_ref.path));
                }
                match blake3_file(&abs) {
                    Ok((digest, bytes)) => {
                        if bytes != out_ref.byte_len || digest != out_ref.blake3 {
                            Some(format!("output hash mismatch for {}", out_ref.path))
                        } else {
                            None
                        }
                    }
                    Err(e) => Some(format!("failed reading {}: {e}", out_ref.path)),
                }
            })
            .collect();

        if let Some(reason) = checks.into_iter().flatten().next() {
            return Ok(CacheLookup::Miss { reason });
        }

        Ok(CacheLookup::Hit(entry))
    }

    pub fn record(&self, entry: &MerkleCacheEntry) -> Result<PathBuf> {
        fs::create_dir_all(&self.cache_dir)?;
        let target = self.entry_path(&entry.stage_key_blake3);
        let tmp = self
            .cache_dir
            .join(format!("{}.json.tmp", entry.stage_key_blake3));
        let rendered = format!("{}\n", serde_json::to_string_pretty(entry)?);
        fs::write(&tmp, rendered)?;
        fs::rename(&tmp, &target)?;
        Ok(target)
    }

    pub fn build_and_record(
        &self,
        stage_name: &str,
        repo_root: &Path,
        input_specs: &[(String, String)],
        params: BTreeMap<String, String>,
        output_paths: &[String],
    ) -> Result<MerkleCacheEntry> {
        let (stage_key_blake3, inputs) =
            compute_stage_key(stage_name, repo_root, input_specs, &params)?;
        let mut outputs: Vec<StageOutputRef> = output_paths
            .par_iter()
            .map(|rel_path| -> Result<StageOutputRef> {
                let abs = resolve_rel_path(repo_root, rel_path);
                let (digest, byte_len) = blake3_file(&abs)
                    .with_context(|| format!("hashing Merkle output {}", abs.display()))?;
                Ok(StageOutputRef {
                    path: rel_path.clone(),
                    blake3: digest,
                    byte_len,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        outputs.sort_by(|a, b| a.path.cmp(&b.path));
        let entry = MerkleCacheEntry {
            schema_version: "1.0".to_string(),
            stage_name: stage_name.to_string(),
            stage_key_blake3,
            created_utc: utc_now_iso(),
            inputs,
            params,
            outputs,
        };
        self.record(&entry)?;
        Ok(entry)
    }

    pub fn verify_dag(&self, repo_root: &Path) -> Result<Vec<MerkleDagStatus>> {
        if !self.cache_dir.exists() {
            return Ok(Vec::new());
        }
        let mut paths: Vec<PathBuf> = fs::read_dir(&self.cache_dir)?
            .filter_map(|e| e.ok().map(|d| d.path()))
            .filter(|p| p.extension().and_then(|s| s.to_str()) == Some("json"))
            .collect();
        paths.sort();

        paths
            .par_iter()
            .map(|path| -> Result<MerkleDagStatus> {
                let raw = fs::read_to_string(path)?;
                let entry: MerkleCacheEntry = serde_json::from_str(&raw)?;
                let mut sorted_inputs = entry.inputs.clone();
                sorted_inputs.sort_by(|a, b| a.role.cmp(&b.role).then_with(|| a.path.cmp(&b.path)));
                let expected_key =
                    hash_stage_key_from_refs(&entry.stage_name, &sorted_inputs, &entry.params);
                if expected_key != entry.stage_key_blake3 {
                    return Ok(MerkleDagStatus {
                        stage_name: entry.stage_name,
                        stage_key_blake3: entry.stage_key_blake3,
                        valid: false,
                        reason: Some("stage_key_blake3 recomputation mismatch".to_string()),
                    });
                }
                for inp in &entry.inputs {
                    let abs = resolve_rel_path(repo_root, &inp.path);
                    match blake3_file(&abs) {
                        Ok((d, b)) if d == inp.blake3 && b == inp.byte_len => {}
                        Ok(_) => {
                            return Ok(MerkleDagStatus {
                                stage_name: entry.stage_name,
                                stage_key_blake3: entry.stage_key_blake3,
                                valid: false,
                                reason: Some(format!("input modified: {}", inp.path)),
                            });
                        }
                        Err(_) => {
                            return Ok(MerkleDagStatus {
                                stage_name: entry.stage_name,
                                stage_key_blake3: entry.stage_key_blake3,
                                valid: false,
                                reason: Some(format!("input missing: {}", inp.path)),
                            });
                        }
                    }
                }
                for out_ref in &entry.outputs {
                    let abs = resolve_rel_path(repo_root, &out_ref.path);
                    match blake3_file(&abs) {
                        Ok((d, b)) if d == out_ref.blake3 && b == out_ref.byte_len => {}
                        Ok(_) => {
                            return Ok(MerkleDagStatus {
                                stage_name: entry.stage_name,
                                stage_key_blake3: entry.stage_key_blake3,
                                valid: false,
                                reason: Some(format!("output modified: {}", out_ref.path)),
                            });
                        }
                        Err(_) => {
                            return Ok(MerkleDagStatus {
                                stage_name: entry.stage_name,
                                stage_key_blake3: entry.stage_key_blake3,
                                valid: false,
                                reason: Some(format!("output missing: {}", out_ref.path)),
                            });
                        }
                    }
                }
                Ok(MerkleDagStatus {
                    stage_name: entry.stage_name,
                    stage_key_blake3: entry.stage_key_blake3,
                    valid: true,
                    reason: None,
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merkle_cache_hits_when_unchanged_and_misses_on_mutation() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let in_file = root.join("input.json");
        let out_file = root.join("output.json");
        fs::write(&in_file, b"{\"n\": 10}\n").unwrap();
        fs::write(&out_file, b"{\"score\": 0.91}\n").unwrap();

        let store = MerkleCacheStore::new(root.join("cache"));
        let inputs = vec![("dataset".to_string(), "input.json".to_string())];
        let mut params = BTreeMap::new();
        params.insert("seed".to_string(), "42".to_string());

        let entry = store
            .build_and_record(
                "4e_screen",
                root,
                &inputs,
                params.clone(),
                &["output.json".to_string()],
            )
            .unwrap();

        let (key_again, _) = compute_stage_key("4e_screen", root, &inputs, &params).unwrap();
        assert_eq!(key_again, entry.stage_key_blake3);
        assert!(matches!(
            store.lookup(&key_again, root).unwrap(),
            CacheLookup::Hit(_)
        ));

        let mut changed_params = params.clone();
        changed_params.insert("seed".to_string(), "99".to_string());
        let (param_key, _) =
            compute_stage_key("4e_screen", root, &inputs, &changed_params).unwrap();
        assert_ne!(param_key, entry.stage_key_blake3);
        assert!(matches!(
            store.lookup(&param_key, root).unwrap(),
            CacheLookup::Miss { .. }
        ));

        fs::write(&out_file, b"{\"score\": 0.50}\n").unwrap();
        assert!(matches!(
            store.lookup(&key_again, root).unwrap(),
            CacheLookup::Miss { .. }
        ));

        let dag = store.verify_dag(root).unwrap();
        assert_eq!(dag.len(), 1);
        assert!(!dag[0].valid);

        fs::write(&out_file, b"{\"score\": 0.91}\n").unwrap();
        fs::write(&in_file, b"{\"n\": 11}\n").unwrap();
        let (in_changed_key, _) = compute_stage_key("4e_screen", root, &inputs, &params).unwrap();
        assert_ne!(in_changed_key, entry.stage_key_blake3);
        let dag_after_in = store.verify_dag(root).unwrap();
        assert!(!dag_after_in[0].valid);
    }
}

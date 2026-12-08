use anyhow::{Context, Result, bail};
use cannabis_onc_core::provenance::stamp_row_provenance;
use reqwest::{Client, Url};
use serde::de::DeserializeOwned;
use serde_json::Value;
use std::collections::BTreeMap;
use std::fs;
use std::future::Future;
use std::path::Path;
use std::process::Command;
use std::sync::Arc;
use std::time::Duration;
use tokio::sync::Semaphore;
use tokio::task::JoinSet;
use tokio::time::sleep;

pub async fn run_bounded_concurrent<I, Fut, R>(
    items: Vec<I>,
    concurrency: usize,
    mut f: impl FnMut(I) -> Fut,
) -> Result<Vec<R>>
where
    I: Send + 'static,
    Fut: Future<Output = Result<R>> + Send + 'static,
    R: Send + 'static,
{
    let sem = Arc::new(Semaphore::new(concurrency.max(1)));
    let mut set: JoinSet<Result<(usize, R)>> = JoinSet::new();
    for (idx, item) in items.into_iter().enumerate() {
        let permit = sem.clone().acquire_owned().await?;
        let fut = f(item);
        set.spawn(async move {
            let _permit = permit;
            let res = fut.await?;
            Ok((idx, res))
        });
    }
    let mut ordered = Vec::new();
    while let Some(joined) = set.join_next().await {
        ordered.push(joined.context("concurrent task panicked")??);
    }
    ordered.sort_by_key(|(idx, _)| *idx);
    Ok(ordered.into_iter().map(|(_, r)| r).collect())
}

pub struct IngestHttp {
    client: Client,
    pacing_ms: u64,
}

impl IngestHttp {
    pub fn new(pacing_ms: u64) -> Result<Self> {
        let client = Client::builder()
            .timeout(Duration::from_secs(45))
            .user_agent("cannabinoid-oncology-research/0.1.0 (Apache-2.0)")
            .build()
            .context("failed to build reqwest HTTP client")?;
        Ok(Self { client, pacing_ms })
    }

    pub async fn get_text(&self, url: &str) -> Result<String> {
        let backoffs_ms = [500u64, 1500, 3000];
        let mut last_err = anyhow::anyhow!("HTTP GET failed for {url}");
        for attempt in 0..=backoffs_ms.len() {
            match self
                .client
                .get(url)
                .header("Accept-Encoding", "identity")
                .send()
                .await
            {
                Ok(resp) => {
                    let status = resp.status();
                    if status.is_success() {
                        let body = resp
                            .text()
                            .await
                            .with_context(|| format!("failed to read HTTP body from {url}"))?;
                        if body.trim().is_empty() {
                            last_err = anyhow::anyhow!("empty HTTP body returned from {url}");
                        } else {
                            if self.pacing_ms > 0 {
                                sleep(Duration::from_millis(self.pacing_ms)).await;
                            }
                            return Ok(body);
                        }
                    } else if status.as_u16() == 429 || status.is_server_error() {
                        last_err = anyhow::anyhow!(
                            "HTTP GET {} returned {} for {url}",
                            status,
                            status.as_u16()
                        );
                    } else {
                        bail!("HTTP GET {} returned {} for {url}", status, status.as_u16());
                    }
                }
                Err(err) => {
                    last_err = anyhow::Error::new(err).context(format!("HTTP GET failed for {url}"));
                }
            }
            if let Some(&delay_ms) = backoffs_ms.get(attempt) {
                sleep(Duration::from_millis(delay_ms)).await;
            }
        }
        Err(last_err)
    }

    pub async fn get_json_cached(&self, cache_path: &Path, url: &str) -> Result<Value> {
        if cache_path.exists() {
            let txt = fs::read_to_string(cache_path)
                .with_context(|| format!("failed to read cache {}", cache_path.display()))?;
            return serde_json::from_str(&txt)
                .with_context(|| format!("failed to parse cached JSON {}", cache_path.display()));
        }
        let text = self.get_text(url).await?;
        let parsed: Value = serde_json::from_str(&text)
            .with_context(|| format!("failed to decode JSON from {url}"))?;
        if let Some(parent) = cache_path.parent() {
            fs::create_dir_all(parent)?;
        }
        fs::write(cache_path, &text)
            .with_context(|| format!("failed to write cache {}", cache_path.display()))?;
        Ok(parsed)
    }

    pub async fn get_json_cached_allow_404(
        &self,
        cache_path: &Path,
        url: &str,
    ) -> Result<Option<Value>> {
        if cache_path.exists() {
            let txt = fs::read_to_string(cache_path)
                .with_context(|| format!("failed to read cache {}", cache_path.display()))?;
            let val: Value = serde_json::from_str(&txt)
                .with_context(|| format!("failed to parse cache {}", cache_path.display()))?;
            return Ok(Some(val));
        }
        let backoffs_ms = [500u64, 1500, 3000];
        let mut last_err = anyhow::anyhow!("HTTP GET failed for {url}");
        let mut fetched_text: Option<String> = None;
        for attempt in 0..=backoffs_ms.len() {
            match self
                .client
                .get(url)
                .header("Accept-Encoding", "identity")
                .send()
                .await
            {
                Ok(resp) => {
                    let status = resp.status();
                    if status.as_u16() == 404 {
                        return Ok(None);
                    }
                    if status.is_success() {
                        let body = resp.text().await?;
                        if body.trim().is_empty() {
                            last_err = anyhow::anyhow!("empty HTTP body returned from {url}");
                        } else {
                            if self.pacing_ms > 0 {
                                sleep(Duration::from_millis(self.pacing_ms)).await;
                            }
                            fetched_text = Some(body);
                            break;
                        }
                    } else if status.as_u16() == 429 || status.is_server_error() {
                        last_err = anyhow::anyhow!(
                            "HTTP GET {} returned {} for {url}",
                            status,
                            status.as_u16()
                        );
                    } else {
                        bail!("HTTP GET {} returned {} for {url}", status, status.as_u16());
                    }
                }
                Err(err) => {
                    last_err = anyhow::Error::new(err).context(format!("HTTP GET failed for {url}"));
                }
            }
            if let Some(&delay_ms) = backoffs_ms.get(attempt) {
                sleep(Duration::from_millis(delay_ms)).await;
            }
        }
        let Some(text) = fetched_text else {
            return Err(last_err);
        };
        let parsed: Value = serde_json::from_str(&text)
            .with_context(|| format!("failed to decode JSON from {url}"))?;
        if let Some(parent) = cache_path.parent() {
            fs::create_dir_all(parent)?;
        }
        fs::write(cache_path, &text)?;
        Ok(Some(parsed))
    }

    pub async fn get_text_cached(&self, cache_path: &Path, url: &str) -> Result<String> {
        if cache_path.exists() {
            return fs::read_to_string(cache_path)
                .with_context(|| format!("failed to read cache {}", cache_path.display()));
        }
        let text = self.get_text(url).await?;
        if let Some(parent) = cache_path.parent() {
            fs::create_dir_all(parent)?;
        }
        fs::write(cache_path, &text)
            .with_context(|| format!("failed to write cache {}", cache_path.display()))?;
        Ok(text)
    }

    pub async fn post_json_cached(
        &self,
        cache_path: &Path,
        url: &str,
        body: &Value,
    ) -> Result<Value> {
        if cache_path.exists() {
            let txt = fs::read_to_string(cache_path)
                .with_context(|| format!("failed to read cache {}", cache_path.display()))?;
            return serde_json::from_str(&txt)
                .with_context(|| format!("failed to parse cache {}", cache_path.display()));
        }
        let resp = self
            .client
            .post(url)
            .json(body)
            .send()
            .await
            .with_context(|| format!("HTTP POST JSON failed for {url}"))?;
        if !resp.status().is_success() {
            bail!("HTTP POST {} for {url}", resp.status());
        }
        let text = resp.text().await?;
        if self.pacing_ms > 0 {
            sleep(Duration::from_millis(self.pacing_ms)).await;
        }
        let parsed: Value = serde_json::from_str(&text)
            .with_context(|| format!("failed to parse JSON response from {url}"))?;
        if let Some(parent) = cache_path.parent() {
            fs::create_dir_all(parent)?;
        }
        fs::write(cache_path, &text)?;
        Ok(parsed)
    }

    pub async fn post_text_cached(
        &self,
        cache_path: &Path,
        url: &str,
        body: &str,
        content_type: &str,
    ) -> Result<String> {
        if cache_path.exists() {
            return fs::read_to_string(cache_path)
                .with_context(|| format!("failed to read cache {}", cache_path.display()));
        }
        let resp = self
            .client
            .post(url)
            .header("Content-Type", content_type)
            .body(body.to_string())
            .send()
            .await
            .with_context(|| format!("HTTP POST text failed for {url}"))?;
        if !resp.status().is_success() {
            bail!("HTTP POST {} for {url}", resp.status());
        }
        let text = resp.text().await?;
        if self.pacing_ms > 0 {
            sleep(Duration::from_millis(self.pacing_ms)).await;
        }
        if let Some(parent) = cache_path.parent() {
            fs::create_dir_all(parent)?;
        }
        fs::write(cache_path, &text)?;
        Ok(text)
    }
}

pub fn build_url(base: &str, params: &[(&str, &str)]) -> Result<String> {
    let mut url = Url::parse_with_params(base, params)
        .with_context(|| format!("failed to build URL from {base}"))?;
    if url.query() == Some("") {
        url.set_query(None);
    }
    Ok(url.to_string())
}

pub fn load_config_json<T: DeserializeOwned>(repo_root: &Path, filename: &str) -> Result<T> {
    let path = repo_root.join("data").join("config").join(filename);
    let txt = fs::read_to_string(&path)
        .with_context(|| format!("failed to read config {}", path.display()))?;
    serde_json::from_str(&txt)
        .with_context(|| format!("failed to parse config {}", path.display()))
}

pub fn write_pretty_json(path: &Path, value: &Value) -> Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)?;
    }
    let text = format!("{}\n", serde_json::to_string_pretty(value)?);
    fs::write(path, text).with_context(|| format!("failed to write {}", path.display()))
}

pub fn stamp_value(
    mut val: Value,
    source_id: &str,
    evidence_tier: Option<&str>,
    endpoint_class: Option<&str>,
    license_lane: &str,
) -> Result<Value> {
    let map = val
        .as_object_mut()
        .context("expected JSON object when stamping provenance")?;
    stamp_row_provenance(map, source_id, evidence_tier, endpoint_class, license_lane);
    Ok(val)
}

pub fn run_uv_command(cwd: &Path, script: &Path, args: &[&str]) -> Result<String> {
    let mut cmd_args = vec!["run".to_string(), script.to_string_lossy().to_string()];
    cmd_args.extend(args.iter().map(|s| (*s).to_string()));
    let output = Command::new("uv")
        .args(&cmd_args)
        .current_dir(cwd)
        .output()
        .with_context(|| format!("failed to launch uv run {}", script.display()))?;
    if !output.status.success() {
        bail!(
            "uv run {} failed ({}): {}\n{}",
            script.display(),
            output.status,
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&output.stdout)
        );
    }
    Ok(String::from_utf8_lossy(&output.stdout).to_string())
}

pub fn parse_tsv_records(tsv: &str) -> Vec<BTreeMap<String, String>> {
    let mut lines = tsv.lines().filter(|l| !l.trim().is_empty());
    let Some(header_line) = lines.next() else {
        return Vec::new();
    };
    let headers: Vec<String> = header_line
        .trim_end_matches('\r')
        .split('\t')
        .map(str::to_string)
        .collect();
    let mut rows = Vec::new();
    for line in lines {
        let cols: Vec<&str> = line.trim_end_matches('\r').split('\t').collect();
        let mut row = BTreeMap::new();
        for (idx, h) in headers.iter().enumerate() {
            row.insert(h.clone(), cols.get(idx).copied().unwrap_or("").to_string());
        }
        rows.push(row);
    }
    rows
}

pub fn decode_xml_entities(input: &str) -> String {
    input
        .replace("&amp;", "&")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&#39;", "'")
}

pub fn strip_xml_tags(input: &str) -> String {
    let mut out = String::with_capacity(input.len());
    let mut inside = false;
    for ch in input.chars() {
        match ch {
            '<' => inside = true,
            '>' => inside = false,
            _ if !inside => out.push(ch),
            _ => {}
        }
    }
    decode_xml_entities(out.trim())
}

pub fn extract_xml_blocks(xml: &str, tag: &str) -> Vec<String> {
    let open_prefix = format!("<{tag}");
    let close_tag = format!("</{tag}>");
    let mut blocks = Vec::new();
    let mut cursor = 0usize;
    while let Some(rel_start) = xml[cursor..].find(&open_prefix) {
        let abs_start = cursor + rel_start;
        let after_prefix = abs_start + open_prefix.len();
        let next_char = xml[after_prefix..].chars().next();
        if !matches!(next_char, Some('>') | Some(' ') | Some('\t') | Some('\n')) {
            cursor = after_prefix;
            continue;
        }
        let Some(rel_open_end) = xml[abs_start..].find('>') else {
            break;
        };
        let content_start = abs_start + rel_open_end + 1;
        let Some(rel_end) = xml[content_start..].find(&close_tag) else {
            break;
        };
        let content_end = content_start + rel_end;
        blocks.push(xml[content_start..content_end].to_string());
        cursor = content_end + close_tag.len();
    }
    blocks
}

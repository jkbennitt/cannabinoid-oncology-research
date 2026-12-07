use anyhow::{Context, Result};
use chrono::Utc;
use serde_json::{Map, Value};
use sha2::{Digest, Sha256};
use std::collections::HashSet;
use std::fmt;
use std::fs::File;
use std::io::Read as _;
use std::path::{Path, PathBuf};

pub const LICENSE_LANE_PERMISSIVE: &str = "permissive_core";
pub const LICENSE_LANE_SHARE_ALIKE_CC_BY_SA: &str = "share_alike_cc_by_sa_3_0";

pub const CORE_PANEL_WITH_CATEGORIES: &[(&str, &str, &str)] = &[
    ("CNR1", "receptor_channel", "Cannabinoid receptor 1 (CB1)"),
    ("CNR2", "receptor_channel", "Cannabinoid receptor 2 (CB2)"),
    ("GPR55", "receptor_channel", "G protein-coupled receptor 55"),
    ("GPR18", "receptor_channel", "G protein-coupled receptor 18"),
    ("GPR119", "receptor_channel", "G protein-coupled receptor 119"),
    ("TRPV1", "receptor_channel", "Transient receptor potential vanilloid 1"),
    ("TRPV2", "receptor_channel", "Transient receptor potential vanilloid 2"),
    ("TRPA1", "receptor_channel", "Transient receptor potential ankyrin 1"),
    ("TRPM8", "receptor_channel", "Transient receptor potential melastatin 8"),
    ("PPARG", "receptor_channel", "Peroxisome proliferator-activated receptor gamma"),
    ("FAAH", "endocannabinoid_enzyme", "Fatty acid amide hydrolase"),
    ("MGLL", "endocannabinoid_enzyme", "Monoglyceride lipase"),
    ("ABCB1", "efflux_transporter", "P-glycoprotein multidrug efflux transporter"),
    ("ABCG2", "efflux_transporter", "Breast cancer resistance protein (BCRP)"),
    ("CYP2C9", "cyp450_enzyme", "Cytochrome P450 2C9"),
    ("CYP2C19", "cyp450_enzyme", "Cytochrome P450 2C19"),
    ("CYP3A4", "cyp450_enzyme", "Cytochrome P450 3A4"),
];

pub fn therapeutic_symbols() -> HashSet<&'static str> {
    CORE_PANEL_WITH_CATEGORIES
        .iter()
        .filter(|(_, cat, _)| matches!(*cat, "receptor_channel" | "endocannabinoid_enzyme"))
        .map(|(sym, _, _)| *sym)
        .collect()
}

pub fn utc_now_iso() -> String {
    Utc::now().format("%Y-%m-%dT%H:%M:%SZ").to_string()
}

pub fn sha256_bytes(bytes: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    hex::encode(hasher.finalize())
}

pub fn sha256_file(path: &Path) -> Result<String> {
    let mut file = File::open(path)
        .with_context(|| format!("failed to open file for sha256: {}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 65536];
    loop {
        let n = file
            .read(&mut buf)
            .with_context(|| format!("failed to read file for sha256: {}", path.display()))?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(hex::encode(hasher.finalize()))
}

pub fn is_close(a: f64, b: f64, rel_tol: f64, abs_tol: f64) -> bool {
    if a == b {
        return true;
    }
    if a.is_nan() || b.is_nan() {
        return false;
    }
    if a.is_infinite() || b.is_infinite() {
        return false;
    }
    let diff = (a - b).abs();
    diff <= (rel_tol * a.abs().max(b.abs())).max(abs_tol)
}

fn mul_u64_big(limbs: &mut Vec<u64>, rhs: u64) {
    let mut carry: u128 = 0;
    for limb in limbs.iter_mut() {
        let prod = (*limb as u128) * (rhs as u128) + carry;
        *limb = prod as u64;
        carry = prod >> 64;
    }
    if carry > 0 {
        limbs.push(carry as u64);
    }
}

fn shr_big_and_round_ties_even(limbs: &[u64], shift: u32) -> u128 {
    let word_shift = (shift / 64) as usize;
    let bit_shift = shift % 64;
    let mut q: u128 = 0;
    for (idx, &limb) in limbs.iter().enumerate().skip(word_shift) {
        let shifted = if bit_shift == 0 {
            limb as u128
        } else {
            let lo = (limb >> bit_shift) as u128;
            let hi = if idx + 1 < limbs.len() {
                ((limbs[idx + 1] & ((1u64 << bit_shift) - 1)) as u128) << (64 - bit_shift)
            } else {
                0
            };
            lo | hi
        };
        let out_pos = idx - word_shift;
        if out_pos < 2 {
            q |= shifted << (out_pos * 64);
        }
    }
    let half_bit = shift - 1;
    let half_word = (half_bit / 64) as usize;
    let half_mask = 1u64 << (half_bit % 64);
    let half_is_set = half_word < limbs.len() && (limbs[half_word] & half_mask) != 0;
    let mut any_lower_set = false;
    if half_is_set {
        for (idx, &limb) in limbs.iter().enumerate() {
            if idx < half_word && limb != 0 {
                any_lower_set = true;
                break;
            }
            if idx == half_word && (limb & (half_mask - 1)) != 0 {
                any_lower_set = true;
                break;
            }
        }
    }
    if half_is_set && (any_lower_set || (q & 1) == 1) {
        q += 1;
    }
    q
}

pub fn py_round(val: f64, ndigits: i32) -> f64 {
    if !val.is_finite() || val == 0.0 {
        return val;
    }
    if ndigits == 0 {
        let res = val.round_ties_even();
        return if res == 0.0 { 0.0 } else { res };
    }
    let neg = val.is_sign_negative();
    let bits = val.abs().to_bits();
    let raw_exp = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (mantissa, exp2) = if raw_exp == 0 {
        (frac, 1 - 1023 - 52)
    } else {
        ((1u64 << 52) | frac, raw_exp - 1023 - 52)
    };
    if ndigits > 0 {
        let d = ndigits as u32;
        if exp2 + (d as i32) >= 0 {
            return val;
        }
        let shift = (-(exp2 + (d as i32))) as u32;
        let mut num = vec![mantissa];
        for _ in 0..d {
            mul_u64_big(&mut num, 5);
        }
        let rounded_int = shr_big_and_round_ties_even(&num, shift);
        if rounded_int == 0 {
            return 0.0;
        }
        let parsed = format!("{rounded_int}e-{d}").parse::<f64>().unwrap_or(0.0);
        if neg { -parsed } else { parsed }
    } else {
        let factor = 10f64.powi(-ndigits);
        let scaled = (val.abs() / factor).round_ties_even() * factor;
        if scaled == 0.0 {
            0.0
        } else if neg {
            -scaled
        } else {
            scaled
        }
    }
}

pub fn format_python_float(val: f64) -> String {
    if val == 0.0 {
        return if val.is_sign_negative() {
            "-0.0".to_string()
        } else {
            "0.0".to_string()
        };
    }
    let raw = serde_json::to_string(&val).unwrap_or_else(|_| val.to_string());
    let (sign, rest) = match raw.strip_prefix('-') {
        Some(r) => ("-", r),
        None => ("", raw.as_str()),
    };
    let (mantissa, explicit_exp) = match rest.find(['e', 'E']) {
        Some(idx) => {
            let m = &rest[..idx];
            let e = rest[idx + 1..].parse::<i32>().unwrap_or(0);
            (m, e)
        }
        None => (rest, 0),
    };
    let dot_pos = mantissa.find('.').unwrap_or(mantissa.len());
    let mut digits = String::with_capacity(mantissa.len());
    let mut first_nonzero: Option<usize> = None;
    let mut idx = 0usize;
    for ch in mantissa.chars() {
        if ch == '.' {
            continue;
        }
        if ch != '0' && first_nonzero.is_none() {
            first_nonzero = Some(idx);
        }
        digits.push(ch);
        idx += 1;
    }
    let Some(first_nz) = first_nonzero else {
        return format!("{sign}0.0");
    };
    let sig_digits = digits[first_nz..].trim_end_matches('0');
    let exp10 = explicit_exp + (dot_pos as i32) - (first_nz as i32) - 1;

    if !(-4..16).contains(&exp10) {
        let exp_sign = if exp10 >= 0 { '+' } else { '-' };
        let abs_exp = exp10.abs();
        if sig_digits.len() <= 1 {
            format!("{sign}{sig_digits}e{exp_sign}{abs_exp:02}")
        } else {
            format!(
                "{sign}{}.{}e{exp_sign}{abs_exp:02}",
                &sig_digits[..1],
                &sig_digits[1..]
            )
        }
    } else if exp10 < 0 {
        let leading_zeros = (-exp10 - 1) as usize;
        format!("{sign}0.{}{sig_digits}", "0".repeat(leading_zeros))
    } else {
        let int_len = (exp10 + 1) as usize;
        if int_len >= sig_digits.len() {
            let trailing_zeros = int_len - sig_digits.len();
            format!("{sign}{sig_digits}{}.0", "0".repeat(trailing_zeros))
        } else {
            format!(
                "{sign}{}.{}",
                &sig_digits[..int_len],
                &sig_digits[int_len..]
            )
        }
    }
}

struct Sha256BufWriter {
    hasher: Sha256,
    buf: [u8; 4096],
    pos: usize,
}

impl Sha256BufWriter {
    fn new() -> Self {
        Self {
            hasher: Sha256::new(),
            buf: [0u8; 4096],
            pos: 0,
        }
    }

    fn write_all_bytes(&mut self, mut bytes: &[u8]) {
        while !bytes.is_empty() {
            if self.pos == 0 && bytes.len() >= self.buf.len() {
                self.hasher.update(bytes);
                return;
            }
            let space = self.buf.len() - self.pos;
            let take = space.min(bytes.len());
            self.buf[self.pos..self.pos + take].copy_from_slice(&bytes[..take]);
            self.pos += take;
            bytes = &bytes[take..];
            if self.pos == self.buf.len() {
                self.hasher.update(self.buf);
                self.pos = 0;
            }
        }
    }

    fn finish_hex(mut self) -> String {
        if self.pos > 0 {
            self.hasher.update(&self.buf[..self.pos]);
        }
        hex::encode(self.hasher.finalize())
    }
}

impl fmt::Write for Sha256BufWriter {
    fn write_str(&mut self, s: &str) -> fmt::Result {
        self.write_all_bytes(s.as_bytes());
        Ok(())
    }

    fn write_char(&mut self, c: char) -> fmt::Result {
        let mut tmp = [0u8; 4];
        self.write_all_bytes(c.encode_utf8(&mut tmp).as_bytes());
        Ok(())
    }
}

fn push_python_escaped_str<W: fmt::Write>(out: &mut W, s: &str) {
    let _ = out.write_char('"');
    for ch in s.chars() {
        match ch {
            '"' => {
                let _ = out.write_str("\\\"");
            }
            '\\' => {
                let _ = out.write_str("\\\\");
            }
            '\u{0008}' => {
                let _ = out.write_str("\\b");
            }
            '\u{000c}' => {
                let _ = out.write_str("\\f");
            }
            '\n' => {
                let _ = out.write_str("\\n");
            }
            '\r' => {
                let _ = out.write_str("\\r");
            }
            '\t' => {
                let _ = out.write_str("\\t");
            }
            c if (c as u32) < 0x20 || (c as u32) == 0x7f => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c if (c as u32) <= 0x7e => {
                let _ = out.write_char(c);
            }
            c if (c as u32) <= 0xffff => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => {
                let mut buf = [0u16; 2];
                for unit in c.encode_utf16(&mut buf) {
                    let _ = write!(out, "\\u{:04x}", unit);
                }
            }
        }
    }
    let _ = out.write_char('"');
}

fn write_canonical_object_entries<W: fmt::Write>(
    out: &mut W,
    map: &Map<String, Value>,
    skip_provenance_sha256: bool,
) {
    let _ = out.write_char('{');
    let mut entries: Vec<(&str, &Value)> = Vec::with_capacity(map.len());
    for (k, v) in map {
        if skip_provenance_sha256 && k == "provenance_sha256" {
            continue;
        }
        entries.push((k.as_str(), v));
    }
    entries.sort_unstable_by(|a, b| a.0.cmp(b.0));
    for (i, (k, v)) in entries.iter().enumerate() {
        if i > 0 {
            let _ = out.write_char(',');
        }
        push_python_escaped_str(out, k);
        let _ = out.write_char(':');
        write_canonical_ascii_to(out, v, false);
    }
    let _ = out.write_char('}');
}

fn write_canonical_ascii_to<W: fmt::Write>(
    out: &mut W,
    val: &Value,
    skip_top_provenance: bool,
) {
    match val {
        Value::Null => {
            let _ = out.write_str("null");
        }
        Value::Bool(b) => {
            let _ = out.write_str(if *b { "true" } else { "false" });
        }
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                let _ = write!(out, "{i}");
            } else if let Some(u) = n.as_u64() {
                let _ = write!(out, "{u}");
            } else if let Some(f) = n.as_f64() {
                let _ = out.write_str(&format_python_float(f));
            }
        }
        Value::String(s) => push_python_escaped_str(out, s),
        Value::Array(arr) => {
            let _ = out.write_char('[');
            for (i, item) in arr.iter().enumerate() {
                if i > 0 {
                    let _ = out.write_char(',');
                }
                write_canonical_ascii_to(out, item, false);
            }
            let _ = out.write_char(']');
        }
        Value::Object(map) => write_canonical_object_entries(out, map, skip_top_provenance),
    }
}

pub fn canonical_json_ascii(val: &Value) -> String {
    let mut out = String::with_capacity(256);
    write_canonical_ascii_to(&mut out, val, false);
    out
}

pub fn canonical_row_sha256(row: &Map<String, Value>) -> String {
    let mut hasher = Sha256BufWriter::new();
    write_canonical_object_entries(&mut hasher, row, true);
    hasher.finish_hex()
}

pub fn canonical_value_sha256(val: &Value) -> Result<String> {
    let obj = val
        .as_object()
        .context("expected JSON object for canonical_value_sha256")?;
    Ok(canonical_row_sha256(obj))
}

pub fn stamp_row_provenance(
    row: &mut Map<String, Value>,
    source_id: &str,
    evidence_tier: Option<&str>,
    endpoint_class: Option<&str>,
    license_lane: &str,
) {
    row.insert("source_id".to_string(), Value::String(source_id.to_string()));
    row.insert(
        "evidence_tier".to_string(),
        match evidence_tier {
            Some(t) => Value::String(t.to_string()),
            None => Value::Null,
        },
    );
    row.insert(
        "endpoint_class".to_string(),
        match endpoint_class {
            Some(e) => Value::String(e.to_string()),
            None => Value::Null,
        },
    );
    row.insert(
        "license_lane".to_string(),
        Value::String(license_lane.to_string()),
    );
    let digest = canonical_row_sha256(row);
    row.insert("provenance_sha256".to_string(), Value::String(digest));
}

pub fn repo_root_or_cwd() -> PathBuf {
    PathBuf::from(".")
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn canonical_json_ascii_matches_cpython_edge_cases() {
        let obj = json!({
            "b": "αβγ—≥\u{007f}😀",
            "a": 3.957275419497197e-05,
            "c": 1.0,
            "d": 1e16,
            "e": 1e-4,
            "provenance_sha256": "ignored"
        });
        let map = obj.as_object().unwrap();
        let mut stripped = Map::new();
        for (k, v) in map {
            if k != "provenance_sha256" {
                stripped.insert(k.clone(), v.clone());
            }
        }
        let s = canonical_json_ascii(&Value::Object(stripped));
        assert_eq!(
            s,
            "{\"a\":3.957275419497197e-05,\"b\":\"\\u03b1\\u03b2\\u03b3\\u2014\\u2265\\u007f\\ud83d\\ude00\",\"c\":1.0,\"d\":1e+16,\"e\":0.0001}"
        );
    }

    #[test]
    fn py_round_matches_bankers_rounding() {
        assert_eq!(py_round(2.5, 0), 2.0);
        assert_eq!(py_round(3.5, 0), 4.0);
        assert_eq!(py_round(0.4150, 2), 0.41);
        assert_eq!(py_round(3.3765, 3), 3.377);
    }

    #[test]
    fn reactome_row0_hash_matches_python() {
        let raw = r#"{"stId":"R-HSA-3295583","name":"TRP channels","species":"Homo sapiens","found_entities":4,"total_entities":32,"p_value":3.957275419497197e-05,"fdr":0.0036802661401323933,"source_id":"R-HSA-3295583","evidence_tier":"in_silico","endpoint_class":null,"license_lane":"permissive_core"}"#;
        let v: Value = serde_json::from_str(raw).unwrap();
        let got = canonical_row_sha256(v.as_object().unwrap());
        let expected_json = r#"{"endpoint_class":null,"evidence_tier":"in_silico","fdr":0.0036802661401323933,"found_entities":4,"license_lane":"permissive_core","name":"TRP channels","p_value":3.957275419497197e-05,"source_id":"R-HSA-3295583","species":"Homo sapiens","stId":"R-HSA-3295583","total_entities":32}"#;
        let got_json = canonical_json_ascii(&v);
        assert_eq!(got_json, expected_json);
        assert_eq!(got, "ede7fe4c9dd0f4d6c4699912f30671a544ee0e683cd56f43e0064cf1d451fe5d");
    }
}

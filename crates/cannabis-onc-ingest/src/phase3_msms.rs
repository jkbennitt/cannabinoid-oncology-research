use crate::http::{stamp_value, write_pretty_json};
use anyhow::{Context, Result};
use cannabis_onc_core::provenance::{LICENSE_LANE_PERMISSIVE, utc_now_iso};
use serde_json::{Value, json};
use std::fs;
use std::path::{Path, PathBuf};

pub const SPECTRA_EXTENSIONS: &[&str] = &["mgf", "mzml", "msp", "mzxml"];

pub struct MsmsSummary {
    pub status: String,
    pub spectra_count: usize,
    pub ref_rows: usize,
}

pub fn discover_spectra_files(root: &Path) -> Result<Vec<PathBuf>> {
    let mut found = Vec::new();
    if !root.exists() {
        return Ok(found);
    }
    collect_recursive(root, &mut found)?;
    found.sort();
    Ok(found)
}

fn collect_recursive(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    for entry in fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_dir() {
            collect_recursive(&path, out)?;
        } else if path.is_file()
            && let Some(ext) = path.extension().and_then(|e| e.to_str())
            && SPECTRA_EXTENSIONS.contains(&ext.to_lowercase().as_str())
        {
            out.push(path);
        }
    }
    Ok(())
}

pub fn run_phase3_msms(
    repo_root: &Path,
    input_dir: &Path,
    output_dir: &Path,
) -> Result<MsmsSummary> {
    fs::create_dir_all(output_dir)?;
    let now = utc_now_iso();
    let spectra_files = discover_spectra_files(input_dir)?;
    let lib_doc: Value = serde_json::from_str(&fs::read_to_string(
        output_dir.join("3a_compound_library.json"),
    )?)?;
    let lib = lib_doc["compounds"]
        .as_array()
        .context("3a compounds missing")?;

    let mut precursor_reference = Vec::with_capacity(lib.len());
    for comp in lib {
        let pcid = comp["pubchem_cid"].as_u64().unwrap_or(0);
        let ik = comp["inchikey"].as_str().unwrap_or("");
        let src_id = format!("CID:{pcid}|{ik}");
        let row = stamp_value(
            json!({
                "compound_id": comp["id"],
                "name": comp["name"],
                "tier": comp["tier"],
                "molecular_formula": comp["molecular_formula"],
                "inchikey": ik,
                "exact_monoisotopic_mass": comp["exact_monoisotopic_mass"],
                "theoretical_mh_plus_mz": comp["theoretical_mh_plus_mz"],
                "theoretical_mh_minus_mz": comp["theoretical_mh_minus_mz"],
                "adducts_supported": ["[M+H]+", "[M-H]-"],
                "provenance": {
                    "source_db": "RDKit",
                    "source_id": src_id,
                    "retrieved_utc": now,
                    "license_lane": LICENSE_LANE_PERMISSIVE,
                    "upstream_license": "RDKit_BSD-3",
                    "notes": "Theoretical monoisotopic precursor m/z table; no experimental MS2 spectra fabricated.",
                },
            }),
            &src_id,
            Some("in_silico"),
            None,
            LICENSE_LANE_PERMISSIVE,
        )?;
        precursor_reference.push(row);
    }

    let status = if spectra_files.is_empty() {
        "skipped_no_spectra_provided"
    } else {
        "spectra_detected"
    };
    let rel_input = input_dir
        .strip_prefix(repo_root)
        .unwrap_or(input_dir)
        .to_string_lossy()
        .to_string();
    let msg = if spectra_files.is_empty() {
        "No experimental LC-MS/MS spectra provided; optional extract chemotyping skipped cleanly without fabricating spectra.".to_string()
    } else {
        format!("Detected {} experimental MS2 spectrum file(s).", spectra_files.len())
    };
    let files_str: Vec<String> = spectra_files
        .iter()
        .map(|p| p.to_string_lossy().to_string())
        .collect();
    let ref_rows = precursor_reference.len();

    write_pretty_json(
        &output_dir.join("3e_msms_chemotyping.json"),
        &json!({
            "schema_version": "1.1",
            "generated_utc": now,
            "license_lane": LICENSE_LANE_PERMISSIVE,
            "status": status,
            "spectra_input_dir": rel_input,
            "spectra_files_detected": files_str.len(),
            "spectra_files": files_str,
            "message": msg,
            "configured_workflow_skills": [
                "spectrum-preprocessing",
                "gnps-spectral-search",
                "mona-spectral-search",
                "sirius",
                "metfrag",
                "magma",
            ],
            "theoretical_precursor_reference": precursor_reference,
        }),
    )?;

    Ok(MsmsSummary {
        status: status.to_string(),
        spectra_count: spectra_files.len(),
        ref_rows,
    })
}

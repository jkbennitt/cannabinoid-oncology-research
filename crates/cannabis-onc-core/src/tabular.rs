use anyhow::{Context, Result, bail};
use arrow_array::builder::{BooleanBuilder, Float64Builder, Int64Builder, LargeStringBuilder};
use arrow_array::{
    Array, ArrayRef, BooleanArray, Float64Array, Int64Array, LargeStringArray, NullArray,
    RecordBatch, StringArray,
};
use arrow_ipc::reader::FileReader as IpcFileReader;
use arrow_ipc::writer::FileWriter as IpcFileWriter;
use arrow_schema::{DataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use serde_json::{Map, Value};
use std::collections::{BTreeSet, HashSet};
use std::fs::{self, File};
use std::path::Path;
use std::sync::Arc;

pub fn flatten_3b_row(row: &Value) -> Result<Map<String, Value>> {
    let obj = row
        .as_object()
        .context("3b parquet row must be a JSON object")?;
    let mut out = Map::with_capacity(obj.len());
    for (k, v) in obj {
        if k == "provenance" {
            continue;
        }
        if k == "document_chembl_ids" {
            let joined = match v.as_array() {
                Some(arr) => arr
                    .iter()
                    .filter_map(|x| x.as_str())
                    .collect::<Vec<_>>()
                    .join(","),
                None => v.as_str().unwrap_or("").to_string(),
            };
            out.insert(k.clone(), Value::String(joined));
        } else {
            out.insert(k.clone(), v.clone());
        }
    }
    if let Some(prov) = obj.get("provenance") {
        let prov_json = serde_json::to_string(prov).context("serializing row provenance")?;
        out.insert("provenance_json".to_string(), Value::String(prov_json));
    }
    Ok(out)
}

fn infer_column_type(maps: &[Map<String, Value>], key: &str) -> DataType {
    let mut has_bool = false;
    let mut has_i64 = false;
    let mut has_f64 = false;
    let mut has_other = false;

    for row in maps {
        let Some(val) = row.get(key) else {
            continue;
        };
        match val {
            Value::Null => {}
            Value::Bool(_) => has_bool = true,
            Value::Number(n) => {
                if n.is_i64() {
                    has_i64 = true;
                } else {
                    has_f64 = true;
                }
            }
            Value::String(_) | Value::Array(_) | Value::Object(_) => has_other = true,
        }
    }

    if !has_bool && !has_i64 && !has_f64 && !has_other {
        DataType::Null
    } else if has_bool && !has_i64 && !has_f64 && !has_other {
        DataType::Boolean
    } else if !has_bool && has_i64 && !has_f64 && !has_other {
        DataType::Int64
    } else if !has_bool && (has_i64 || has_f64) && !has_other {
        DataType::Float64
    } else {
        DataType::LargeUtf8
    }
}

fn build_array(maps: &[Map<String, Value>], key: &str, dtype: &DataType) -> ArrayRef {
    match dtype {
        DataType::Null => Arc::new(NullArray::new(maps.len())),
        DataType::Boolean => {
            let mut b = BooleanBuilder::with_capacity(maps.len());
            for row in maps {
                match row.get(key) {
                    Some(Value::Bool(v)) => b.append_value(*v),
                    _ => b.append_null(),
                }
            }
            Arc::new(b.finish())
        }
        DataType::Int64 => {
            let mut b = Int64Builder::with_capacity(maps.len());
            for row in maps {
                match row.get(key) {
                    Some(Value::Number(n)) if n.is_i64() => {
                        b.append_value(n.as_i64().unwrap_or_default());
                    }
                    _ => b.append_null(),
                }
            }
            Arc::new(b.finish())
        }
        DataType::Float64 => {
            let mut b = Float64Builder::with_capacity(maps.len());
            for row in maps {
                match row.get(key) {
                    Some(Value::Number(n)) => {
                        if let Some(f) = n.as_f64() {
                            b.append_value(f);
                        } else {
                            b.append_null();
                        }
                    }
                    _ => b.append_null(),
                }
            }
            Arc::new(b.finish())
        }
        _ => {
            let mut b = LargeStringBuilder::with_capacity(maps.len(), maps.len() * 24);
            for row in maps {
                match row.get(key) {
                    None | Some(Value::Null) => b.append_null(),
                    Some(Value::String(s)) => b.append_value(s),
                    Some(other) => b.append_value(other.to_string()),
                }
            }
            Arc::new(b.finish())
        }
    }
}

pub fn records_to_record_batch(rows: &[Value], flatten_3b: bool) -> Result<RecordBatch> {
    if rows.is_empty() {
        return Ok(RecordBatch::new_empty(Arc::new(Schema::empty())));
    }

    let mut maps = Vec::with_capacity(rows.len());
    for row in rows {
        if flatten_3b {
            maps.push(flatten_3b_row(row)?);
        } else {
            let obj = row
                .as_object()
                .context("parquet row must be a JSON object")?;
            maps.push(obj.clone());
        }
    }

    let mut seen = HashSet::new();
    let mut columns = Vec::new();
    for k in maps[0].keys() {
        if seen.insert(k.clone()) {
            columns.push(k.clone());
        }
    }
    let mut extras = BTreeSet::new();
    for row in &maps[1..] {
        for k in row.keys() {
            if !seen.contains(k) {
                extras.insert(k.clone());
            }
        }
    }
    columns.extend(extras);

    let mut fields = Vec::with_capacity(columns.len());
    let mut arrays = Vec::with_capacity(columns.len());
    for col in &columns {
        let dtype = infer_column_type(&maps, col);
        fields.push(Field::new(col, dtype.clone(), true));
        arrays.push(build_array(&maps, col, &dtype));
    }

    let schema = Arc::new(Schema::new(fields));
    RecordBatch::try_new(schema, arrays).context("building Arrow RecordBatch from JSON records")
}

pub fn write_record_batches_to_parquet(batches: &[RecordBatch], output_path: &Path) -> Result<usize> {
    if batches.is_empty() {
        bail!("cannot write Parquet from zero RecordBatches");
    }
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent)?;
    }
    let file = File::create(output_path)
        .with_context(|| format!("creating parquet file {}", output_path.display()))?;
    let props = WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .build();
    let mut writer = ArrowWriter::try_new(file, batches[0].schema(), Some(props))
        .context("initializing Parquet ArrowWriter")?;
    let mut total_rows = 0usize;
    for batch in batches {
        total_rows += batch.num_rows();
        writer
            .write(batch)
            .context("writing RecordBatch to Parquet")?;
    }
    writer.close().context("closing Parquet ArrowWriter")?;
    Ok(total_rows)
}

pub fn write_json_records_to_parquet(
    rows: &[Value],
    output_path: &Path,
    flatten_3b: bool,
) -> Result<usize> {
    let batch = records_to_record_batch(rows, flatten_3b)?;
    write_record_batches_to_parquet(&[batch], output_path)
}

pub fn read_parquet_batches(path: &Path) -> Result<Vec<RecordBatch>> {
    let file = File::open(path).with_context(|| format!("opening parquet {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)
        .with_context(|| format!("reading parquet metadata {}", path.display()))?;
    let reader = builder.build().context("building ParquetRecordBatchReader")?;
    let mut batches = Vec::new();
    for item in reader {
        batches.push(item.context("reading Parquet RecordBatch")?);
    }
    Ok(batches)
}

pub fn write_arrow_ipc_file(batches: &[RecordBatch], path: &Path) -> Result<usize> {
    if batches.is_empty() {
        bail!("cannot write Arrow IPC from zero RecordBatches");
    }
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)?;
    }
    let file = File::create(path).with_context(|| format!("creating Arrow IPC {}", path.display()))?;
    let mut writer = IpcFileWriter::try_new(file, &batches[0].schema())
        .context("initializing Arrow IPC FileWriter")?;
    let mut total_rows = 0usize;
    for batch in batches {
        total_rows += batch.num_rows();
        writer.write(batch).context("writing Arrow IPC batch")?;
    }
    writer.finish().context("finishing Arrow IPC file")?;
    Ok(total_rows)
}

pub fn read_arrow_ipc_file(path: &Path) -> Result<Vec<RecordBatch>> {
    let file = File::open(path).with_context(|| format!("opening Arrow IPC {}", path.display()))?;
    let reader = IpcFileReader::try_new(file, None).context("opening Arrow IPC FileReader")?;
    let mut batches = Vec::new();
    for item in reader {
        batches.push(item.context("reading Arrow IPC RecordBatch")?);
    }
    Ok(batches)
}

pub fn extract_string_column(batches: &[RecordBatch], col_name: &str) -> Result<Vec<String>> {
    let total: usize = batches.iter().map(RecordBatch::num_rows).sum();
    let mut out = Vec::with_capacity(total);
    for batch in batches {
        let idx = batch
            .schema()
            .index_of(col_name)
            .with_context(|| format!("missing string column '{col_name}' in RecordBatch"))?;
        let col = batch.column(idx);
        if let Some(arr) = col.as_any().downcast_ref::<LargeStringArray>() {
            for i in 0..arr.len() {
                if arr.is_null(i) {
                    bail!("unexpected null in column '{col_name}' at row {i}");
                }
                out.push(arr.value(i).to_string());
            }
        } else if let Some(arr) = col.as_any().downcast_ref::<StringArray>() {
            for i in 0..arr.len() {
                if arr.is_null(i) {
                    bail!("unexpected null in column '{col_name}' at row {i}");
                }
                out.push(arr.value(i).to_string());
            }
        } else {
            bail!(
                "column '{col_name}' has type {:?}, expected Utf8 or LargeUtf8",
                col.data_type()
            );
        }
    }
    Ok(out)
}

pub fn extract_f64_column(batches: &[RecordBatch], col_name: &str) -> Result<Vec<Option<f64>>> {
    let total: usize = batches.iter().map(RecordBatch::num_rows).sum();
    let mut out = Vec::with_capacity(total);
    for batch in batches {
        let idx = batch
            .schema()
            .index_of(col_name)
            .with_context(|| format!("missing float column '{col_name}' in RecordBatch"))?;
        let col = batch.column(idx);
        let arr = col
            .as_any()
            .downcast_ref::<Float64Array>()
            .with_context(|| format!("column '{col_name}' expected Float64, got {:?}", col.data_type()))?;
        for i in 0..arr.len() {
            out.push(if arr.is_null(i) { None } else { Some(arr.value(i)) });
        }
    }
    Ok(out)
}

pub fn extract_i64_column(batches: &[RecordBatch], col_name: &str) -> Result<Vec<Option<i64>>> {
    let total: usize = batches.iter().map(RecordBatch::num_rows).sum();
    let mut out = Vec::with_capacity(total);
    for batch in batches {
        let idx = batch
            .schema()
            .index_of(col_name)
            .with_context(|| format!("missing int column '{col_name}' in RecordBatch"))?;
        let col = batch.column(idx);
        let arr = col
            .as_any()
            .downcast_ref::<Int64Array>()
            .with_context(|| format!("column '{col_name}' expected Int64, got {:?}", col.data_type()))?;
        for i in 0..arr.len() {
            out.push(if arr.is_null(i) { None } else { Some(arr.value(i)) });
        }
    }
    Ok(out)
}

pub fn extract_bool_column(batches: &[RecordBatch], col_name: &str) -> Result<Vec<Option<bool>>> {
    let total: usize = batches.iter().map(RecordBatch::num_rows).sum();
    let mut out = Vec::with_capacity(total);
    for batch in batches {
        let idx = batch
            .schema()
            .index_of(col_name)
            .with_context(|| format!("missing bool column '{col_name}' in RecordBatch"))?;
        let col = batch.column(idx);
        let arr = col
            .as_any()
            .downcast_ref::<BooleanArray>()
            .with_context(|| format!("column '{col_name}' expected Boolean, got {:?}", col.data_type()))?;
        for i in 0..arr.len() {
            out.push(if arr.is_null(i) { None } else { Some(arr.value(i)) });
        }
    }
    Ok(out)
}

pub fn parquet_metadata_summary(path: &Path) -> Result<(usize, Vec<(String, String)>)> {
    let file = File::open(path).with_context(|| format!("opening parquet {}", path.display()))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file)
        .with_context(|| format!("reading parquet metadata {}", path.display()))?;
    let total_rows = builder.metadata().file_metadata().num_rows() as usize;
    let schema = builder
        .schema()
        .fields()
        .iter()
        .map(|f| (f.name().clone(), format!("{:?}", f.data_type())))
        .collect();
    Ok((total_rows, schema))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::path::PathBuf;

    fn workspace_root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
    }

    #[test]
    fn reads_curated_parquet_files_natively() {
        let curated = workspace_root().join("data").join("curated");

        let (rows_3b, schema_3b) =
            parquet_metadata_summary(&curated.join("3b_chembl_congeneric_series.parquet"))
                .unwrap();
        assert_eq!(rows_3b, 10_947);
        assert!(schema_3b.iter().any(|(n, _)| n == "provenance_json"));

        let batches_4d =
            read_parquet_batches(&curated.join("4d_enumerated_analogues.parquet")).unwrap();
        let fps = extract_string_column(&batches_4d, "morgan_fp_hex").unwrap();
        assert_eq!(fps.len(), 7_019);
        assert!(fps.iter().all(|s| s.len() == 512));

        let batches_4e =
            read_parquet_batches(&curated.join("4e_rust_screened_shortlist.parquet")).unwrap();
        let cids = extract_string_column(&batches_4e, "candidate_id").unwrap();
        assert_eq!(cids.len(), 46);
    }

    #[test]
    fn parquet_and_arrow_ipc_roundtrip_preserve_schema_and_values() {
        let tmp = tempfile::tempdir().unwrap();
        let pq_path = tmp.path().join("sample_3b.parquet");
        let ipc_path = tmp.path().join("sample_3b.arrow");

        let rows = vec![
            json!({
                "molecule_chembl_id": "CHEMBL1",
                "median_value_nm": 12.5,
                "n_measurements": 3,
                "valid": true,
                "document_chembl_ids": ["DOC1", "DOC2"],
                "provenance": {"source_db": "ChEMBL", "license_lane": "permissive_core"},
                "endpoint_class": null
            }),
            json!({
                "molecule_chembl_id": "CHEMBL2",
                "median_value_nm": 40.0,
                "n_measurements": 1,
                "valid": false,
                "document_chembl_ids": ["DOC3"],
                "provenance": {"source_db": "ChEMBL", "license_lane": "permissive_core"},
                "endpoint_class": null
            }),
        ];

        let written = write_json_records_to_parquet(&rows, &pq_path, true).unwrap();
        assert_eq!(written, 2);

        let pq_batches = read_parquet_batches(&pq_path).unwrap();
        let ids = extract_string_column(&pq_batches, "molecule_chembl_id").unwrap();
        assert_eq!(ids, vec!["CHEMBL1", "CHEMBL2"]);
        let docs = extract_string_column(&pq_batches, "document_chembl_ids").unwrap();
        assert_eq!(docs, vec!["DOC1,DOC2", "DOC3"]);
        let provs = extract_string_column(&pq_batches, "provenance_json").unwrap();
        assert_eq!(provs.len(), 2);

        let ipc_rows = write_arrow_ipc_file(&pq_batches, &ipc_path).unwrap();
        assert_eq!(ipc_rows, 2);
        let ipc_batches = read_arrow_ipc_file(&ipc_path).unwrap();
        let ipc_ids = extract_string_column(&ipc_batches, "molecule_chembl_id").unwrap();
        assert_eq!(ipc_ids, ids);
    }
}

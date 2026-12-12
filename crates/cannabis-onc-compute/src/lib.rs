use anyhow::{Context, Result, bail};
use cannabis_onc_core::LicenseLane;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::fs;
use std::path::Path;

pub mod docking;
pub mod fp_index;
pub mod gate3;
pub mod gate3_verify;
pub mod phase5_cofolding;
pub mod phase5_docking;
pub mod phase5_md;
pub mod phase5_verify;
pub mod screening;
pub mod shard_submissions;
pub mod structure3d;
pub use docking::*;
pub use fp_index::*;
pub use gate3::*;
pub use gate3_verify::*;
pub use phase5_cofolding::*;
pub use phase5_docking::*;
pub use phase5_md::*;
pub use phase5_verify::*;
pub use screening::*;
pub use shard_submissions::*;
pub use structure3d::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ComputeEngine {
    AutoDockVina,
    Smina,
    Boltz2Mit,
    OpenMmSage,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShardTask {
    pub task_id: String,
    pub receptor_symbol: String,
    pub receptor_pdb_or_af: String,
    pub ligand_id: String,
    pub ligand_isomeric_smiles: String,
    pub random_seed: u64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShardManifest {
    pub shard_id: String,
    pub engine: ComputeEngine,
    pub license_lane: LicenseLane,
    pub tasks: Vec<ShardTask>,
}

pub fn sha256_file_hex(path: impl AsRef<Path>) -> Result<String> {
    let path_ref = path.as_ref();
    let bytes =
        fs::read(path_ref).with_context(|| format!("reading file for sha256 {}", path_ref.display()))?;
    let mut hasher = Sha256::new();
    hasher.update(&bytes);
    Ok(hex::encode(hasher.finalize()))
}

pub fn manifest_sha256(manifest: &ShardManifest) -> Result<String> {
    let bytes = serde_json::to_vec(manifest).context("serializing shard manifest")?;
    let mut hasher = Sha256::new();
    hasher.update(&bytes);
    Ok(hex::encode(hasher.finalize()))
}

pub fn load_and_verify_manifest(path: impl AsRef<Path>) -> Result<(ShardManifest, String)> {
    let path_ref = path.as_ref();
    let raw = fs::read_to_string(path_ref)
        .with_context(|| format!("reading shard manifest {}", path_ref.display()))?;
    let manifest: ShardManifest = serde_json::from_str(&raw)
        .with_context(|| format!("parsing shard manifest {}", path_ref.display()))?;

    if manifest.shard_id.trim().is_empty() {
        bail!("shard_id must not be empty");
    }
    if manifest.tasks.is_empty() {
        bail!("shard {} contains zero tasks", manifest.shard_id);
    }
    if manifest.license_lane != LicenseLane::PermissiveCore {
        bail!(
            "shard {} is tagged {:?}; public Phase 5 volunteer shards must use permissive_core",
            manifest.shard_id,
            manifest.license_lane
        );
    }
    for task in &manifest.tasks {
        if task.ligand_isomeric_smiles.trim().is_empty() {
            bail!("task {} has empty SMILES", task.task_id);
        }
    }

    let digest = manifest_sha256(&manifest)?;
    Ok((manifest, digest))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn manifest_hash_is_deterministic() {
        let m = ShardManifest {
            shard_id: "shard_0001".to_string(),
            engine: ComputeEngine::AutoDockVina,
            license_lane: LicenseLane::PermissiveCore,
            tasks: vec![ShardTask {
                task_id: "t1".to_string(),
                receptor_symbol: "CNR2".to_string(),
                receptor_pdb_or_af: "6PT0".to_string(),
                ligand_id: "BCP".to_string(),
                ligand_isomeric_smiles: "C/C/1=C\\CC[C@]2(C)[C@@H](CC1)[C@@H]2C(C)=C".to_string(),
                random_seed: 42,
            }],
        };
        let h1 = manifest_sha256(&m).unwrap();
        let h2 = manifest_sha256(&m).unwrap();
        assert_eq!(h1, h2);
        assert_eq!(h1.len(), 64);
    }
}

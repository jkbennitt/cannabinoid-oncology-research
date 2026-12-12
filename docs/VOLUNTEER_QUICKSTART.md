# Volunteer Compute Quickstart (No Build Required)

> **Research & Preclinical Hypothesis Generation Only (`evidence_tier: in_silico` | `license_lane: permissive_core`):** All shards produce computational predictions (`in_silico`) for downstream preclinical screening. Outputs do **not** establish biological activity, clinical safety, or medical protocols. Direct antitumor hypotheses remain strictly separated from supportive-care endpoints, and preclinical models remain separated from human studies.

## Choose Your Compute Track

| Track | Hardware Needed | Toolchain Required | Time per Shard | Entry Point |
| --- | --- | --- | --- | --- |
| **CPU Docking (`auto_dock_vina`)** | Any Linux, macOS, or Windows PC | **Zero Rust / zero Python.** Prebuilt `cannabis-onc` + `AutoDock Vina 1.2.7` (`Apache-2.0`) | ~1–15 min | [GitHub Releases](https://github.com/jkbennitt/cannabinoid-oncology-research/releases) |
| **GPU Co-Folding / MD (`boltz2_mit`, `open_mm_sage`)** | Free NVIDIA GPU (Google Colab / Kaggle) | Browser only (notebook installs pinned `uvx` / `pixi` runtime) | ~15–30 min | [notebooks/colab/run_gpu_shard.ipynb](../notebooks/colab/run_gpu_shard.ipynb) |

> **Honest External-Tool Note:** `cannabis-onc` is a pure-Rust coordinator that drives the native C++ `AutoDock Vina 1.2.7` executable (`Apache-2.0`) for CPU docking shards. The ready-to-run release archive (`.tar.gz` / `.zip`) bundles both `cannabis-onc` and the SHA-256-verified `vina` binary together. If you download only the standalone `cannabis-onc` binary, run `cannabis-onc shard fetch-vina` once to download and verify `vina 1.2.7` into your local cache. GPU shards (`Boltz-2`, `OpenMM`) require CUDA + Python and run in the Colab notebook.

---

## Path A — Run a CPU Docking Shard (Zero Build)

### 1. Download & Verify the Prebuilt Bundle
Download the `.tar.gz` (Linux/macOS) or `.zip` (Windows) bundle for your OS/CPU plus `SHA-256SUMS` from [GitHub Releases](https://github.com/jkbennitt/cannabinoid-oncology-research/releases):

- **Linux (`x86_64` or `aarch64`):**
  ```bash
  sha256sum -c SHA-256SUMS --ignore-missing
  tar -xzf cannabis-onc-*-linux-musl.tar.gz
  ```
- **macOS (`aarch64` Apple Silicon or `x86_64` Intel):**
  ```bash
  shasum -a 256 -c SHA-256SUMS --ignore-missing
  tar -xzf cannabis-onc-*-apple-darwin.tar.gz
  ```
- **Windows (`x86_64` PowerShell):**
  ```powershell
  (Get-FileHash .\cannabis-onc-*-x86_64-pc-windows-msvc.zip -Algorithm SHA256).Hash.ToLower()
  Expand-Archive .\cannabis-onc-*-x86_64-pc-windows-msvc.zip -DestinationPath .\cannabis-onc-bin
  ```

### 2. Clone the Repository & Check Readiness
```bash
git clone --depth 1 https://github.com/jkbennitt/cannabinoid-oncology-research.git
cd cannabinoid-oncology-research
```
Run `shard doctor` (using the unpacked `cannabis-onc` binary in your path or folder) to confirm `vina 1.2.7` and the prepared inputs pass SHA-256 checks:
```bash
./cannabis-onc shard doctor
```
List available shards and see how many submissions already exist:
```bash
./cannabis-onc shard list
```

### 3. Claim & Run a Shard
Before starting a multi-ligand shard, check [open Pull Requests](https://github.com/jkbennitt/cannabinoid-oncology-research/pulls) (or comment on the tracking issue) so two volunteers do not duplicate the same shard.

Run the 1-task smoke shard first (`~2 seconds`):
```bash
./cannabis-onc shard run \
  --manifest data/manifests/shards/example_shard.json \
  --output-dir data/submissions/shards/example_shard_0001/$(date -u +%Y%m%d)_YOURHANDLE_cpu
```
Expected output ends with `SHARD_RUN_OK`.

### 4. Verify & Submit Your Result via Pull Request
Validate your local bundle against the manifest, SHA-256 pins, and physical bounds:
```bash
./cannabis-onc verify-shard-results \
  --bundle data/submissions/shards/example_shard_0001/$(date -u +%Y%m%d)_YOURHANDLE_cpu/result_bundle.json
```
Expected output ends with `SHARD_RESULTS_VERIFIED`. Commit only your new folder under `data/submissions/shards/<shard_id>/<submission_id>/`, push to your fork, and open a Pull Request using `.github/PULL_REQUEST_TEMPLATE/shard_result.md`. CI checks every hash and bound automatically; `@jkbennitt` reviews and merges.

---

## Path B — Run a GPU Shard (Free Google Colab / Kaggle)

1. Open [notebooks/colab/run_gpu_shard.ipynb](../notebooks/colab/run_gpu_shard.ipynb) in Google Colab (**Runtime -> Change runtime type -> T4/L4/A100 GPU**) or Kaggle.
2. In Cell 1, select `SHARD_MANIFEST` (`phase5_boltz2_all46.json` or `phase5_openmm_popc.json`) and set your `GITHUB_HANDLE`.
3. Run Cells 1–5 in order. The notebook downloads the prebuilt Linux `cannabis-onc` binary, checks weight/MSA SHA-256 pins, executes the shard with fixed seeds, seals `result_bundle.json`, runs `verify-shard-results`, and saves `/content/shard_submission.zip`.
4. Download `shard_submission.zip`, extract it into `data/submissions/shards/<shard_id>/<submission_id>/` in your fork, and open a Pull Request using the `shard_result.md` template.

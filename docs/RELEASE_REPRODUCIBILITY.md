# Release Binaries, External Tools & Reproducibility

## 1. Prebuilt Release Matrix & Tag Convention

Every dated release tag matching `gate*-*`, `phase*-*`, or `launch-kit-*` via [.github/workflows/release.yml](../.github/workflows/release.yml) builds `cannabis-onc` in `--release --locked` mode with `rustc 1.100.1` across five targets and attaches both standalone binaries and self-contained bundle archives plus `SHA-256SUMS`:

| Tag Prefix Pattern | Canonical Format | Examples |
| --- | --- | --- |
| `gate*-*` | `gate<N>-YYYY-MM-DD` (optional `-<suffix>`) | `gate1-2026-12-06`, `gate3-2026-12-11` |
| `phase*-*` | `phase<N>-YYYY-MM-DD` (optional `-<suffix>`) | `phase4-2026-12-07`, `phase5-2026-12-08` |
| `launch-kit-*` | `launch-kit-YYYY-MM-DD` (optional `-<suffix>`) | `launch-kit-2026-12-12` |

### Non-Clobbering Upload, Idempotency & Backfill

1. **Existing Release (Curated Notes Preserved):** When a GitHub Release already exists for the pushed tag, `checksums-and-release` runs `gh release upload <tag> release-assets/* --clobber` to attach or refresh all 10 binary/bundle files plus `SHA-256SUMS` without altering the release title or curated notes body. Re-running the workflow on the same tag refreshes assets idempotently.
2. **Draft Protection & Minimal Fallback:** If only an unpublished draft release exists for the tag, the job fails explicitly so the maintainer publishes the draft notes first. Only when no release exists at all does the job create a minimal release with static notes (`--notes ...`; never `--generate-notes`).
3. **Manual Dry-Run & Tag Backfill (`workflow_dispatch`):** Running `Release Binaries` with `upload_to_release=false` (default) builds workflow artifacts labeled with `release_tag` without publishing a release. Running with `release_tag=<existing-dated-tag>` and `upload_to_release=true` checks out `refs/tags/<existing-dated-tag>`, rebuilds all 5 targets, and attaches verified assets to that release via the same `--clobber` path.

| Target Triple | Runner OS | Linking | Standalone Binary | Self-Contained Bundle |
| --- | --- | --- | --- | --- |
| `x86_64-unknown-linux-musl` | `ubuntu-24.04` | Static (`musl` + `+crt-static`) | `cannabis-onc-<tag>-x86_64-unknown-linux-musl` | `cannabis-onc-<tag>-x86_64-unknown-linux-musl.tar.gz` |
| `aarch64-unknown-linux-musl` | `ubuntu-24.04-arm` | Static (`musl` + `+crt-static`) | `cannabis-onc-<tag>-aarch64-unknown-linux-musl` | `cannabis-onc-<tag>-aarch64-unknown-linux-musl.tar.gz` |
| `aarch64-apple-darwin` | `macos-15` | Portable macOS arm64 | `cannabis-onc-<tag>-aarch64-apple-darwin` | `cannabis-onc-<tag>-aarch64-apple-darwin.tar.gz` |
| `x86_64-apple-darwin` | `macos-15-intel` | Portable macOS x86_64 | `cannabis-onc-<tag>-x86_64-apple-darwin` | `cannabis-onc-<tag>-x86_64-apple-darwin.tar.gz` |
| `x86_64-pc-windows-msvc` | `windows-2022` | Static CRT (`+crt-static`) | `cannabis-onc-<tag>-x86_64-pc-windows-msvc.exe` | `cannabis-onc-<tag>-x86_64-pc-windows-msvc.zip` |

## 2. External Tool Resolution (`AutoDock Vina 1.2.7`, `Apache-2.0`)

`cannabis-onc` handles external compute tools explicitly by shard type:

- **CPU docking shards (`auto_dock_vina`):** `cannabis-onc` is a pure-Rust driver that invokes the official C++ `AutoDock Vina 1.2.7` executable (`Apache-2.0`, [.licenses/autodock_vina_LICENSE.txt](../.licenses/autodock_vina_LICENSE.txt)). Each release bundle archive ships the exact SHA-256-verified `vina` binary alongside `cannabis-onc`, so unpacking the archive requires zero extra downloads. If you download the standalone `cannabis-onc` binary instead, run `cannabis-onc shard fetch-vina` to fetch and SHA-256 verify the pinned official `v1.2.7` binary into your local cache (`~/.cache/cannabis-onc/tools/` on Linux/macOS, `%LOCALAPPDATA%\cannabis-onc\tools\` on Windows), or pass `--binary <path>`.
- **GPU co-folding & MD shards (`boltz2_mit`, `open_mm_sage`):** These require CUDA/MPS Python toolchains (`Boltz-2 2.2.1` MIT, `OpenMM 8.6.1` + `OpenFF Sage 2.2.0`) and are cleanly routed to [notebooks/colab/run_gpu_shard.ipynb](../notebooks/colab/run_gpu_shard.ipynb). Running a GPU manifest with `cannabis-onc shard run` prints an explicit pointer to the GPU notebook rather than pretending the dependency is absent.

Pinned `forlilab/AutoDock-Vina` `v1.2.7` (`Apache-2.0`) binaries in [data/config/volunteer_shard_pins.json](../data/config/volunteer_shard_pins.json):

| Platform | Upstream Asset | Size (bytes) | SHA-256 |
| --- | --- | ---: | --- |
| `linux-x86_64` | `vina_1.2.7_linux_x86_64` | 4,056,088 | `f31f774f723bba7bbe6e9d1c47577020eea9a8da16424284c043d22593570644` |
| `linux-aarch64` | `vina_1.2.7_linux_aarch64` | 4,414,616 | `d30c18a7d5f6f8ea9146e1cbc0aa7ade0bbb105b54ece08b4e5a7fa53edb6c62` |
| `macos-x86_64` | `vina_1.2.7_mac_x86_64` | 1,215,392 | `9f44ccbb163223613283a75d0be53235d9e63f4da08292cb7196144f9838b7f9` |
| `macos-aarch64` | `vina_1.2.7_mac_aarch64` | 1,171,704 | `823c2bbacf26d72183861322345f0a89736aca66c8e81054c66f93af5ad623f1` |
| `windows-x86_64` | `vina_1.2.7_win.exe` | 1,233,920 | `e0c4b2715e0c1a74f6e92d0f3be0328ac97542eafbc111e6b1efad897a73cce5` |

## 3. Verifying `SHA-256SUMS`

Download `SHA-256SUMS` and your target binary or bundle from the GitHub Release page, then verify:

- **Linux:** `sha256sum -c SHA-256SUMS --ignore-missing`
- **macOS:** `shasum -a 256 -c SHA-256SUMS --ignore-missing`
- **Windows (PowerShell):** `(Get-FileHash .\cannabis-onc-<tag>-x86_64-pc-windows-msvc.zip -Algorithm SHA256).Hash.ToLower()` and compare with `SHA-256SUMS`.

## 4. Build Reproducibility & Irreducible Nondeterminism

The release workflow pins `rustc 1.100.1`, `--locked` (`Cargo.lock`), `CARGO_INCREMENTAL=0`, `lto = "thin"`, `codegen-units = 1`, `strip = "symbols"`, `--remap-path-prefix` for workspace and `$CARGO_HOME`, `SOURCE_DATE_EPOCH` from the tagged commit timestamp, zeroed gzip headers (`mtime=0`), and sorted canonical tar/zip entries.

Residual bit-level nondeterminism across rebuilds is documented honestly by platform:

| Target | Expected Reproducibility | Irreducible Nondeterminism Source |
| --- | --- | --- |
| `x86_64-unknown-linux-musl` | High (typically bit-identical given same `rustc 1.100.1` + Ubuntu 24.04 `musl-tools`) | Upstream `musl-libc` / `gcc` system archive updates if runner image updates |
| `aarch64-unknown-linux-musl` | High (same as above) | Upstream `musl-libc` / `gcc` system archive updates if runner image updates |
| `aarch64-apple-darwin`, `x86_64-apple-darwin` | Functional/AST deterministic; binary hashes may vary across Xcode updates | Mach-O `LC_UUID` linker UUIDs, ad-hoc code-signature metadata, and Xcode `libSystem.tbd` SDK minor updates |
| `x86_64-pc-windows-msvc` | Functional/AST deterministic; PE hashes may vary across VS Build Tools updates | PE/COFF linker TimeDateStamp / Rich header & MSVC CRT/Windows SDK updates |

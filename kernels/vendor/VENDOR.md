# Vendored Antigravity Chemistry engine

Apache-2.0. The license text shipped with the plugin is `kernels/vendor/chemistry/LICENSE` (copied to `.licenses/antigravity_chemistry_plugin_LICENSE.txt`). That upstream `LICENSE` file is the standard Apache-2.0 boilerplate with **no named copyright holder**. Upstream skill reference notices are vendored verbatim in `kernels/vendor/chemistry/SKILL_LICENSES.md`.

| Field | Value |
| :--- | :--- |
| Upstream name | Chemistry (`chemistry`) |
| Mirror source (community mirror) | `1pzd/agy-plugins-pack` — **community mirror, NOT a Google-hosted source** ([commit `7ed8bbfd670add1ceb8c048ea5dc614a1a70511a`](https://github.com/1pzd/agy-plugins-pack/tree/7ed8bbfd670add1ceb8c048ea5dc614a1a70511a/plugins/chemistry)) |
| Credit line (`THIRD-PARTY-NOTICES.md:37`) | `` `chemistry` \| Chemistry \| `1.0.2` \| **Google DeepMind** & Science Skill Contributors \| Apache-2.0 \| [google-deepmind/science-skills](https://github.com/google-deepmind/science-skills) \| `LICENSE` · `SKILL_LICENSES.md` `` |
| Version | `1.0.2` (`plugins/chemistry/plugin.json` field `version`) |
| Retrieval date | 2026-12-06 (`SKILL_LICENSES.md` vendored 2026-12-07) |
| Upstream tree SHA-256 (original 13-file slice) | `c29603ab21ae12a493621d9728a89efd40b665ed3862ab0cf8376317aaac55a9` |

`docs/PHASE4_REGENERATION.md` previously said `1.0.3`. That tag is not this tree. `google-deepmind/science-skills` tag `v1.0.3` publishes `plugin.json` version `1.0.0` and does not contain these scripts. The files under `kernels/vendor/chemistry/` were retrieved from the community mirror `1pzd/agy-plugins-pack` (not a Google-hosted source) at the commit above for Chemistry plugin `1.0.2`, after the modifications described below.

The upstream tree SHA-256 is SHA-256 over the original 13 vendored files (`LICENSE` + 12 Python files) in sorted POSIX path order. Each file contributes its relative path as UTF-8, a NUL byte, and the raw SHA-256 digest of the upstream file bytes. `SKILL_LICENSES.md` is archived unmodified from the same mirror commit alongside `LICENSE`.

| Path | Upstream SHA-256 | Vendored copy |
| :--- | :--- | :--- |
| `LICENSE` | `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30` | unmodified (generic Apache-2.0; no named copyright holder) |
| `SKILL_LICENSES.md` | `59e7720129723ea6f21b1bacaaf81a99c868296c0e6bc31e3735d17634bbea29` | unmodified |
| `skills/cheminformatics_core/scripts/descriptors.py` | `0defc47d48d5c6cd87b9e0563d860b0f116c65b77c628f79504cee3af70c5162` | modified |
| `skills/cheminformatics_core/scripts/filter_catalogs.py` | `d2937097795d729ea1d8feef56d522fbb7728b19c22b8a90b746ec6dc5d2068f` | modified |
| `skills/cheminformatics_core/scripts/standardize_physiological_ionization.py` | `e22d2cc14d67c99cd87b9e0567fafef3b2eb171edf8a952b534bee4b542aa46fdfe` | modified |
| `skills/cheminformatics_core/scripts/synthetic_accessibility_scorer.py` | `d9f55d4fc1d012c5f6193036c24c57992158145c1d65ddbf23c5c566ed1abf38` | modified |
| `skills/cheminformatics_ml/scripts/__init__.py` | `a85a47edb4011463fd8cf085a906bbf56ee35fe3b8835b3e1eaf673c0ff7d267` | modified (Apache-2.0 §4(b) header added) |
| `skills/cheminformatics_ml/scripts/congeneric_series_ml.py` | `f19be7eded24111bc2de33755671f32b7f65e7550bd84f7e2dce1bcb068a4561` | modified |
| `skills/cheminformatics_ml/scripts/mmpa_sar_analysis.py` | `1f1cfca4ee510c556a8120d83b426f8a506a3480285eb36a69dfe953be504679` | modified |
| `skills/cheminformatics_ml/scripts/plot_archetypes.py` | `0201c61dcfdeba177fe5ba62d5fc9f11306a9d3e5b9530ca84d3d72d6874704c` | modified |
| `skills/cheminformatics_ml/scripts/predict_potency.py` | `016f7ceb85e831f165daa1ff9cf8b1ad26e144919db1d4d4d405507fcc083adf` | modified |
| `skills/cheminformatics_ml/scripts/scaffold_splitter.py` | `5b39d65f9366556b1736a515ead3f56834d969a55087f18f4038490248d75ac5` | modified |
| `skills/rdkit_general/scripts/compat.py` | `6b9ba5ecd6d90ab399a8b5796644910ac8eaf63d7bb9ea56d0a1ef2c1e284d04` | modified |
| `skills/rdkit_general/scripts/skill_paths.py` | `f699ab5207b1d41b6f1fddeea553527e37d65caa19a36e7980c1270093e58b9e` | modified |

## Modification notice

Every Python source file under `kernels/vendor/chemistry/skills/` (all 12 `.py` files) carries an explicit Apache-2.0 §4(b) modification header (`# Modified from upstream Chemistry plugin 1.0.2; ...`). Compared to the upstream Chemistry plugin `1.0.2` from the community mirror, inline comments were removed from the 11 standalone scripts and each PEP 723 `# /// script` header was re-pinned to exact dependency versions (`requires-python >= 3.11`); `__init__.py` carries the §4(b) modification notice header without code changes. `LICENSE` and `SKILL_LICENSES.md` are unmodified copies from the mirror commit.

`scripts/verify_phase4_integrity.py` pins the vendored SHA-256 of all 12 Python files under `kernels/vendor/chemistry/skills/` as well as `LICENSE` and `SKILL_LICENSES.md`.

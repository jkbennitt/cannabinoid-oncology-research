# Phase 5 3D Structural Selectivity, Docking, Co-Folding & Molecular Dynamics Evidence Dossier

> [!IMPORTANT]
> **Preclinical Research Scope Only (`evidence_tier: in_silico` | `license_lane: permissive_core`):** All Phase 5 energies, poses, Boltz-2 co-folds, and OpenMM trajectories are **in silico computational hypotheses** for experimental wet-lab prioritization. They do not establish biological activity, clinical efficacy, safety, or treatment protocols. Antitumor hypotheses remain strictly separated from supportive care, preclinical models remain separated from clinical studies, and **Gate 3 remains pending maintainer review (`recommended_pick: null`)**. Offline CI verification validates 3D geometry, Parquet pose values, 3D PLIF contacts, license isolation, and SHA-256 digests from committed artifacts rather than rerunning remote servers or GPU engines.

## 1. Stage 5a — Pocket Conservation & Selectivity Mapping (CB2 vs CB1 vs GPR55)

- **Targets (`UniProt` / `AlphaFold DB` / `InterPro`):** `CNR2` (`P34972`, 360 aa), `CNR1` (`P21554`, 472 aa), `GPR55` (`Q9Y2T6`, 319 aa).
- **Sequence & Structural Divergence:** Clustal Omega 1.2.4 pairwise overlap identity CB2 vs CB1 = `42.4%` (Foldseek TM-score `6PT0` vs `5XRA` = `0.9358`, Kabsch Cα RMSD = `2.14 Å`); CB2 vs GPR55 = `19.2%` (Foldseek TM-score `6PT0` vs `9GE2` = `0.7288`).
- **Non-Conserved Orthosteric Selectivity Drivers (`CB2` vs `CB1` / `GPR55`):**

| CB2 Residue | Aligned CB1 | Aligned GPR55 | CB2 Active Pocket (6PT0) | CB2 Inactive Pocket (5ZTY) | Min Dist (Å) |
| --- | --- | --- | --- | --- | ---: |
| `I110` | `L193` | `L96` | true | true | 3.725 |
| `L182` | `I267` | `N171` | true | false | 4.379 |
| `V261` | `L359` | `V242` | true | true | 4.029 |

![CB2 vs CB1 vs GPR55 Orthosteric Pocket Selectivity](figures/phase5_pocket_selectivity_cb2_cb1_gpr55.png)

## 2. Stage 5b — pH 7.4 Protonation, AutoDock Vina Docking & Strain Controls

- **Coverage:** All **46** Phase 4 shortlist candidates + 5 native co-crystallized positive controls + 7 cannabinoid benchmarks + 2 negative decoys (`60` ligands × `5` receptors = `300` AutoDock Vina v1.2.7 dockings via native Rust shard driver).
- **Strain Qualification:** `42/46` shortlist candidates pass the MMFF94s bound-conformational strain filter (`<= 5.0 kcal/mol` low-strain / `<= 8.0 kcal/mol` moderate-caution).

### Redocking Positive Controls & Negative Decoy Discrimination

| Receptor Key | PDB | Native Ligand | Best Vina ΔG (kcal/mol) | Heavy-Atom RMSD (Å) | Status |
| --- | --- | --- | ---: | ---: | --- |
| `CNR2_active_agonist` | `6PT0` | WIN 55,212-2 | -11.72 | 1.908 | PASS |
| `CNR2_inactive_antagonist` | `5ZTY` | AM10257 | -11.11 | 0.551 | PASS |
| `CNR1_active_agonist` | `5XRA` | AM11542 | -12.29 | 0.664 | PASS |
| `CNR1_inactive_antagonist` | `5TGZ` | AM6538 | -12.81 | 0.401 | PASS |
| `GPR55_active_agonist` | `9GE2` | ML184 | -11.15 | 0.673 | PASS |

| Receptor Key | Negative Decoy | Decoy ΔG (kcal/mol) | Native ΔG (kcal/mol) | ΔΔG Gap (kcal/mol) | Status |
| --- | --- | ---: | ---: | ---: | --- |
| `CNR2_active_agonist` | D-glucose | -5.32 | -11.72 | +6.40 | PASS |
| `CNR2_active_agonist` | Urea | -3.31 | -11.72 | +8.41 | PASS |
| `CNR2_inactive_antagonist` | D-glucose | -5.13 | -11.11 | +5.98 | PASS |
| `CNR2_inactive_antagonist` | Urea | -3.10 | -11.11 | +8.01 | PASS |
| `CNR1_active_agonist` | D-glucose | -5.31 | -12.29 | +6.98 | PASS |
| `CNR1_active_agonist` | Urea | -3.27 | -12.29 | +9.02 | PASS |
| `CNR1_inactive_antagonist` | D-glucose | -5.01 | -12.81 | +7.80 | PASS |
| `CNR1_inactive_antagonist` | Urea | -3.87 | -12.81 | +8.94 | PASS |
| `GPR55_active_agonist` | D-glucose | -5.56 | -11.15 | +5.59 | PASS |
| `GPR55_active_agonist` | Urea | -3.23 | -11.15 | +7.92 | PASS |

### Top Per-Context Strain-Qualified Candidates (`in_silico`)

| Candidate | Context Eligibility | CB2 ΔG (kcal/mol) | CB1 ΔG (kcal/mol) | ΔΔG (CB2-CB1) | Strain (kcal/mol) | Driver Contacts | Structural Score |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: |
| `vcan_01482` | BRCA #1, PAAD #1 | -11.52 | -8.74 | -2.78 | 4.91 (low_strain_pass) | ILE110, LEU182, TYR25, VAL261 | 0.8137 |
| `vcan_00845` | BRCA #2, PAAD #2 | -11.48 | -7.34 | -4.14 | 4.33 (low_strain_pass) | LEU182, TYR25, VAL261 | 0.7944 |
| `vcan_05934` | GBM #1 | -11.69 | -9.00 | -2.69 | 0.08 (low_strain_pass) | ILE110, VAL261 | 0.7454 |
| `vcan_01315` | BRCA #3, PAAD #3 | -11.96 | -10.98 | -0.98 | 3.59 (low_strain_pass) | GLU181, ILE110, LEU182, TYR25, VAL261 | 0.7341 |
| `vcan_02677` | BRCA #4, PAAD #4 | -11.36 | -9.27 | -2.09 | 2.25 (low_strain_pass) | ILE110, LEU182, TYR25 | 0.7272 |
| `vcan_02940` | BRCA #5, PAAD #5 | -10.68 | -9.83 | -0.85 | 0.00 (low_strain_pass) | ILE110, LEU182, TYR25, VAL261 | 0.6534 |
| `vcan_04045` | BRCA #6, PAAD #6 | -9.87 | -7.26 | -2.61 | 4.83 (low_strain_pass) | - | 0.6187 |
| `vcan_05897` | BRCA #7, PAAD #7 | -10.27 | -9.39 | -0.88 | 4.07 (low_strain_pass) | ILE110, TYR25, VAL261 | 0.6095 |
| `vcan_02660` | GBM #2 | -10.20 | -10.12 | -0.08 | 2.06 (low_strain_pass) | GLU181, ILE110, LEU182, TYR25 | 0.5849 |
| `vcan_00624` | GBM #3 | -10.26 | -9.61 | -0.66 | 1.43 (low_strain_pass) | ILE110, VAL261 | 0.5603 |
| `vcan_01409` | GBM #4 | -9.69 | -8.80 | -0.88 | 0.00 (low_strain_pass) | ILE110, VAL261 | 0.5588 |
| `vcan_05933` | GBM #5 | -11.50 | -10.98 | -0.52 | 0.88 (low_strain_pass) | ILE110 | 0.5547 |

![Top TCGA-GBM Lead in CB2 Active Pocket](figures/phase5_top_gbm_cb2_complex.png)

![Top Peripheral BRCA/PAAD Lead in CB2 Active Pocket](figures/phase5_top_peripheral_cb2_complex.png)

## 3. Stage 5c — Boltz-2 (MIT) Joint Co-Folding & Native Rust 3D PLIF

- **Engine & License:** `Boltz-2 2.2.1` (`MIT` license, `accelerator=gpu`); **14** complexes co-folded including **5** complexes on the orphan receptor **GPR55** (`gpr55_scoring_weight = 0.0` preserved).
- **GPR55 Docking vs. Co-Folding Caveat:** For the 4 lead candidates on orphan `GPR55`, Boltz-2 ligand poses diverge substantially from rigid AutoDock Vina poses (`3.29–7.05 Å` nearest-heavy-atom RMSD, with `19` steric atom-pair clashes on `GPR55__vcan_01482`); these predictions do **not** provide independent GPR55 pose confirmation (`gpr55_scoring_weight = 0.0`).
- **PLIF Counting Semantics:** Favorable counts (`HB`, `Hyd`, `π`, halogen, salt-bridge) are reported per residue and summed into `total_contacts`; `clash_count` counts individual heavy-atom pairs `< 2.2 Å` (excluded from `total_contacts`, included in detailed `contacts`).

| Complex ID | Target | Ligand | Role | ipTM | Complex pLDDT | Cα RMSD vs Ref (Å) | Vina RMSD (Å) | Rust PLIF (HB / Hyd / π) |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| `CTRL_GPR55_ML184` | `GPR55` | `CTRL_9GE2_A1IKH` | structural_positive_control | 0.882 | 0.869 | 2.42 | - | 2 / 10 / 6 |
| `CTRL_CB2_WIN55212_2` | `CNR2` | `CTRL_6PT0_WI5` | structural_positive_control | 0.990 | 0.852 | 2.55 | - | 2 / 20 / 11 |
| `CNR2__vcan_05934` | `CNR2` | `vcan_05934` | gbm_lead | 0.951 | 0.854 | 3.31 | 1.56 | 0 / 14 / 9 |
| `CNR1__vcan_05934` | `CNR1` | `vcan_05934` | gbm_lead | 0.916 | 0.647 | 1.70 | 2.52 | 0 / 17 / 11 |
| `GPR55__vcan_05934` | `GPR55` | `vcan_05934` | gbm_lead | 0.827 | 0.852 | 2.61 | 3.29 | 2 / 11 / 7 |
| `CNR2__vcan_02660` | `CNR2` | `vcan_02660` | gbm_lead | 0.921 | 0.860 | 3.28 | 1.92 | 1 / 18 / 11 |
| `CNR1__vcan_02660` | `CNR1` | `vcan_02660` | gbm_lead | 0.859 | 0.659 | 1.64 | 1.42 | 1 / 17 / 12 |
| `GPR55__vcan_02660` | `GPR55` | `vcan_02660` | gbm_lead | 0.918 | 0.848 | 2.63 | 4.27 | 5 / 17 / 9 |
| `CNR2__vcan_01482` | `CNR2` | `vcan_01482` | brca_lead | 0.943 | 0.812 | 2.48 | 1.65 | 3 / 16 / 9 |
| `CNR1__vcan_01482` | `CNR1` | `vcan_01482` | brca_lead | 0.951 | 0.662 | 1.64 | 2.62 | 3 / 16 / 11 |
| `GPR55__vcan_01482` | `GPR55` | `vcan_01482` | brca_lead | 0.827 | 0.834 | 2.46 | 7.05 | 3 / 14 / 6 |
| `CNR2__vcan_00845` | `CNR2` | `vcan_00845` | paad_lead | 0.838 | 0.763 | 2.46 | 2.96 | 1 / 14 / 10 |
| `CNR1__vcan_00845` | `CNR1` | `vcan_00845` | paad_lead | 0.846 | 0.636 | 1.49 | 1.81 | 3 / 16 / 11 |
| `GPR55__vcan_00845` | `GPR55` | `vcan_00845` | paad_lead | 0.867 | 0.870 | 2.52 | 5.67 | 5 / 12 / 6 |

![Boltz-2 Co-Folded GPR55 Complex vs Experimental 9GE2](figures/phase5_gpr55_boltz2_cofold.png)

## 4. Stage 5d — OpenMM + OpenFF Sage Molecular Dynamics Stability

- **Protocol & Timescale Caveat:** `amber14-all.xml` protein + `openff-2.2.0.offxml` (OpenFF Sage) ligand in `OBC2_Cutoff1.2nm` implicit solvent (`300 K`, `4 fs` HMR, `RDKit-MMFF94` charges, OpenMM `platform=OpenCL`, non-pocket transmembrane Cα backbone restraint, pocket sidechains & ligand 100% unrestrained). Heuristic pass rule: `mean_ligand_rmsd <= 2.5 Å` and `contact_persistence >= 0.50` over `500 ps`. Because `500 ps` restrained implicit-solvent MD samples local pocket retention rather than microsecond conformational transitions or lipid permeation, passing trajectories represent a **short-timescale pose-retention heuristic**, not long-timescale (`>= 100 ns` explicit POPC bilayer) binding stability.

| Complex ID | Target | Ligand | Role | Prod (ps) | Mean Lig RMSD (Å) | Pocket Cα RMSD (Å) | Contact Persistence | Stable |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| `MD_CTRL_CB2_WIN55212_2` | `CNR2` | `CTRL_6PT0_WI5` | positive_control | 500 | 0.876 ± 0.202 | 0.659 | 94.4% | PASS |
| `MD_CB2_vcan_05934` | `CNR2` | `vcan_05934` | gbm_lead | 500 | 0.939 ± 0.242 | 0.566 | 87.8% | PASS |
| `MD_CB2_vcan_01482` | `CNR2` | `vcan_01482` | peripheral_brca_lead | 500 | 1.376 ± 0.299 | 0.832 | 92.3% | PASS |
| `MD_CB2_vcan_02660` | `CNR2` | `vcan_02660` | gbm_runner_up_lead | 500 | 1.695 ± 0.347 | 0.709 | 91.0% | PASS |
| `MD_CB1_vcan_05934` | `CNR1` | `vcan_05934` | cb1_offtarget_comparison | 500 | 1.223 ± 0.301 | 0.575 | 93.7% | PASS |
| `MD_GPR55_vcan_02660` | `GPR55` | `vcan_02660` | gpr55_cofold_stability | 500 | 1.642 ± 0.472 | 0.725 | 91.6% | PASS |

## 5. Gate 3 Evidence Summary (Maintainer Decision Pending)

- **Gate 3 Status:** `pending_maintainer_review` (`recommended_pick: null`).
- **Oncology Safety & Regimen Compatibility Notes:**
  - *CYP / Efflux Baseline (`1d_openfda_labels_ddi.json`):* Approved cannabinoid class flags `CYP2C9`, `CYP2C19`, `CYP3A4`, `UGT1A9`, `UGT2B7`, `ABCB1` (P-gp), and `ABCG2` (BCRP). Candidates with `cLogP > 3.5` or `MW > 400` carry a lipophilic CYP inhibition screening flag requiring recombinant CYP3A4/2C9 IC50 profiling.
  - *Checkpoint Immunotherapy (`1c_literature_mechanisms_ici.json`):* Observational human studies (PMID `30670598`, PMID `32872248`) and preclinical `CNR2` signaling warrant explicit syngeneic T-cell/macrophage safety controls before any anti-PD-1/PD-L1 combination testing.
  - *Indication-Specific Caveats:* `TCGA-GBM` requires CNS penetration (`CNS MPO >= 4`); `TCGA-BRCA` excludes `HER2+` due to conflicting pro-oncogenic CB2 literature (PMID `25855725`); `TCGA-PAAD` contrasts non-CYP gemcitabine vs CYP3A4/ABCG2-sensitive FOLFIRINOX.
- **Tool, Data & Model License Inventory:**

| Component | Version | License | Isolation / Scope |
| --- | --- | --- | --- |
| `autodock_vina` | `1.2.7` | `Apache-2.0` | Permissive native CLI binary (Rust Command::new) |
| `boltz2` | `2.2.1` | `MIT` | Permissive weights & inference subprocess (uvx) |
| `clustal_omega` | `1.2.4` | `GPL-2.0` | Copyleft GPL-2.0 subprocess-only CLI (Rust Command::new; zero library linking) |
| `foldseek` | `11.b853a93` | `GPL-3.0` | Copyleft GPL-3.0 subprocess-only CLI (Rust Command::new; zero library linking) |
| `gemmi` | `0.7.5` | `MPL-2.0` | Weak-copyleft MPL-2.0 isolated kernel dependency |
| `meeko` | `0.8.0` | `LGPL-2.1` | Weak-copyleft LGPL-2.1 subprocess-only CLI (mk_prepare_ligand.py / mk_export.py; zero Python import) |
| `openbabel` | `3.2.1` | `GPL-2.0` | Copyleft GPL-2.0 subprocess-only CLI (obabel; zero Python import) |
| `openff_toolkit` | `0.18.0` | `MIT` | Permissive MIT + CC-BY 4.0 Sage force-field parameters (isolated kernel) |
| `openmm` | `8.6.1` | `MIT/LGPL-3.0` | MIT core + LGPL-3.0 OpenCL/CUDA runtime plugins (isolated MD kernel) |
| `openmmforcefields` | `0.16.0` | `MIT` | Permissive MIT template generator (isolated MD kernel) |
| `pdbfixer` | `1.12` | `MIT` | Permissive MIT structure preparation (isolated kernels) |
| `pymol_open_source` | `3.2.0.3` | `PyMOL-Open-Source-BSD-Like` | Permissive historical-BSD visualization kernel (isolated uv run) |
| `rdkit` | `2026.03.5` | `BSD-3-Clause` | Permissive BSD-3-Clause cheminformatics kernel |

## 6. Primary Citations & Structural Provenance

- CB2 active cryo-EM (`6PT0`, WIN 55,212-2; `6KPF`, AM12033) and inactive crystal (`5ZTY`, AM10257): RCSB PDB.
- CB1 active crystal (`5XRA`, AM11542) and inactive crystal (`5TGZ`, AM6538): RCSB PDB.
- GPR55 cryo-EM (`9GE2`, ML184; `8ZX5`, AM251; `8ZX4`, LPI) and AlphaFold DB (`AF-Q9Y2T6-F1`): RCSB PDB & EBI AlphaFold DB.
- Clinical ICI observational cohorts: Taha et al. (2019, PMID `30670598`), Bar-Sela et al. (2020, PMID `32872248`).
- HER2+ CB2 subtype stratification caveat: Pérez-Gómez et al. (2015, PMID `25855725`).

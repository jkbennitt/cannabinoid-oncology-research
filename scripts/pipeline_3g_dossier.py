#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from common_provenance import CURATED_DIR, REPO_ROOT


def fmt_num(val: float | None, places: int = 1) -> str:
    if val is None:
        return "—"
    return f"{val:.{places}f}"


def fmt_target(row: dict[str, Any]) -> str:
    t = row["best_human_pd_target"]
    v = row["best_human_pd_nm"]
    if t is None or v is None:
        non_panel = row["pharmacodynamic_targets"]
        if non_panel:
            k, info = next(iter(non_panel.items()))
            return f"{k} ({info['median_nm']:.1f} nM)"
        return "—"
    return f"{t} ({v:.2f} nM)"


def build_dossier(curated_dir: Path) -> str:
    d3a_t = json.loads((curated_dir / "3a_target_pocket_context.json").read_text(encoding="utf-8"))
    d3b = json.loads((curated_dir / "3b_bioactivity_curated.json").read_text(encoding="utf-8"))
    d3b_ser = json.loads((curated_dir / "3b_chembl_congeneric_series.json").read_text(encoding="utf-8"))
    d3d = json.loads((curated_dir / "3d_synthesis_precedents.json").read_text(encoding="utf-8"))
    d3e = json.loads((curated_dir / "3e_msms_chemotyping.json").read_text(encoding="utf-8"))
    d3f = json.loads((curated_dir / "3f_gate2_filter_results.json").read_text(encoding="utf-8"))

    summ = d3f["summary"]
    periph = d3f["peripheral_indication_comparison"]
    qcomp = periph["quantitative_comparison"]
    paad = qcomp["TCGA-PAAD"]
    brca = qcomp["TCGA-BRCA"]
    cellular_evidence = d3f["cellular_rescue_si_evidence"]
    if cellular_evidence["records_with_rescue_and_si_gt_3"] == 0:
        cellular_branch_note = (
            "No curated cell-line IC50 has both antagonist/KO rescue and matched normal-cell SI > 3; "
            "Gate 2 branch (b) is unexercised in the data and the advanceable shortlist is receptor-potency only."
        )
    else:
        cellular_branch_note = (
            f"{cellular_evidence['records_with_rescue_and_si_gt_3']} curated cell-line IC50 records have "
            f"rescue and SI > 3; {cellular_evidence['records_passing_cellular_branch']} pass the cellular branch."
        )
    pick_label = periph["recommended_pick"] if periph["recommended_pick"] else "None (within sensitivity band — maintainer decides)"

    lines: list[str] = [
        "# Gate 2 Specificity & Artifact Filter Dossier (Phase 3)",
        "",
        "> **Research-Use-Only Guardrail:** This dossier is a computational pharmacology, cheminformatics, and medicinal-chemistry evidence synthesis for preclinical hypothesis generation and wet-lab collaborator planning. It does not establish clinical efficacy or provide clinical care guidance. All tables strictly separate **(1) direct antitumor mechanisms vs. supportive/palliative care** and **(2) in vitro / animal preclinical findings vs. human clinical or pharmacovigilance data**. All `PermissiveCore` artifacts reside under Apache-2.0 (code) / CC-BY 4.0 (curated data); zero `exploratory_noncommercial/` outputs or copyrighted PDFs are committed.",
        "",
        "## 1. Executive Gate 2 Summary & Peripheral Indication Comparison",
        "",
        "- **CNS Track (Hard-Locked at Gate 1):** `TCGA-GBM` (`MONDO:0018177`), carried forward unchanged (`status: locked`).",
        f"- **Peripheral Track (Unlocked — Within Band):** `disposition: {periph['disposition']}`, `recommended_pick: {pick_label}`. `TCGA-PAAD` and `TCGA-BRCA` remain within +/-{periph['sensitivity_band_5comp_points']:.1f} points on Gate 1 safety-adjusted score (`{paad['gate1_5comp_with_safety']:.2f}` vs. `{brca['gate1_5comp_with_safety']:.2f}`). Per-metric leaders are `{periph['gate1_4comp_leader']}` for Gate 1 4-component (`{brca['gate1_4comp_no_safety']:.2f}` vs. `{paad['gate1_4comp_no_safety']:.2f}`), `{periph['gate1_5comp_leader']}` for Gate 1 5-component (`{paad['gate1_5comp_with_safety']:.2f}` vs. `{brca['gate1_5comp_with_safety']:.2f}`), `{periph['ddi_ici_differentiator_leader']}` for Regimen DDI / 1L ICI compatibility (`{paad['regimen_ddi_compatibility']:.2f}` vs. `{brca['regimen_ddi_compatibility']:.2f}`), `{periph['bulk_rna_leader']}` for bulk TCGA target RNA (`{paad['bulk_tcga_rna_subscore']:.4f}` vs. `{brca['bulk_tcga_rna_subscore']:.4f}`), and `{periph['in_vivo_rescue_leader']}` for in vivo antagonist-rescued library studies (`{brca['in_vivo_antagonist_rescue_library_count']}` vs. `{paad['in_vivo_antagonist_rescue_library_count']}`)."

        f"- **Gate 2 Compound Filtering ({summ['named_total']} Named Compounds, Strict Direct-Affinity + Cellular Rules):** **{summ['named_advance_leads']}** advancing agonist/modulator leads + **{summ['named_advance_reference_probes']}** advancing wet-lab reference antagonist probes + **{summ['named_discard']}** discarded (`Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme` <= 1,000 nM at a human 17-panel target and `0` PAINS alerts; functional `IC50_receptor` does not bypass the cellular gate).",
        f"- **Cellular Assay Gate ({summ['cellular_records_total']} Curated Tumor `IC50_cell` Assays):** **{summ['cellular_records_pass']}** pass and **{summ['cellular_records_reject']}** discard (all {summ['cellular_records_reject']} curated `IC50_cell` cytotoxicity measurements sit in the 14.6–26.7 µM lipophilic artifact band lacking antagonist/KO rescue and matched normal-cell selectivity index > 3).",
        f"- **Cellular Branch (b) Evidence:** {cellular_branch_note}",
        f"- **ChEMBL Congeneric Series (`CNR2` / `CNR1` / `GPR55` / `TRPV1`):** **{d3b_ser['total_curated_measurements']}** WT human exact measurements across **{d3b_ser['unique_compounds']}** unique compounds (`{d3b_ser['paired_cb2_cb1_compound_count']}` paired CB2/CB1 compounds; **{d3b_ser['cb2_selective_le_1000nm_ge_10x_count']}** with CB2 Ki <= 1,000 nM and >= 10x CB2/CB1 selectivity across **{summ['congeneric_series_cb2_selective_scaffolds']}** scaffolds with n >= 15). Of the top 50 CB2-selective series representatives, **{summ['top50_cb2_series_advance']}** pass Gate 2 (**{summ['top50_cb2_series_advance_cns_mpo_ge_4']}** achieve `CNS MPO >= 4.0`) and **{summ['top50_cb2_series_discard_pains']}** are discarded for PAINS alerts.",
        "",
        "### A. Quantitative Peripheral Cohort Comparison (`TCGA-PAAD` vs. `TCGA-BRCA`, Within Sensitivity Band)",
        "",
        "| Criterion | `TCGA-PAAD` | `TCGA-BRCA` | Provenance |",
        "| :--- | :--- | :--- | :--- |",
        f"| Gate 1 Score (4-comp / 5-comp w/ Safety) | {paad['gate1_4comp_no_safety']:.2f} / **{paad['gate1_5comp_with_safety']:.2f}** | **{brca['gate1_4comp_no_safety']:.2f}** / {brca['gate1_5comp_with_safety']:.2f} | `2e_gate1_ranking_table.json` |",
        f"| Regimen DDI & 1L ICI Compatibility (Primary Differentiator) | **{paad['regimen_ddi_compatibility']:.2f}** (non-CYP gemcitabine clearance; 1L ICI MSI-H/dMMR subset only) | {brca['regimen_ddi_compatibility']:.2f} (paclitaxel/tamoxifen/everolimus CYP/P-gp DDI; higher 1L PD-L1+ TNBC ICI overlap) | `1d_openfda_*`, `1c_literature_*` |",
        f"| Bulk TCGA Target RNA Subscore (`CNR2` p90 / `GPR55` / `TRPV2` / `PPARG` RSEM) | **{paad['bulk_tcga_rna_subscore']:.4f}** (**{paad['tcga_cnr2_p90_rsem']:.2f}** / **{paad['tcga_gpr55_med_rsem']:.2f}** / **{paad['tcga_trpv2_med_rsem']:.2f}** / **{paad['tcga_pparg_med_rsem']:.2f}**) | {brca['bulk_tcga_rna_subscore']:.4f} ({brca['tcga_cnr2_p90_rsem']:.2f} / {brca['tcga_gpr55_med_rsem']:.2f} / {brca['tcga_trpv2_med_rsem']:.2f} / {brca['tcga_pparg_med_rsem']:.2f}) | `2d_somatic_tcga_cbioportal.json` |",
        "| Pathway/Axis Count Use | Curated coverage only; no cohort axis-count comparison | Curated coverage only; no cohort axis-count comparison | Not a systematic review; see per-study audit below |",
        f"| In Vivo Antagonist-Rescued Library Compound Studies | {paad['in_vivo_antagonist_rescue_library_count']} | **{brca['in_vivo_antagonist_rescue_library_count']}** (`PMID:19887554`: JWH-133 + SR144528) | `3b_bioactivity_curated.json` |",
        "| Subtype & Mechanistic Caveats | `PMID:30061636` GPR55 is pro-tumorigenic LOF (opposite direction to CB2 agonism); FOLFIRINOX irinotecan CYP3A4/ABCG2 DDI note | Scoped to **HER2+ breast cancer** only: `PMID:25855725` HER2–CB2 pro-oncogenic crosstalk & heteromers, whereas `PMID:20649976` shows THC/JWH-133 agonist inhibition in `MMTV-neu` | `PMID:30061636`, `PMID:25855725`, `PMID:20649976` |",
        "",
        "### B. Preclinical Pathway & Evidence-Tier Audit (`TCGA-PAAD` vs. `TCGA-BRCA`; Curated Studies, Not a Systematic Review)",
        "",
        "| Cohort | Study (`PMID`) | Evidence Tier | Axis & Direction | In Vitro / In Vivo Rescue | Library Compound | Key Experimental Finding |",
        "| :--- | :--- | :---: | :--- | :---: | :---: | :--- |",
    ]

    for entry in d3b["preclinical_pathway_evidence"]:
        cids = ", ".join(entry["compound_ids"]) if entry["compound_ids"] else "None (non-library)"
        lines.append(
            f"| `{entry['tumor_cohort']}` | `{entry['provenance']['source_id']}` ({entry['year']}) | `{entry['evidence_tier']}` | "
            f"`{entry['target_axis']}` (`{entry['mechanism_direction']}`) | "
            f"{entry['in_vitro_rescue_verified']} / {entry['in_vivo_rescue_verified']} | "
            f"{cids} | {entry['model_summary']} |"
        )

    lines.extend(
        [
            "",
            "**Count interpretation:** `target_axes_evidenced`, `in_vivo_pathway_studies_count`, and `in_vitro_rescue_studies_count` are curation-coverage metadata, not systematic-review effect estimates, and are not used as comparative evidence in the peripheral decision. The specific antagonist-rescued library-study count remains a separate, study-level field.",
            "",
            "---",
            "",
            "## 2. 4-Tier Stereochemical Compound Library & Gate 2 Verdicts (All 31 Compounds)",
            "",
            "| Compound | Tier | Chiral InChIKey | CID / ChEMBL | pH 7.4 q | cLogP | CNS MPO | PAINS/Brenk | Best Strict Target (Median) | CB2/CB1 | Gate 2 Verdict |",
            "| :--- | :--- | :--- | :--- | ---: | ---: | ---: | :---: | :--- | ---: | :--- |",
        ]
    )

    for r in d3f["named_compound_decisions"]:
        sel = f"{r['cb2_over_cb1_selectivity']:.2f}x" if r["cb2_over_cb1_selectivity"] is not None else "—"
        ids = f"{r['pubchem_cid']} / `{r['chembl_id']}`"
        lines.append(
            f"| {r['name']} | `{r['tier']}` | `{r['inchikey']}` | {ids} | "
            f"{r['ph74_formal_charge']} | {r['clogp']:.2f} | {r['cns_mpo']:.2f} | "
            f"{r['pains_alerts']}/{r['brenk_alerts']} | {fmt_target(r)} | {sel} | **{r['verdict']}** |"
        )

    lines.extend(
        [
            "",
            "**Stereochemical, Assay-Rule & ADMET Positive/Negative Controls:**",
            "- `(-)-trans-Δ9-THC` (`CYQFCXCEBYINGO-IAGOWNOFSA-N`) vs. `(-)-trans-Δ8-THC` (`HCAWPGARWVBULJ-IAGOWNOFSA-N`): identical formula `C21H30O2`, distinct canonical chiral SMILES and InChIKeys.",
            "- `(-)-trans-Δ9-THC` vs. synthetic `(+)-trans-Δ9-THC` (`CYQFCXCEBYINGO-IRXDYDNUSA-N`): identical connectivity block (`CYQFCXCEBYINGO`), distinct stereo block.",
            "- `THCA-A`, `CBDA`, `CBGA` vs. decarboxylated neutrals: distinct InChIKeys, exact `+43.9898 Da` CO2 delta, and pH 7.4 anionic charge `-1` vs. `0` for neutral phytocannabinoids.",
            "- Rhodanine PAINS positive control (`O=C1NC(=S)SC1=Cc2ccccc2`) triggered 1 PAINS alert (`ene_rhod_A(235)`), whereas all 31 named library compounds had `0` PAINS alerts.",
            "- **THCA-A Caveat & Strict Direct-Target Discard (`PMID:28861508`):** ChEMBL entries (`CHEMBL4422692`) reporting `hCB1 Ki = 24 nM` / `hCB2 Ki = 56 nM` were flagged and excluded because McPartland et al. (2017) demonstrated ~2% Δ9-THC decarboxylation contamination in a certified THCA-A reference standard (yielding apparent `hCB1 Ki ≈ 3.1 µM`, `hCB2 Ki ≈ 12.5 µM`, with the authors concluding true THCA-A affinity is even weaker). With functional `IC50_receptor` (`TRPM8` `150 nM`, `PPARG` `470 nM`) reverted out of the direct-affinity pass rule (`Ki`/`Kd`/`EC50_receptor`/`IC50_enzyme`), `THCA-A` is **`discard`** at Gate 2.",
            "",
            "---",
            "",
            "## 3. Advancing Shortlist by Track & ChEMBL Congeneric Series",
            "",
            "### A. Peripheral CB2-Selective Agonist Track (`TCGA-PAAD` / `TCGA-BRCA`) & CNS Optimization Targets",
            "",
            "| Lead / Benchmark | Human `CNR2` (nM) | Human `CNR1` (nM) | CB2/CB1 Selectivity | CNS MPO | SA Score | PubChem Vendors | Track & Next-Phase Role |",
            "| :--- | ---: | ---: | ---: | ---: | ---: | :---: | :--- |",
        ]
    )

    for r in d3f["named_compound_decisions"]:
        if r["verdict"] == "advance" and r["best_human_pd_target"] == "CNR2":
            sel = f"{r['cb2_over_cb1_selectivity']:.2f}x" if r["cb2_over_cb1_selectivity"] is not None else "—"
            vend = "Yes" if r["has_pubchem_chemical_vendors"] else "No (custom)"
            lines.append(
                f"| {r['name']} | {fmt_num(r['cb2_median_nm'], 2)} | {fmt_num(r['cb1_median_nm'], 2)} | "
                f"{sel} | {r['cns_mpo']:.2f} | {r['sa_score']:.2f} | {vend} | `{r['track']}` |"
            )

    lines.extend(
        [
            "",
            "### B. Dual CNS / Peripheral Non-CB1/CB2 & Phytocannabinoid Shortlist + Wet-Lab Antagonist Probes",
            "",
            "- **Dual-Track Phytocannabinoids (Strict Direct Targets <= 1,000 nM):** `(-)-CBD` (`CNR2` 372.0 nM, `GPR55` EC50 445.0 nM; ADME flags `CYP2C19` 790 nM, `CYP3A4` 1,000 nM, `CYP2C9` 5,600 nM), `(-)-CBDV` (`GPR55` 400.0 nM, `TRPA1` 420.0 nM, `CNR2` 574.0 nM, `25.63x` CB2/CB1; `CYP2C19` 1,400 nM), `(-)-trans-Δ9-THCV` (`CNR2` 62.9 nM, `CNR1` 75.4 nM, `TRPA1` 785.0 nM, `TRPV1` 850.0 nM, `GPR55` 880.0 nM), `CBG` (`TRPA1` 700.0 nM, `CNR1` 828.5 nM, `CNR2` 880.0 nM), `CBC` (`TRPA1` 90.0 nM, `CNR2` 257.0 nM, `CNR1` 710.0 nM), `CBN` (`CNR1` 87.5 nM, `CNR2` 96.0 nM, `TRPA1` 180.0 nM).",
            f"- **GBM CNS MPO Optimization Gap:** None of the {summ['named_advance_leads']} advancing named leads achieve `CNS MPO >= 4.0` (range `2.93–3.50`, limited by `cLogP > 5.0`), whereas **{summ['top50_cb2_series_advance_cns_mpo_ge_4']} of the {summ['top50_cb2_series_advance']}** passing ChEMBL CB2-selective series compounds achieve `CNS MPO >= 4.0` (up to `5.08`), making `cLogP` reduction and `CNS MPO` elevation primary Phase 4 MMPA objectives for `TCGA-GBM`.",
            "- **Wet-Lab Reference Antagonist / Rescue Probes (`advance_reference_probe`):** `SR141716A` (`CNR1` 6.18 nM, `CYP2C9` 5.3 nM flag), `SR144528` (`CNR2` 5.40 nM, `80.93x` CB2-selective), and `AM630` (`CNR2` 31.20 nM, `165.13x` CB2-selective).",
            "",
            "### C. Top ChEMBL CB2-Selective Scaffolds for Phase 4 QSAR / MMPA",
            "",
            "| Exemplar ChEMBL ID | Murcko Scaffold SMILES | Paired N | Potent Selective N | Median CB2 Ki (nM) | Median CB2/CB1 | Year Span |",
            "| :--- | :--- | ---: | ---: | ---: | ---: | :--- |",
        ]
    )

    for sc in d3b_ser["top_cb2_selective_scaffolds"][:10]:
        lines.append(
            f"| `{sc['exemplar_chembl_id']}` | `{sc['murcko_scaffold_smiles']}` | "
            f"{sc['paired_compound_count']} | {sc['potent_selective_count']} | "
            f"{sc['median_cnr2_ki_nm']:.2f} | {sc['median_cb2_over_cb1_selectivity']:.1f}x | "
            f"{sc['min_year']}–{sc['max_year']} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            f"## 4. Curated Tumor Cellular `IC50_cell` Assays (All {summ['cellular_records_reject']}/{summ['cellular_records_total']} Rejected) & Unqualified Named Compounds",
            "",
            "| Record / Compound | Cohort / Assay | Measured Value (nM) | Antagonist/KO Rescue | Normal-Cell SI | Gate 2 Verdict | Reason & Provenance |",
            "| :--- | :--- | ---: | :---: | :---: | :--- | :--- |",
        ]
    )

    for c in d3f["cellular_artifact_and_rescue_decisions"]:
        lines.append(
            f"| {c['compound_name']} (`{c['cell_line']}`) | `{c['tumor_cohort']}` / `{c['assay_type']}` | "
            f"{c['value_nm']:.1f} | {c['antagonist_or_ko_verified']} | "
            f"{fmt_num(c['normal_cell_selectivity_index'], 1)} | **{c['verdict']}** | {c['reason']} (`{c['source_id']}`) |"
        )

    lines.extend(
        [
            "",
            f"- **Named Library Discards ({summ['named_discard']}/{summ['named_total']}):** `THCA-A`, `CBDA`, `CBGA`, `11-OH-Δ9-THC`, `11-COOH-Δ9-THC`, `7-OH-CBD`, `7-COOH-CBD`, `α-humulene`, `D-limonene`, `(R)-(-)-linalool`, `(+)-α-pinene`, `Cannflavin A`, `Cannflavin B`, `Cannflavin C`. Note that `Cannflavin A` (`mPGES-1 IC50 = 1,800 nM`, `KMO IC50 = 29,400 nM`) and `Cannflavin B` (`mPGES-1 IC50 = 3,700 nM`) exceed the `1,000 nM` Gate 2 target threshold (`PMID:32858172`, `PMID:36290320`), and `11-OH-Δ9-THC` lacks an absolute WT human nM Ki in ChEMBL despite ~1.5-fold relative CB1 affinity vs. THC (`PMID:32810571`).",
            "",
            "---",
            "",
            "## 5. Human Pocket Structural Context (`CNR2`, `CNR1`, `GPR55`, `TRPV1`)",
            "",
            "| Symbol | UniProt | ChEMBL Target | Experimental PDB Entries | Representative InterPro Signatures |",
            "| :--- | :--- | :--- | ---: | :--- |",
        ]
    )

    for t in d3a_t["targets"]:
        if t["pocket_context_queried"]:
            iprs = ", ".join(f"{d['accession']} ({d['name']})" for d in t["interpro_domains"][:3])
            lines.append(
                f"| `{t['symbol']}` | `{t['uniprot_accession']}` | `{t['chembl_target_id']}` | "
                f"{t['pdb_total_entries']} | {iprs} |"
            )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 6. Synthesis Precedents, Decarboxylation Stoichiometry & Optional LC-MS/MS Status",
            "",
            f"- **Thermal Decarboxylation Routes (Atom-Conserved + Chiral Retention Verified):** All {d3d['summary']['decarboxylation_routes_conserved']}/3 (`THCA-A -> (-)-trans-Δ9-THC + CO2`, `CBDA -> (-)-CBD + CO2`, `CBGA -> CBG + CO2`) passed strict heavy-atom and hydrogen stoichiometry (`ΔC=0, ΔH=0, ΔO=0`) with stereocenter retention.",
            f"- **ORD v2 & Patent Precedents:** Evaluated {d3d['summary']['targets_evaluated']} synthesis targets; **{d3d['summary']['targets_with_ord_hits']}** returned ORD/USPTO reaction precedents (`SR141716A` 8 hits, `GW405833` 2 hits, `(-)-trans-Δ9-THC` 10 hits, `(-)-CBD` 5 hits, `CBG` 2 hits) and **{d3d['summary']['targets_with_patent_xrefs_or_hits']}** carried verified patent cross-references (`PubChem PatentID` / Google Patents).",
            f"- **Optional Extract LC-MS/MS Chemotyping:** `{d3e['status']}` (`spectra_files_detected = {d3e['spectra_files_detected']}`). {d3e['message']} RDKit theoretical `[M+H]+` and `[M-H]-` precursor masses for all 31 compounds are stored in `data/curated/3e_msms_chemotyping.json`.",
            "",
            "---",
            "",
            "## 7. References",
            "",
            "1. Gertsch J, Leonti M, Raduner S, et al. Beta-caryophyllene is a dietary cannabinoid. *Proceedings of the National Academy of Sciences of the United States of America*. 2008. https://pubmed.ncbi.nlm.nih.gov/18574142/ doi:10.1073/pnas.0803601105",
            "2. McPartland JM, MacDonald C, Young M, Grant PS, Furkert DP, Glass M. Affinity and Efficacy Studies of Tetrahydrocannabinolic Acid A at Cannabinoid Receptor Types One and Two. *Cannabis and cannabinoid research*. 2017. https://pubmed.ncbi.nlm.nih.gov/28861508/ doi:10.1089/can.2016.0032",
            "3. Erridge S, Mangal N, Salazar O, Pacchetti B, Sodergren MH. Cannflavins - From plant to patient: A scoping review. *Fitoterapia*. 2020. https://pubmed.ncbi.nlm.nih.gov/32858172/ doi:10.1016/j.fitote.2020.104712",
            "4. Puopolo T, Chang T, Liu C, et al. Gram-Scale Preparation of Cannflavin A from Hemp (*Cannabis sativa* L.) and Its Inhibitory Effect on Tryptophan Catabolism Enzyme Kynurenine-3-Monooxygenase. *Biology*. 2022. https://pubmed.ncbi.nlm.nih.gov/36290320/ doi:10.3390/biology11101416",
            "5. Carracedo A, Gironella M, Lorente M, et al. Cannabinoids induce apoptosis of pancreatic tumor cells via endoplasmic reticulum stress-related genes. *Cancer research*. 2006. https://pubmed.ncbi.nlm.nih.gov/16818650/ doi:10.1158/0008-5472.CAN-06-0169",
            "6. Ferro R, Adamska A, Lattanzio R, et al. GPR55 signalling promotes proliferation of pancreatic cancer cells and tumour growth in mice, and its inhibition increases effects of gemcitabine. *Oncogene*. 2018. https://pubmed.ncbi.nlm.nih.gov/30061636/ doi:10.1038/s41388-018-0390-1",
            "7. Qamri Z, Preet A, Nasser MW, et al. Synthetic cannabinoid receptor agonists inhibit tumor growth and metastasis of breast cancer. *Molecular cancer therapeutics*. 2009. https://pubmed.ncbi.nlm.nih.gov/19887554/ doi:10.1158/1535-7163.MCT-09-0448",
            "8. Pérez-Gómez E, Andradas C, Blasco-Benito S, et al. Role of cannabinoid receptor CB2 in HER2 pro-oncogenic signaling in breast cancer. *Journal of the National Cancer Institute*. 2015. https://pubmed.ncbi.nlm.nih.gov/25855725/ doi:10.1093/jnci/djv077",
            "9. Xiong X, Chen S, Shen J, et al. Cannabis suppresses antitumor immunity by inhibiting JAK/STAT signaling in T cells through CNR2. *Signal transduction and targeted therapy*. 2022. https://pubmed.ncbi.nlm.nih.gov/35383142/ doi:10.1038/s41392-022-00918-y",
            "10. Bar-Sela G, Cohen I, Campisi-Pinto S, et al. Cannabis Consumption Used by Cancer Patients during Immunotherapy Correlates with Poor Clinical Outcome. *Cancers*. 2020. https://pubmed.ncbi.nlm.nih.gov/32872248/ doi:10.3390/cancers12092447",
            "11. Massi P, Vaccani A, Ceruti S, et al. Antitumor effects of cannabidiol, a nonpsychoactive cannabinoid, on human glioma cell lines. *The Journal of pharmacology and experimental therapeutics*. 2004. https://pubmed.ncbi.nlm.nih.gov/14617682/",
            "12. Guan L, Deng X, et al. Cannabidiol Suppresses Glioma Growth and Limits Invasion Partly Through an LOXL2-Associated EMT-Like Program. *BioMed research international*. 2026. https://pubmed.ncbi.nlm.nih.gov/42661582/ doi:10.1155/bmri/6385332",
            "13. Çifçi KU, Çelik AB, et al. The Effect of Cannabidiol on Cancer-Pathway Genes in Doxorubicin-Sensitive and Resistant Breast Cancer Cells. *Pharmaceuticals (Basel, Switzerland)*. 2026. https://pubmed.ncbi.nlm.nih.gov/42075870/ doi:10.3390/ph19040615",
            "14. Aare M, Bagde A, et al. Enhanced oral bioavailability and in vitro evaluation of cannabidiol camel milk-derived exosome formulation in resistant MDA-MB-231 and MDA-MB-468 breast cancer cells. *International journal of pharmaceutics*. 2024. https://pubmed.ncbi.nlm.nih.gov/38914353/ doi:10.1016/j.ijpharm.2024.124375",
            "15. von Bueren AO, Schlumpf M, et al. Delta(9)-tetrahydrocannabinol inhibits 17beta-estradiol-induced proliferation and fails to activate androgen and estrogen receptors in MCF7 human breast cancer cells. *Anticancer research*. 2008. https://pubmed.ncbi.nlm.nih.gov/18383828/",
            "16. Li K, Ge X, et al. Synthesis and antiproliferative activity of CBD aromatic ester derivatives. *Natural product research*. 2025. https://pubmed.ncbi.nlm.nih.gov/39004890/ doi:10.1080/14786419.2024.2369914",
            "17. Karelia D, Corey Z, Wang H, et al. Library Screening and Preliminary Characterization of Synthetic Cannabinoids Against Prostate and Pancreatic Cancer Cell Lines. *Cannabis and cannabinoid research*. 2024. https://pubmed.ncbi.nlm.nih.gov/36880938/ doi:10.1089/can.2022.0270",
            "18. Wiley JL, Barrus DG, Farquhar CE, et al. Sex, species and age: Effects of rodent demographics on the pharmacology of ∆9-tetrahydrocanabinol. *Progress in Neuro-Psychopharmacology and Biological Psychiatry*. 2021. https://pubmed.ncbi.nlm.nih.gov/32810571/ doi:10.1016/j.pnpbp.2020.110064",
            "19. Caffarel MM, Andradas C, Mira E, et al. Cannabinoids reduce ErbB2-driven breast cancer progression through Akt inhibition. *Molecular cancer*. 2010. https://pubmed.ncbi.nlm.nih.gov/20649976/ doi:10.1186/1476-4598-9-196",
            "20. Andradas C, Blasco-Benito S, Castillo-Lluva S, et al. Activation of the orphan receptor GPR55 by lysophosphatidylinositol promotes metastasis in triple-negative breast cancer. *Oncotarget*. 2016. https://pubmed.ncbi.nlm.nih.gov/27340777/ doi:10.18632/oncotarget.10206",
            "21. Elbaz M, Ahirwar D, Xiaoli Z, et al. TRPV2 is a novel biomarker and therapeutic target in triple negative breast cancer. *Oncotarget*. 2018. https://pubmed.ncbi.nlm.nih.gov/30323891/ doi:10.18632/oncotarget.9663",
            "22. Tomko A, O'Leary L, Trask H, et al. Antitumor Activity of Abnormal Cannabidiol and Its Analog O-1602 in Taxol-Resistant Preclinical Models of Breast Cancer. *Frontiers in pharmacology*. 2019. https://pubmed.ncbi.nlm.nih.gov/31611800/ doi:10.3389/fphar.2019.01124",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate dossiers/gate2_specificity_filter.md from Phase 3 JSON outputs.")
    parser.add_argument("--curated-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--output", type=Path, default=REPO_ROOT / "dossiers" / "gate2_specificity_filter.md")
    args = parser.parse_args()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(build_dossier(args.curated_dir), encoding="utf-8")
    print(f"DOSSIER_WRITTEN: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

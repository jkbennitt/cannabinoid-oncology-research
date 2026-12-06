#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    LICENSE_LANE_PERMISSIVE,
    REPO_ROOT,
    stamp_row_provenance,
    utc_now_iso,
)

PHARMACODYNAMIC_CATEGORIES = {"receptor_channel", "endocannabinoid_enzyme"}
ADME_CATEGORIES = {"efflux_transporter", "cyp450_enzyme"}
DIRECT_TARGET_ASSAYS = frozenset({"Ki", "Kd", "EC50_receptor", "IC50_enzyme"})
MOLAR_FACTORS_TO_NM: dict[str, float] = {
    "M": 1e9,
    "mM": 1e6,
    "uM": 1e3,
    "µM": 1e3,
    "μM": 1e3,
    "nM": 1.0,
    "pM": 1e-3,
}

LITERATURE_TARGET_MEASUREMENTS: list[dict[str, Any]] = [
    {
        "compound_id": "b_caryophyllene",
        "target_symbol": "CNR2",
        "assay_type": "Ki",
        "standard_relation": "=",
        "value_nm": 155.0,
        "source_db": "PubMed",
        "source_id": "PMID:18574142",
        "document_year": 2008,
        "notes": "Gertsch et al. 2008 PNAS: (E)-beta-caryophyllene selective hCB2 radioligand Ki = 155 +/- 4 nM.",
    },
    {
        "compound_id": "thca_a",
        "target_symbol": "CNR1",
        "assay_type": "Ki",
        "standard_relation": "=",
        "value_nm": 3100.0,
        "source_db": "PubMed",
        "source_id": "PMID:28861508",
        "document_year": 2017,
        "notes": "McPartland et al. 2017: certified THCA-A reference standard (2% THC contamination) apparent hCB1 Ki ~ 3.1 uM; authors conclude true THCA-A affinity is even weaker (23.5 nM in PMID:25311884 reflects ~2% THC artifact).",
    },
    {
        "compound_id": "thca_a",
        "target_symbol": "CNR2",
        "assay_type": "Ki",
        "standard_relation": "=",
        "value_nm": 12500.0,
        "source_db": "PubMed",
        "source_id": "PMID:28861508",
        "document_year": 2017,
        "notes": "McPartland et al. 2017: certified THCA-A reference standard (2% THC contamination) apparent hCB2 Ki ~ 12.5 uM; authors conclude true THCA-A affinity is even weaker.",
    },
    {
        "compound_id": "cannflavin_a",
        "target_symbol": "MPGES1_NON_PANEL",
        "assay_type": "IC50_enzyme",
        "standard_relation": "=",
        "value_nm": 1800.0,
        "source_db": "PubMed",
        "source_id": "PMID:32858172",
        "document_year": 2020,
        "notes": "Erridge/Werz scoping review: Cannflavin A mPGES-1 cell-free IC50 = 1.8 uM (intact-cell PGE2 IC50 = 700 nM).",
    },
    {
        "compound_id": "cannflavin_b",
        "target_symbol": "MPGES1_NON_PANEL",
        "assay_type": "IC50_enzyme",
        "standard_relation": "=",
        "value_nm": 3700.0,
        "source_db": "PubMed",
        "source_id": "PMID:32858172",
        "document_year": 2020,
        "notes": "Erridge/Werz scoping review: Cannflavin B mPGES-1 cell-free IC50 = 3.7 uM (intact-cell PGE2 IC50 = 700 nM).",
    },
    {
        "compound_id": "cannflavin_a",
        "target_symbol": "KMO_NON_PANEL",
        "assay_type": "IC50_enzyme",
        "standard_relation": "=",
        "value_nm": 29400.0,
        "source_db": "PubMed",
        "source_id": "PMID:36290320",
        "document_year": 2022,
        "notes": "Kynurenine-3-monooxygenase inhibition IC50 = 29.4 uM (SPR Kd = 41 uM).",
    },
    {
        "compound_id": "11_oh_d9_thc",
        "target_symbol": "UGT2B7_NON_PANEL",
        "assay_type": "IC50_enzyme",
        "standard_relation": "=",
        "value_nm": 820.0,
        "source_db": "PubMed",
        "source_id": "PMID:38399297",
        "document_year": 2024,
        "notes": "Human liver microsome UGT glucuronidation Ki,u range 0.82-3.7 uM across CBD/11-OH-THC/THC.",
    },
]

CELLULAR_ONCOLOGY_EVIDENCE: list[dict[str, Any]] = [
    {
        "record_id": "cell_cbd_u87_2004",
        "compound_id": "cbd",
        "tumor_cohort": "TCGA-GBM",
        "cell_line": "U87 / U373 glioma",
        "assay_type": "IC50_cell",
        "value_nm": 25000.0,
        "antagonist_or_ko_verified": False,
        "normal_cell_selectivity_index": None,
        "evidence_tier": "in_vitro",
        "endpoint_class": "antitumor",
        "source_db": "PubMed",
        "source_id": "PMID:14617682",
        "notes": "Massi et al. 2004: 24h MTT IC50 = 25 uM; only partial rescue by SR144528/alpha-tocopherol; exceeds 5 uM Gate 2 cutoff and sits in >10-20 uM lipophilic artifact band.",
    },
    {
        "record_id": "cell_cbd_u87_2026",
        "compound_id": "cbd",
        "tumor_cohort": "TCGA-GBM",
        "cell_line": "U87 glioma (48h)",
        "assay_type": "IC50_cell",
        "value_nm": 26700.0,
        "antagonist_or_ko_verified": False,
        "normal_cell_selectivity_index": None,
        "evidence_tier": "in_vitro",
        "endpoint_class": "antitumor",
        "source_db": "PubMed",
        "source_id": "PMID:42661582",
        "notes": "2026 CCK-8 IC50 = 36.5/26.7/21.4 uM at 24/48/72h; LOXL2 overexpression gave only partial rescue; >10-20 uM artifact band.",
    },
    {
        "record_id": "cell_cbd_mcf7_2026",
        "compound_id": "cbd",
        "tumor_cohort": "TCGA-BRCA",
        "cell_line": "MCF-7 (48h)",
        "assay_type": "IC50_cell",
        "value_nm": 17570.0,
        "antagonist_or_ko_verified": False,
        "normal_cell_selectivity_index": None,
        "evidence_tier": "in_vitro",
        "endpoint_class": "antitumor",
        "source_db": "PubMed",
        "source_id": "PMID:42075870",
        "notes": "2026 MTT 48h IC50 = 17.57 uM (11.41 uM in MCF-7/Adr); lacks antagonist rescue or normal-cell SI; >10-20 uM artifact band.",
    },
    {
        "record_id": "cell_cbd_tnbc_3d_2024",
        "compound_id": "cbd",
        "tumor_cohort": "TCGA-BRCA",
        "cell_line": "MDA-MB-231 DOX-RT 3D spheroid",
        "assay_type": "IC50_cell",
        "value_nm": 25000.0,
        "antagonist_or_ko_verified": False,
        "normal_cell_selectivity_index": None,
        "evidence_tier": "in_vitro",
        "endpoint_class": "antitumor",
        "source_db": "PubMed",
        "source_id": "PMID:38914353",
        "notes": "3D spheroid free CBD IC50 = 25 uM (34.7 uM in MDA-MB-468 RM-RT); >20 uM artifact band.",
    },
    {
        "record_id": "cell_thc_mcf7_2008",
        "compound_id": "d9_thc",
        "tumor_cohort": "TCGA-BRCA",
        "cell_line": "MCF-7 (E2-induced proliferation)",
        "assay_type": "IC50_cell",
        "value_nm": 26000.0,
        "antagonist_or_ko_verified": False,
        "normal_cell_selectivity_index": None,
        "evidence_tier": "in_vitro",
        "endpoint_class": "antitumor",
        "source_db": "PubMed",
        "source_id": "PMID:18383828",
        "notes": "WT MCF-7 IC50 = 26 uM (9 uM in MCF7-AR1); exceeds 5 uM Gate 2 cutoff and lacks receptor rescue.",
    },
    {
        "record_id": "cell_cbd_lps_hepg2_paad_ref",
        "compound_id": "cbd",
        "tumor_cohort": "TCGA-PAAD",
        "cell_line": "HepG2 / AsPC-1 / BxPC-3 free CBD comparator",
        "assay_type": "IC50_cell",
        "value_nm": 14630.0,
        "antagonist_or_ko_verified": False,
        "normal_cell_selectivity_index": None,
        "evidence_tier": "in_vitro",
        "endpoint_class": "antitumor",
        "source_db": "PubMed",
        "source_id": "PMID:39004890",
        "notes": "2025 comparator free CBD IC50 = 14.63 uM (5.32 x 2.75 uM); >10 uM unrescued cellular artifact regime.",
    },
]

PRECLINICAL_PATHWAY_EVIDENCE: list[dict[str, Any]] = [
    {
        "record_id": "paad_carracedo_2006_invitro_rescue",
        "tumor_cohort": "TCGA-PAAD",
        "compound_ids": ["d9_thc"],
        "library_compound_matched": True,
        "target_axis": "CNR2",
        "mechanism_direction": "receptor_agonist",
        "evidence_tier": "in_vitro",
        "in_vitro_rescue_verified": True,
        "in_vivo_rescue_verified": False,
        "model_summary": "MiaPaCa2/Panc1 in vitro apoptosis (SR144528 and ceramide/p8/ATF4/TRB3 siRNA rescue). Full text checked: s.c. MiaPaCa2 xenografts received THC, JWH-133, or vehicle; intrapancreatic MiaPaCa2 tumors received WIN55,212-2 or vehicle. Neither animal arm included antagonist or CB2-KO rescue.",
        "source_db": "PubMed",
        "source_id": "PMID:16818650",
        "doi": "10.1158/0008-5472.CAN-06-0169",
        "year": 2006,
        "fulltext_verified": True,
        "fulltext_source_url": "https://aacrjournals.org/cancerres/article/66/13/6748/526025/Cannabinoids-Induce-Apoptosis-of-Pancreatic-Tumor",
        "notes": "Carracedo et al. 2006 Cancer Res 66:6748-6755, AACR full text checked 2026-12-06: the s.c. MiaPaCa2 arm used THC, JWH-133, or vehicle and the intrapancreatic arm used WIN55,212-2 or vehicle; neither animal arm included SR144528 or CB2-KO rescue. SR144528 and siRNA rescue evidence is in vitro.",
    },
    {
        "record_id": "paad_ferro_2018_gpr55_lof",
        "tumor_cohort": "TCGA-PAAD",
        "compound_ids": ["cbd"],
        "library_compound_matched": True,
        "target_axis": "GPR55",
        "mechanism_direction": "loss_of_function_inhibition",
        "evidence_tier": "in_vivo",
        "in_vitro_rescue_verified": False,
        "in_vivo_rescue_verified": False,
        "model_summary": "KPC PDAC: Gpr55 genetic ablation prolongs survival; separately CBD + gemcitabine prolongs survival ~3x vs vehicle/gemcitabine",
        "source_db": "PubMed",
        "source_id": "PMID:30061636",
        "doi": "10.1038/s41388-018-0390-1",
        "year": 2018,
        "notes": "Ferro et al. 2018 Oncogene: loss-of-function axis (GPR55 is pro-tumorigenic; inhibition is antitumor, opposite to CB2 agonism). Gpr55 genetic ablation survival extension and pharmacological CBD + gemcitabine ~3x survival extension are separate in vivo experiments without a knockout-plus-gemcitabine combination arm.",
    },
    {
        "record_id": "paad_karelia_2024_invitro_screen",
        "tumor_cohort": "TCGA-PAAD",
        "compound_ids": [],
        "library_compound_matched": False,
        "target_axis": "CNR2",
        "mechanism_direction": "receptor_agonist",
        "evidence_tier": "in_vitro",
        "in_vitro_rescue_verified": True,
        "in_vivo_rescue_verified": False,
        "model_summary": "Panc-1 in vitro 48h MTT screen (10 uM); SR144528 abolishes apoptosis induced by non-library (±)5-epi-CP55,940",
        "source_db": "PubMed",
        "source_id": "PMID:36880938",
        "doi": "10.1089/can.2022.0270",
        "year": 2024,
        "notes": "Karelia et al. 2024 in vitro MTT screen: SR144528 abolished Panc-1 apoptosis on (±)5-epi-CP55,940, which is not in the 31-compound Phase 3 library.",
    },
    {
        "record_id": "brca_qamri_2009_invivo_cb2_rescue",
        "tumor_cohort": "TCGA-BRCA",
        "compound_ids": ["jwh_133"],
        "library_compound_matched": True,
        "target_axis": "CNR2",
        "mechanism_direction": "receptor_agonist",
        "evidence_tier": "in_vivo",
        "in_vitro_rescue_verified": True,
        "in_vivo_rescue_verified": True,
        "model_summary": "MDA-MB-231 s.c. flank xenograft: JWH-133 (46%) and WIN-55,212-2 (42%) reduced tumor growth; SR144528 reversed the JWH-133 effect. MDA-MB-231-luc-D3H2LN i.v. lung-metastasis model: JWH-133 and WIN-55,212-2 reduced metastasis and lung nodules, with reversal by CB1/CB2 antagonists including SR144528. MDA-MB-468 was in vitro only. PyMT transgenic mice received JWH-133 without an antagonist arm.",
        "source_db": "PubMed",
        "source_id": "PMID:19887554",
        "doi": "10.1158/1535-7163.MCT-09-0448",
        "year": 2009,
        "fulltext_verified": True,
        "fulltext_source_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4128286/",
        "notes": "Qamri et al. 2009 Mol Cancer Ther, full text PMC4128286 checked 2026-12-06: SR144528 reversal applies to the MDA-MB-231 s.c. tumor-growth arm and the MDA-MB-231-luc-D3H2LN i.v. lung-metastasis arm; MDA-MB-468 was in vitro only; PyMT mice received JWH-133 without an antagonist arm.",
    },
    {
        "record_id": "brca_caffarel_2010_mmtv_neu",
        "tumor_cohort": "TCGA-BRCA",
        "compound_ids": ["d9_thc", "jwh_133"],
        "library_compound_matched": True,
        "target_axis": "CNR2",
        "mechanism_direction": "receptor_agonist",
        "evidence_tier": "in_vivo",
        "in_vitro_rescue_verified": False,
        "in_vivo_rescue_verified": False,
        "model_summary": "ErbB2/HER2-driven MMTV-neu transgenic mice; Δ9-THC and JWH-133 reduce tumor growth, tumor number, and lung metastases via Akt inhibition",
        "source_db": "PubMed",
        "source_id": "PMID:20649976",
        "doi": "10.1186/1476-4598-9-196",
        "year": 2010,
        "notes": "Caffarel et al. 2010 Mol Cancer: Δ9-THC and JWH-133 show in vivo agonist efficacy in ErbB2/HER2+ MMTV-neu mice; 91% of human ErbB2+ breast tumors express CB2.",
    },
    {
        "record_id": "brca_perez_gomez_2015_her2_caveat",
        "tumor_cohort": "TCGA-BRCA",
        "compound_ids": [],
        "library_compound_matched": False,
        "target_axis": "CNR2",
        "mechanism_direction": "receptor_crosstalk_caveat",
        "evidence_tier": "in_vivo",
        "evidence_tier_detail": "mouse_in_vivo_plus_human_observational",
        "endpoint_class": "pro_oncogenic_caveat",
        "in_vitro_rescue_verified": False,
        "in_vivo_rescue_verified": False,
        "model_summary": "HER2+ breast cancer only: CB2 genetic inactivation impairs tumor generation and progression in MMTV-neu mice; HER2/CB2 heteromers and c-SRC signaling in human breast cancer cells; human tumor series associate elevated CB2 with poor prognosis. Pro-oncogenic caveat, not an antitumor-efficacy experiment.",
        "source_db": "PubMed",
        "source_id": "PMID:25855725",
        "doi": "10.1093/jnci/djv077",
        "year": 2015,
        "notes": "Perez-Gomez et al. 2015 JNCI, PubMed abstract checked 2026-12-06: CB2 loss impairs tumor generation in MMTV-neu; HER2-CB2 heteromers and c-SRC signaling; human HER2+ series associate CB2 with poor prognosis. This is a pro-oncogenic mechanistic/prognostic caveat, not an antitumor efficacy experiment. evidence_tier remains in_vivo for the mouse arm; the row is excluded from antitumor pathway counts.",
    },
    {
        "record_id": "brca_andradas_2016_gpr55_tnbc",
        "tumor_cohort": "TCGA-BRCA",
        "compound_ids": [],
        "library_compound_matched": False,
        "target_axis": "GPR55",
        "mechanism_direction": "loss_of_function_inhibition",
        "evidence_tier": "in_vivo",
        "in_vitro_rescue_verified": False,
        "in_vivo_rescue_verified": False,
        "model_summary": "Basal/TNBC metastasis models; LPI activation of GPR55 promotes invasion in vitro and metastasis in vivo via Gq/11-ERK-ETV4/PEA3",
        "source_db": "PubMed",
        "source_id": "PMID:27340777",
        "doi": "10.18632/oncotarget.10206",
        "year": 2016,
        "notes": "Andradas et al. 2016 Oncotarget: elevated GPR55 marks aggressive TNBC and promotes metastasis in vivo (pro-tumorigenic loss-of-function therapeutic target).",
    },
    {
        "record_id": "brca_elbaz_2018_trpv2_cbd_dox",
        "tumor_cohort": "TCGA-BRCA",
        "compound_ids": ["cbd"],
        "library_compound_matched": True,
        "target_axis": "TRPV2",
        "mechanism_direction": "ion_channel_sensitizer",
        "evidence_tier": "in_vivo",
        "in_vitro_rescue_verified": True,
        "in_vivo_rescue_verified": False,
        "model_summary": "TNBC models; CBD/TRPV2 increases doxorubicin uptake & apoptosis (abrogated in vitro by TRPV2 block/knockdown); CBD+DOX shrinks tumors in vivo",
        "source_db": "PubMed",
        "source_id": "PMID:30323891",
        "doi": "10.18632/oncotarget.9663",
        "year": 2018,
        "notes": "Elbaz et al. 2018 Oncotarget: TRPV2 blocking/knockdown abrogates CBD-enhanced DOX uptake in vitro, and CBD + DOX reduces TNBC tumor weight in vivo.",
    },
    {
        "record_id": "brca_tomko_2019_gpr55_gpr18",
        "tumor_cohort": "TCGA-BRCA",
        "compound_ids": [],
        "library_compound_matched": False,
        "target_axis": "GPR55+GPR18",
        "mechanism_direction": "receptor_agonist",
        "evidence_tier": "in_vitro",
        "in_vitro_rescue_verified": True,
        "in_vivo_rescue_verified": False,
        "model_summary": "Paclitaxel-resistant MDA-MB-231/MCF-7 (blocked in vitro by GPR55+GPR18 siRNA) + 2 uM zebrafish xenograft with O-1602/abnormal-CBD",
        "source_db": "PubMed",
        "source_id": "PMID:31611800",
        "doi": "10.3389/fphar.2019.01124",
        "year": 2019,
        "notes": "Tomko et al. 2019 Front Pharmacol: non-library O-1602 and abnormal-CBD cytotoxicity in Taxol-resistant breast cells blocked in vitro by combined GPR55+GPR18 siRNA.",
    },
]


def to_nm(act: dict[str, Any]) -> float | None:
    norm = act.get("normalized_value_nM")
    if norm is not None:
        val = float(norm)
        if val > 0.0 and math.isfinite(val):
            return val
    raw_val = act.get("standard_value")
    units = act.get("standard_units")
    if raw_val is None or units not in MOLAR_FACTORS_TO_NM:
        return None
    val = float(raw_val) * MOLAR_FACTORS_TO_NM[units]
    return val if val > 0.0 and math.isfinite(val) else None


def map_assay_type(standard_type: str, target_symbol: str, target_category: str) -> str:
    if standard_type == "Ki":
        return "Ki"
    if standard_type == "Kd":
        return "Kd"
    if standard_type == "EC50":
        return "EC50_receptor"
    if standard_type == "IC50":
        if target_category in PHARMACODYNAMIC_CATEGORIES and target_symbol in ("FAAH", "MGLL"):
            return "IC50_enzyme"
        if target_category in ADME_CATEGORIES:
            return "IC50_enzyme"
        return "IC50_receptor"
    return standard_type


def is_mutant_assay(desc: str | None) -> bool:
    if not desc:
        return False
    lower = desc.lower()
    return "mutant" in lower or "mutation" in lower


def build_congeneric_series(
    cache_dir: Path,
    output_dir: Path,
    target_map: dict[str, dict[str, Any]],
    now: str,
) -> dict[str, Any]:
    raw_rows: list[dict[str, Any]] = []
    for path in sorted(cache_dir.glob("ch_series_*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        for act in payload.get("activities", []):
            tid = act.get("target_chembl_id")
            if tid not in target_map:
                continue
            if act.get("standard_relation") != "=":
                continue
            if act.get("standard_type") not in ("Ki", "EC50", "IC50"):
                continue
            if is_mutant_assay(act.get("assay_description")):
                continue
            val_nm = to_nm(act)
            if val_nm is None or val_nm > 1e7:
                continue
            smi = act.get("canonical_smiles")
            doc_year = act.get("document_year")
            if not smi or doc_year is None:
                continue
            raw_rows.append(
                {
                    "molecule_chembl_id": act["molecule_chembl_id"],
                    "target_symbol": target_map[tid]["symbol"],
                    "target_chembl_id": tid,
                    "standard_type": act["standard_type"],
                    "assay_type": map_assay_type(
                        act["standard_type"],
                        target_map[tid]["symbol"],
                        target_map[tid]["panel_category"],
                    ),
                    "value_nm": val_nm,
                    "pchembl_value": float(act["pchembl_value"]) if act.get("pchembl_value") is not None else round(9.0 - math.log10(val_nm), 4),
                    "document_chembl_id": act.get("document_chembl_id"),
                    "document_year": int(doc_year),
                    "assay_chembl_id": act.get("assay_chembl_id"),
                    "input_smiles": smi,
                }
            )

    unique_smiles_inputs = []
    seen_smiles: set[str] = set()
    for row in raw_rows:
        smi = row["input_smiles"]
        if smi not in seen_smiles:
            seen_smiles.add(smi)
            unique_smiles_inputs.append({"id": row["molecule_chembl_id"], "input_smiles": smi})

    canon_in = cache_dir / "3b_series_canon_in.json"
    canon_out = cache_dir / "3b_series_canon_out.json"
    canon_in.write_text(json.dumps(unique_smiles_inputs), encoding="utf-8")
    subprocess.run(
        [
            "uv",
            "run",
            str(REPO_ROOT / "kernels" / "phase3_rdkit_admet.py"),
            "canonicalize",
            "--input-json",
            str(canon_in),
            "--output-json",
            str(canon_out),
        ],
        cwd=REPO_ROOT,
        check=True,
    )
    canon_by_input = {
        rec["input_smiles"]: rec for rec in json.loads(canon_out.read_text(encoding="utf-8"))
    }

    grouped: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in raw_rows:
        canon = canon_by_input[row["input_smiles"]]
        grouped[(canon["inchikey"], row["target_symbol"], row["assay_type"])].append(
            {**row, "canon": canon}
        )

    curated_rows: list[dict[str, Any]] = []
    ki_by_ik_target: dict[tuple[str, str], float] = {}

    for (ik, target_sym, assay_type), bucket in sorted(grouped.items()):
        med_nm = float(statistics.median(item["value_nm"] for item in bucket))
        rep = min(bucket, key=lambda x: (x["document_year"], abs(x["value_nm"] - med_nm)))
        canon = rep["canon"]
        doc_ids = sorted({b["document_chembl_id"] for b in bucket if b["document_chembl_id"]})
        years = sorted({b["document_year"] for b in bucket})
        src_id = f"{rep['molecule_chembl_id']}|{rep['target_chembl_id']}|{doc_ids[0]}"
        row = {
            "molecule_chembl_id": rep["molecule_chembl_id"],
            "inchikey": ik,
            "isomeric_smiles": canon["isomeric_smiles"],
            "murcko_scaffold_smiles": canon["murcko_scaffold_smiles"],
            "target_symbol": target_sym,
            "target_chembl_id": rep["target_chembl_id"],
            "assay_type": assay_type,
            "median_value_nm": round(med_nm, 4),
            "min_value_nm": round(min(b["value_nm"] for b in bucket), 4),
            "max_value_nm": round(max(b["value_nm"] for b in bucket), 4),
            "pchembl_median": round(9.0 - math.log10(med_nm), 4),
            "n_measurements": len(bucket),
            "earliest_document_year": years[0],
            "latest_document_year": years[-1],
            "document_chembl_ids": doc_ids,
            "provenance": {
                "source_db": "ChEMBL",
                "source_id": src_id,
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "CC-BY-SA-3.0",
                "notes": f"Aggregated {len(bucket)} WT human ChEMBL '=' {assay_type} records",
            },
        }
        stamp_row_provenance(row, src_id, "in_vitro", None, LICENSE_LANE_PERMISSIVE)
        curated_rows.append(row)
        if assay_type == "Ki":
            ki_by_ik_target[(ik, target_sym)] = med_nm

    by_ik_meta: dict[str, dict[str, Any]] = {}
    for row in curated_rows:
        by_ik_meta.setdefault(
            row["inchikey"],
            {
                "molecule_chembl_id": row["molecule_chembl_id"],
                "inchikey": row["inchikey"],
                "isomeric_smiles": row["isomeric_smiles"],
                "murcko_scaffold_smiles": row["murcko_scaffold_smiles"],
                "earliest_document_year": row["earliest_document_year"],
            },
        )

    paired_cb2_cb1: list[dict[str, Any]] = []
    scaffold_buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for ik, meta in by_ik_meta.items():
        cb2_ki = ki_by_ik_target.get((ik, "CNR2"))
        cb1_ki = ki_by_ik_target.get((ik, "CNR1"))
        if cb2_ki is not None and cb1_ki is not None:
            sel = cb1_ki / cb2_ki
            entry = {
                **meta,
                "cnr2_ki_nm": round(cb2_ki, 4),
                "cnr1_ki_nm": round(cb1_ki, 4),
                "cb2_over_cb1_selectivity": round(sel, 3),
            }
            paired_cb2_cb1.append(entry)
            if meta["murcko_scaffold_smiles"]:
                scaffold_buckets[meta["murcko_scaffold_smiles"]].append(entry)

    paired_cb2_cb1.sort(key=lambda r: (-r["cb2_over_cb1_selectivity"], r["cnr2_ki_nm"]))

    top_scaffolds: list[dict[str, Any]] = []
    for scaffold, items in scaffold_buckets.items():
        if len(items) < 15:
            continue
        potent_selective = [x for x in items if x["cnr2_ki_nm"] <= 1000.0 and x["cb2_over_cb1_selectivity"] >= 10.0]
        if not potent_selective:
            continue
        top_scaffolds.append(
            {
                "murcko_scaffold_smiles": scaffold,
                "paired_compound_count": len(items),
                "potent_selective_count": len(potent_selective),
                "median_cnr2_ki_nm": round(float(statistics.median(x["cnr2_ki_nm"] for x in items)), 3),
                "median_cnr1_ki_nm": round(float(statistics.median(x["cnr1_ki_nm"] for x in items)), 3),
                "median_cb2_over_cb1_selectivity": round(
                    float(statistics.median(x["cb2_over_cb1_selectivity"] for x in items)), 2
                ),
                "min_year": min(x["earliest_document_year"] for x in items),
                "max_year": max(x["earliest_document_year"] for x in items),
                "exemplar_chembl_id": min(potent_selective, key=lambda x: x["cnr2_ki_nm"])["molecule_chembl_id"],
                "exemplar_cnr2_ki_nm": min(potent_selective, key=lambda x: x["cnr2_ki_nm"])["cnr2_ki_nm"],
                "exemplar_selectivity": min(potent_selective, key=lambda x: x["cnr2_ki_nm"])["cb2_over_cb1_selectivity"],
            }
        )
    top_scaffolds.sort(key=lambda s: (-s["potent_selective_count"], -s["median_cb2_over_cb1_selectivity"]))

    parquet_in = cache_dir / "3b_series_rows_for_parquet.json"
    parquet_in.write_text(json.dumps(curated_rows), encoding="utf-8")
    parquet_out = output_dir / "3b_chembl_congeneric_series.parquet"
    subprocess.run(
        [
            "uv",
            "run",
            "--with",
            "pandas>=2.2.0",
            "--with",
            "pyarrow>=17.0.0",
            "python",
            "-c",
            (
                "import json, pandas as pd; "
                f"rows = json.load(open('{parquet_in}')); "
                "df = pd.DataFrame(rows); "
                "df['document_chembl_ids'] = df['document_chembl_ids'].apply(lambda x: ','.join(x)); "
                "df['provenance_json'] = df['provenance'].apply(json.dumps); "
                "df = df.drop(columns=['provenance']); "
                f"df.to_parquet('{parquet_out}', index=False)"
            ),
        ],
        cwd=REPO_ROOT,
        check=True,
    )

    target_counts = {
        sym: sum(1 for r in curated_rows if r["target_symbol"] == sym)
        for sym in ("CNR2", "CNR1", "GPR55", "TRPV1")
    }
    series_summary_doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "parquet_file": "data/curated/3b_chembl_congeneric_series.parquet",
        "total_curated_measurements": len(curated_rows),
        "unique_compounds": len(by_ik_meta),
        "target_measurement_counts": target_counts,
        "paired_cb2_cb1_compound_count": len(paired_cb2_cb1),
        "cb2_selective_le_1000nm_ge_10x_count": sum(
            1 for x in paired_cb2_cb1 if x["cnr2_ki_nm"] <= 1000.0 and x["cb2_over_cb1_selectivity"] >= 10.0
        ),
        "top_cb2_selective_scaffolds": top_scaffolds[:25],
        "top_50_cb2_selective_compounds": [
            x for x in paired_cb2_cb1 if x["cnr2_ki_nm"] <= 100.0
        ][:50],
    }
    (output_dir / "3b_chembl_congeneric_series.json").write_text(
        json.dumps(series_summary_doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return series_summary_doc


def main() -> int:
    parser = argparse.ArgumentParser(description="Curate Phase 3 human bioactivities, ChEMBL series, and tumor rescue rows.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    args = parser.parse_args()

    now = utc_now_iso()
    lib = json.loads((args.output_dir / "3a_compound_library.json").read_text(encoding="utf-8"))["compounds"]
    targets = json.loads((args.output_dir / "3a_target_pocket_context.json").read_text(encoding="utf-8"))["targets"]
    target_map = {t["chembl_target_id"]: t for t in targets}
    target_by_sym = {t["symbol"]: t for t in targets}

    named_measurements: list[dict[str, Any]] = []
    seen_chembl_act_ids: set[tuple[str, int]] = set()

    for comp in lib:
        cid = comp["id"]
        mol_ids = [comp["chembl_id"]] + [x for x in comp.get("alternate_chembl_ids", []) if x != comp["chembl_id"]]
        for mid in mol_ids:
            d = json.loads((args.cache_dir / f"ch_acts_mol_{mid}.json").read_text(encoding="utf-8"))
            for act in d.get("activities", []):
                tid = act.get("target_chembl_id")
                if tid not in target_map:
                    continue
                act_id = int(act["activity_id"])
                if (cid, act_id) in seen_chembl_act_ids:
                    continue
                seen_chembl_act_ids.add((cid, act_id))
                st = act.get("standard_type")
                if st not in ("Ki", "Kd", "EC50", "IC50"):
                    continue
                if is_mutant_assay(act.get("assay_description")):
                    continue
                val_nm = to_nm(act)
                if val_nm is None:
                    continue
                tinfo = target_map[tid]
                tcat = tinfo["panel_category"]
                assay_type = map_assay_type(st, tinfo["symbol"], tcat)
                rel = act.get("standard_relation") or "="
                is_exact = rel == "="
                is_thca_artifact_flagged = cid == "thca_a" and tinfo["symbol"] in ("CNR1", "CNR2")
                src_id = f"{mid}|{tid}|{act.get('document_chembl_id')}|ACT:{act_id}"
                row = {
                    "record_id": f"chembl_{cid}_{act_id}",
                    "compound_id": cid,
                    "compound_name": comp["name"],
                    "molecule_chembl_id": mid,
                    "target_symbol": tinfo["symbol"],
                    "target_chembl_id": tid,
                    "target_category": "adme_ddi" if tcat in ADME_CATEGORIES else "pharmacodynamic",
                    "assay_type": assay_type,
                    "standard_type_raw": st,
                    "standard_relation": rel,
                    "exact_measurement": is_exact and not is_thca_artifact_flagged,
                    "artifact_or_caveat_flag": (
                        "PMID:28861508 warns THCA-A CB1/CB2 nM binding can reflect ~2% THC decarboxylation contamination"
                        if is_thca_artifact_flagged
                        else None
                    ),
                    "value_nm": round(val_nm, 4),
                    "antagonist_or_ko_verified": False,
                    "normal_cell_selectivity_index": None,
                    "pains_alerts": 0,
                    "assay_chembl_id": act.get("assay_chembl_id"),
                    "document_chembl_id": act.get("document_chembl_id"),
                    "document_year": act.get("document_year"),
                    "assay_description": act.get("assay_description"),
                    "provenance": {
                        "source_db": "ChEMBL",
                        "source_id": src_id,
                        "retrieved_utc": now,
                        "license_lane": LICENSE_LANE_PERMISSIVE,
                        "upstream_license": "CC-BY-SA-3.0",
                        "notes": f"Human {tinfo['symbol']} {st}{rel}{val_nm:.4g} nM",
                    },
                }
                stamp_row_provenance(row, src_id, "in_vitro", None, LICENSE_LANE_PERMISSIVE)
                named_measurements.append(row)

    for lit in LITERATURE_TARGET_MEASUREMENTS:
        tsym = lit["target_symbol"]
        in_panel = tsym in target_by_sym
        tcat = target_by_sym[tsym]["panel_category"] if in_panel else "non_panel_enzyme"
        row = {
            "record_id": f"lit_{lit['compound_id']}_{tsym.lower()}_{lit['document_year']}",
            "compound_id": lit["compound_id"],
            "compound_name": next(c["name"] for c in lib if c["id"] == lit["compound_id"]),
            "molecule_chembl_id": next(c["chembl_id"] for c in lib if c["id"] == lit["compound_id"]),
            "target_symbol": tsym,
            "target_chembl_id": target_by_sym[tsym]["chembl_target_id"] if in_panel else None,
            "target_category": "adme_ddi" if tcat in ADME_CATEGORIES else ("pharmacodynamic" if in_panel else "non_panel_pharmacodynamic"),
            "assay_type": lit["assay_type"],
            "standard_type_raw": lit["assay_type"],
            "standard_relation": lit["standard_relation"],
            "exact_measurement": True,
            "artifact_or_caveat_flag": None,
            "value_nm": lit["value_nm"],
            "antagonist_or_ko_verified": False,
            "normal_cell_selectivity_index": None,
            "pains_alerts": 0,
            "assay_chembl_id": None,
            "document_chembl_id": None,
            "document_year": lit["document_year"],
            "assay_description": lit["notes"],
            "provenance": {
                "source_db": lit["source_db"],
                "source_id": lit["source_id"],
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "PubMed_Metadata_CC-BY-4.0",
                "notes": lit["notes"],
            },
        }
        stamp_row_provenance(row, lit["source_id"], "in_vitro", None, LICENSE_LANE_PERMISSIVE)
        named_measurements.append(row)

    cellular_rows: list[dict[str, Any]] = []
    for cell in CELLULAR_ONCOLOGY_EVIDENCE:
        comp = next(c for c in lib if c["id"] == cell["compound_id"])
        row = {
            "record_id": cell["record_id"],
            "compound_id": cell["compound_id"],
            "compound_name": comp["name"],
            "tumor_cohort": cell["tumor_cohort"],
            "cell_line": cell["cell_line"],
            "target_symbol": cell["tumor_cohort"],
            "assay_type": cell["assay_type"],
            "value_nm": cell["value_nm"],
            "antagonist_or_ko_verified": cell["antagonist_or_ko_verified"],
            "normal_cell_selectivity_index": cell["normal_cell_selectivity_index"],
            "pains_alerts": 0,
            "provenance": {
                "source_db": cell["source_db"],
                "source_id": cell["source_id"],
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "PubMed+ChEMBL_CC-BY-4.0",
                "notes": cell["notes"],
            },
        }
        stamp_row_provenance(
            row,
            cell["source_id"],
            cell["evidence_tier"],
            cell["endpoint_class"],
            LICENSE_LANE_PERMISSIVE,
        )
        cellular_rows.append(row)

    pathway_rows: list[dict[str, Any]] = []
    for item in PRECLINICAL_PATHWAY_EVIDENCE:
        p_row = {
            "record_id": item["record_id"],
            "tumor_cohort": item["tumor_cohort"],
            "compound_ids": item["compound_ids"],
            "library_compound_matched": item["library_compound_matched"],
            "target_axis": item["target_axis"],
            "mechanism_direction": item["mechanism_direction"],
            "in_vitro_rescue_verified": item["in_vitro_rescue_verified"],
            "in_vivo_rescue_verified": item["in_vivo_rescue_verified"],
            "model_summary": item["model_summary"],
            "year": item["year"],
            "doi": item["doi"],
            "provenance": {
                "source_db": item["source_db"],
                "source_id": item["source_id"],
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "PubMed_Metadata_CC-BY-4.0",
                "notes": item["notes"],
            },
        }
        endpoint_class = item.get("endpoint_class", "antitumor")
        p_row["antitumor_efficacy_evidence"] = endpoint_class == "antitumor"
        p_row["include_in_antitumor_pathway_counts"] = endpoint_class == "antitumor"
        if "evidence_tier_detail" in item:
            p_row["evidence_tier_detail"] = item["evidence_tier_detail"]
        if item.get("fulltext_verified") is True:
            p_row["fulltext_verified"] = True
            p_row["fulltext_source_url"] = item["fulltext_source_url"]
        stamp_row_provenance(
            p_row,
            item["source_id"],
            item["evidence_tier"],
            endpoint_class,
            LICENSE_LANE_PERMISSIVE,
        )
        pathway_rows.append(p_row)

    by_comp_target: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in named_measurements:
        if not row["exact_measurement"]:
            continue
        if row["target_category"] != "adme_ddi" and row["assay_type"] not in DIRECT_TARGET_ASSAYS:
            continue
        by_comp_target[(row["compound_id"], row["target_symbol"])].append(row)

    compound_summaries: list[dict[str, Any]] = []
    for comp in lib:
        cid = comp["id"]
        pd_medians: dict[str, dict[str, Any]] = {}
        adme_medians: dict[str, dict[str, Any]] = {}
        for (row_cid, tsym), bucket in sorted(by_comp_target.items()):
            if row_cid != cid:
                continue
            vals = [b["value_nm"] for b in bucket]
            med = round(float(statistics.median(vals)), 4)
            entry = {
                "median_nm": med,
                "min_nm": round(min(vals), 4),
                "max_nm": round(max(vals), 4),
                "n_exact": len(vals),
                "assay_types": sorted({b["assay_type"] for b in bucket}),
                "sources": sorted({b["provenance"]["source_id"] for b in bucket})[:5],
            }
            if bucket[0]["target_category"] == "adme_ddi":
                adme_medians[tsym] = entry
            else:
                pd_medians[tsym] = entry

        cb2_ki = pd_medians.get("CNR2", {}).get("median_nm")
        cb1_ki = pd_medians.get("CNR1", {}).get("median_nm")
        cb2_cb1_sel = round(cb1_ki / cb2_ki, 2) if (cb2_ki and cb1_ki and cb2_ki > 0) else None
        in_panel_pd = {k: v for k, v in pd_medians.items() if k in target_by_sym}
        best_pd_target = min(in_panel_pd.items(), key=lambda kv: kv[1]["median_nm"]) if in_panel_pd else None
        row = {
            "compound_id": cid,
            "name": comp["name"],
            "tier": comp["tier"],
            "best_human_pd_target": best_pd_target[0] if best_pd_target else None,
            "best_human_pd_nm": best_pd_target[1]["median_nm"] if best_pd_target else None,
            "cb2_median_nm": cb2_ki,
            "cb1_median_nm": cb1_ki,
            "cb2_over_cb1_selectivity": cb2_cb1_sel,
            "pharmacodynamic_targets": pd_medians,
            "adme_ddi_targets": adme_medians,
        }
        stamp_row_provenance(row, comp["provenance"]["source_id"], "in_vitro", None, LICENSE_LANE_PERMISSIVE)
        compound_summaries.append(row)

    series_summary = build_congeneric_series(args.cache_dir, args.output_dir, target_map, now)

    bio_doc = {
        "schema_version": "1.1",
        "generated_utc": now,
        "license_lane": LICENSE_LANE_PERMISSIVE,
        "unit_standard": "nM",
        "named_compound_count": len(compound_summaries),
        "named_target_measurement_count": len(named_measurements),
        "cellular_oncology_record_count": len(cellular_rows),
        "preclinical_pathway_record_count": len(pathway_rows),
        "congeneric_series_overview": {
            "total_curated_measurements": series_summary["total_curated_measurements"],
            "unique_compounds": series_summary["unique_compounds"],
            "paired_cb2_cb1_compound_count": series_summary["paired_cb2_cb1_compound_count"],
            "cb2_selective_le_1000nm_ge_10x_count": series_summary["cb2_selective_le_1000nm_ge_10x_count"],
        },
        "compound_target_summaries": compound_summaries,
        "named_target_measurements": named_measurements,
        "cellular_oncology_measurements": cellular_rows,
        "preclinical_pathway_evidence": pathway_rows,
    }
    (args.output_dir / "3b_bioactivity_curated.json").write_text(
        json.dumps(bio_doc, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    print(
        f"STEP_3B_OK named_targets={len(named_measurements)} cellular={len(cellular_rows)} "
        f"series_rows={series_summary['total_curated_measurements']} "
        f"series_unique={series_summary['unique_compounds']} "
        f"cb2_sel_scaffolds={len(series_summary['top_cb2_selective_scaffolds'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

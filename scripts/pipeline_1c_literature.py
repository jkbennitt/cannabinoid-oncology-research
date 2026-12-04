#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from typing import Any

from common_provenance import (
    CURATED_DIR,
    DEFAULT_PLUGINS_ROOT,
    LICENSE_LANE_PERMISSIVE,
    stamp_row_provenance,
    utc_now_iso,
)

PUBMED_QUERIES: list[tuple[str, str, int]] = [
    (
        "er_stress_autophagy_glioma",
        '(cannabinoid*[tiab] OR tetrahydrocannabinol[tiab] OR cannabidiol[tiab]) AND (glioblastoma[tiab] OR glioma[tiab]) AND (autophagy[tiab] OR "endoplasmic reticulum"[tiab] OR TRIB3[tiab] OR apoptosis[tiab])',
        20,
    ),
    (
        "angiogenesis_metastasis_breast",
        '(cannabinoid*[tiab] OR cannabidiol[tiab] OR JWH-133[tiab]) AND ("breast cancer"[tiab] OR melanoma[tiab] OR "pancreatic cancer"[tiab] OR colorectal[tiab]) AND (angiogenesis[tiab] OR metastasis[tiab] OR Id-1[tiab] OR GPR55[tiab] OR CB2[tiab])',
        20,
    ),
    (
        "ici_checkpoint_interaction",
        '(cannabis[tiab] OR cannabinoid*[tiab] OR THC[tiab] OR CB2[tiab] OR CNR2[tiab]) AND ("immune checkpoint"[tiab] OR nivolumab[tiab] OR pembrolizumab[tiab] OR "PD-1"[tiab] OR "PD-L1"[tiab] OR immunotherapy[tiab]) AND (cancer[tiab] OR tumor[tiab] OR tumour[tiab] OR melanoma[tiab] OR "lung cancer"[tiab])',
        25,
    ),
    (
        "gbm_clinical_trials_pub",
        '(nabiximols[tiab] OR sativex[tiab] OR tetrahydrocannabinol[tiab] OR cannabidiol[tiab]) AND glioblastoma[tiab] AND (temozolomide[tiab] OR "clinical trial"[pt] OR pilot[tiab] OR randomized[tiab])',
        15,
    ),
    (
        "pdac_gpr55_cb2_trpv",
        '(GPR55[tiab] OR TRPV1[tiab] OR TRPV2[tiab] OR PPARG[tiab] OR FAAH[tiab] OR MGLL[tiab]) AND (cannabidiol[tiab] OR cannabinoid*[tiab]) AND (pancreatic[tiab] OR glioblastoma[tiab] OR colorectal[tiab] OR prostate[tiab] OR leukemia[tiab] OR lymphoma[tiab])',
        20,
    ),
]

NON_EXPERIMENTAL_PUBTYPES = frozenset(
    {
        "review",
        "systematic review",
        "meta-analysis",
        "editorial",
        "comment",
        "letter",
        "published erratum",
        "erratum",
        "news",
        "practice guideline",
        "introductory journal article",
    }
)

MANUAL_REVIEW_OR_COMMENTARY_PMIDS = frozenset(
    {
        "17952650",
        "24039449",
        "38457018",
        "34850894",
        "31024307",
        "36854495",
        "43090672",
        "41257868",
        "37830595",
        "33623077",
        "35322459",
        "38621244",
        "40109334",
        "40166425",
        "26389781",
        "29055040",
        "32673642",
        "27607913",
    }
)

VERIFIED_RECEPTOR_RESCUE_PMIDS = frozenset({"30061636", "36880938"})

SUPPLEMENTAL_PUBMED_ARTICLES: list[dict[str, Any]] = [
    {
        "pmid": "30061636",
        "title": "GPR55 signalling promotes proliferation of pancreatic cancer cells and tumour growth in mice, and its inhibition increases effects of gemcitabine.",
        "abstract": "",
        "doi": "10.1038/s41388-018-0390-1",
        "pubdate": "2018 Dec",
        "authors": ["Ferro R", "Adamska A", "Lattanzio R", "Mavrommati I", "Edling CE", "Arifin SA"],
        "journal": "Oncogene",
        "query_buckets": ["pdac_gpr55_cb2_trpv"],
        "pubtypes": ["Journal Article", "Research Support, Non-U.S. Gov't"],
    }
]

CURATED_PRIMARY_TUMOR_OVERRIDES: dict[str, str] = {
    "25974027": "melanoma",
    "23499687": "non_oncology",
    "26494286": "non_oncology",
    "27607913": "non_oncology",
    "32673642": "non_oncology",
    "14979873": "non_oncology",
    "20143779": "non_oncology",
    "21719698": "non_oncology",
    "31878942": "non_oncology",
    "34916909": "non_oncology",
    "38690023": "non_oncology",
    "34384982": "non_oncology",
    "19509271": "sarcoma_other",
    "41008526": "non_oncology",
    "41393573": "glioblastoma_or_cns",
}

CURATED_TIER_ENDPOINT_OVERRIDES: dict[str, tuple[str | None, str | None]] = {
    "39516685": ("in_vitro", "antitumor"),
    "35383142": ("in_vivo", "antitumor"),
    "40109334": (None, None),
    "30670598": ("clinical", "antitumor"),
    "32872248": ("clinical", "antitumor"),
    "19425170": ("in_vivo", "antitumor"),
    "21566064": ("in_vitro", "antitumor"),
    "33477420": ("in_vivo", "antitumor"),
    "36497400": ("in_vitro", "antitumor"),
    "37887294": ("in_vitro", "antitumor"),
    "42603608": ("in_vivo", "supportive_care"),
    "41393573": ("clinical", None),
    "35779108": ("clinical", "supportive_care"),
    "36525104": ("clinical", "supportive_care"),
    "32134708": ("clinical", "supportive_care"),
    "37703852": ("in_vitro", "antitumor"),
}

MECH_MAP = {
    "apoptosis": re.compile(r"\b(apoptos\w*|caspase|bax|bcl-2|cytochrome c|cell death)\b", re.I),
    "er_stress_autophagy": re.compile(r"\b(autophag\w*|er stress|endoplasmic reticulum|trib3|p8\b|nupr1|chop|atf4|akt/mtor|mtor|lc3)\b", re.I),
    "angiogenesis": re.compile(r"\b(angiogen\w*|vegf|vascular endothelial|neovascular|microvessel)\b", re.I),
    "metastasis_invasion": re.compile(r"\b(metastas\w*|invasion|migration|id-1|mmp-?2|mmp-?9|emt\b|epithelial[- ]mesenchymal)\b", re.I),
    "ici_immunomodulation": re.compile(r"\b(checkpoint|pd-?1|pd-?l1|nivolumab|pembrolizumab|ctla-?4|immunotherapy|cd8|t[- ]cell|tumor microenvironment|tme|macrophage|microglia)\b", re.I),
}

TUMOR_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("glioblastoma_or_cns", re.compile(r"\b(glioblastoma|glioma|gbm|astrocytoma|medulloblastoma|brain tumor)\b", re.I)),
    ("breast_cancer", re.compile(r"\b(breast cancer|mammary|tnbc|triple[- ]negative|her2)\b", re.I)),
    ("pancreatic_cancer", re.compile(r"\b(pancreatic cancer|pancreatic ductal adenocarcinoma|pdac|panc-1|mia paca)\b", re.I)),
    ("colorectal_cancer", re.compile(r"\b(colorectal|colon cancer|rectal cancer|crc)\b", re.I)),
    ("lung_cancer", re.compile(r"\b(lung cancer|nsclc|non-small cell lung)\b", re.I)),
    ("melanoma", re.compile(r"\b(melanoma|a375)\b", re.I)),
    ("prostate_cancer", re.compile(r"\b(prostate cancer|prostate carcinoma|pc-3)\b", re.I)),
    ("hepatocellular_carcinoma", re.compile(r"\b(hepatocellular|liver cancer|hcc)\b", re.I)),
    ("hematologic_malignancy", re.compile(r"\b(leukemia|leukaemia|lymphoma|myeloma|aml|dlbcl)\b", re.I)),
    ("renal_cell_carcinoma", re.compile(r"\b(renal cell|kidney cancer|rcc)\b", re.I)),
    ("pan_cancer_or_solid", re.compile(r"\b(cancer|tumor|tumour|carcinoma|oncology|malignan\w*)\b", re.I)),
]

TARGET_RE = re.compile(
    r"\b(CB1|CB2|CNR1|CNR2|GPR55|GPR18|GPR119|TRPV1|TRPV2|TRPA1|TRPM8|PPAR[Gγ]|PPAR-?gamma|FAAH|MGLL|MAGL|ABCB1|P-gp|ABCG2|BCRP)\b",
    re.I,
)
CONC_RE = re.compile(r"(\d+(?:\.\d+)?)\s*(nM|µM|μM|uM|mM)", re.I)
SUPP_TITLE_RE = re.compile(
    r"\b(antidepressant|neuropathic pain|symptom management|palliative|pain relief|nausea|vomiting|cachexia|insomnia|anxiety|pneumonitis)\b",
    re.I,
)


def classify_primary_tumor(pmid: str | None, title: str, abstract: str) -> tuple[str, list[str]]:
    blob = f"{title} {abstract}"
    tumors = [k for k, rx in TUMOR_PATTERNS if rx.search(blob)]
    if pmid and pmid in CURATED_PRIMARY_TUMOR_OVERRIDES:
        return CURATED_PRIMARY_TUMOR_OVERRIDES[pmid], tumors
    title_tumors = [k for k, rx in TUMOR_PATTERNS if rx.search(title) and k != "pan_cancer_or_solid"]
    if title_tumors:
        return title_tumors[0], tumors
    specific = [t for t in tumors if t != "pan_cancer_or_solid"]
    if specific:
        return specific[0], tumors
    return (tumors[0] if tumors else "unspecified"), tumors


def classify_ici_signal(pmid: str | None, mechs: list[str], blob: str) -> str:
    if pmid == "40109334":
        return "no_clinical_benefit_and_cb2_immunosuppression_concern"
    if "ici_immunomodulation" not in mechs:
        return "not_applicable"
    if re.search(
        r"\b(worse|reduced|decreased|inferior|impaired|blunt\w*|suppress\w*|inhibit\w*.*t[- ]cell|lower response|shorter.*survival|negative\w*.*associat|detrimental|no significant beneficial)\b",
        blob,
        re.I,
    ):
        return "potential_blunting_or_worse_outcome"
    if re.search(r"\b(synerg\w*|enhanc\w*|improv\w*|sensitiz\w*)\b", blob, re.I):
        return "potential_synergy_or_enhancement"
    return "mixed_or_descriptive"


def main() -> int:
    parser = argparse.ArgumentParser(description="Curate and audit Phase 1 mechanistic and ICI literature without copyrightable abstract prose.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--pubtypes-json", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    now = utc_now_iso()

    pubtypes: dict[str, list[str]] = json.loads(args.pubtypes_json.read_text(encoding="utf-8")) if args.pubtypes_json.exists() else {}

    pmid_to_queries: dict[str, list[str]] = {}
    for f in sorted(args.cache_dir.glob("pm_search_*.json")):
        tag = f.stem.replace("pm_search_", "")
        for pm in json.loads(f.read_text(encoding="utf-8")):
            pmid_to_queries.setdefault(str(pm), []).append(tag)

    pubmed_articles: dict[str, dict[str, Any]] = {}
    for f in sorted(args.cache_dir.glob("pm_abs_*.json")):
        for rec in json.loads(f.read_text(encoding="utf-8")):
            pm = str(rec.get("pmid", ""))
            if pm:
                pubmed_articles[pm] = rec

    for extra in SUPPLEMENTAL_PUBMED_ARTICLES:
        pm = str(extra["pmid"])
        pubmed_articles.setdefault(
            pm,
            {
                "pmid": pm,
                "title": extra["title"],
                "abstract": extra.get("abstract") or "",
                "doi": extra.get("doi") or "",
                "pubdate": extra.get("pubdate") or "",
                "authors": extra.get("authors") or [],
                "journal": extra.get("journal"),
            },
        )
        buckets = pmid_to_queries.setdefault(pm, [])
        for bucket in extra.get("query_buckets") or []:
            if bucket not in buckets:
                buckets.append(bucket)
        pubtypes.setdefault(pm, list(extra.get("pubtypes") or []))

    oa_works: dict[str, dict[str, Any]] = {}
    for f in sorted(args.cache_dir.glob("oa_*.json")):
        if f.name == "oa_biorxiv_cannabinoid_cancer.json":
            continue
        for w in json.loads(f.read_text(encoding="utf-8")).get("results", []):
            if w.get("id"):
                oa_works[w["id"]] = w

    epmc_articles: dict[str, dict[str, Any]] = {}
    for f in sorted(args.cache_dir.glob("epmc_*.json")):
        for r in json.loads(f.read_text(encoding="utf-8")).get("results", []):
            key = r.get("doi") or r.get("pmid") or r.get("pmcid")
            if key:
                epmc_articles[str(key).lower()] = r

    biorxiv_hits: list[dict[str, Any]] = []
    for f in sorted(args.cache_dir.glob("biorxiv_doi_*.json")):
        obj = json.loads(f.read_text(encoding="utf-8"))
        if isinstance(obj, list):
            biorxiv_hits.extend(obj)
        elif isinstance(obj, dict) and obj.get("doi"):
            biorxiv_hits.append(obj)

    doi_to_oa: dict[str, dict[str, Any]] = {}
    pmid_to_oa: dict[str, dict[str, Any]] = {}
    for w in oa_works.values():
        doi_raw = (w.get("doi") or "").replace("https://doi.org/", "").strip().lower()
        if doi_raw:
            doi_to_oa[doi_raw] = w
        pmid_num = re.sub(r"\D+", "", (w.get("ids") or {}).get("pmid") or "")
        if pmid_num:
            pmid_to_oa[pmid_num] = w

    records: list[dict[str, Any]] = []
    seen_dois: set[str] = set()

    for pm, rec in sorted(pubmed_articles.items()):
        title = rec.get("title") or ""
        abstract = rec.get("abstract") or ""
        if not title:
            continue
        blob = f"{title} {abstract}"
        doi = (rec.get("doi") or "").strip().lower()
        if doi:
            seen_dois.add(doi)
        oa = doi_to_oa.get(doi) or pmid_to_oa.get(pm)
        epmc = epmc_articles.get(doi) or epmc_articles.get(pm)
        pts = pubtypes.get(pm, [])
        is_review_or_editorial = (
            pm in MANUAL_REVIEW_OR_COMMENTARY_PMIDS
            or any(p.lower() in NON_EXPERIMENTAL_PUBTYPES for p in pts)
            or bool(re.search(r"\b(review|meta-analysis|editorial|overview|perspective)\b", title, re.I))
        )

        primary_tumor, all_tumors = classify_primary_tumor(pm, title, abstract)
        mechs = [k for k, rx in MECH_MAP.items() if rx.search(blob)]
        targets = sorted({m.group(0).upper() for m in TARGET_RE.finditer(blob)})
        concs = [f"{m.group(1)} {m.group(2)}" for m in CONC_RE.finditer(blob)][:6]

        if pm in CURATED_TIER_ENDPOINT_OVERRIDES:
            tier, ep = CURATED_TIER_ENDPOINT_OVERRIDES[pm]
            ev_type = "review_or_editorial" if is_review_or_editorial else (
                "human_clinical_or_cohort" if tier == "clinical" else (
                    "preclinical_in_vivo_and_in_vitro" if tier == "in_vivo" else "preclinical_in_vitro"
                )
            )
        elif is_review_or_editorial:
            tier = None
            ev_type = "review_or_editorial"
            ep = None
        else:
            cohort_text = bool(
                re.search(
                    r"\b(pilot clinical study|phase\s*[123i]+|patients?\s+with\s+recurrent|retrospective|prospective cohort)\b"
                    r"|\bretrospectiv\w*\b.{0,160}\b(?:cohort|patients?)\b",
                    blob,
                    re.I | re.S,
                )
                or re.search(r"\bpatients?\s+with\b", title, re.I)
            )
            if any(p.lower() in ("clinical trial", "clinical trial, phase i", "randomized controlled trial", "observational study", "case reports") for p in pts) or (
                cohort_text
                and not re.search(r"\b(mouse|mice|murine|xenograft|cell line|in vitro)\b", title, re.I)
            ):
                tier = "clinical"
                ev_type = "human_clinical_or_cohort"
            elif re.search(r"\b(xenograft|orthotopic|mouse|mice|murine|in vivo|rat)\b", blob, re.I) and not re.search(r"\bin vitro\b", title, re.I):
                tier = "in_vivo"
                ev_type = "preclinical_in_vivo_and_in_vitro"
            else:
                tier = "in_vitro"
                ev_type = "preclinical_in_vitro"

            if primary_tumor == "non_oncology":
                ep = None
            elif SUPP_TITLE_RE.search(title):
                ep = "supportive_care"
            else:
                ep = "antitumor"

        year_m = re.search(r"(19|20)\d{2}", str(rec.get("pubdate") or ""))
        year = int(year_m.group(0)) if year_m else (oa.get("publication_year") if oa else None)
        citations = oa.get("cited_by_count") if oa else (epmc.get("citedByCount") if epmc else None)
        authors = rec.get("authors") or []
        first_author = authors[0] if isinstance(authors, list) and authors else str(authors)[:60]
        source_id = f"PMID:{pm}"

        row: dict[str, Any] = {
            "record_id": source_id,
            "pmid": pm,
            "pmcid": epmc.get("pmcid") if epmc else None,
            "doi": doi or None,
            "title": title,
            "first_author": first_author,
            "journal": rec.get("journal"),
            "year": year,
            "pubmed_publication_types": pts,
            "is_review_or_editorial": is_review_or_editorial,
            "cited_by_count": citations,
            "source_databases": sorted({"PubMed"} | ({"OpenAlex"} if oa else set()) | ({"EuropePMC"} if epmc else set())),
            "query_buckets": pmid_to_queries.get(pm, []),
            "evidence_type": ev_type,
            "primary_tumor": primary_tumor,
            "all_tumors_mentioned": all_tumors,
            "mechanisms": mechs,
            "targets_mentioned": targets,
            "receptor_rescue_or_ko_verified": pm in VERIFIED_RECEPTOR_RESCUE_PMIDS,
            "concentrations_mentioned": concs,
            "ici_interaction_signal": classify_ici_signal(pm, mechs, blob),
            "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{pm}/",
            "doi_url": f"https://doi.org/{doi}" if doi else None,
            "provenance": {
                "source_db": "PubMed+OpenAlex+EuropePMC",
                "source_id": f"PMID:{pm}" + (f"|DOI:{doi}" if doi else ""),
                "paper_id": source_id,
                "source_type": "bibliographic_metadata",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Bibliographic_Metadata_Only_No_Abstract_Text",
            },
        }
        records.append(stamp_row_provenance(row, source_id, tier, ep, LICENSE_LANE_PERMISSIVE))

    for w in sorted(oa_works.values(), key=lambda x: x.get("cited_by_count") or 0, reverse=True):
        doi = (w.get("doi") or "").replace("https://doi.org/", "").strip().lower()
        if doi and doi in seen_dois:
            continue
        pmid_num = re.sub(r"\D+", "", (w.get("ids") or {}).get("pmid") or "")
        if pmid_num and pmid_num in pubmed_articles:
            continue
        title = w.get("display_name") or ""
        if not title:
            continue
        if doi:
            seen_dois.add(doi)
        pts = pubtypes.get(pmid_num, []) if pmid_num else []
        is_rev = (
            (pmid_num in MANUAL_REVIEW_OR_COMMENTARY_PMIDS if pmid_num else False)
            or any(p.lower() in NON_EXPERIMENTAL_PUBTYPES for p in pts)
            or bool(re.search(r"\b(review|minireview|guide to pharmacology)\b", title, re.I))
        )
        primary_tumor, all_tumors = classify_primary_tumor(pmid_num or None, title, "")
        mechs = [k for k, rx in MECH_MAP.items() if rx.search(title)]
        journal = ((w.get("primary_location") or {}).get("source") or {}).get("display_name")
        source_id = f"PMID:{pmid_num}" if pmid_num else (f"DOI:{doi}" if doi else w.get("id", "").split("/")[-1])

        if pmid_num and pmid_num in CURATED_TIER_ENDPOINT_OVERRIDES:
            tier, ep = CURATED_TIER_ENDPOINT_OVERRIDES[pmid_num]
            ev_type = "human_clinical_or_cohort" if tier == "clinical" else ("preclinical_in_vivo_and_in_vitro" if tier == "in_vivo" else "preclinical_in_vitro")
        elif is_rev:
            tier, ep = None, None
            ev_type = "review_or_editorial"
        else:
            tier = None
            ep = "supportive_care" if SUPP_TITLE_RE.search(title) else None
            ev_type = "openalex_title_indexed_only"

        row = {
            "record_id": w.get("id", "").split("/")[-1],
            "pmid": pmid_num or None,
            "pmcid": None,
            "doi": doi or None,
            "title": title,
            "first_author": None,
            "journal": journal,
            "year": w.get("publication_year"),
            "pubmed_publication_types": pts,
            "is_review_or_editorial": is_rev,
            "cited_by_count": w.get("cited_by_count"),
            "source_databases": ["OpenAlex"],
            "query_buckets": ["openalex_top_cited"],
            "evidence_type": ev_type,
            "primary_tumor": primary_tumor,
            "all_tumors_mentioned": all_tumors,
            "mechanisms": mechs,
            "targets_mentioned": sorted({m.group(0).upper() for m in TARGET_RE.finditer(title)}),
            "receptor_rescue_or_ko_verified": False,
            "concentrations_mentioned": [],
            "ici_interaction_signal": classify_ici_signal(pmid_num or None, mechs, title),
            "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid_num}/" if pmid_num else None,
            "doi_url": f"https://doi.org/{doi}" if doi else w.get("id"),
            "provenance": {
                "source_db": "OpenAlex",
                "source_id": w.get("id", ""),
                "paper_id": w.get("id", "").split("/")[-1],
                "source_type": "bibliographic_metadata",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "CC0",
            },
        }
        records.append(stamp_row_provenance(row, source_id, tier, ep, LICENSE_LANE_PERMISSIVE))

    for b in biorxiv_hits:
        doi = (b.get("doi") or "").strip().lower()
        if doi and doi in seen_dois:
            continue
        title = b.get("title") or ""
        abstract = b.get("abstract") or ""
        blob = f"{title} {abstract}"
        if doi:
            seen_dois.add(doi)
        primary_tumor, all_tumors = classify_primary_tumor(None, title, abstract)
        mechs = [k for k, rx in MECH_MAP.items() if rx.search(blob)]
        tier = "in_silico" if re.search(r"\b(mendelian randomization|bioinformatics|microbiome)\b", blob, re.I) else None
        ep = "antitumor" if primary_tumor == "glioblastoma_or_cns" else None
        source_id = f"DOI:{doi}"
        row = {
            "record_id": f"bioRxiv:{doi}",
            "pmid": None,
            "pmcid": None,
            "doi": doi,
            "title": title,
            "first_author": (b.get("authors") or "").split(";")[0].strip(),
            "journal": f"{b.get('server', 'bioRxiv')} (preprint)",
            "year": int(str(b.get("date", "2024"))[:4]),
            "pubmed_publication_types": ["Preprint"],
            "is_review_or_editorial": False,
            "cited_by_count": 0,
            "source_databases": ["bioRxiv"],
            "query_buckets": [f"biorxiv_{b.get('category', '')}"],
            "evidence_type": "preprint_not_peer_reviewed",
            "primary_tumor": primary_tumor,
            "all_tumors_mentioned": all_tumors,
            "mechanisms": mechs,
            "targets_mentioned": sorted({m.group(0).upper() for m in TARGET_RE.finditer(blob)}),
            "receptor_rescue_or_ko_verified": False,
            "concentrations_mentioned": [f"{m.group(1)} {m.group(2)}" for m in CONC_RE.finditer(blob)][:6],
            "ici_interaction_signal": classify_ici_signal(None, mechs, blob),
            "pubmed_url": None,
            "doi_url": f"https://doi.org/{doi}",
            "provenance": {
                "source_db": "bioRxiv",
                "source_id": doi,
                "paper_id": f"bioRxiv:{doi}",
                "source_type": "bibliographic_metadata",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Bibliographic_Metadata_Only_No_Abstract_Text",
            },
        }
        records.append(stamp_row_provenance(row, source_id, tier, ep, LICENSE_LANE_PERMISSIVE))

    exp_antitumor = [
        r for r in records
        if not r["is_review_or_editorial"]
        and r["evidence_tier"] in ("in_vitro", "in_vivo", "clinical")
        and r["endpoint_class"] == "antitumor"
    ]
    summary = {
        "schema_version": "1.1",
        "generated_utc": now,
        "total_curated_records": len(records),
        "experimental_antitumor_records_count": len(exp_antitumor),
        "reviews_or_editorials_excluded_from_experimental_counts": sum(1 for r in records if r["is_review_or_editorial"]),
        "counts_by_evidence_tier": dict(Counter(str(r["evidence_tier"]) for r in records)),
        "counts_by_endpoint_class": dict(Counter(str(r["endpoint_class"]) for r in records)),
        "experimental_antitumor_by_primary_tumor": dict(Counter(r["primary_tumor"] for r in exp_antitumor)),
        "verified_receptor_rescue_or_ko_count": sum(1 for r in records if r["receptor_rescue_or_ko_verified"]),
        "verified_receptor_rescue_pmids": sorted(VERIFIED_RECEPTOR_RESCUE_PMIDS),
        "counts_by_ici_signal": dict(Counter(r["ici_interaction_signal"] for r in records)),
        "abstract_text_policy": "Publisher abstract excerpts omitted from curated JSON; bibliographic metadata and structured classifications only.",
    }

    (args.output_dir / "1c_literature_mechanisms_ici.json").write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    (args.output_dir / "1c_literature_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"1c complete: {len(records)} total | {len(exp_antitumor)} experimental antitumor | rescue={summary['verified_receptor_rescue_or_ko_count']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

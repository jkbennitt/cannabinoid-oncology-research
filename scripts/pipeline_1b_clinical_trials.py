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

CT_FIELDS = (
    "NCTId,BriefTitle,OfficialTitle,OverallStatus,Phase,StudyType,"
    "ConditionsModule,ArmsInterventionsModule,PrimaryOutcome,SecondaryOutcome,"
    "BriefSummary,EnrollmentCount,StartDate,CompletionDate,LeadSponsorName,HasResults"
)

INTERVENTIONS = [
    "cannabis",
    "cannabinoid",
    "cannabidiol",
    "tetrahydrocannabinol",
    "dronabinol",
    "nabiximols",
    "Sativex",
    "nabilone",
    "dexanabinol",
    "Epidiolex",
    "cannabigerol",
    "marijuana",
]

EXTRA_CANCER_QUERIES = [
    ("cancer", "THC"),
    ("cancer", "CBD"),
    ("cancer", "TN-TC11G"),
    ("glioblastoma", "cannabinoid"),
    ("glioblastoma", "cannabidiol"),
    ("glioblastoma", "nabiximols"),
    ("cancer", "dexanabinol"),
]

EXCLUDED_NON_ONCOLOGY_OR_ACRONYM_NCTS = frozenset(
    {
        "NCT02054754",
        "NCT02056756",
        "NCT02071862",
        "NCT04902092",
    }
)

STUDY_GROUP_COLLAPSE: dict[str, str] = {
    "NCT01812603": "GWCA1208",
    "NCT01812616": "GWCA1208",
}

VERIFIED_SUPPORTIVE_OVERRIDES: dict[str, str] = {
    "NCT06538389": "pain_or_neuropathy",
    "NCT05119244": "epidemiology_or_exposure_observational",
    "NCT05407298": "cannabis_use_prevalence_observational",
    "NCT07107607": "cannabis_use_registry_observational",
    "NCT07661459": "ici_ancillary_avoidance_interventional",
}

VERIFIED_ANTITUMOR_INTENT_NCTS = frozenset({"NCT04428203"})

CANNABINOID_RE = re.compile(
    r"\b(cannab\w*|tetrahydrocannabinol|dronabinol|nabilone|nabiximols|sativex|marinol|syndros|"
    r"cesamet|epidiolex|dexanabinol|marijuana|marihuana|\bthc\b|\bcbd\b|\bcbg\b|\bcbn\b|"
    r"endocannabinoid|namisol|tn-tc11g|tn-tc11m|art27\.13|art26\.12|lenabasum|ajulemic|gwp42003|brc-001|ppp001|ppp005)\b",
    re.I,
)
FALSE_POS_RE = re.compile(
    r"\b(common bile duct|bile duct|biliary|cholangiocarcinoma|choledocholithiasis|total hip|total hemoglobin|tetrahydrocurcumin|tetrahydrocortisol)\b",
    re.I,
)
ANTITUMOR_OUTCOME_RE = re.compile(
    r"\b(overall survival|progression[- ]free survival|\bpfs\b|\bos\b|objective response|tumor response|tumour response|"
    r"complete response|partial response|disease control|recist|rano|anti[- ]?tumor|antitumor|anti[- ]?cancer|anticancer|"
    r"tumor growth|tumour growth|tumor size|tumor volume|ki-?67|apoptosis|biochemical recurrence|psa response|psa progression|"
    r"minimal residual disease|disease[- ]free survival|time to progression|event[- ]free survival|tumor regression|cytotoxic|"
    r"maximum tolerated dose|dose[- ]limiting toxicit|\bmtd\b|\bdlt\b|recommended phase 2 dose|\brp2d\b|"
    r"pathologic complete response|pcr rate|response rate|regimen-limiting toxicity)\b",
    re.I,
)
SUPPORTIVE_RE = re.compile(
    r"\b(pain|arthralgia|nausea|vomiting|emesis|cinv|appetite|anorexia|cachexia|weight loss|anxiety|distress|depression|"
    r"insomnia|sleep|fatigue|neuropathy|cipn|symptom|palliative|quality of life|qol|mucositis|hot flash|xerostomia|dyspnea|"
    r"spasticity|pruritus|graft[- ]versus[- ]host|gvhd|opioid|analges|comfort|well[- ]being|stress|mood|ptsd|"
    r"fear of recurrence|sexual|behavioral|cannabis use|smoking cessation|vaping|substance use|patient education|survey|prevalence|adherence|caregiver)\b",
    re.I,
)
SAFETY_PRIMARY_RE = re.compile(
    r"\b(adverse events?|dose[- ]limiting toxicit|\bdlt\b|maximum tolerated dose|\bmtd\b|regimen-limiting toxicity|safety|tolerability|ctcae)\b",
    re.I,
)
EFFICACY_PRIMARY_RE = re.compile(
    r"\b(overall survival|progression[- ]free survival|objective response|recist|response rate|tumor size|pathological complete response|pcr|cell proliferation|apoptosis)\b",
    re.I,
)

COHORT_KEYWORD_RULES: list[tuple[str, tuple[str, ...]]] = [
    ("TCGA-GBM", ("glioblastoma", "gbm", "glioma", "brain tumor", "brain cancer", "brain neoplasm", "cns tumor")),
    ("TCGA-BRCA", ("breast cancer", "breast neoplasm", "breast carcinoma", "mammary")),
    ("TCGA-COAD", ("colorectal", "colon cancer", "rectal cancer", "cancer of colon", "cancer of rectum")),
    ("TCGA-PAAD", ("pancreatic", "pancreas")),
    ("TCGA-LUAD", ("lung cancer", "non-small cell lung", "nsclc")),
    ("TCGA-PRAD", ("prostate cancer", "prostate neoplasm", "prostatic", "prostate adenocarcinoma")),
    ("TCGA-SKCM", ("melanoma",)),
    ("TCGA-LIHC", ("hepatocellular", "liver cancer", "cancer of liver")),
    ("TCGA-KIRC", ("renal cell", "kidney cancer")),
    ("TCGA-OV", ("ovarian",)),
    ("TCGA-HNSC", ("head and neck", "oral cancer", "oropharyngeal", "nasopharyngeal")),
    ("TCGA-BLCA", ("urinary bladder", "bladder cancer", "bladder neoplasm", "bladder carcinoma", "urothelial")),
    ("TCGA-LAML", ("acute myeloid leukemia", "aml")),
    ("TCGA-DLBC", ("diffuse large b-cell lymphoma", "dlbcl")),
]

TUMOR_GROUP_RULES: list[tuple[str, tuple[str, ...]]] = [
    ("glioblastoma_or_cns", ("glioblastoma", "gbm", "glioma", "brain tumor", "brain cancer", "brain neoplasm", "astrocytoma", "cns tumor")),
    ("breast_cancer", ("breast cancer", "breast neoplasm", "breast carcinoma", "mammary")),
    ("colorectal_cancer", ("colorectal", "colon cancer", "rectal cancer", "cancer of colon", "cancer of rectum")),
    ("pancreatic_cancer", ("pancreatic", "pancreas")),
    ("lung_cancer", ("lung cancer", "non-small cell lung", "nsclc", "small cell lung")),
    ("prostate_cancer", ("prostate cancer", "prostate neoplasm", "prostatic")),
    ("melanoma", ("melanoma",)),
    ("hepatocellular_carcinoma", ("hepatocellular", "liver cancer", "cancer of liver")),
    ("renal_cell_carcinoma", ("renal cell", "kidney cancer")),
    ("ovarian_gynecologic", ("ovarian", "endometrial", "cervical", "gynecologic")),
    ("hematologic_malignancy", ("leukemia", "leukaemia", "lymphoma", "myeloma", "hematologic", "haematologic", "stem cell transplant", "myelodysplastic")),
    ("head_and_neck", ("head and neck", "oral cancer", "oropharyngeal", "nasopharyngeal")),
    ("urothelial_bladder", ("bladder", "urothelial")),
    ("solid_tumors_mixed", ("solid tumor", "solid tumour", "advanced cancer", "metastatic cancer", "malignant neoplasm", "cancer", "neoplasm", "oncology", "tumor", "tumour", "malignancy")),
]


def classify_tumor_group(conditions: list[str], title: str) -> str:
    blob = (" | ".join(conditions) + " | " + title).lower()
    for label, keywords in TUMOR_GROUP_RULES:
        if any(kw in blob for kw in keywords):
            return label
    return "other_oncology"


def map_attributed_cohorts(conditions: list[str], title: str) -> list[str]:
    blob = (" | ".join(conditions) + " | " + title).lower()
    matched = [proj for proj, kws in COHORT_KEYWORD_RULES if any(kw in blob for kw in kws)]
    return sorted(set(matched))


def classify_primary_endpoint(primary_outcomes: list[str]) -> str:
    joined = " | ".join(primary_outcomes)
    if EFFICACY_PRIMARY_RE.search(joined) and not SAFETY_PRIMARY_RE.search(joined):
        return "efficacy_or_biomarker"
    if SAFETY_PRIMARY_RE.search(joined):
        return "safety_dlt_mtd"
    return "other_or_supportive"


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch, filter, and classify ClinicalTrials.gov cannabinoid oncology studies.")
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=CURATED_DIR)
    parser.add_argument("--plugins-dir", type=Path, default=DEFAULT_PLUGINS_ROOT)
    args = parser.parse_args()

    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    ct_dir = args.plugins_dir / "scientific-literature" / "skills" / "clinical_trials_database"
    now = utc_now_iso()

    for intr in INTERVENTIONS:
        page_token: str | None = None
        page = 0
        while True:
            page += 1
            out_f = args.cache_dir / f"ct_{intr}_p{page}.json"
            if not out_f.exists():
                cmd = [
                    "uv", "run", "scripts/clinical_trials_api.py", "search",
                    "--condition", "neoplasms",
                    "--intervention", intr,
                    "--fields", CT_FIELDS,
                    "--limit", "100",
                    "--count-total",
                    "--output", str(out_f),
                ]
                if page_token:
                    cmd.extend(["--page-token", page_token])
                res = subprocess.run(cmd, cwd=ct_dir, capture_output=True, text=True, check=False)
                if res.returncode != 0 or not out_f.exists():
                    break
            data = json.loads(out_f.read_text(encoding="utf-8"))
            page_token = data.get("nextPageToken")
            if not page_token or page >= 10:
                break

    for cond, intr in EXTRA_CANCER_QUERIES:
        out_f = args.cache_dir / f"ct_cancer_{intr}.json" if cond == "cancer" else args.cache_dir / f"ct_extra_{cond}_{intr}.json"
        if not out_f.exists():
            subprocess.run(
                [
                    "uv", "run", "scripts/clinical_trials_api.py", "search",
                    "--condition", cond,
                    "--intervention", intr,
                    "--fields", CT_FIELDS,
                    "--limit", "100",
                    "--count-total",
                    "--output", str(out_f),
                ],
                cwd=ct_dir,
                capture_output=True,
                text=True,
                check=False,
            )

    all_studies: dict[str, dict[str, Any]] = {}
    for f in sorted(args.cache_dir.glob("ct_*.json")):
        d = json.loads(f.read_text(encoding="utf-8"))
        for study in d.get("studies", []):
            nct = study.get("protocolSection", {}).get("identificationModule", {}).get("nctId")
            if nct:
                all_studies[nct] = study

    curated: list[dict[str, Any]] = []
    dropped = 0
    for nct, study in sorted(all_studies.items()):
        if nct in EXCLUDED_NON_ONCOLOGY_OR_ACRONYM_NCTS:
            dropped += 1
            continue
        ps = study.get("protocolSection", {})
        ident = ps.get("identificationModule", {})
        status_mod = ps.get("statusModule", {})
        design = ps.get("designModule", {})
        cond_mod = ps.get("conditionsModule", {})
        arms_mod = ps.get("armsInterventionsModule", {})
        out_mod = ps.get("outcomesModule", {})
        desc_mod = ps.get("descriptionModule", {})
        spons_mod = ps.get("sponsorCollaboratorsModule", {})

        brief_title = ident.get("briefTitle", "")
        official_title = ident.get("officialTitle", "")
        summary = desc_mod.get("briefSummary", "")
        conditions = cond_mod.get("conditions", [])
        intr_names = [i.get("name", "") for i in arms_mod.get("interventions", [])]
        intr_blob = " ".join(intr_names + [brief_title, official_title, summary])

        if not CANNABINOID_RE.search(intr_blob):
            dropped += 1
            continue
        if FALSE_POS_RE.search(intr_blob) and not re.search(
            r"\b(cannab\w*|tetrahydrocannabinol|dronabinol|nabilone|nabiximols|sativex|marijuana|dexanabinol|tn-tc11g)\b",
            intr_blob,
            re.I,
        ):
            dropped += 1
            continue

        prim_outcomes = [o.get("measure", "") for o in out_mod.get("primaryOutcomes", [])]
        prim_blob = " | ".join(prim_outcomes)
        title_and_prim = f"{brief_title} | {official_title} | {prim_blob}"
        full_blob = f"{title_and_prim} | {summary}"

        is_gvhd = bool(re.search(r"\b(graft[- ]versus[- ]host|gvhd)\b", full_blob, re.I))
        is_ici = bool(re.search(r"\b(immunotherapy|checkpoint inhibitor|pd-?1|pd-?l1|pembrolizumab|nivolumab|atezolizumab|ipilimumab|\bici\b)\b", full_blob, re.I))
        has_antitumor = bool(ANTITUMOR_OUTCOME_RE.search(title_and_prim))
        has_supportive_title = bool(SUPPORTIVE_RE.search(brief_title + " | " + prim_blob))
        is_direct_antitumor = bool(
            re.search(
                r"\b(tn-tc11g|dexanabinol|sativex.*glioblastoma|nabiximols.*glioblastoma|aristocrat.*temozolomide|"
                r"cannabidiol.*(prostate|breast cancer primary|solid tumor|multiple myeloma|glioblastoma|liver cancer)|"
                r"cannabis oil.*liver cancer|bevacizumab and cannabinoids|quadrate combination.*cannabidiol|"
                r"tolerability of cannabis.*concurrent chemoradiation.*glioblastoma)\b",
                full_blob,
                re.I,
            )
        )

        if nct in VERIFIED_SUPPORTIVE_OVERRIDES:
            intent = "supportive_care"
            subcat = VERIFIED_SUPPORTIVE_OVERRIDES[nct]
        elif nct in VERIFIED_ANTITUMOR_INTENT_NCTS:
            intent = "antitumor_intent"
            subcat = "antitumor_intent_interventional"
        elif is_gvhd:
            intent = "supportive_care"
            subcat = "gvhd_prophylaxis_or_treatment"
        elif (is_direct_antitumor or (has_antitumor and not has_supportive_title)) and design.get("studyType") == "INTERVENTIONAL" and not has_supportive_title:
            intent = "antitumor_intent"
            subcat = "antitumor_intent_interventional"
        else:
            intent = "supportive_care"
            if re.search(r"\b(pain|arthralgia|opioid|analges|neuropathy|cipn)\b", title_and_prim, re.I):
                subcat = "pain_or_neuropathy"
            elif re.search(r"\b(nausea|vomiting|emesis|cinv)\b", title_and_prim, re.I):
                subcat = "cinv_nausea_vomiting"
            elif re.search(r"\b(appetite|anorexia|cachexia|weight)\b", title_and_prim, re.I):
                subcat = "cachexia_anorexia"
            elif is_ici:
                subcat = "ici_interaction_observational_or_avoidance"
            elif re.search(r"\b(anxiety|sleep|insomnia|distress|mood|depression|fatigue|symptom|quality of life|palliative)\b", title_and_prim, re.I):
                subcat = "symptom_qol_psychosocial"
            else:
                subcat = "other_supportive_or_observational"

        endpoint_class = "antitumor" if intent == "antitumor_intent" else "supportive_care"
        study_group_id = STUDY_GROUP_COLLAPSE.get(nct, nct)
        attributed_cohorts = map_attributed_cohorts(conditions, brief_title)
        primary_ep_cat = classify_primary_endpoint(prim_outcomes)

        row: dict[str, Any] = {
            "nct_id": nct,
            "study_group_id": study_group_id,
            "brief_title": brief_title,
            "trial_intent": intent,
            "intent_subcategory": subcat,
            "primary_endpoint_category": primary_ep_cat,
            "ici_related": is_ici,
            "study_type": design.get("studyType", "UNKNOWN"),
            "phase": "/".join(design.get("phases") or ["NA"]),
            "overall_status": status_mod.get("overallStatus", "UNKNOWN"),
            "tumor_group": classify_tumor_group(conditions, brief_title),
            "attributed_cohorts": attributed_cohorts,
            "multi_tumor_cohort_count": len(attributed_cohorts),
            "conditions": conditions,
            "interventions": intr_names,
            "primary_outcomes": prim_outcomes[:5],
            "enrollment": design.get("enrollmentInfo", {}).get("count"),
            "start_date": status_mod.get("startDateStruct", {}).get("date"),
            "completion_date": status_mod.get("completionDateStruct", {}).get("date"),
            "lead_sponsor": spons_mod.get("leadSponsor", {}).get("name"),
            "has_results": bool(study.get("hasResults", False)),
            "url": f"https://clinicaltrials.gov/study/{nct}",
            "provenance": {
                "source_db": "ClinicalTrials.gov_APIv2",
                "source_id": nct,
                "paper_id": nct,
                "source_type": "registry",
                "retrieved_utc": now,
                "license_lane": LICENSE_LANE_PERMISSIVE,
                "upstream_license": "Public_Domain_US_Gov",
            },
        }
        curated.append(stamp_row_provenance(row, nct, "clinical", endpoint_class, LICENSE_LANE_PERMISSIVE))

    antitumor = [t for t in curated if t["endpoint_class"] == "antitumor"]
    distinct_antitumor_groups = sorted({t["study_group_id"] for t in antitumor})
    safety_primary_ncts = [t["nct_id"] for t in antitumor if t["primary_endpoint_category"] == "safety_dlt_mtd"]

    summary = {
        "schema_version": "1.1",
        "generated_utc": now,
        "source": "ClinicalTrials.gov API v2 (via clinical-trials-database skill wrapper)",
        "total_trials": len(curated),
        "excluded_false_positives_and_non_oncology": dropped,
        "counts_by_intent": dict(Counter(t["trial_intent"] for t in curated)),
        "distinct_antitumor_study_groups_count": len(distinct_antitumor_groups),
        "collapsed_study_groups": {"GWCA1208": ["NCT01812603", "NCT01812616"]},
        "multi_tumor_attribution_rule": (
            "Every antitumor-intent trial is credited equally (1 distinct study_group_id) to every surveyed TCGA cohort "
            "explicitly matched in its conditionsModule.conditions or briefTitle; NCT01812603 and NCT01812616 collapse to one study (GWCA1208)."
        ),
        "antitumor_safety_dlt_mtd_primary_ncts": safety_primary_ncts,
        "antitumor_safety_dlt_mtd_primary_count": len(safety_primary_ncts),
        "antitumor_nct_ids": [t["nct_id"] for t in antitumor],
        "ici_related_nct_ids": [t["nct_id"] for t in curated if t["ici_related"]],
    }

    (args.output_dir / "1b_clinical_trials.json").write_text(json.dumps(curated, indent=2) + "\n", encoding="utf-8")
    (args.output_dir / "1b_clinical_trials_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"1b complete: {len(curated)} trials | {len(antitumor)} antitumor-intent NCTs "
        f"({len(distinct_antitumor_groups)} distinct study groups, {len(safety_primary_ncts)} with safety/DLT/MTD primary endpoints)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

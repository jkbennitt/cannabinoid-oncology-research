use cannabis_onc_ingest::http::load_config_json;
use cannabis_onc_ingest::phase1_clinical_trials::{
    Phase1ClinicalTrialsConfig, TrialRegexes, classify_primary_endpoint, classify_tumor_group,
    curate_trial_study, map_attributed_cohorts,
};
use cannabis_onc_ingest::phase1_literature::{
    LitRegexes, PERTURBATION_CONCORDANT, PERTURBATION_NONE, PERTURBATION_RESCUE,
    Phase1LiteratureConfig, apply_review_metadata, classify_ici_signal, perturbation_class,
};
use cannabis_onc_ingest::phase1_ontologies::{
    Phase1OntologiesConfig, pick_best_ols_term, pick_primary_uniprot_entry,
    select_mane_or_canonical_transcript,
};
use cannabis_onc_ingest::phase1_openfda::{
    Phase1OpenFdaConfig, extract_cyp_and_transporter_flags, openfda_cache_prefix,
    openfda_drug_field,
};
use cannabis_onc_ingest::phase2_gtex_hpa::evaluate_gtex_controls;
use cannabis_onc_ingest::phase2_opentargets::summarize_association_rows;
use cannabis_onc_ingest::phase3_admet::{is_valid_cas_mod10, verify_admet_controls};
use cannabis_onc_ingest::phase3_bioactivity::{
    Phase3BioactivityCurationConfig, is_mutant_assay, map_assay_type, to_nm,
};
use cannabis_onc_ingest::phase3_library::{
    Phase3CompoundLibraryConfig, verify_stereochemical_controls,
};
use cannabis_onc_ingest::phase3_msms::run_phase3_msms;
use cannabis_onc_ingest::phase3_synthesis::Phase3SynthesisConfig;
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(Path::parent)
        .expect("workspace root")
        .to_path_buf()
}

#[test]
fn all_extracted_config_files_deserialize_cleanly() {
    let root = repo_root();
    let ont: Phase1OntologiesConfig = load_config_json(&root, "phase1_ontologies.json").unwrap();
    assert_eq!(ont.tumor_panel.len(), 16);
    assert_eq!(ont.tissue_panel.len(), 30);

    let ct: Phase1ClinicalTrialsConfig =
        load_config_json(&root, "phase1_clinical_trials.json").unwrap();
    assert!(!ct.interventions.is_empty());
    assert_eq!(ct.study_group_collapse.get("NCT01812603").map(String::as_str), Some("GWCA1208"));

    let lit: Phase1LiteratureConfig =
        load_config_json(&root, "phase1_literature_curation.json").unwrap();
    assert_eq!(lit.pubmed_queries.len(), 5);
    assert!(lit.concordant_target_validation_pmids.contains(&"30061636".to_string()));

    let fda: Phase1OpenFdaConfig = load_config_json(&root, "phase1_openfda.json").unwrap();
    assert_eq!(fda.products.len(), 4);
    assert_eq!(fda.faers_drugs.len(), 4);

    let lib: Phase3CompoundLibraryConfig =
        load_config_json(&root, "phase3_compound_library.json").unwrap();
    assert_eq!(lib.compounds.len(), 31);
    assert_eq!(lib.pocket_targets.len(), 4);

    let bio: Phase3BioactivityCurationConfig =
        load_config_json(&root, "phase3_bioactivity_curation.json").unwrap();
    assert!(!bio.literature_target_measurements.is_empty());
    assert!(!bio.cellular_oncology_evidence.is_empty());
    assert!(!bio.preclinical_pathway_evidence.is_empty());

    let syn: Phase3SynthesisConfig =
        load_config_json(&root, "phase3_synthesis_config.json").unwrap();
    assert_eq!(syn.decarb_pairs.len(), 3);
}

#[test]
fn ensembl_uniprot_and_ols4_selection_follow_biomed_hygiene() {
    let tx_json = json!({
        "Transcript": [
            {"id": "ENST00000001", "is_canonical": 1, "Translation": {"id": "ENSP00000001"}},
            {"id": "ENST00000002", "is_canonical": 0, "MANE": [{"type": "MANE_Select", "refseq_match": "NM_001841.3"}], "Translation": {"id": "ENSP00000002"}}
        ]
    });
    let (tx, refseq, ensp) = select_mane_or_canonical_transcript(&tx_json);
    assert_eq!(tx.as_deref(), Some("ENST00000002"));
    assert_eq!(refseq.as_deref(), Some("NM_001841.3"));
    assert_eq!(ensp.as_deref(), Some("ENSP00000002"));

    let up_json = json!({
        "results": [
            {"primaryAccession": "Q99999", "genes": [{"geneName": {"value": "CNR1"}}]},
            {"primaryAccession": "P34972", "genes": [{"geneName": {"value": "CNR2"}}]}
        ]
    });
    let picked = pick_primary_uniprot_entry(&up_json, "CNR2").unwrap();
    assert_eq!(picked["primaryAccession"], "P34972");

    let ols = json!({
        "terms": [
            {"label": "astrocytoma cell line", "obo_id": "EFO:0001"},
            {"label": "astrocytoma", "obo_id": "MONDO:0019781"}
        ]
    });
    let term = pick_best_ols_term(&ols, "astrocytoma", "MONDO").unwrap();
    assert_eq!(term["obo_id"], "MONDO:0019781");
}

#[test]
fn clinical_trials_filters_acronyms_false_positives_and_collapses_groups() {
    let root = repo_root();
    let cfg: Phase1ClinicalTrialsConfig =
        load_config_json(&root, "phase1_clinical_trials.json").unwrap();
    let rx = TrialRegexes::compile();

    let excluded_study = json!({
        "protocolSection": {
            "identificationModule": {"nctId": "NCT02054754", "briefTitle": "Cannabidiol test"},
            "designModule": {"studyType": "INTERVENTIONAL"}
        }
    });
    assert!(
        curate_trial_study("NCT02054754", &excluded_study, &cfg, &rx, "2026-12-06T00:00:00Z")
            .unwrap()
            .is_none()
    );

    let cbd_bile_duct = json!({
        "protocolSection": {
            "identificationModule": {"nctId": "NCT09999999", "briefTitle": "CBD stone management in common bile duct"},
            "conditionsModule": {"conditions": ["Choledocholithiasis"]},
            "armsInterventionsModule": {"interventions": [{"name": "ERCP CBD"}]},
            "designModule": {"studyType": "INTERVENTIONAL"}
        }
    });
    assert!(
        curate_trial_study("NCT09999999", &cbd_bile_duct, &cfg, &rx, "2026-12-06T00:00:00Z")
            .unwrap()
            .is_none()
    );

    let gbm_trial = json!({
        "protocolSection": {
            "identificationModule": {"nctId": "NCT01812603", "briefTitle": "Sativex + Temozolomide in Recurrent Glioblastoma"},
            "conditionsModule": {"conditions": ["Glioblastoma"]},
            "armsInterventionsModule": {"interventions": [{"name": "Nabiximols"}]},
            "outcomesModule": {"primaryOutcomes": [{"measure": "Maximum tolerated dose and adverse events"}]},
            "designModule": {"studyType": "INTERVENTIONAL", "phases": ["PHASE1"]}
        }
    });
    let curated = curate_trial_study("NCT01812603", &gbm_trial, &cfg, &rx, "2026-12-06T00:00:00Z")
        .unwrap()
        .unwrap();
    assert_eq!(curated["study_group_id"], "GWCA1208");
    assert_eq!(curated["endpoint_class"], "antitumor");
    assert_eq!(curated["primary_endpoint_category"], "safety_dlt_mtd");
    assert_eq!(curated["tumor_group"], "glioblastoma_or_cns");
    assert_eq!(
        map_attributed_cohorts(&cfg.cohort_keyword_rules, &["Glioblastoma".to_string()], "Sativex"),
        vec!["TCGA-GBM".to_string()]
    );
    assert_eq!(
        classify_primary_endpoint(&rx, &["Progression-free survival".to_string()]),
        "efficacy_or_biomarker"
    );
    assert_eq!(
        classify_tumor_group(&cfg.tumor_group_rules, &["Melanoma".to_string()], "Skin"),
        "melanoma"
    );
}

#[test]
fn literature_curation_enforces_perturbation_scope_and_preprint_isolation() {
    let root = repo_root();
    let cfg: Phase1LiteratureConfig =
        load_config_json(&root, "phase1_literature_curation.json").unwrap();
    let rx = LitRegexes::compile();

    assert_eq!(perturbation_class(&cfg, Some("36880938")), PERTURBATION_RESCUE);
    assert_eq!(perturbation_class(&cfg, Some("30061636")), PERTURBATION_CONCORDANT);
    assert_eq!(perturbation_class(&cfg, Some("16818650")), PERTURBATION_NONE);
    assert_eq!(
        classify_ici_signal(&rx, Some("40109334"), &[], "checkpoint"),
        "no_clinical_benefit_and_cb2_immunosuppression_concern"
    );
    assert_eq!(
        classify_ici_signal(
            &rx,
            Some("30670598"),
            &["ici_immunomodulation".to_string()],
            "nivolumab worse survival impaired response"
        ),
        "potential_blunting_or_worse_outcome"
    );

    let mut preprint_val = json!({
        "pmid": null,
        "doi": "10.1101/2025.01.01",
        "journal": "bioRxiv (preprint)",
        "pubmed_publication_types": ["Preprint"],
        "source_databases": ["bioRxiv"],
        "is_review_or_editorial": false,
        "primary_tumor": "glioblastoma_or_cns",
        "evidence_tier": "in_silico",
        "endpoint_class": "antitumor",
    });
    apply_review_metadata(preprint_val.as_object_mut().unwrap(), &cfg);
    assert_eq!(preprint_val["peer_review_status"], "preprint");
    assert_eq!(preprint_val["include_in_primary_score"], false);

    let mut ferro_val = json!({
        "pmid": "30061636",
        "doi": "10.1038/s41388-018-0390-1",
        "journal": "Oncogene",
        "pubmed_publication_types": ["Journal Article"],
        "source_databases": ["PubMed"],
        "is_review_or_editorial": false,
        "primary_tumor": "pancreatic_cancer",
        "evidence_tier": "in_vivo",
        "endpoint_class": "antitumor",
    });
    apply_review_metadata(ferro_val.as_object_mut().unwrap(), &cfg);
    assert_eq!(ferro_val["include_in_primary_score"], true);
    assert_eq!(ferro_val["include_in_preprint_sensitivity"], true);
}

#[test]
fn openfda_gtex_and_opentargets_helpers_preserve_controls() {
    assert_eq!(openfda_drug_field("NABILONE"), "patient.drug.medicinalproduct");
    assert_eq!(openfda_cache_prefix("NABIXIMOLS"), "faers_mp");
    assert_eq!(
        openfda_drug_field("CANNABIDIOL"),
        "patient.drug.openfda.generic_name.exact"
    );
    let flags = extract_cyp_and_transporter_flags("Inhibits CYP2C19, CYP3A4, and ABCB1/P-gp efflux.");
    assert_eq!(flags, vec!["ABCB1", "CYP2C19", "CYP3A4", "P-gp"]);

    let rows = vec![
        json!({
            "score": 0.45,
            "target": {"id": "ENSG00000188822", "approvedSymbol": "CNR2"},
            "datatypeScores": [{"id": "literature", "score": 0.45}]
        }),
        json!({
            "score": 0.90,
            "target": {"id": "ENSG00000106546", "approvedSymbol": "CYP3A4"},
            "datatypeScores": [{"id": "clinical", "score": 0.90}]
        }),
    ];
    let ot = summarize_association_rows(&rows);
    assert_eq!(ot.panel_targets_associated, 2);
    assert_eq!(ot.therapeutic_targets_associated, 1);
    assert_eq!(ot.sum_official_therapeutic_ot_score, 0.45);

    let mut by_sym = BTreeMap::new();
    by_sym.insert(
        "CNR1".to_string(),
        json!({"gtex_cns_max_tpm": 20.0, "gtex_immune_max_tpm": 0.5, "gtex_cns_to_immune_ratio": 39.235}),
    );
    by_sym.insert(
        "CNR2".to_string(),
        json!({"gtex_cns_max_tpm": 0.2, "gtex_immune_max_tpm": 8.0, "gtex_cns_to_immune_ratio": 0.026}),
    );
    by_sym.insert(
        "CYP3A4".to_string(),
        json!({"gtex_liver_tpm": 150.0, "gtex_cns_max_tpm": 0.05}),
    );
    let ctrl = evaluate_gtex_controls(&by_sym).unwrap();
    assert_eq!(ctrl["cnr1_cns_enriched_positive_control"]["passed"], true);
    assert_eq!(ctrl["cnr2_immune_vs_cns_positive_control"]["passed"], true);
    assert_eq!(ctrl["cyp3a4_hepatic_adme_positive_control"]["passed"], true);

    by_sym.insert(
        "CNR2".to_string(),
        json!({"gtex_cns_max_tpm": 9.0, "gtex_immune_max_tpm": 1.0, "gtex_cns_to_immune_ratio": 8.9}),
    );
    let neg_ctrl = evaluate_gtex_controls(&by_sym).unwrap();
    assert_eq!(neg_ctrl["cnr2_immune_vs_cns_positive_control"]["passed"], false);
}

#[test]
fn phase3_units_cas_admet_and_stereo_controls_hold() {
    assert_eq!(
        to_nm(&json!({"standard_value": 2.5, "standard_units": "uM"})),
        Some(2500.0)
    );
    assert_eq!(to_nm(&json!({"standard_value": -1.0, "standard_units": "nM"})), None);
    assert_eq!(map_assay_type("IC50", "FAAH", "endocannabinoid_enzyme"), "IC50_enzyme");
    assert_eq!(map_assay_type("IC50", "CNR2", "receptor_channel"), "IC50_receptor");
    assert!(is_mutant_assay(Some("CB2 Q63R mutant radioligand assay")));
    assert!(!is_mutant_assay(Some("Wild-type human CB2 membrane binding")));

    assert!(is_valid_cas_mod10("13956-29-1"));
    assert!(!is_valid_cas_mod10("13956-29-9"));
    assert!(!is_valid_cas_mod10("not-a-cas"));

    let mut lib_by_id = HashMap::new();
    lib_by_id.insert(
        "d9_thc".to_string(),
        json!({
            "molecular_formula": "C21H30O2",
            "inchikey": "CYQFCXCEBYINGO-IAGOWNOFSA-N",
            "inchikey_connectivity": "CYQFCXCEBYINGO",
            "inchikey_stereo": "IAGOWNOFSA",
            "isomeric_smiles": "d9",
            "exact_monoisotopic_mass": 314.224580,
            "ph74_formal_charge": 0,
            "ph74_ionization_class": "neutral",
            "pains_alerts": 0,
        }),
    );
    lib_by_id.insert(
        "d8_thc".to_string(),
        json!({
            "molecular_formula": "C21H30O2",
            "inchikey": "CYQFCXCEBYINGO-OTZNYPQRSA-N",
            "isomeric_smiles": "d8",
            "ph74_formal_charge": 0,
            "ph74_ionization_class": "neutral",
            "pains_alerts": 0,
        }),
    );
    for aid in ["thca_a", "cbda", "cbga"] {
        lib_by_id.insert(
            aid.to_string(),
            json!({
                "inchikey": format!("ACID_{aid}"),
                "exact_monoisotopic_mass": 314.224580 + 43.989829,
                "ph74_formal_charge": -1,
                "ph74_ionization_class": "anion",
            }),
        );
    }
    for extra_acid in ["11_cooh_d9_thc", "7_cooh_cbd"] {
        lib_by_id.insert(
            extra_acid.to_string(),
            json!({"ph74_formal_charge": -1, "ph74_ionization_class": "anion"}),
        );
    }
    for nid in ["cbd", "cbg", "cbc", "cbn", "d9_thcv", "cbdv", "jwh_133"] {
        lib_by_id.insert(
            nid.to_string(),
            json!({
                "inchikey": format!("NEUT_{nid}"),
                "exact_monoisotopic_mass": 314.224580,
                "ph74_formal_charge": 0,
                "ph74_ionization_class": "neutral",
                "pains_alerts": 0,
            }),
        );
    }
    let plus_d9 = json!({
        "inchikey": "CYQFCXCEBYINGO-FLIPPED-N",
        "inchikey_connectivity": "CYQFCXCEBYINGO",
        "inchikey_stereo": "FLIPPED",
    });
    let stereo = verify_stereochemical_controls(&lib_by_id, &plus_d9, 43.989829).unwrap();
    assert_eq!(stereo["delta9_vs_delta8_distinct_inchikey"]["passed"], true);
    assert_eq!(stereo["enantiomer_stereo_block_distinct"]["passed"], true);

    let pains_ctrl = json!({"pains_alerts": 1, "pains_alert_names": ["rhodanine"]});
    let admet = verify_admet_controls(&lib_by_id, &pains_ctrl).unwrap();
    assert_eq!(admet["pains_positive_vs_negative_control"]["passed"], true);

    assert!(verify_admet_controls(&lib_by_id, &json!({"pains_alerts": 0})).is_err());
}

#[test]
fn phase3_msms_matches_committed_curated_schema_and_precursor_rows() {
    let root = repo_root();
    let curated = root.join("data").join("curated");
    let tmp = TempDir::new().unwrap();
    fs::copy(
        curated.join("3a_compound_library.json"),
        tmp.path().join("3a_compound_library.json"),
    )
    .unwrap();
    let stats = run_phase3_msms(&root, &root.join("data/raw/msms"), tmp.path()).unwrap();
    assert_eq!(stats.status, "skipped_no_spectra_provided");
    assert_eq!(stats.ref_rows, 31);

    let produced: Value =
        serde_json::from_str(&fs::read_to_string(tmp.path().join("3e_msms_chemotyping.json")).unwrap())
            .unwrap();
    let committed: Value =
        serde_json::from_str(&fs::read_to_string(curated.join("3e_msms_chemotyping.json")).unwrap())
            .unwrap();

    assert_eq!(produced["status"], committed["status"]);
    assert_eq!(produced["spectra_input_dir"], committed["spectra_input_dir"]);
    assert_eq!(
        produced["configured_workflow_skills"],
        committed["configured_workflow_skills"]
    );
    let prod_rows = produced["theoretical_precursor_reference"].as_array().unwrap();
    let comm_rows = committed["theoretical_precursor_reference"].as_array().unwrap();
    assert_eq!(prod_rows.len(), comm_rows.len());
    for (p, c) in prod_rows.iter().zip(comm_rows.iter()) {
        assert_eq!(p["compound_id"], c["compound_id"]);
        assert_eq!(p["inchikey"], c["inchikey"]);
        assert_eq!(p["exact_monoisotopic_mass"], c["exact_monoisotopic_mass"]);
        assert_eq!(p["theoretical_mh_plus_mz"], c["theoretical_mh_plus_mz"]);
        assert_eq!(p["theoretical_mh_minus_mz"], c["theoretical_mh_minus_mz"]);
    }
}

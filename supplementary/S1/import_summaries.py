"""Collect aggregate inputs from the archived analysis and its creatinine addendum."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from source_extract import digest, require, save_csv

TABLES = [
    "st001639_baseline", "gut_plasma_adjusted", "copd_stool_genus_adjusted",
    "cross_cohort_genus_overlap", "spiromics_fev1_metabolites_adjusted", "hippurate_sensitivity",
    "copd_metabolites_adjusted", "st001639_missingness", "arivale_missingness", "copd_stool_missingness",
    "st002088_missingness", "aecopd_serum_fecal_correlations", "aecopd_taxon_serum_correlations",
    "copd_stool_fev1_within_cases", "ipa_fev1_cross_cohort_overlap", "hummanet_xuq_gut_serum_transport",
    "xuq_original_source_robustness", "st001639_all_named_sensitivity", "bowerman_data2873_genus_unadjusted",
    "bowerman_data2873_genus_overlap", "supplementary_table_s21_renal_signal_sensitivity"
]
AUDITS = {
    "audit": ["st001639", "arivale", "candidate_metabolites"],
    "aecopd_paired_audit": ["case_n", "control_n", "case_keys_exactly_match_all_omics", "metabolite_control_n"],
    "bowerman_stool_audit": ["source_sample_columns", "bowerman_copd_n", "bowerman_control_n",
                              "source_variant_rows", "frequency_equal_matrix_sum_variant_rows"],
    "copd_stool_audit": ["clinical_rows", "stool_rows", "stool_copd_cases", "stool_controls",
                         "exact_genus_overlap", "hippurate_fdr_hit_overlap", "fev1_complete_case_n"],
    "spiromics_fev1_audit": ["metabolite_samples", "clinical_samples", "never_smoker_dash_pack_years_set_to_zero"],
    "xuq_original_source_audit": ["bundle_matched_source_metadata_and_plasma", "control_labels",
                                  "control_labels_with_all_12_disease_flags_N",
                                  "eligible_control_no_recorded_disease_no_recent_antibiotic",
                                  "bacteroides_hippurate_source_adjusted",
                                  "bacteroides_hippurate_cystatin_c_instead_of_creatinine",
                                  "bacteroides_hippurate_generation_strata"]
}


def extract(archive, addendum, folder):
    folder.mkdir(parents=True, exist_ok=False)
    hashes = []

    def record(name, data, target):
        hashes.append(dict(source=name, sha256=digest(data), extracted_as=target))

    record(archive.name, archive.read_bytes(), "selected aggregate results")
    with ZipFile(archive) as z:
        for i, stem in enumerate(TABLES, 1):
            name = "results/" + stem + ".csv"
            data = z.read(name) if i < 21 else (addendum / name).read_bytes()
            dest = f"S{i}.csv"
            (folder / dest).write_bytes(data)
            record(name if i < 21 else "reviewer_addendum_2026-10-02/" + name, data, dest)
        data = z.read("results/st002088_baseline.csv")
        record("results/st002088_baseline.csv", data, "st002088_baseline.csv")
        (folder / "st002088_baseline.csv").write_bytes(data)
        audit = {}
        for stem, keys in AUDITS.items():
            name = "results/" + stem + ".json"
            data = z.read(name)
            d = json.loads(data)
            audit[stem] = {k: d[k] for k in keys}
            record(name, data, "audit_extract.json")
        for stem in ("analyze_pilot", "analyze_spiromics_fev1", "analyze_copd_stool", "audit_xuq_original_source"):
            name = "scripts/" + stem + ".py"
            record(name, z.read(name), "method reference only")
    (folder / "audit_extract.json").write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n",
                                               encoding="utf-8", newline="\n")
    require(len(hashes) == 1 + len(TABLES) + 1 + len(AUDITS) + 4, "Missing source")
    save_csv(folder / "archive_source_sha256.csv", hashes)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive", type=Path)
    ap.add_argument("addendum", type=Path)
    ap.add_argument("directory", type=Path, help="New output directory")
    args = ap.parse_args()
    extract(args.archive, args.addendum, args.directory)

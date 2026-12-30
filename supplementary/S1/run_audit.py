"""Rebuild the supplementary tables without network access or participant data."""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

from source_extract import CANDIDATES, digest, require, save_csv

BASE = Path(__file__).resolve().parent
I = BASE / "inputs"
A = I / "archive"
P = I / "public"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def single(records, **labels):
    subset = [r for r in records if all(r[k] == v for k, v in labels.items())]
    require(len(subset) == 1, f"Expected one match for {labels}")
    return subset[0]


def bh(values):
    """Return Benjamini-Hochberg adjusted P values in the original order."""
    n = len(values)
    require(n > 0 and all(math.isfinite(x) and 0 <= x <= 1 for x in values), "Invalid P vector")
    order = sorted(range(n), key=values.__getitem__)
    adjusted, minimum = [None] * n, 1.
    for j in range(n, 0, -1):
        i = order[j-1]
        minimum = min(minimum, values[i] * n / j)
        adjusted[i] = minimum
    return adjusted


def family_checks(tables, out):
    families = [
        (2, "Arivale", "p", "q_bh_all", None), (3, "DATA2873", "p", "q_bh_stool", None),
        (5, "ST002088", "p", "q_bh_5", None), (7, "ST001639", "p", "q_bh_5", None),
        (12, "AECOPD", "p", "q_BH_40", None), (13, "AECOPD", "p", "q_BH_1400", None),
        (14, "DATA2873", "p", "q_bh_case_genera", None), (16, "XuQ", "xuq_p", "xuq_q_family", "population"),
        (17, "XuQ", "p", "q_bh_115", None), (18, "ST001639", "p", "q_bh_named", None),
        (19, "Stool comparison", "p", "q_bh_within_cohort", "cohort"),
        (21, "ST001639", "p", "q_bh_5_within_specification", "specification")
    ]
    result = []
    for number, name, p_field, q_field, group in families:
        records = tables[number]
        if number == 18:
            records = [r for r in records if r["status"] == "ok"]
        for g in sorted({r[group] if group else "all eligible rows" for r in records}):
            subset = [r for r in records if not group or r[group] == g]
            q = bh([float(r[p_field]) for r in subset])
            gap = max(abs(value - float(r[q_field])) for value, r in zip(q, subset))
            require(gap <= 1e-12, "BH values disagree")
            use = {16:"Historical only. Family dependence not modelled. Do not interpret intervals, P or q.",
                   18:"Historical only. Superseded by the defined full HC3 analysis.",
                   12:"Exploratory. Asymptotic Spearman P values with n=22.",
                   13:"Exploratory. Asymptotic Spearman P values with n=22."}.get(number, "Arithmetic check")
            result.append(dict(table=f"S{number}", source=name, subset=g, n_tests=len(q),
                               n_q_below_005=sum(v < 0.05 for v in q), min_q=min(q),
                               max_abs_difference=gap, p_field=p_field, q_field=q_field, interpretation=use))
    save_csv(out / "family_checks.csv", result)
    return result


def compare(t, out):
    published = read(P / "published_coefficients.csv")
    archived = sorted([r for r in t[18] if r["status"] == "ok"], key=lambda r: float(r["p"]))
    refit = read(I / "mwtab_all.csv")
    strict = sorted([r for r in refit if r["status"] == "ok"], key=lambda r: float(r["p"]))
    sensitivity = sorted([r for r in refit if r["status"] in ("ok","unit_leverage_contrast_only")],
                         key=lambda r: float(r["p"]))
    methods = []
    for analysis, group, qfield, label in [
        ("Primary full HC3", strict, "q_wide_HC3", "feature"),
        ("Contrast sensitivity", sensitivity, "q_wide_contrast", "feature"),
        ("Historical S18 only", archived, "q_bh_named", "metabolite")]:
        values = bh([float(r["p"]) for r in group])
        error = max(abs(q - float(r[qfield])) for r, q in zip(group, values))
        require(error <= 1e-12, "Wide-family q discrepancy")
        h = next(i for i, r in enumerate(group) if r[label] == "hippurate")
        methods.append(dict(analysis=analysis, m=len(group), minimum_q=min(values),
                            n_q_below_005=sum(q < .05 for q in values), hippurate_rank=h+1,
                            hippurate_q=values[h], max_abs_difference=error))
    save_csv(out / "wide_families.csv", methods)
    rows = {m: dict(metabolite=m) for m in CANDIDATES}
    for cohort in ("COPDGene", "SPIROMICS"):
        group = [single(published, metabolite=m, cohort=cohort) for m in CANDIDATES]
        for item, q5 in zip(group, bh([float(r["p"]) for r in group])):
            d = rows[item["metabolite"]]
            for key in ["sheet", "row", "beta", "se", "p", "q_published"]:
                d[cohort + "_" + key] = item[key]
            d[cohort + "_q5_post_hoc"] = q5
    for m, d in rows.items():
        r = single(t[7], metabolite=m)
        full = single(archived, metabolite=m)
        corrected = single(strict, feature=m)
        original = single(t[21], metabolite=m, specification="original_covariates")
        sensitivity = single(t[21], metabolite=m, specification="plus_creatinine_relative_signal")
        for field in ("n_complete", "beta", "lo", "hi", "p"):
            require(float(r[field]) == float(full[field]) == float(original[field]), "Inconsistent baseline")
            d["ST001639_" + field] = r[field]
        for k, field in [("n","n_complete"),("beta","beta"),("lo95","lo"),("hi95","hi"),("p","p")]:
            require(abs(float(r[field])-float(corrected[k])) < 1e-10, "Independent candidate mismatch")
        d["ST001639_q_full_HC3"] = corrected["q_wide_HC3"]
        d["ST001639_full_HC3_m"] = len(strict)
        d["ST001639_nominal_rank_full_HC3"] = strict.index(corrected) + 1
        d["ST001639_q_contrast_sensitivity"] = corrected["q_wide_contrast"]
        d["ST001639_q_archive_S18"] = full["q_bh_named"]
        d["ST001639_q5_exploratory"] = r["q_bh_5"]
        require(sensitivity["n_complete"] == r["n_complete"], "Sensitivity denominator changed")
    save_csv(out / "candidate_comparison.csv", list(rows.values()))
    return rows


def diagnostics(t, out):
    """Trace the leverage and export comparisons to the independent aggregate model tables."""
    archived = {r["metabolite"]: r for r in t[18] if r["status"] == "ok"}
    flagged = "methylnaphthyl sulfate (2)*"
    require(len(archived) == 985 and float(archived[flagged]["p"]) == 1., "Historical S18 table differs")
    result = []
    for source in ["mwtab", "datatable"]:
        source_rows = read(I / (source + "_all.csv"))
        keys = [r["feature"].replace(",", "_").replace("'", "^") for r in source_rows]
        require(len(keys) == len(set(keys)) == 1174, "Nonunique archive feature keys")
        require(set(keys) == {r["metabolite"] for r in t[18]}, "Archive keys differ")
        models = {key:r for key,r in zip(keys, source_rows) if r["p"]}
        require(set(models) == set(archived), "Wide features do not match")
        units = Counter(int(r["unit_leverages"]) for r in models.values())
        require(units == {0:954, 1:22, 2:8, 3:1}, "Unit-leverage counts differ")
        other = [k for k in models if k != flagged]
        gap = max(abs(float(archived[k]["p"]) - float(models[k]["p"])) for k in other)
        result.append(dict(export=source, models=len(models), full_HC3=units[0],
                           one_unit_row=units[1], two_unit_rows=units[2], three_unit_rows=units[3],
                           within_model_occurrences=sum(n*k for n,k in units.items()),
                           flagged_feature=flagged, flagged_contrast_p=models[flagged]["p"],
                           other_features=len(other), other_max_abs_p_gap_from_S18=gap))
    save_csv(out / "export_comparison.csv", result)
    groups = {"all":"all", "former_smokers":"former smoker", "current_smokers":"current smoker",
              "male":"M", "female":"F", "white":"White", "all_winsor_log_1_99":"all_winsor_01_99"}
    refit = read(I / "extra_sensitivity.csv")
    require(len(t[6]) == len(refit) == len(groups), "Unexpected subgroup table size")
    result = []
    for r in t[6]:
        check = single(refit, group=groups[r["stratum"]])
        full = int(check["unit_leverages"]) == 0
        prefix = "" if full else "contrast_only_"
        require(int(r["n_complete"]) == int(check["n_complete"]), "Different model size")
        gaps = {f:abs(float(r[f])-float(check[f if f == "beta" else prefix+f])) for f in ["beta","lo","hi","p"]}
        require(max(gaps.values()) < 1e-10, "S6 contrast mismatch")
        result.append(dict(archive_group=r["stratum"], independent_group=check["group"],
                           complete=int(check["n_complete"]), unit_leverages=int(check["unit_leverages"]),
                           interval_check="full HC3" if full else "zero-weight case contrast only",
                           **{"absolute_gap_" + f:v for f,v in gaps.items()}))
    save_csv(out / "hippurate_checks.csv", result)


def coverage(audit, out):
    inventory = read(I / "release_inventory.csv")
    ae = audit["aecopd_paired_audit"]
    require(ae["case_keys_exactly_match_all_omics"] and ae["metabolite_control_n"] == 0, "Check pairing")
    pair_counts = {"Arivale": audit["audit"]["arivale"]["matched_rows"],
                   "XuQ": audit["xuq_original_source_audit"]["bundle_matched_source_metadata_and_plasma"],
                   "AECOPD": ae["case_n"]}
    require(len(inventory) == len({r["release"] for r in inventory}) == 7, "Check inventory")
    for r in inventory:
        r["linked_records_including_inferred"] = pair_counts.get(r["release"], 0)
        require((r["paired_evidence"] != "absent") == (r["linked_records_including_inferred"] > 0), "Pairing disagreement")
    save_csv(out / "release_coverage.csv", inventory)
    results = []
    for scenario, allowed in [("Including inferred AECOPD blood block", {"documented", "inferred"}),
                              ("Documented blood only", {"documented"})]:
        passes = inventory
        for i, (condition, keep) in enumerate([
            ("Eligible processed releases", lambda r: True),
            ("Any stool and circulating signal linked within a person", lambda r: r["paired_evidence"] in allowed),
            ("At least one such COPD case", lambda r: r["paired_copd_cases"] == "yes"),
            ("At least one such control as well", lambda r: r["paired_controls_for_copd"] == "yes"),
            ("Same visit verified in both groups", lambda r: r["concurrent_sampling_verified"] == "yes"),
            ("All five blood annotations available", lambda r: r["five_blood_annotations"] == "yes")
        ]):
            passes = [r for r in passes if keep(r)]
            results.append(dict(scenario=scenario, stage=i, condition=condition, n_releases=len(passes),
                                denominator=len(inventory), releases=" | ".join(r["release"] for r in passes)))
    save_csv(out / "pairing_stages.csv", results)
    return results


def demographics(t, audit, out):
    meta = {s: read(P / (s + "_metadata.csv")) for s in ["ST001639", "ST002088"]}
    for s in meta:
        fields = json.loads((P / (s + "_fields.json")).read_text(encoding="utf-8"))
        require(all(fields["agreement_with_first_block_for_audited_fields"]), "Label mismatch between assays")
    def count(accession, **labels):
        return sum(int(r["n"]) for r in meta[accession] if all(r[k] == v for k, v in labels.items()))
    fn = audit["audit"]["st001639"]
    require(fn["clinical_rows"] == count("ST001639"), "ST001639 metadata discrepancy")
    smoking = []
    for group in ("case", "control", "NA"):
        br = single(t[1], group=group) if group != "NA" else None
        for label, field in [("current smoker", "current_smoker_n"), ("former smoker", "former_smoker_n"), ("NA", "smoking_missing_n")]:
            all_n = count("ST001639", copd_label=group, smoking_label=label)
            n = int(br[field]) if br else 0
            require(all_n >= n, "Incompatible margins")
            smoking.append(dict(release="ST001639", copd_label=group, smoking=label,
                                metadata_n=all_n, analysis_pool_n=n, difference=all_n-n,
                                analysis_pool="Keyed measurement and COPD label before covariate exclusions"))
    st2 = read(A / "st002088_baseline.csv")[0]
    for label, field in [("Current Smoker", "current_smoker_n"), ("Former Smoker", "former_smoker_n"),
                         ("Never Smoked", "never_smoker_n"), ("NA", None)]:
        all_n = count("ST002088", smoking_label=label)
        n = int(st2[field]) if field else int(single(t[11], field="smoking")["missing_or_nonpositive"])
        require(n == all_n, "ST002088 smoking totals differ")
        smoking.append(dict(release="ST002088", copd_label="no COPD field", smoking=label, metadata_n=all_n,
                            analysis_pool_n=n, difference=all_n-n, analysis_pool="All assayed before covariate exclusions"))
    save_csv(out / "smoking_margins.csv", smoking)
    info = []
    def add(source, measure, n, evidence):
        info.append(dict(source=source, measure=measure, n=n, evidence=evidence))
    for r in read(I / "published_design.csv"):
        cohort = "Published " + r["cohort"]
        add(cohort, "Initially selected", r["initial_n"], r["location"])
        add(cohort, "After selection", r["analysed_n"], r["location"])
        add(cohort, "Reported cases summed over sexes", int(r["cases_male"]) + int(r["cases_female"]), r["location"])
    for group in ("case", "control", "NA"):
        add("ST001639", "All metadata with COPD=" + group, count("ST001639", copd_label=group), "Public metadata")
    for field in ("clinical_rows", "matrix_samples", "excluded_missing_copd", "case", "control"):
        add("ST001639", field, fn[field], "audit.json")
    require(fn["matrix_samples"] - fn["excluded_missing_copd"] == sum(int(r["n"]) for r in t[1]) == fn["case"] + fn["control"], "Case pool differs")
    for r in t[7]:
        add("ST001639", "Complete records for " + r["metabolite"], r["n_complete"], "S7")
    add("ST002088", "All metadata", count("ST002088"), "Public metadata")
    add("ST002088", "Never smokers", count("ST002088", smoking_label="Never Smoked"), "Public metadata")
    n = count("ST002088", pack_year_action="zero for dash")
    require(n == audit["spiromics_fev1_audit"]["never_smoker_dash_pack_years_set_to_zero"], "Pack-year counts differ")
    add("ST002088", "Never smokers with dash recoded to zero pack-years", n, "Public metadata and spiromics_fev1_audit.json")
    require(len(set(r["n_complete"] for r in t[5])) == 1, "Check FEV1 complete cases")
    add("ST002088", "Complete for each FEV1 model", t[5][0]["n_complete"], "S5")
    save_csv(out / "denominators.csv", info)


def displays(t, audit, out):
    hip = [dict(r, genus=r["taxon"].split(".")[-1]) for r in t[2] if r["metabolite"] == "hippurate"]
    named = {r["genus"]: r for r in hip if r["genus"] not in ("", "nan", "uncultured")}
    sig = sorted([r for r in hip if float(r["q_bh_all"]) < 0.05], key=lambda r: float(r["p"]))
    top = [r["taxon"] for r in sig if not r["taxon"].endswith(".nan")][:8]
    shared = set(named) & {r["genus"] for r in t[3]}
    require(shared == {r["genus"] for r in t[4]}, "Mismatch in exact-name overlaps")
    overlapping = sorted([r for r in t[4] if float(r["q_bh_all"]) < 0.05], key=lambda r: float(r["p_stool"]))
    require(len(overlapping) == audit["copd_stool_audit"]["hippurate_fdr_hit_overlap"], "S4 selection differs")
    shown = [r["genus"] for r in overlapping[:10]]
    result = []
    for r in sorted(hip, key=lambda x: float(x["p"])):
        g = r["genus"]
        stool = single(t[3], genus=g) if g in shared else None
        if stool:
            other = single(t[4], genus=g)
            require(abs(float(other["q_bh_all"]) - float(r["q_bh_all"])) <= 1e-15 and
                    float(other["p_stool"]) == float(stool["p"]), "S4 P or q differs")
        result.append(dict(taxon=r["taxon"], genus_label=g, terminal_nan=g == "nan",
                           arivale_p=r["p"], arivale_q355=r["q_bh_all"], arivale_display=r["taxon"] in top,
                           exact_overlap=g in shared, stool_p=stool["p"] if stool else "",
                           stool_q85=stool["q_bh_stool"] if stool else "", stool_display=g in shown))
    save_csv(out / "feature_selection.csv", result)
    return dict(features=len(hip), terminal_nan=sum(r["terminal_nan"] for r in result), significant_hippurate=len(sig),
                significant_unnamed=sum(r["genus"] == "nan" for r in sig), arivale_shown=len(top),
                shared=len(shared), selected=len(overlapping), stool_shown=len(shown))


def xuq(t, audit, out):
    data = audit["xuq_original_source_audit"]
    base = data["bacteroides_hippurate_source_adjusted"]
    reference = single(t[17], metabolite="hippurate", genus="Bacteroides")
    require(all(float(base[k]) == float(reference[k]) for k in ["n", "family_stems", "beta", "ci95_low", "ci95_high", "p", "q_bh_115"]), "XuQ inconsistent")
    result = []
    covars = "age, sex, BMI, log2 creatinine, current smoking, fruit frequency"
    for name, d, adjustment in [
        ("Source-adjusted", base, covars),
        ("Cystatin C", data["bacteroides_hippurate_cystatin_c_instead_of_creatinine"], covars.replace("creatinine", "cystatin C")),
        *[(label, row, "age, sex, log2 creatinine") for label, row in data["bacteroides_hippurate_generation_strata"].items()]
    ]:
        result.append(dict(analysis=name, adjustment=adjustment, **{k: d.get(k, "") for k in
                           ["n", "family_stems", "beta", "ci95_low", "ci95_high", "p", "q_bh_115"]}))
    save_csv(out / "xuq_sensitivities.csv", result)


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    audit = json.loads((A / "audit_extract.json").read_text(encoding="utf-8"))
    t = {i: read(A / f"S{i}.csv") for i in range(1, 22)}
    require(audit["audit"]["candidate_metabolites"] == CANDIDATES, "Candidate set differs")
    families = family_checks(t, out)
    contrasts = compare(t, out)
    diagnostics(t, out)
    pairing = coverage(audit, out)
    demographics(t, audit, out)
    display = displays(t, audit, out)
    xuq(t, audit, out)
    summary = dict(bh_checks=len(families), max_absolute_q_discrepancy=max(r["max_abs_difference"] for r in families),
                   candidate_count=len(contrasts), st001639_archive_status=dict(Counter(r["status"] for r in t[18])),
                   st001639_refit_status=dict(Counter(r["status"] for r in read(I / "mwtab_all.csv"))),
                   pairing_release_counts=[r["n_releases"] for r in pairing], display_counts=display)
    (out / "verification.json").write_text(json.dumps(summary, indent=2, sort_keys=True)+"\n", encoding="utf-8", newline="\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New directory for audit results")
    parser.add_argument("--compare", action="store_true", help="Check every regenerated file against the distributed outputs")
    args = parser.parse_args()
    main(args.directory)
    if args.compare:
        def inventory(folder):
            return {p.name: digest(p.read_bytes()) for p in folder.iterdir() if p.is_file()}
        require(inventory(args.directory) == inventory(BASE / "results"), "Output hashes differ")
        print("All regenerated result files match the distributed files byte for byte.")

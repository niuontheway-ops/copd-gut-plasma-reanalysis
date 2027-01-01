# Plasma hippurate, COPD and gut microbial profiles

The [supplementary analyses](supplementary/README.md) contain the code and aggregate results for the comparison of seven public releases, the plasma analyses, the figure sources and [Tables S1–S21](supplementary/Tables/). Use the [ST001639 recalculation](supplementary/S3/README.md) for the wide plasma panel. Table S18 preserves the earlier output. The 954 models with estimable full HC3 covariance and the sensitivity analysis of 985 contrasts are reported separately.

## Reproduce the analyses

- [S1](supplementary/S1/README.md) reproduces the release audit, published comparisons and multiple-testing checks from aggregate inputs.
- [S2](supplementary/S2/README.md) regenerates all 12 figures from aggregate data. [Download Supplementary File S2](supplementary/Supplementary_File_S2.zip) or [view the five main and seven supplementary figures](supplementary/Figures/).
- [S3](supplementary/S3/README.md) checks the ST001639 estimates and documents how to repeat the regressions on the public source files.
- [File checksums](SHA256SUMS.txt) list SHA-256 digests of the distributed files. Retain the original line endings when checking them.

The source studies control access to individual records. Use the [study identifiers, sources and reuse terms](supplementary/README.md#sources-and-reuse) to obtain these data. The initial archive and the creatinine analysis use a separate environment from the supplementary analyses.

## Original cross-cohort analysis

Extract [the analysis ZIP](COPD_GUT_PLASMA_CODE_DERIVED_RESULTS.zip) into a working directory with `scripts/`, `sources/` and `results/` subdirectories. The source data are excluded. Both `analyze_pilot.py` and `analyze_copd_stool.py` document the Python 3.12 environment. Only their module docstrings differ from the September archive. All executable statements and aggregate results are unchanged. The [September archive](https://github.com/niuontheway-ops/copd-gut-plasma-reanalysis/blob/09714cdf795c1104094adf561c42b7c6bff649cc/COPD_GUT_PLASMA_CODE_DERIVED_RESULTS_2026-09-26.zip) is the reference for the original archive and helper-script hashes in S1 and the October addendum.

Run on Python 3.12 after obtaining the public source files under the relative paths expected by each script. Install `requirements-pilot.txt` and `requirements-hummanet.txt` into the project-local `.deps` directory, then run in this order: `analyze_pilot.py`, `analyze_copd_stool.py`, `analyze_spiromics_fev1.py`, `analyze_aecopd_paired.py`, `analyze_xuq_gut_serum.py`, `audit_xuq_original_source.py`, `audit_published_ltrc.py`, `analyze_bowerman_stool.py`, `plot_cohort_flow.py`. The separate `analyze_mtbls9119.py` output is an eligibility audit, not a manuscript result. `fetch_public.py` and `audit_hummanet.py` help inspect/download public deposits but do not override their reuse terms.

The authors' access to the source studies does not confer permission to redistribute participant-level records. The public Arivale subset has no explicit redistribution licence in the archived documentation. The LTRC workbooks supplied aggregate literature comparisons only.

## Relative creatinine signal

The [October addendum](reviewer_addendum_2026-10-02/) includes the analysis plan, Python script, ten aggregate estimates in Table S21, the original version of Figure S5 and the audit record. The [current Figure S5](supplementary/Figures/Figure_S5.png) plots the Table S21 estimates. The hippurate coefficient changed from 0.219943 to 0.220825 after adding an uncalibrated creatinine signal. This post hoc comparison cannot establish the adequacy of renal adjustment. Neither age nor measured clinical renal function was available for this analysis. The Benjamini–Hochberg correction was applied to five candidates within each model specification.

Obtain the four ST001639 assay matrices and their metadata from Metabolomics Workbench, using the filenames in the audit. Install the original dependencies and an HTML parser compatible with `pandas.read_html()`, such as `lxml`. Run the following command from the repository root, specifying the extracted project and a new output directory.

```text
python reviewer_addendum_2026-10-02/analyze_renal_signal_sensitivity.py --source-project PATH_TO_EXTRACTED_ORIGINAL_PROJECT --output-dir PATH_TO_NEW_AGGREGATE_OUTPUTS
```

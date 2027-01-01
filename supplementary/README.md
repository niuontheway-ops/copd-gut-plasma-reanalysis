# Supplementary analyses of COPD, plasma metabolites and stool profiles

The S1, S2, S3 and Tables directories mirror the four supplementary archives accompanying the article. The Figures directory contains the rendered images. The [repository root](../) also contains the original analysis materials and the addendum on adjustment for the relative creatinine signal.

| Directory | Contents and use |
| --- | --- |
| [S1](S1/README.md) | Audit of seven selected releases, record counts, comparisons with published coefficients and checks of multiple-testing corrections. The scripts work from aggregate inputs. |
| [S2](S2/README.md) | [Plotting code and aggregate inputs](Supplementary_File_S2.zip) for Figures 1–5 and S1–S7. The [figure index](S2/figure_index.csv) identifies each input, selection rule and plotting function. |
| [Figures](Figures/) | Twelve reference images at 600 dpi. Their [SHA-256 checksums](S2/rendered_sha256.csv) are included in S2. |
| [S3](S3/README.md) | Independent recalculation of the ST001639 plasma contrasts, checks across data exports, model diagnostics and comparisons with historical estimates. |
| [Tables](Tables/README.txt) | Tables S1–S21 in CSV format and notes on the interpretation of Tables S6, S9, S16 and S18. |

The audit counts seven releases, including two from the same SPIROMICS cohort. It asks whether a single release links stool profiles and circulating metabolites for at least one person with COPD and one control. No records were linked across releases.

## File integrity and archive versions

The [repository checksum list](../SHA256SUMS.txt) covers the four archive directories, the S2 ZIP and all 12 rendered figures. Each archive directory preserves the files and layout of the corresponding supplementary ZIP. S1 and S2 also include their own checksum lists. In S3, the frozen results and the separate Table S6 recalculation have their own checksums.

The [analysis archive](../COPD_GUT_PLASMA_CODE_DERIVED_RESULTS.zip) at the repository root has a shorter filename and revised environment documentation. The analysis is unchanged. The optional import example in [S1](S1/README.md) uses the original filename, `COPD_GUT_PLASMA_CODE_DERIVED_RESULTS_2026-09-26.zip`. For an exact comparison with the historical archive, use the original ZIP from commit `09714cdf795c1104094adf561c42b7c6bff649cc`. Retain the source checksums recorded in S1 for that comparison.

## Reproduce the aggregate checks and figures

Use a working copy and preserve the distributed files and line endings for checksum comparisons. The commands below run offline once the dependencies are installed. Run each command from the directory shown. Use new output directories for S1 and S2. The S3 check regenerates files in `comparisons/`.

| Directory | Command | Environment used for the supplementary analyses |
| --- | --- | --- |
| `S1/` | `python -B run_audit.py check --compare` | Python 3.10.6, standard library |
| `S2/` | `python -B draw_figures.py output` | Python 3.10.6 and the packages in [requirements.txt](S2/requirements.txt) |
| `S3/` | `python -B check.py` | Python 3.10 and NumPy 2.2.6 |

After running the plotting script from S2, run `python -B verify_files.py output` to check the source files and all 12 regenerated images. Use `python -B verify_files.py ../Figures` to check the distributed images. Different rendering libraries may change file bytes.

S1 compares regenerated results with the distributed checksums. S3 checks the frozen outputs and matches the 1174 feature labels to the archive. These offline checks use aggregate files. To refit the ST001639 models, follow the [S3 instructions](S3/README.md) in a fresh working copy. The source download requires network access. The separate Table S6 calculation uses the same AN002683 mwTab file. Keep downloaded participant-level files out of the repository.

## Interpreting the historical tables

- **Table S6.** The current-smoker and F-labelled subsets each contained an observation with unit leverage. Full HC3 covariance was undefined in both models. The intervals and P values in these two rows agree numerically with a calculation limited to the COPD contrast. The subsets are descriptive. No interaction was tested.
- **Table S16.** The historical XuQ models ignored dependence within families. Use the point estimates descriptively and exclude the intervals, P values and adjusted P values from inference. Table S17 reports a separate analysis with sample restrictions and family-clustered standard errors.
- **Table S18.** Use [the recalculated ST001639 results](S3/blind/frozen_v3/mwtab_all.csv) for the wider plasma comparison. The `q_wide_HC3` column covers 954 models with defined full HC3 covariance (`status` = `ok`). The `q_wide_contrast` column covers 985 contrasts in a sensitivity analysis that includes 31 models with unit leverage. Table S18 preserves the earlier output for comparison only.

## Sources and reuse

Participant-level data remain with the source custodians. Obtain those files directly under the applicable access and reuse terms. The [release inventory](S1/inputs/release_inventory.csv) identifies the material examined. The [public source checksums](S1/inputs/public/public_source_sha256.csv), [archive checksums](S1/inputs/archive/archive_source_sha256.csv) and [ST001639 source records](S3/blind/frozen_v3/sources.json) distinguish the inputs used at each step.

| Material | Source and scope |
| --- | --- |
| SPIROMICS plasma | [Metabolomics Workbench project PR001048](https://doi.org/10.21228/M87D6G), ST001639 and ST002088. Reuse is subject to the [data sharing policy](https://www.metabolomicsworkbench.org/data/datasharing.php). |
| Arivale | [Public processed subset](https://github.com/Gibbons-Lab/Aberrant-BMF-Cell-Reports). Access to the [full individual-level resource](https://doi.org/10.1016/j.xcrm.2024.101646) requires a data-use agreement. |
| COPD stool profiles | [DATA2873, version 1.0](https://doi.org/10.34810/DATA2873) and [source and supplementary data for the second stool comparison](https://doi.org/10.1038/s41467-020-19701-0), including Supplementary Data 2 and 28. |
| Acute exacerbation workbook | [Mendeley Data, version 1](https://doi.org/10.17632/vymjrkhr22.1). The specimen assignments for the X and F blocks were inferred. |
| XuQ | [HuMMANet, version 3](https://doi.org/10.5281/zenodo.22799569) and [the source study’s supplementary tables](https://doi.org/10.1038/s43587-022-00193-0). Whether the harmonized matrix incorporated the [published correction](https://doi.org/10.1038/s43587-022-00258-0) could not be established. |

S1 reproduces ten COPDGene and SPIROMICS coefficient records from the [supplementary workbook in *Metabolites* 2021, 11, 161](https://doi.org/10.3390/metabo11030161), sheets S2 and S3, columns AU–AX, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The published values are preserved. The five-test adjustments were calculated post hoc within each cohort. See [S1](S1/README.md) for attribution and extraction details. The Lung Tissue Research Consortium comparison in the article uses [published aggregate tables ST2 and ST4](https://doi.org/10.1007/s11306-026-02508-3).

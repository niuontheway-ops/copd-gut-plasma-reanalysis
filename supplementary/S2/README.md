# Supplementary File S2. Figure source code and aggregate results

Extract the archive and run this command from its root.

    python -B draw_figures.py output

Use an empty destination. The script writes five main figures and seven supplementary figures at 600 dpi. Existing files with the same names will be replaced. Rendering requires no network access or individual records. The code plots estimates from aggregate tables and does not fit models. No random numbers are used.

The reference environment used Python 3.10.6, Matplotlib 3.10.9, NumPy 2.2.6 and Pillow 12.3.0. If needed, install the packages listed in `requirements.txt` in a separate environment before rendering. Matplotlib supplies DejaVu Sans.

## Files and checks

- `figure_index.csv` links each output to its plotting function, inputs, columns, scale, denominator and selection rule. The S-numbered CSV files are unchanged copies of the corresponding tables in Supplementary_Tables.zip. S3, S14 and S19 also document the full DATA2873 and Bowerman comparison sets behind the overlap tables.
- `display_labels.csv` gives the original keys, source row numbers and display order for Figures 3, 4 and S7. A row number counts data rows starting at 1 after the header. Figure 3 uses the last field of each dot-delimited taxon. Spaces replace underscores only in the displayed labels. Matching and selection use the original keys.
- `audit_extract.json` is the aggregate extract from Supplementary File S1. The sample counts in Figure S2 use the record and linkage fields only. The historical wide-screen results in this extract and Table S18 do not enter the plots.
- `mwtab_all.csv` and `mwtab_five.csv` contain the recalculated ST001639 results from Supplementary File S3. The analysis and model diagnostics are documented there.
- `SHA256SUMS.txt` covers the package files except the manifest itself. `rendered_sha256.csv` lists the checksums of the separate reference images. To verify both after rendering, run `python -B verify_files.py output`. Rendering libraries and compression can affect image bytes on other systems.

## Reading the figures

Figure 1 groups analyses by purpose. The timing of candidate selection relative to inspection of the results could not be verified. The rows do not establish a complete chronology. ST001639 and ST002088 share a SPIROMICS source.

The forest plots use the supplied 95% HC3 confidence limits. In Figures 3, 4 and S7, CLR denotes a centred log-ratio. Each figure uses the full testing family for the reported Benjamini–Hochberg adjusted P values (q). Subsets selected for display do not define new families.

In Figures 2 and S3, 954 ST001639 models had defined full HC3 covariance. Figure S3B includes 31 additional contrasts with unit leverage. Figure S5 uses Table S21, which preserves the original and creatinine-adjusted estimates on the same records. The added creatinine signal is uncalibrated.

Figure S1 shows only point estimates. The archived XuQ models ignored family clustering, so their uncertainty estimates and P and q values are unsuitable for inference. Table S17 presents the separate clustered analysis. In Figure S4, agreement refers to the signs of the unadjusted estimates. The same taxonomic label can represent different underlying features across releases.

In Figure S6, X and F were provisionally interpreted as serum and faeces. QNK is retained as a source label. Nominal P values use a two-sided asymptotic t approximation in 22 cases with possible rank ties. The q values cover all 40 comparisons.

Figure 5 uses absolute post-bronchodilator FEV₁ in litres. Figure S7 uses FEV₁ as a percentage of predicted and reports differences in percentage points. The two scales and samples differ.

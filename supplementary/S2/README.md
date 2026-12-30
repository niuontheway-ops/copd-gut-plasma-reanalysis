# Supplementary File S2. Figure source files and aggregate inputs

Run the following command from the extracted directory. The destination should be a new folder.

    python -B draw_figures.py output

Tested with Python 3.10.6, Matplotlib 3.10.9, NumPy 2.2.6 and Pillow 12.3.0. Install the packages from requirements.txt in a separate environment if needed. DejaVu Sans is supplied with Matplotlib. Raster resolution is 600 dpi. No internet connection or individual records are required for rendering.

- Figure 1 uses evidence_coverage.csv and analysis_provenance.csv. These files describe the selected releases and analysis history. The order of additions is incompletely known.
- Figure 2 uses the recalculated five contrasts and the count of models with full HC3 covariance in mwtab_all.csv. The whiskers show 95% HC3 intervals.
- Figure 5 uses the absolute post-bronchodilator FEV₁ outcome in litres and all five estimates from Table S5. Its whiskers are 95% HC3 intervals. ST002088 did not supply height for adjustment.
- Figure S1 uses point estimates for the 115 Control-labelled comparisons in Table S16. The horizontal axis uses 456 linked Arivale records. The vertical axis uses 119–122 XuQ records. These archived XuQ comparisons omit family clustering. Their intervals, P values and q values are retained for provenance only and are not used in the figure or for inference. See Table S17 for the restricted, clustered analysis.
- Figure S2 uses the archived aggregate counts in audit_extract.json, with model denominators from Tables S3, S5 and S7. In ST001639, the figure counts the 648 sample keys that matched metadata. It omits the unkeyed column in each mwTab block. The sources for the extract are identified in Supplementary File S1 and the sample-key checks in Supplementary File S3.
- Figure S3 shows two Benjamini–Hochberg comparisons from mwtab_all.csv in Supplementary File S3. Panel A retains status ok. Panel B adds the 31 unit-leverage contrasts with their contrast-specific P values. The archived Table S18 is excluded from both panels.
- Figure S6 uses the ten smallest nominal P values in Table S12. It preserves the original 40-test correction. The X and F specimen assignments are inferred. The plotted association measure is Spearman's rank correlation. The nominal P values use the two-sided asymptotic t approximation and are exploratory for 22 records with potential ties.

The other figures use the original archived code and its sensitivity addendum as identified in the article. The aggregate inputs for these seven figures are included here for reproducibility.

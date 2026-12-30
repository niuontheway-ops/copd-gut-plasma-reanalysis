# Results of the aggregate audit

## Availability

Two of seven releases documented a stool profile and a circulating metabolite in the same person. Neither identified a verified COPD group. Including the inferred blood block in the AECOPD workbook raised that count to three. The workbook supplied 22 paired cases and no controls with metabolite measurements. No release supplied even one paired case and one paired control. This limitation appeared before any requirement for five specific metabolites, concurrent collection or clinical kidney measures.

## Plasma comparisons

The original SPIROMICS publication selected 446 participants from 649 initially selected returnees. Public ST001639 metadata contained 649 rows, of which 648 matched a key in each plasma matrix. Twelve keyed records lacked a COPD label. We excluded one unkeyed measurement column in each block and did not assign it to the unmatched control record. The 636 labelled records comprised 262 cases and 374 controls. The two analyses used different populations and adjustments. The ST001639 metadata contained no explicit never-smoking level, whereas ST002088 recorded 57 never smokers among 648 records. Aggregate counts cannot identify how individuals were classified across releases.

The ST001639 hippurate contrast was 0.220 SD (95% CI 0.056 to 0.384, n = 623, P = 0.00841). Its adjusted P was 0.0420 among five candidates and 0.9961 among 954 models with defined full HC3 covariance. None of the 954 met q < 0.05. The original analysis retained 31 additional models with unit leverage. In one of them, methylnaphthyl sulfate (2)*, the archived interval was unbounded and the nominal P value was 1. The recalculated contrast-specific P value was 0.46754. The 985-contrast sensitivity yielded q = 0.9958 for hippurate. The historical value of 0.9968 in Table S18 is retained only for traceability. See Supplementary File S3 for the model checks.

Twenty-two models had one unit-leverage observation, eight had two and one had three. The 41 occurrences may include the same record across models. Excluding the feature with an unbounded interval, the largest absolute difference in P from archived results was 1.77 × 10⁻¹⁴ for the mwTab calculation and 5.4031 × 10⁻⁸ for the REST data table calculation. All seven coefficients in Table S6 were reproduced. The current-smoker and F-labelled models had undefined full HC3 covariance. Their archived intervals agreed with the zero-weight contrast calculation. These rows support no subgroup inference.

In the published COPDGene and SPIROMICS analyses, hippurate had reported adjusted P values of 0.331 and 0.861. Restricting those published P values to the same five annotations yielded 0.227 and 0.530, respectively. With this post hoc restriction, indolelactate met q < 0.05 in both published datasets and indolepropionate in published SPIROMICS. Only indolelactate in COPDGene had met that threshold under the originally reported corrections. These restricted comparisons do not validate the five-candidate selection.

## Checks on the displayed features

All 15 BH checks agreed with the archived values to within 1.2 × 10⁻¹⁶. Seven of the 71 Arivale features had no terminal genus assignment. Three of the 29 hippurate associations below the 355-test threshold were among these seven features. The comparison with DATA2873 involved 38 shared labels, 11 of which met the Arivale hippurate threshold. Ten were displayed in order of the stool P value. No adjusted DATA2873 comparison met q < 0.05.

The two historical XuQ comparisons in Table S16 ignored within-family dependence. Only their coefficients are used descriptively. The cluster-adjusted Bacteroides–hippurate analysis in Table S17 included 117 records with 84 distinct family prefixes. The estimate was −0.532 with either creatinine or cystatin C after rounding. With fewer covariates the estimate was −0.709 among 37 parents and −0.544 among 81 offspring. These estimates describe a family cohort without verified COPD status.

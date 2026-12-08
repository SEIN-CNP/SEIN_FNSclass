# Eyes-closed EEG analysis pipeline

This MATLAB pipeline analyzes resting-state eyes-closed EEG from participants
with functional/dissociative seizures (FDS), epilepsy, and syncope. Some tables
and figures use FS for the FDS group.

## Run from the saved participant tables

Keep the MATLAB scripts and the following input tables in the same folder.
If a script prompts for a file, select the corresponding table.

- `BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes.xlsx`
  or the CSV with the same base name. Contains participant-level alpha power
  and Phase Lag Index (PLI) for the expanded set of electrodes and pairs.
- `BiomarkerSummaryTable_EyesClosed_Corrected20s.csv`. Contains the narrower
  set of measures used by `diagFND06`.
- `PSI_P10C4_P10P9_EyesClosed.xlsx` or its CSV equivalent. Contains
  participant-level Phase Slope Index (PSI) for P10–C4 and P10–P9.

### Relative alpha power variability

`diagFND10_RelativeAlphaVariability_ExpandedEC_BHFDR.m` reads the expanded
biomarker table and compares between-participant IQRs at P10, T8, P8, and P4.
It compares FDS with epilepsy and FDS with syncope.

It exports `RelativeAlpha_Variability_ExpandedEC_BHFDR.xlsx`, summary CSVs,
and distribution plots. The workbook contains group descriptors, ΔIQRs,
bootstrap confidence intervals, raw permutation p-values, and
Benjamini–Hochberg FDR results across eight IQR tests. Use the `AllTests`
sheet to check the raw values for Supplementary Table S1. Report the
multiplicity correction used in the manuscript explicitly.

### PLI variability

`diagFND13_PLI_Variability_ExpandedEC_BHFDR.m` reads the expanded biomarker
table and compares between-participant PLI IQRs for 16 electrode pairs.
It applies Benjamini–Hochberg FDR across 32 tests, covering 16 pairs and two
diagnostic comparisons.

It exports `PLI_Variability_ExpandedEC_BHFDR.xlsx`,
`PLI_Variability_Summary_BHFDR.csv`, a descriptor CSV, and a 16-connection
plot. This is the selected source for the article’s PLI variability results.
Use `AllTests` for individual results and confidence intervals.

### Between-group PLI comparisons

`diagFND06_PLI_ConnectivityStats_Corrected20s.m` reads the narrower biomarker
CSV and runs two-sided Mann–Whitney U tests on participant PLI values for
six sensorimotor–rTPJ pairs, including P10–C4. P10–P9 is outside this script’s
scope.

It produces boxplots and
`Sensorimotor_rTPJ_IndividualConnectionStats_EyesClosed_Corrected20s.csv`
with group medians, quartiles, effect sizes, and raw and adjusted p-values.

### Between-group relative alpha power comparisons

`diagFND07_RelativeAlpha_PowerStats_Corrected20s.m` reads the expanded
biomarker table and runs two-sided Mann–Whitney U tests at P10, T8, P8, and
P4 for FDS vs epilepsy and FDS vs syncope.

It writes `RelativeAlpha_MannWhitney_EyesClosed_Corrected20s.xlsx` with
group sample sizes, medians, quartiles, U statistics, Cliff’s delta, and raw
and Bonferroni-adjusted p-values. The workbook includes adjustments for
four tests within each diagnostic comparison and for all eight tests together.

The suffix `_Pct` means percent. For example, `Median_FDS_Pct` is the
median relative alpha power across FDS participants, expressed as a
percentage. A value of 12 means 12% relative alpha power and corresponds
to a proportion of 0.12 in the input table. The Mann–Whitney test compares
participant values by rank. The separate `diagFND10` script tests IQR
differences.

### Supplementary figures

`FinalFigures.m` reads the expanded biomarker table and the PSI results table
and matches participants by `SubjectID`. It exports PNG and PDF copies to
`Focused_Figures_Output`.

- `RelativeAlpha_rTPJ_2x2` (Figure S2) shows relative alpha power as a
  percentage at P10, T8, P8, and P4.
- `PLI_with_PSI_P10C4_P10P9` (Figure S3) shows PLI on a shared scale for both
  pairs. Filled markers indicate positive PSI and hollow markers indicate
  negative PSI.

## Reprocess the raw EEG

1. Run `diagFND01_SequentialLoad_EyesClosed_Corrected20s_ExpandedElectrodes_FIXED.m`.
   It writes `BiomarkerSummaryTable_EyesClosed_Corrected20s_ExpandedElectrodes.csv`
   and `QC_EyesClosed_Corrected20s_ExpandedElectrodes.csv`. The loader requires
   22 continuous seconds of eyes-closed EEG, discards the first 2 seconds,
   and analyzes the next 20. The participant-level relative alpha values are
   averages. The figure medians summarize those values across participants.
2. Run `diagFND16_PSI_Directionality_EyesClosed.m`. It computes ordered PSI
   for P10–C4 and P10–P9 and writes `PSI_P10C4_P10P9_EyesClosed.xlsx` and
   `PSI_P10C4_P10P9_QC.xlsx`.
3. Run the statistics and figure scripts above on the resulting tables.
   To regenerate the narrower CSV used by `diagFND06`, use the original
   `diagFND01_SequentialLoad_EyesClosed_Corrected20s.m`.

Raw EEG processing requires access to the original BIDS recordings and
annotations, `patient_keys.csv`, the project’s MATLAB helpers and path
configuration, and FieldTrip for PSI. Use a MATLAB release that supports
`boxchart` and `exportgraphics`, with Statistics and Machine Learning
Toolbox for `ranksum` and Signal Processing Toolbox for EEG preprocessing.

Keep the QC exports with the results. The screening records behind
Supplementary Figure S1 and the demographics source for Table 1 are kept
with the study records.
# Corrected paired HSL-HSN analysis

The first paired-analysis run contained a dplyr data-masking error: inside the study-fitting function, `study_id == study_id` compared the data column with itself and therefore pooled Schneider and Lam before duplicating the same estimate under both study labels. Those erroneous outputs were overwritten.

The canonical corrected entry point is `run_clear_paired_hsl_hsn_corrected.R`, which explicitly compares `.data$study_id` with an environment-level study name.

Corrected results:

- Schneider 2020: 20 matched subject-site pairs from 11 subjects; 0 genera with nominal p < 0.05 and 0 with within-study BH FDR < 0.05.
- Lam 2021: 3 matched pairs from 3 subjects; 0 genera with nominal p < 0.05 and 0 with within-study BH FDR < 0.05.
- Random-effects synthesis: 50 genera present in both study-level results; 0 with nominal p < 0.05 and 0 with BH FDR < 0.05.
- The smallest pooled p-value was for Prevotella: pooled CLR effect 0.800, p = 0.0731, FDR = 0.901.

The paired heatmap uses the earlier blue-white-red CLR-effect style and orders displayed taxa by pooled HSL-HSN CLR difference. `*` denotes FDR < 0.05 and `\u2020` denotes nominal p < 0.05; no marks are expected in the corrected result.

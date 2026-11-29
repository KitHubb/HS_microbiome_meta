# Reproduction

Use the canonical compatibility entry point from the project root:

```bash
Rscript 04_Analysis/four_study_combined/run_combined_four_studies.R
```

`analyze_combined_four_studies.R` is the readable analysis source. The entry point applies an installed-dplyr compatibility fix and recognizes the existing meta-analysis column name `pooled_effect_clr` before evaluating that source.

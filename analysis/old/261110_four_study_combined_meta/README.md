# Four-study combined HS microbiome analysis

This directory contains the actual sample-level merge of Schneider 2020, Naik 2020, Lam 2021, and McCarthy 2022.

ASVs are not directly merged because Naik targets V1-V3 and the other studies target V3-V4. Each QIIME2 feature table is collapsed independently to the Genome Taxonomy Database release 2 (GG2) genus label, then genus rows are unioned and absent study-genus combinations are filled with zero.

The full archival table retains every sample found in the four selected QIIME2 tables. The primary inferential table retains biological swabs with at least 1,000 genus-assigned reads, uses HS lesion or unresolved-HS samples versus healthy controls, and keeps body sites represented in both groups within each study.

For cross-region inference, `core4` requires prevalence >=10% and total count >=10 separately in every study. The one-stage model is:

`genus CLR ~ HS case/control + study + harmonized body site + (1 | study-specific subject)`

The study-adjusted CLR table and PCA are for visualization only. Statistical inference is based on the mixed model, while the earlier study-level random-effects meta-analysis is retained as a sensitivity analysis.

Run from this directory with:

```bash
Rscript analyze_combined_four_studies.R
```

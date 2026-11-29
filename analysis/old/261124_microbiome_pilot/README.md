# HS microbiome visualization pilot

Reference: https://github.com/KitHubb/Swab_comparison/tree/da1c7adad7c56ddc94f3b665fa1a5d4d35440ae6

The reference's boxplot + sample points, PCoA + ellipses, stacked relative-abundance bars, and clean theme informed this implementation. Reference source snapshots are in `reference/`. Analysis and visualization functions are separate; these are adaptations for HS, not a verbatim execution of the swab-comparison analysis.

## Run

From the HS_meta_analysis project root in PowerShell:

```powershell
& 'C:/Program Files/R/R-4.5.2/bin/Rscript.exe' --vanilla 04_Analysis/microbiome_pilot/run_pilot.R
```

Dependencies: ggplot2, vegan, phyloseq, dplyr, tidyr, patchwork, ape, jsonlite, RColorBrewer, scales.

Editable figure export additionally requires officer and rvg. `outputs/HS_microbiome_pilot_figures.pptx` contains the five pilot figures as editable vector objects. This is a local figure bundle, not an update to the Google Slides meeting presentation.

The meeting presentation was subsequently updated in place at `https://docs.google.com/presentation/d/1dnwQxCcpc1FEEUcpRYBwqdd4ADf1vN69RIheAQTGMo4/edit`: slide 7 summarizes study-stratified alpha and beta diversity, and slide 8 combines subject-weighted genus composition with the existing differential and paired-analysis results. The deck remains 10 slides.

Additional reference: [MockITS Figure 4](https://github.com/KitHubb/MockITS/blob/a836488b68bc958877fdec03855863cc764887e6/Rproj/analysis/final/03_Figure4_stool_PERMANOVA.Rmd). Its officer/rvg export pattern is implemented in `save_hs_editable_pptx()`. The ITS-specific preprocessing and extraction/workflow permutation design are not transferred to the HS 16S disease comparison. Its source snapshot is retained in `reference/MockITS_Figure4.Rmd`.

- `hs_analysis_functions.R`: input checks, phyloseq object, alpha diversity, Bray–Curtis PCoA, composition aggregation.
- `hs_visualization_functions.R`: reusable plot and export functions.
- `run_pilot.R`: reproducible pipeline and numerical validation.

## Data and outputs

Inputs: genus counts and sample metadata in `05_ppt/04_final_tables/`. The provided relative-abundance table is independently checked against normalized counts.

The pilot includes 226 primary swab samples from 94 subjects across four studies and 1,105 nonzero genus features. No additional samples are dropped by this pilot. Alpha diversity uses one seeded rarefaction to 2,180 genus-assigned reads per sample (seed 42); unrarefied metrics are also saved for sensitivity review.

PNG and PDF figures in `outputs/`:

- `alpha_diversity`: Shannon, Simpson (1-D), observed genera, stratified by study.
- `beta_diversity_by_study`: relative-abundance Bray–Curtis PCoA, with Lingoes correction for negative eigenvalues. Each study has independent axes.
- `taxonomic_composition`: top 12 genera plus Other, equal subject weighting within each study/group after averaging samples within subject.
- `taxonomic_composition_samples`: all individual samples with the same taxon colors.
- `beta_combined_diagnostic`: identical pooled coordinates colored by study and disease group, for study-pattern inspection only.

Tables, phyloseq/pilot RDS objects, input hashes, analysis manifest, and session information accompany the figures. Numerical checks cover input abundance agreement, integer subsampling, alpha formulae, composition totals, distance symmetry, and finite coordinates. All passed during the initial run.

## Interpretation limits

These are genus-level descriptive plots. Observed genera are not ASV richness; ASV-level singleton filtering cannot be recovered from aggregated counts. UniFrac is not computed without a suitable feature table and phylogenetic tree. Relative abundance is conditional on genus-assigned reads. Taxon labels are retained as supplied, including database suffixes; no phylum assignments are inferred.

HS_case is the existing analysis group and is not uniformly equivalent to lesional samples. Repeated sites from the same subject are displayed, so no independent-sample disease p-values or naive PERMANOVA are provided. Ellipses describe sample spread, not evidence of group significance. Study differences in sampling, sequencing region, and processing limit pooled interpretation; uniform contamination correction has not been established. A single rarefaction is a pilot visualization choice, not a robustness analysis.

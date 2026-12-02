Schneider Glue addition, 2026-12-02

Source: analysis/04_basic_analysis_with_glue_20261202.Rmd, derived from the current
04_basic_analysis_decom_054.Rmd. Original analysis and poster files are preserved.

Main editable figures (PNG, PDF and PPTX):
figures/F_alpha_vertical_by_study
figures/F_beta_swab_above_Ring_Glue_site_shapes
figures/F_taxa_common15_group_means
Additional separate Ring/Glue beta: figures/F_beta_Ring_and_Glue
Sample-level composition: figures/F_taxa_common15_all_samples

Alpha retains Ring and Schneider Glue side by side in the lower panels.
Beta now pools Ring and Glue using all genera, union with zeros, count + 0.5 CLR,
and subject-by-site-by-group means. No study adjustment is applied to this pool.
The left panel colors the same coordinates by study, the right by clinical group.
The pool contains 146 specimens from 75 subjects. Sampling method is confounded
with study. The biopsy/Glue axes are separate from the swab coordinate system.
No new beta significance claim is made for these descriptive panels.

Schneider input retains the common decontam prevalence threshold 0.4.
Of 64 biological Glue specimens, 63 meet the existing 1000-read entry threshold.
Of these, 59 meet the existing 4000-read alpha threshold (HC 17, HSN 21, HSL 21).
Taxa/beta include HC 20, HSN 21 and HSL 22 specimens from 21 subjects.
The Glue specimens belong to existing Schneider participants: 465 specimens,
181 distinct subjects across six studies, with Schneider separated by collection method.
source_study_id preserves study identity; study_id separates displayed analysis strata.

Swab pooled beta and the 15-genus selection population exclude Ring and Glue.
Naik group assignments remain pending, as in the current source analysis.
Naik remains in ungrouped sample composition and the five-study unadjusted study view.
Individual-study taxonomy figures also include a separate Glue >=1% selection.
All composition bars retain the full denominator and sum to 100%.

validation.json records preservation of existing alpha values, swab beta coordinates
and statistics (numeric tolerance 1e-10), and common selected genera. Input MD5
checks pass in the Rmd. All 36 PPTX files contain editable native shapes and no
raster pictures. Main alpha, beta composite and mean taxa PPTX were rendered in
PowerPoint and visually inspected. ppt_preview contains those renderings.

#!/usr/bin/env Rscript
if (.Platform$OS.type == 'windows') Sys.setlocale('LC_CTYPE', 'Korean_Korea.utf8')
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub('^--file=', '', argv[grepl('^--file=', argv)][1]), winslash = '/')
here <- dirname(script); root <- normalizePath(file.path(here,'../..'), winslash = '/')
source(file.path(here,'hs_analysis_functions.R'))
source(file.path(here,'hs_visualization_functions.R'))
out <- file.path(here,'outputs'); dir.create(out, recursive = TRUE, showWarnings = FALSE)
input <- file.path(root,'05_ppt/04_final_tables')
dat <- read_hs_data(file.path(input,'combined_primary_genus_counts_union.tsv'), file.path(input,'combined_primary_sample_metadata.tsv'))
x <- dat$counts; md <- dat$metadata
relative <- x / rowSums(x)
alpha <- calculate_alpha(x, md)
beta <- calculate_beta(relative, md)
combined_beta <- calculate_beta(relative, md, studywise = FALSE)[[1]]
comp <- prepare_composition(relative, md)
stats <- calculate_diversity_statistics(relative, alpha$rarefied, md)
write_tsv <- function(d, name) write.table(d, file.path(out,name), sep = '\t', quote = FALSE, row.names = FALSE, na = 'NA')
write_tsv(alpha$rarefied, 'alpha_rarefied.tsv'); write_tsv(alpha$unrarefied, 'alpha_unrarefied.tsv')
write_tsv(bind_rows(lapply(beta, `[[`, 'data')), 'beta_coordinates_by_study.tsv')
write_tsv(bind_rows(lapply(beta, function(b) data.frame(study = b$label, correction = b$correction, PC1_pct = b$axis_pct[1], PC2_pct = b$axis_pct[2], negative_eigen_sum = b$negative_eigen_sum))), 'beta_diagnostics.tsv')
write_tsv(comp$group, 'composition_subject_weighted.tsv'); write_tsv(comp$sample, 'composition_by_sample.tsv'); write_tsv(comp$ranking, 'genus_abundance_ranking.tsv')
write_tsv(stats$subject_alpha, 'alpha_subject_means.tsv'); write_tsv(stats$alpha_wilcox, 'alpha_wilcoxon_by_study.tsv')
write_tsv(stats$alpha_lmm, 'alpha_lmm_pooled.tsv'); write_tsv(stats$beta_tests, 'beta_permanova_permdisp_by_study.tsv')
write_tsv(stats$global_beta_stats, 'beta_global_permanova_permdisp.tsv')
write_tsv(md |> group_by(study_id, model_group) |> summarise(n_samples = n(), n_subjects = n_distinct(subject_uid), min_reads = min(genus_library_size), median_reads = median(genus_library_size), .groups = 'drop'), 'sample_summary.tsv')
saveRDS(dat$phyloseq, file.path(out,'hs_primary_genus_phyloseq.rds'))
saveRDS(list(alpha = alpha, beta = beta, composition = comp, statistics = stats), file.path(out,'pilot_objects.rds'))
save_hs_plot(plot_hs_alpha(alpha$rarefied, alpha$depth), file.path(out,'alpha_diversity'), 13, 9)
save_hs_plot(plot_hs_beta(beta), file.path(out,'beta_diversity_by_study'), 11, 10)
save_hs_plot(plot_hs_composition(comp), file.path(out,'taxonomic_composition'), 13, 7)
save_hs_plot(plot_hs_composition(comp, TRUE), file.path(out,'taxonomic_composition_samples'), 16, 7)
p <- (plot_hs_beta_panel(combined_beta, 'study_id', FALSE) + labs(title = 'Colour: study')) +
     (plot_hs_beta_panel(combined_beta, 'model_group', FALSE) + labs(title = 'Colour: HS case / HC')) +
     plot_annotation(title = 'Combined PCoA: study-pattern diagnostic', subtitle = 'Identical unadjusted coordinates in both panels; not evidence of a disease effect', theme = theme_hs())
save_hs_plot(p, file.path(out,'beta_combined_diagnostic'), 12, 6)
save_hs_editable_pptx(
  list(plot_hs_alpha(alpha$rarefied, alpha$depth), plot_hs_beta(beta),
       plot_hs_composition(comp), plot_hs_composition(comp, TRUE), p),
  list(c(13,9), c(11,10), c(13,7), c(16,7), c(12,6)),
  file.path(out, 'HS_microbiome_pilot_figures.pptx'))
# Meaningful numerical checks against independent formulae and input proportions.
input_rel <- read.delim(file.path(input,'combined_primary_genus_relative_abundance_union.tsv'), check.names = FALSE)
ref <- as.matrix(input_rel[match(rownames(x), input_rel$sample_uid), colnames(x), drop = FALSE])
stopifnot(max(abs(ref-relative)) < 1e-12, all(rowSums(alpha$rarefied_counts) == alpha$depth))
stopifnot(all(alpha$rarefied_counts <= x), all(alpha$rarefied$Observed_genera <= alpha$unrarefied$Observed_genera))
pr <- alpha$rarefied_counts[1,] / alpha$depth; nz <- pr > 0
stopifnot(abs(-sum(pr[nz]*log(pr[nz])) - alpha$rarefied$Shannon[1]) < 1e-12)
stopifnot(abs((1-sum(pr^2)) - alpha$rarefied$Simpson[1]) < 1e-12)
sums <- comp$group |> group_by(study_id, model_group) |> summarise(s = sum(Abundance), .groups = 'drop')
stopifnot(all(abs(sums$s-1) < 1e-12))
for (b in beta) { stopifnot(all(is.finite(as.matrix(b$data[,c('PCoA1','PCoA2')])))); dm <- as.matrix(b$distance); stopifnot(max(abs(dm-t(dm))) < 1e-12, all(diag(dm)==0)) }
capture.output(sessionInfo(), file = file.path(out,'sessionInfo.txt'))
manifest <- list(samples = nrow(x), subjects = n_distinct(md$subject_uid), genera_nonzero = ncol(x), rarefaction_depth = alpha$depth,
  seed = 42, scope = 'Genus-level descriptive pilot; no disease hypothesis tests',
  reference = 'https://github.com/KitHubb/Swab_comparison/tree/da1c7adad7c56ddc94f3b665fa1a5d4d35440ae6',
  validation = 'Relative-abundance input match; integer subsampling; independent Shannon/Simpson; composition sums; distance and coordinates checks passed',
  input_md5 = as.list(tools::md5sum(file.path(input,c('combined_primary_genus_counts_union.tsv','combined_primary_sample_metadata.tsv')))))
jsonlite::write_json(manifest, file.path(out,'manifest.json'), pretty = TRUE, auto_unbox = TRUE)
print(manifest[1:4]); cat('Pilot complete; numerical checks passed.\n')

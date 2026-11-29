#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(biomformat)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(lmerTest)
  library(limma)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)
set.seed(2601001)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "analyze_combined_four_studies.R"
out_dir <- dirname(normalizePath(script_path, mustWork = FALSE))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
project_dir <- normalizePath(file.path(out_dir, "..", ".."))

min_library_size <- 1000
min_prevalence_each_study <- 0.10
min_total_each_study <- 10

study_cfg <- list(
  Schneider_2020 = list(
    root = file.path(project_dir, "03_Results", "HS2020_Schneider_PRJNA549733"),
    metadata = "PRJNA549733_qiime_metadata.tsv",
    restrict_method = "Swab",
    target_region = "V3-V4"
  ),
  Naik_2020 = list(
    root = file.path(project_dir, "03_Results", "HS2020_Naik_PRJNA543491"),
    metadata = "PRJNA543491_skin_controls_qiime_metadata.tsv",
    restrict_method = "Swab",
    target_region = "V1-V3"
  ),
  Lam_2021 = list(
    root = file.path(project_dir, "03_Results", "HS2021_Lam_PRJNA687260"),
    metadata = "PRJNA687260_skin_qiime_metadata.tsv",
    restrict_method = "Swab",
    target_region = "V3-V4"
  ),
  McCarthy_2022 = list(
    root = file.path(project_dir, "03_Results", "HS2022_McCarthy_PRJEB43835"),
    metadata = "PRJEB43835_skin_qiime_metadata.tsv",
    restrict_method = "Swab",
    target_region = "V3-V4"
  )
)

extract_qza_data <- function(qza, pattern) {
  td <- tempfile("qza_")
  dir.create(td)
  unzip(qza, exdir = td)
  hits <- list.files(td, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (length(hits) != 1L) stop("Expected one ", pattern, " in ", qza, "; found ", length(hits))
  hits[[1]]
}

read_metadata <- function(path) {
  x <- fread(path, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
  x <- x[x[[1]] != "#q2:types", , drop = FALSE]
  names(x)[1] <- "sample_id"
  names(x) <- gsub("-", "_", names(x))
  x
}

extract_rank <- function(taxon, prefix = "g__") {
  pieces <- strsplit(as.character(taxon), ";", fixed = TRUE)
  vapply(pieces, function(z) {
    z <- trimws(z)
    hit <- z[startsWith(z, prefix)]
    if (!length(hit)) return(NA_character_)
    val <- sub(paste0("^", prefix), "", tail(hit, 1))
    if (!nzchar(val) || grepl("^(uncultured|unclassified|metagenome|Ambiguous_taxa)$", val, ignore.case = TRUE)) return(NA_character_)
    val
  }, character(1))
}

harmonize_body_site <- function(x) {
  z <- tolower(trimws(as.character(x)))
  case_when(
    z == "axilla" ~ "Axilla",
    z %in% c("groin", "inguinal-crease", "inguinal crease") ~ "Groin",
    z %in% c("gluteal-crease", "gluteal crease") ~ "Gluteal",
    z == "inframammary" ~ "Inframammary",
    z == "back" ~ "Back",
    TRUE ~ as.character(x)
  )
}

standardize_metadata <- function(md, study_id, target_region) {
  required <- c("subject_id", "body_site", "sampling_method", "disease_group", "lesion_status")
  missing_cols <- setdiff(required, names(md))
  if (length(missing_cols)) stop(study_id, " metadata missing: ", paste(missing_cols, collapse = ", "))
  if (!"sample_role" %in% names(md)) md$sample_role <- NA_character_
  md$study_id <- study_id
  md$target_region_analysis <- target_region
  md$subject_id <- as.character(md$subject_id)
  md$body_site <- as.character(md$body_site)
  md$body_site_harmonized <- harmonize_body_site(md$body_site)
  md$sampling_method <- as.character(md$sampling_method)
  md$disease_group <- as.character(md$disease_group)
  md$lesion_status <- as.character(md$lesion_status)

  lesion <- tolower(gsub("[_ -]", "", md$lesion_status))
  disease <- tolower(gsub("[_ -]", "", md$disease_group))
  role <- tolower(gsub("[_ -]", "", md$sample_role))
  md$analysis_group <- case_when(
    lesion == "lesion" ~ "HSL",
    lesion %in% c("nonlesion", "unaffected") ~ "HSN",
    lesion %in% c("healthy", "normal") ~ "HC",
    disease == "hs" & lesion %in% c("unknownhsstatus", "unknown", "na", "") ~ "HSU",
    TRUE ~ "Other"
  )
  negative_text <- paste(md$lesion_status, md$disease_group, md$sample_role)
  md$is_negative_control <- grepl("negative|blank|collection[- ]?control", negative_text, ignore.case = TRUE) &
    !grepl("mock", negative_text, ignore.case = TRUE)
  md$is_mock_control <- grepl("mock", negative_text, ignore.case = TRUE)
  md$is_biological <- md$analysis_group %in% c("HSL", "HSN", "HSU", "HC")
  md$subject_uid <- paste(md$study_id, md$subject_id, sep = "::")
  md$sample_uid <- paste(md$study_id, md$sample_id, sep = "::")
  md
}

load_study <- function(study_id, cfg) {
  table_qza <- file.path(cfg$root, "Output", "05_trimm_optimal_GG2", "selected", "selected-table.qza")
  tax_qza <- file.path(cfg$root, "Output", "06_taxonomy", "taxonomy_GG2.qza")
  metadata_path <- file.path(cfg$root, "Metadata", cfg$metadata)
  for (path in c(table_qza, tax_qza, metadata_path)) if (!file.exists(path)) stop("Missing input: ", path)

  biom <- read_biom(extract_qza_data(table_qza, "feature-table\\.biom$"))
  asv_counts <- as.matrix(biom_data(biom))
  tax <- fread(extract_qza_data(tax_qza, "taxonomy\\.tsv$"), sep = "\t", header = TRUE,
               data.table = FALSE, check.names = FALSE)
  names(tax)[1:2] <- c("feature_id", "taxonomy")
  tax$genus <- extract_rank(tax$taxonomy)
  tax$excluded <- is.na(tax$genus) | grepl("mitochond|chloroplast|eukary", tax$taxonomy, ignore.case = TRUE)
  keep_tax <- tax[!tax$excluded & tax$feature_id %in% rownames(asv_counts), , drop = FALSE]
  asv_counts <- asv_counts[keep_tax$feature_id, , drop = FALSE]
  genus_counts <- rowsum(asv_counts, group = keep_tax$genus, reorder = TRUE)

  md <- standardize_metadata(read_metadata(metadata_path), study_id, cfg$target_region)
  shared <- intersect(colnames(genus_counts), md$sample_id)
  if (!length(shared)) stop("No shared samples for ", study_id)
  genus_counts <- genus_counts[, shared, drop = FALSE]
  md <- md[match(shared, md$sample_id), , drop = FALSE]
  md$genus_library_size <- as.numeric(colSums(genus_counts)[md$sample_id])
  list(genus_counts = genus_counts, metadata = md)
}

valid_body_site <- function(x) {
  !is.na(x) & !grepl("not-recovered|not-applicable|not-specified|^nr$|^na$|^blank$", x, ignore.case = TRUE)
}

pad_rows <- function(mat, genera) {
  out <- matrix(0, nrow = length(genera), ncol = ncol(mat), dimnames = list(genera, colnames(mat)))
  out[rownames(mat), ] <- mat
  out
}

write_sample_matrix <- function(mat, path, id_name = "sample_uid") {
  x <- as.data.frame(t(mat), check.names = FALSE)
  x <- cbind(setNames(data.frame(rownames(x), check.names = FALSE), id_name), x)
  fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
}

clr_transform <- function(counts, pseudocount = 0.5) {
  x <- log(counts + pseudocount)
  sweep(x, 2, colMeans(x), "-")
}

loaded <- Map(load_study, names(study_cfg), study_cfg)
names(loaded) <- names(study_cfg)

# Full archival merge: all samples present in each selected-table, including controls.
all_genera <- sort(unique(unlist(lapply(loaded, function(x) rownames(x$genus_counts)))))
all_counts_list <- lapply(names(loaded), function(study_id) {
  obj <- loaded[[study_id]]
  m <- pad_rows(obj$genus_counts, all_genera)
  colnames(m) <- obj$metadata$sample_uid[match(colnames(obj$genus_counts), obj$metadata$sample_id)]
  m
})
all_counts <- do.call(cbind, all_counts_list)
all_md <- bind_rows(lapply(loaded, `[[`, "metadata"))
all_md <- all_md[match(colnames(all_counts), all_md$sample_uid), , drop = FALSE]
fwrite(all_md, file.path(out_dir, "combined_all_sample_metadata.tsv"), sep = "\t", quote = FALSE, na = "NA")
write_sample_matrix(all_counts, file.path(out_dir, "combined_all_genus_counts.tsv"))

# Primary biological merge: HS lesion/unknown-status versus healthy controls.
primary_parts <- lapply(names(loaded), function(study_id) {
  obj <- loaded[[study_id]]
  cfg <- study_cfg[[study_id]]
  md <- obj$metadata
  md$model_group <- case_when(
    md$analysis_group == "HC" ~ "HC",
    md$analysis_group %in% c("HSL", "HSU") ~ "HS_case",
    TRUE ~ NA_character_
  )
  keep <- md$is_biological & !is.na(md$model_group) & md$genus_library_size >= min_library_size &
    valid_body_site(md$body_site_harmonized)
  if (!is.null(cfg$restrict_method)) keep <- keep & md$sampling_method == cfg$restrict_method
  md0 <- md[keep, , drop = FALSE]
  site_tab <- table(md0$body_site_harmonized, factor(md0$model_group, levels = c("HC", "HS_case")))
  shared_sites <- rownames(site_tab)[rowSums(site_tab > 0) == 2]
  md1 <- md0[md0$body_site_harmonized %in% shared_sites, , drop = FALSE]
  md1$model_group <- factor(md1$model_group, levels = c("HC", "HS_case"))
  list(metadata = md1, counts = obj$genus_counts[, md1$sample_id, drop = FALSE], shared_sites = shared_sites)
})
names(primary_parts) <- names(loaded)

primary_genera <- sort(unique(unlist(lapply(primary_parts, function(x) rownames(x$counts)))))
primary_counts_list <- lapply(names(primary_parts), function(study_id) {
  obj <- primary_parts[[study_id]]
  m <- pad_rows(obj$counts, primary_genera)
  colnames(m) <- obj$metadata$sample_uid[match(colnames(obj$counts), obj$metadata$sample_id)]
  m
})
primary_counts <- do.call(cbind, primary_counts_list)
primary_md <- bind_rows(lapply(primary_parts, `[[`, "metadata"))
primary_md <- primary_md[match(colnames(primary_counts), primary_md$sample_uid), , drop = FALSE]
primary_md$model_group <- factor(primary_md$model_group, levels = c("HC", "HS_case"))
primary_md$study_id <- factor(primary_md$study_id, levels = names(study_cfg))
primary_md$body_site_harmonized <- factor(primary_md$body_site_harmonized)

fwrite(primary_md, file.path(out_dir, "combined_primary_sample_metadata.tsv"), sep = "\t", quote = FALSE, na = "NA")
write_sample_matrix(primary_counts, file.path(out_dir, "combined_primary_genus_counts_union.tsv"))

relative_abundance <- sweep(primary_counts, 2, colSums(primary_counts), "/")
write_sample_matrix(relative_abundance, file.path(out_dir, "combined_primary_genus_relative_abundance_union.tsv"))
primary_clr <- clr_transform(primary_counts)
write_sample_matrix(primary_clr, file.path(out_dir, "combined_primary_genus_clr_union.tsv"))

# Require measurable representation in every study before cross-region inference.
eligibility <- bind_rows(lapply(names(primary_parts), function(study_id) {
  ids <- primary_parts[[study_id]]$metadata$sample_uid
  m <- primary_counts[, ids, drop = FALSE]
  data.frame(
    genus = rownames(m),
    study_id = study_id,
    prevalence = rowMeans(m > 0),
    total_count = rowSums(m),
    passes_filter = rowMeans(m > 0) >= min_prevalence_each_study & rowSums(m) >= min_total_each_study
  )
}))
eligibility_wide <- eligibility %>%
  select(genus, study_id, prevalence, total_count, passes_filter) %>%
  pivot_wider(names_from = study_id, values_from = c(prevalence, total_count, passes_filter), names_sep = "__") %>%
  mutate(n_studies_pass = rowSums(across(starts_with("passes_filter__"))), core4 = n_studies_pass == 4) %>%
  arrange(desc(core4), desc(n_studies_pass), genus)
fwrite(eligibility_wide, file.path(out_dir, "genus_cross_study_eligibility.tsv"), sep = "\t", quote = FALSE, na = "NA")

core_genera <- eligibility_wide$genus[eligibility_wide$core4]
if (length(core_genera) < 2) stop("Fewer than two core4 genera passed the cross-study filter")
core_counts <- primary_counts[core_genera, , drop = FALSE]
core_clr <- clr_transform(core_counts)
write_sample_matrix(core_counts, file.path(out_dir, "combined_primary_genus_counts_core4.tsv"))
write_sample_matrix(core_clr, file.path(out_dir, "combined_primary_genus_clr_core4.tsv"))

# One-stage individual-sample analysis of the merged table.
fit_one_genus <- function(genus) {
  d <- primary_md
  d$value <- as.numeric(core_clr[genus, d$sample_uid])
  fit <- tryCatch(
    suppressWarnings(lmerTest::lmer(
      value ~ model_group + study_id + body_site_harmonized + (1 | subject_uid),
      data = d, REML = TRUE,
      control = lmerControl(check.conv.singular = "ignore", check.conv.hess = "ignore")
    )),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  co <- summary(fit)$coefficients
  target <- "model_groupHS_case"
  if (!target %in% rownames(co)) return(NULL)
  data.frame(
    genus = genus,
    effect_clr = co[target, "Estimate"],
    se = co[target, "Std. Error"],
    df = if ("df" %in% colnames(co)) co[target, "df"] else NA_real_,
    statistic = co[target, "t value"],
    p_value = if ("Pr(>|t|)" %in% colnames(co)) co[target, "Pr(>|t|)"] else 2 * pnorm(-abs(co[target, "t value"])),
    n_samples = nrow(d),
    n_subjects = n_distinct(d$subject_uid),
    random_subject_intercept = TRUE,
    adjusted_study = TRUE,
    adjusted_body_site = TRUE
  )
}

mixed <- bind_rows(lapply(core_genera, fit_one_genus))
mixed$fdr <- p.adjust(mixed$p_value, method = "BH")
mixed$ci_low <- mixed$effect_clr - 1.96 * mixed$se
mixed$ci_high <- mixed$effect_clr + 1.96 * mixed$se
mixed <- mixed %>% arrange(fdr, p_value)
fwrite(mixed, file.path(out_dir, "combined_mixed_model_hs_case_vs_hc.tsv"), sep = "\t", quote = FALSE, na = "NA")

# PCA before and after study-batch removal. The adjusted PCA is visualization only.
make_pca_df <- function(mat) {
  p <- prcomp(t(mat), center = TRUE, scale. = FALSE)
  var_exp <- 100 * p$sdev^2 / sum(p$sdev^2)
  scores <- as.data.frame(p$x[, 1:2, drop = FALSE])
  scores$sample_uid <- rownames(scores)
  scores <- left_join(scores, primary_md %>% select(sample_uid, model_group, study_id, body_site_harmonized), by = "sample_uid")
  list(scores = scores, variance = var_exp)
}

plot_pca <- function(obj, title, path_stub) {
  p <- ggplot(obj$scores, aes(PC1, PC2, color = model_group, shape = study_id)) +
    geom_point(size = 2.5, alpha = 0.82) +
    scale_color_manual(values = c(HC = "#2C7FB8", HS_case = "#D95F0E")) +
    labs(
      title = title,
      x = sprintf("PC1 (%.1f%%)", obj$variance[1]),
      y = sprintf("PC2 (%.1f%%)", obj$variance[2]),
      color = NULL, shape = NULL
    ) +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
  ggsave(file.path(out_dir, paste0(path_stub, ".png")), p, width = 8.5, height = 6.2, dpi = 220)
  ggsave(file.path(out_dir, paste0(path_stub, ".pdf")), p, width = 8.5, height = 6.2)
}

raw_pca <- make_pca_df(core_clr)
plot_pca(raw_pca, "Four-study merged genus CLR: raw PCA", "figure_combined_pca_raw")
design <- model.matrix(~ model_group + body_site_harmonized, data = primary_md)
adjusted_clr <- removeBatchEffect(core_clr, batch = primary_md$study_id, design = design)
adjusted_pca <- make_pca_df(adjusted_clr)
plot_pca(adjusted_pca, "Four-study merged genus CLR: study-adjusted PCA", "figure_combined_pca_study_adjusted")
write_sample_matrix(adjusted_clr, file.path(out_dir, "combined_primary_genus_clr_core4_study_adjusted_visualization_only.tsv"))

# Forest plot of the one-stage merged-model estimates.
top <- mixed %>% slice_head(n = min(25, n())) %>% mutate(genus = factor(genus, levels = rev(genus)))
p_top <- ggplot(top, aes(effect_clr, genus, color = fdr < 0.05)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.15) +
  geom_point(size = 2.3) +
  scale_color_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#666666"), guide = "none") +
  labs(x = "Adjusted CLR difference (HS case - healthy control)", y = NULL,
       title = "Four-study merged mixed model") +
  theme_bw(base_size = 11)
ggsave(file.path(out_dir, "figure_top_combined_mixed_model.png"), p_top, width = 8.3, height = 7.2, dpi = 220)
ggsave(file.path(out_dir, "figure_top_combined_mixed_model.pdf"), p_top, width = 8.3, height = 7.2)

# Compare the one-stage result with the previous two-stage random-effects analysis.
meta_path <- file.path(project_dir, "04_Analysis", "four_study_preliminary", "meta_effects_hs_case_vs_hc.tsv")
if (file.exists(meta_path)) {
  meta <- fread(meta_path, data.table = FALSE)
  meta_effect_col <- if ("pooled_effect" %in% names(meta)) "pooled_effect" else if ("effect_clr" %in% names(meta)) "effect_clr" else NA_character_
  if (!is.na(meta_effect_col)) {
    concordance <- mixed %>%
      select(genus, combined_effect_clr = effect_clr, combined_p = p_value, combined_fdr = fdr) %>%
      inner_join(meta %>% transmute(genus, meta_effect_clr = .data[[meta_effect_col]], meta_fdr = fdr_meta), by = "genus") %>%
      mutate(same_direction = sign(combined_effect_clr) == sign(meta_effect_clr))
    fwrite(concordance, file.path(out_dir, "combined_vs_meta_concordance.tsv"), sep = "\t", quote = FALSE, na = "NA")
  }
}

sample_summary <- primary_md %>%
  count(study_id, model_group, name = "n_samples") %>%
  left_join(primary_md %>% distinct(study_id, model_group, subject_uid) %>% count(study_id, model_group, name = "n_subjects"),
            by = c("study_id", "model_group"))
fwrite(sample_summary, file.path(out_dir, "primary_sample_summary.tsv"), sep = "\t", quote = FALSE, na = "NA")

concordance_text <- "not calculated"
concordance_file <- file.path(out_dir, "combined_vs_meta_concordance.tsv")
if (file.exists(concordance_file)) {
  cc <- fread(concordance_file, data.table = FALSE)
  concordance_text <- sprintf("Spearman rho %.3f; direction agreement %d/%d",
                              cor(cc$combined_effect_clr, cc$meta_effect_clr, method = "spearman"),
                              sum(cc$same_direction), nrow(cc))
}

summary_lines <- c(
  "# Four-study combined analysis run summary",
  "",
  sprintf("- Full archival merge: %d samples x %d genus columns.", ncol(all_counts), nrow(all_counts)),
  sprintf("- Primary merged analysis: %d samples, %d unique subjects.", nrow(primary_md), n_distinct(primary_md$subject_uid)),
  sprintf("- Primary counts by study: %s.", paste(sprintf("%s=%d", names(primary_parts), sapply(primary_parts, function(x) nrow(x$metadata))), collapse = ", ")),
  sprintf("- Union genera: %d; strict core4 genera: %d.", nrow(primary_counts), length(core_genera)),
  sprintf("- Mixed-model FDR < 0.05: %d/%d genera.", sum(mixed$fdr < 0.05, na.rm = TRUE), nrow(mixed)),
  sprintf("- One-stage versus two-stage result: %s.", concordance_text),
  "- Model: genus CLR ~ HS case/control + study + harmonized body site + (1 | study-specific subject).",
  "- Study-adjusted PCA and adjusted CLR are visualization-only; inferential results use the mixed model.",
  "- ASVs were not merged because Naik targeted V1-V3 whereas the other studies targeted V3-V4."
)
writeLines(summary_lines, file.path(out_dir, "RUN_SUMMARY.md"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

message("Completed four-study combined analysis in: ", out_dir)

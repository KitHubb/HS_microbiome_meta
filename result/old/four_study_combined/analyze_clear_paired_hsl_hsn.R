#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(lmerTest)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)
set.seed(2601001)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "analyze_clear_paired_hsl_hsn.R"
out_dir <- dirname(normalizePath(script_path))

min_library_size <- 1000
min_prevalence <- 0.10
min_total <- 10

md <- fread(file.path(out_dir, "combined_all_sample_metadata.tsv"), data.table = FALSE)
count_df <- fread(file.path(out_dir, "combined_all_genus_counts.tsv"), data.table = FALSE, check.names = FALSE)
stopifnot(identical(md$sample_uid, count_df$sample_uid))

genera <- setdiff(names(count_df), "sample_uid")
counts <- t(as.matrix(count_df[, genera, drop = FALSE]))
colnames(counts) <- count_df$sample_uid
storage.mode(counts) <- "numeric"

valid_site <- function(x) {
  !is.na(x) & !grepl("not-recovered|not-applicable|not-specified|^nr$|^na$|^blank$", x, ignore.case = TRUE)
}

candidate <- md %>%
  filter(
    is_biological,
    analysis_group %in% c("HSL", "HSN"),
    sampling_method == "Swab",
    genus_library_size >= min_library_size,
    valid_site(body_site_harmonized)
  ) %>%
  mutate(pair_id = paste(subject_uid, body_site_harmonized, sep = "::"))

pair_keys <- candidate %>%
  distinct(study_id, pair_id, subject_uid, body_site_harmonized, analysis_group) %>%
  count(study_id, pair_id, subject_uid, body_site_harmonized, name = "n_groups") %>%
  filter(n_groups == 2)

paired_md_all <- candidate %>%
  semi_join(pair_keys, by = c("study_id", "pair_id", "subject_uid", "body_site_harmonized"))

eligibility <- data.frame(
  study_id = c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022"),
  lesion_status_quality = c("clear", "unclear", "clear", "clear but insufficient/unmatched HSN"),
  stringsAsFactors = FALSE
) %>%
  left_join(
    paired_md_all %>% distinct(study_id, pair_id, subject_uid) %>%
      group_by(study_id) %>% summarise(n_matched_subject_site_pairs = n(), n_matched_subjects = n_distinct(subject_uid), .groups = "drop"),
    by = "study_id"
  ) %>%
  mutate(
    n_matched_subject_site_pairs = replace_na(n_matched_subject_site_pairs, 0L),
    n_matched_subjects = replace_na(n_matched_subjects, 0L),
    included = lesion_status_quality == "clear" & n_matched_subjects >= 3,
    reason = case_when(
      study_id == "Naik_2020" ~ "Public metadata do not distinguish lesional from non-lesional HS skin",
      study_id == "McCarthy_2022" ~ "Only two HSN samples; anatomical site is not recovered, so no valid subject-site pairs",
      included ~ "Clear HSL/HSN labels with at least three matched subjects",
      TRUE ~ "Insufficient valid matched pairs"
    )
  )

fwrite(eligibility, file.path(out_dir, "paired_hsl_hsn_study_eligibility.tsv"), sep = "\t", quote = FALSE, na = "NA")
included_studies <- eligibility$study_id[eligibility$included]
paired_md <- paired_md_all %>% filter(study_id %in% included_studies)

fit_study <- function(study_id) {
  smd <- paired_md %>% filter(.data$study_id == study_id)
  sample_ids <- smd$sample_uid
  smat <- counts[, sample_ids, drop = FALSE]
  keep_genus <- rowMeans(smat > 0) >= min_prevalence & rowSums(smat) >= min_total
  smat <- smat[keep_genus, , drop = FALSE]
  clr <- log(smat + 0.5)
  clr <- sweep(clr, 2, colMeans(clr), "-")

  result <- lapply(rownames(clr), function(genus) {
    x <- smd %>%
      transmute(sample_uid, pair_id, subject_uid, body_site_harmonized, analysis_group) %>%
      mutate(value = as.numeric(clr[genus, sample_uid])) %>%
      group_by(pair_id, subject_uid, body_site_harmonized, analysis_group) %>%
      summarise(value = mean(value), .groups = "drop") %>%
      pivot_wider(names_from = analysis_group, values_from = value) %>%
      filter(!is.na(HSL), !is.na(HSN)) %>%
      mutate(delta = HSL - HSN)

    if (n_distinct(x$subject_uid) < 3 || nrow(x) < 3 || sd(x$delta) == 0) return(NULL)
    repeated_subject <- any(table(x$subject_uid) > 1)
    if (repeated_subject) {
      fit <- tryCatch(
        suppressWarnings(lmerTest::lmer(
          delta ~ 1 + (1 | subject_uid), data = x, REML = TRUE,
          control = lmerControl(check.conv.singular = "ignore", check.conv.hess = "ignore")
        )),
        error = function(e) NULL
      )
      if (is.null(fit)) return(NULL)
      co <- summary(fit)$coefficients["(Intercept)", ]
      estimate <- unname(co["Estimate"])
      se <- unname(co["Std. Error"])
      df <- if ("df" %in% names(co)) unname(co["df"]) else n_distinct(x$subject_uid) - 1
      statistic <- unname(co["t value"])
      p <- if ("Pr(>|t|)" %in% names(co)) unname(co["Pr(>|t|)"]) else 2 * pt(-abs(statistic), df = df)
      model <- "delta mixed model with subject random intercept"
    } else {
      tt <- t.test(x$delta, mu = 0)
      estimate <- mean(x$delta)
      se <- sd(x$delta) / sqrt(nrow(x))
      df <- unname(tt$parameter)
      statistic <- unname(tt$statistic)
      p <- tt$p.value
      model <- "paired t-test on subject-site CLR delta"
    }

    data.frame(
      study_id = study_id,
      genus = genus,
      effect_clr = estimate,
      se = se,
      df = df,
      statistic = statistic,
      p_value = p,
      n_subject_site_pairs = nrow(x),
      n_subjects = n_distinct(x$subject_uid),
      model = model,
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows(result)
  if (nrow(out)) out$fdr_within_study <- p.adjust(out$p_value, method = "BH")
  out
}

study_effects <- bind_rows(lapply(included_studies, fit_study))
fwrite(study_effects, file.path(out_dir, "paired_hsl_hsn_study_effects.tsv"), sep = "\t", quote = FALSE, na = "NA")

meta_dl <- function(d) {
  d <- d[is.finite(d$effect_clr) & is.finite(d$se) & d$se > 0, , drop = FALSE]
  if (nrow(d) < 2) return(NULL)
  vi <- d$se^2
  wi <- 1 / vi
  fixed <- sum(wi * d$effect_clr) / sum(wi)
  q <- sum(wi * (d$effect_clr - fixed)^2)
  cval <- sum(wi) - sum(wi^2) / sum(wi)
  tau2 <- if (cval > 0) max(0, (q - (nrow(d) - 1)) / cval) else 0
  wr <- 1 / (vi + tau2)
  pooled <- sum(wr * d$effect_clr) / sum(wr)
  se <- sqrt(1 / sum(wr))
  z <- pooled / se
  data.frame(
    genus = d$genus[[1]],
    k_studies = nrow(d),
    studies = paste(d$study_id, collapse = ";"),
    pooled_effect_clr = pooled,
    se = se,
    ci_low = pooled - 1.96 * se,
    ci_high = pooled + 1.96 * se,
    z = z,
    p_value = 2 * pnorm(-abs(z)),
    tau2 = tau2,
    Q = q,
    I2_pct = if (q > 0) max(0, (q - (nrow(d) - 1)) / q) * 100 else 0
  )
}

shared_genera <- Reduce(intersect, split(study_effects$genus, study_effects$study_id))
paired_meta <- bind_rows(lapply(shared_genera, function(g) meta_dl(study_effects[study_effects$genus == g, , drop = FALSE])))
paired_meta$fdr_meta <- p.adjust(paired_meta$p_value, method = "BH")
paired_meta <- paired_meta %>% arrange(fdr_meta, p_value)
fwrite(paired_meta, file.path(out_dir, "paired_hsl_hsn_random_effects_meta.tsv"), sep = "\t", quote = FALSE, na = "NA")

# Forest plot: study-specific and pooled paired effects for the leading genera.
top_genera <- paired_meta %>% slice_head(n = min(15, nrow(paired_meta))) %>% pull(genus)
forest_study <- study_effects %>%
  filter(genus %in% top_genera) %>%
  transmute(
    genus,
    estimate = sub("_2020$|_2021$", "", study_id),
    effect = effect_clr,
    ci_low = effect_clr - 1.96 * se,
    ci_high = effect_clr + 1.96 * se,
    fdr = fdr_within_study
  )
forest_meta <- paired_meta %>%
  filter(genus %in% top_genera) %>%
  transmute(genus, estimate = "Pooled", effect = pooled_effect_clr, ci_low, ci_high, fdr = fdr_meta)
forest <- bind_rows(forest_study, forest_meta) %>%
  mutate(
    genus = factor(genus, levels = rev(top_genera)),
    estimate = factor(estimate, levels = c("Schneider", "Lam", "Pooled")),
    status = case_when(
      fdr < 0.05 & effect > 0 ~ "Significant HSL enrichment",
      fdr < 0.05 & effect < 0 ~ "Significant HSN enrichment",
      TRUE ~ "Not significant"
    )
  )

p_forest <- ggplot(forest, aes(effect, genus, shape = estimate, color = status)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = position_dodge(0.55), width = 0) +
  geom_point(position = position_dodge(0.55), size = 2.4) +
  scale_color_manual(values = c(
    `Significant HSL enrichment` = "#C51B29",
    `Significant HSN enrichment` = "#2166AC",
    `Not significant` = "#A9A9A9"
  )) +
  scale_shape_manual(values = c(Schneider = 16, Lam = 15, Pooled = 18)) +
  labs(x = "Paired CLR difference (HSL - HSN)", y = NULL, color = NULL, shape = NULL) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.y = element_text(size = 10, color = "black"),
    legend.position = "right",
    legend.text = element_text(size = 9),
    plot.margin = margin(4, 4, 4, 4)
  )
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_forest.png"), p_forest, width = 6.4, height = 6.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_forest.pdf"), p_forest, width = 6.4, height = 6.2, bg = "white")

# Taxonomic composition heatmap from the exact matched samples used above.
paired_counts <- counts[, paired_md$sample_uid, drop = FALSE]
paired_ra <- sweep(paired_counts, 2, pmax(colSums(paired_counts), 1), "/")
top_taxa <- names(sort(rowMeans(paired_ra), decreasing = TRUE))[seq_len(min(20, nrow(paired_ra)))]

composition_long <- as.data.frame(t(paired_ra[top_taxa, , drop = FALSE]), check.names = FALSE) %>%
  mutate(sample_uid = rownames(.)) %>%
  pivot_longer(cols = all_of(top_taxa), names_to = "genus", values_to = "relative_abundance") %>%
  left_join(paired_md %>% select(sample_uid, study_id, analysis_group), by = "sample_uid") %>%
  group_by(study_id, analysis_group, genus) %>%
  summarise(mean_relative_abundance = mean(relative_abundance), .groups = "drop") %>%
  mutate(
    mean_percent = 100 * mean_relative_abundance,
    column = paste(sub("_2020$|_2021$", "", study_id), analysis_group, sep = "\n")
  )

column_levels <- c("Schneider\nHSN", "Schneider\nHSL", "Lam\nHSN", "Lam\nHSL")
taxon_order <- composition_long %>% group_by(genus) %>% summarise(overall = mean(mean_percent), .groups = "drop") %>%
  arrange(overall) %>% pull(genus)
composition_long$column <- factor(composition_long$column, levels = column_levels)
composition_long$genus <- factor(composition_long$genus, levels = taxon_order)
composition_long$label <- ifelse(composition_long$mean_percent >= 0.05,
                                 sprintf("%.1f", composition_long$mean_percent), "<0.1")

fwrite(
  composition_long %>% mutate(column = as.character(column), genus = as.character(genus)),
  file.path(out_dir, "paired_hsl_hsn_taxa_composition.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

p_heat <- ggplot(composition_long, aes(column, genus, fill = mean_percent)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = label), size = 2.7, color = "black") +
  scale_fill_viridis_c(option = "C", trans = "sqrt", name = "Mean relative\nabundance (%)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 11, color = "black", face = "bold"),
    axis.text.y = element_text(size = 10, color = "black", face = "italic"),
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(4, 4, 4, 4)
  )
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_taxa_composition_heatmap.png"), p_heat, width = 6.0, height = 6.8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_taxa_composition_heatmap.pdf"), p_heat, width = 6.0, height = 6.8, bg = "white")

summary_lines <- c(
  "# Clear lesion/non-lesion paired analysis",
  "",
  sprintf("- Included studies: %s.", paste(included_studies, collapse = ", ")),
  sprintf("- Matched subject-site pairs: %s.", paste(sprintf("%s=%d pairs/%d subjects", included_studies,
    eligibility$n_matched_subject_site_pairs[match(included_studies, eligibility$study_id)],
    eligibility$n_matched_subjects[match(included_studies, eligibility$study_id)]), collapse = "; ")),
  "- Naik 2020 was excluded because lesion status is not available in public metadata.",
  "- McCarthy 2022 was excluded because only two HSN samples exist and their anatomical site is not recovered.",
  sprintf("- Shared meta-analyzed genera: %d; pooled FDR < 0.05: %d.", nrow(paired_meta), sum(paired_meta$fdr_meta < 0.05, na.rm = TRUE)),
  "- Positive CLR effects indicate higher abundance in lesional than matched non-lesional skin.",
  "- The composition heatmap reports actual mean relative abundance (%) in the matched samples."
)
writeLines(summary_lines, file.path(out_dir, "PAIRED_HSL_HSN_SUMMARY.md"))

message("Completed clear HSL-HSN paired analysis and taxa composition heatmap")

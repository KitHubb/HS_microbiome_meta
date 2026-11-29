#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(lme4)
  library(lmerTest)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)
set.seed(2601001)

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_study_specific_mixed_model_figure.R"
out_dir <- dirname(normalizePath(script_path))

md <- fread(file.path(out_dir, "combined_primary_sample_metadata.tsv"), data.table = FALSE)
clr <- fread(file.path(out_dir, "combined_primary_genus_clr_core4.tsv"), data.table = FALSE, check.names = FALSE)
combined <- fread(file.path(out_dir, "combined_mixed_model_hs_case_vs_hc.tsv"), data.table = FALSE)

stopifnot(identical(md$sample_uid, clr$sample_uid))
study_levels <- c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022")
md$model_group <- factor(md$model_group, levels = c("HC", "HS_case"))
md$study_id <- factor(md$study_id, levels = study_levels)
md$body_site_harmonized <- factor(md$body_site_harmonized)
md$subject_uid <- factor(md$subject_uid)
genera <- setdiff(names(clr), "sample_uid")

contrast_result <- function(fit, study_id) {
  beta <- fixef(fit)
  v <- as.matrix(vcov(fit))
  L <- setNames(rep(0, length(beta)), names(beta))
  base_term <- "model_groupHS_case"
  if (!base_term %in% names(L)) return(NULL)
  L[base_term] <- 1
  if (study_id != study_levels[[1]]) {
    candidates <- c(
      paste0("model_groupHS_case:study_id", study_id),
      paste0("study_id", study_id, ":model_groupHS_case")
    )
    interaction_term <- intersect(candidates, names(L))
    if (length(interaction_term) != 1L) return(NULL)
    L[interaction_term] <- 1
  }
  ct <- tryCatch(
    lmerTest::contest1D(fit, L, ddf = "Satterthwaite"),
    error = function(e) NULL
  )
  if (!is.null(ct)) {
    data.frame(
      study_id = study_id,
      effect_clr = unname(ct[1, "Estimate"]),
      se = unname(ct[1, "Std. Error"]),
      df = unname(ct[1, "df"]),
      statistic = unname(ct[1, "t value"]),
      p_value = unname(ct[1, "Pr(>|t|)"])
    )
  } else {
    estimate <- sum(L * beta)
    se <- sqrt(as.numeric(t(L) %*% v %*% L))
    data.frame(
      study_id = study_id,
      effect_clr = estimate,
      se = se,
      df = NA_real_,
      statistic = estimate / se,
      p_value = 2 * pnorm(-abs(estimate / se))
    )
  }
}

fit_genus <- function(genus) {
  d <- md
  d$value <- clr[[genus]]
  fit <- tryCatch(
    suppressWarnings(lmerTest::lmer(
      value ~ model_group * study_id + body_site_harmonized + (1 | subject_uid),
      data = d, REML = TRUE,
      control = lmerControl(check.conv.singular = "ignore", check.conv.hess = "ignore")
    )),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  bind_rows(lapply(study_levels, function(s) contrast_result(fit, s))) %>%
    mutate(genus = genus, .before = 1)
}

study_specific <- bind_rows(lapply(genera, fit_genus)) %>%
  mutate(
    ci_low = effect_clr - 1.96 * se,
    ci_high = effect_clr + 1.96 * se,
    fdr_all_study_contrasts = p.adjust(p_value, method = "BH"),
    estimate = sub("_2020$|_2021$|_2022$", "", study_id),
    model = "group-by-study interaction mixed model"
  )

combined_rows <- combined %>%
  transmute(
    genus,
    study_id = "Combined",
    effect_clr,
    se,
    df,
    statistic,
    p_value,
    ci_low,
    ci_high,
    fdr_all_study_contrasts = fdr,
    estimate = "Combined",
    model = "common-effect mixed model"
  )

plot_data <- bind_rows(study_specific, combined_rows)
genus_order <- combined %>% arrange(fdr, p_value) %>% pull(genus)
plot_data$genus <- factor(plot_data$genus, levels = rev(genus_order))
plot_data$estimate <- factor(
  plot_data$estimate,
  levels = c("Schneider", "Naik", "Lam", "McCarthy", "Combined")
)
plot_data <- plot_data %>% arrange(genus, estimate)

fwrite(
  plot_data %>% mutate(genus = as.character(genus)),
  file.path(out_dir, "study_specific_interaction_mixed_model_hs_case_vs_hc.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

palette <- c(
  Schneider = "#1B9E77",
  Naik = "#D95F02",
  Lam = "#7570B3",
  McCarthy = "#E7298A",
  Combined = "#111111"
)
shapes <- c(Schneider = 16, Naik = 17, Lam = 15, McCarthy = 18, Combined = 23)
dodge <- position_dodge(width = 0.64)

p <- ggplot(plot_data, aes(effect_clr, genus, color = estimate, shape = estimate)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.45, color = "grey55") +
  geom_errorbar(
    aes(xmin = ci_low, xmax = ci_high),
    orientation = "y", position = dodge, width = 0, linewidth = 0.42, alpha = 0.72
  ) +
  geom_point(position = dodge, size = 2.15, stroke = 0.7) +
  scale_color_manual(values = palette, drop = FALSE) +
  scale_shape_manual(values = shapes, drop = FALSE) +
  labs(
    x = "Adjusted CLR difference\n(HS case - healthy control)",
    y = NULL,
    color = NULL,
    shape = NULL
  ) +
  guides(
    color = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 2.8)),
    shape = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(size = 13, margin = margin(t = 5)),
    axis.text.x = element_text(size = 10.5, color = "black"),
    axis.text.y = element_text(size = 9.8, color = "black", margin = margin(r = 2)),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 9.5),
    legend.key.width = unit(0.75, "lines"),
    legend.spacing.x = unit(0.1, "lines"),
    plot.margin = margin(4, 5, 2, 3)
  )

ggsave(
  file.path(out_dir, "figure_top_combined_mixed_model.png"),
  p, width = 4.5, height = 4.55, units = "in", dpi = 300, bg = "white"
)
ggsave(
  file.path(out_dir, "figure_top_combined_mixed_model.pdf"),
  p, width = 4.5, height = 4.55, units = "in", bg = "white"
)

message("Created study-specific interaction mixed-model estimates and compact forest plot")

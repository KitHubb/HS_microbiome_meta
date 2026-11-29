#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_study_specific_mixed_model_figure.R"
out_dir <- dirname(normalizePath(script_path))

d <- fread(
  file.path(out_dir, "study_specific_interaction_mixed_model_hs_case_vs_hc.tsv"),
  data.table = FALSE
)

estimate_levels <- c("Schneider", "Naik", "Lam", "McCarthy", "Combined")
d$estimate <- factor(d$estimate, levels = estimate_levels)

# Study-specific contrasts are corrected within study; Combined retains the
# BH correction from the common-effect mixed model.
d <- d %>%
  group_by(estimate) %>%
  mutate(
    fdr_display = if_else(
      as.character(estimate) == "Combined",
      fdr_all_study_contrasts,
      p.adjust(p_value, method = "BH")
    )
  ) %>%
  ungroup() %>%
  mutate(
    significant = !is.na(fdr_display) & fdr_display < 0.05,
    effect_status = case_when(
      significant & effect_clr > 0 ~ "Significant increase",
      significant & effect_clr < 0 ~ "Significant decrease",
      TRUE ~ "Not significant"
    )
  )

# Genus ordering is determined only by the Combined adjusted CLR effect.
genus_order <- d %>%
  filter(as.character(estimate) == "Combined") %>%
  arrange(effect_clr) %>%
  pull(genus)

d <- d %>%
  mutate(
    genus = factor(genus, levels = genus_order),
    genus_index = as.numeric(genus),
    study_offset = recode(
      as.character(estimate),
      Schneider = -0.24,
      Naik = -0.12,
      Lam = 0,
      McCarthy = 0.12,
      Combined = 0.24
    ),
    y_plot = genus_index + study_offset
  )

x_span <- diff(range(c(d$ci_low, d$ci_high), finite = TRUE))
d$star_x <- d$ci_high + 0.012 * x_span
d$significance_mark <- ifelse(d$significant, "*", "")

fwrite(
  d %>% mutate(genus = as.character(genus), estimate = as.character(estimate)),
  file.path(out_dir, "study_specific_mixed_model_display_data.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

status_palette <- c(
  `Significant increase` = "#C51B29",
  `Significant decrease` = "#2166AC",
  `Not significant` = "#A9A9A9"
)
study_shapes <- c(Schneider = 16, Naik = 17, Lam = 15, McCarthy = 3, Combined = 18)

p <- ggplot(d, aes(x = effect_clr, y = y_plot)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.45, color = "grey50") +
  geom_errorbar(
    aes(xmin = ci_low, xmax = ci_high, color = effect_status),
    orientation = "y", width = 0, linewidth = 0.43, alpha = 0.78
  ) +
  geom_point(
    aes(color = effect_status, shape = estimate),
    size = 2.15, stroke = 0.75
  ) +
  geom_text(
    aes(x = star_x, label = significance_mark, color = effect_status),
    hjust = 0, vjust = 0.35, size = 3.5, fontface = "bold", show.legend = FALSE
  ) +
  scale_y_continuous(
    breaks = seq_along(genus_order),
    labels = genus_order,
    expand = expansion(add = c(0.48, 0.48))
  ) +
  scale_color_manual(values = status_palette, drop = FALSE) +
  scale_shape_manual(values = study_shapes, drop = FALSE) +
  labs(
    x = "Adjusted CLR difference\n(HS case - healthy control)",
    y = NULL,
    color = NULL,
    shape = NULL
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 2, byrow = TRUE, override.aes = list(shape = 16, size = 2.6)),
    shape = guide_legend(order = 2, nrow = 2, byrow = TRUE, override.aes = list(color = "#333333", size = 2.6))
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(size = 13, margin = margin(t = 5)),
    axis.text.x = element_text(size = 10.5, color = "black"),
    axis.text.y = element_text(size = 9.8, color = "black", margin = margin(r = 2)),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 8.7),
    legend.key.width = unit(0.72, "lines"),
    legend.key.height = unit(0.72, "lines"),
    legend.spacing.y = unit(0.05, "lines"),
    plot.margin = margin(4, 7, 2, 3)
  )

ggsave(
  file.path(out_dir, "figure_top_combined_mixed_model.png"),
  p, width = 4.5, height = 4.85, units = "in", dpi = 300, bg = "white"
)
ggsave(
  file.path(out_dir, "figure_top_combined_mixed_model.pdf"),
  p, width = 4.5, height = 4.85, units = "in", bg = "white"
)

message("Rendered CLR-sorted study-specific mixed-model forest plot")

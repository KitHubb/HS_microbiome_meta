#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) {
  sub("^--file=", "", script_arg[[1]])
} else {
  "render_hsl_vs_hv_study_effect_forest.R"
}
out_dir <- dirname(normalizePath(script_path))
meta_dir <- normalizePath(file.path(out_dir, "..", "four_study_preliminary"))

study <- fread(
  file.path(meta_dir, "study_effects_hsl_vs_hc_sensitivity.tsv"),
  data.table = FALSE
)
pooled <- fread(
  file.path(meta_dir, "meta_effects_hsl_vs_hc_sensitivity.tsv"),
  data.table = FALSE
)

# Keep the same taxa as the HSL-vs-HV effect heatmap: the 24 leading
# meta-ranked genera plus prespecified Lawsonella. Rows are then ordered only
# by the pooled HSL-vs-HV CLR effect.
selected <- pooled %>%
  arrange(fdr_meta, p_value) %>%
  slice_head(n = min(24L, nrow(pooled))) %>%
  bind_rows(pooled %>% filter(genus == "Lawsonella")) %>%
  distinct(genus, .keep_all = TRUE) %>%
  arrange(pooled_effect_clr)

genus_order <- selected$genus
source_levels <- c("Schneider", "Lam", "McCarthy", "Pooled")

study_plot <- study %>%
  filter(genus %in% genus_order) %>%
  transmute(
    genus,
    source = sub("_2020$|_2021$|_2022$", "", study_id),
    effect_clr,
    se,
    ci_low = effect_clr - 1.96 * se,
    ci_high = effect_clr + 1.96 * se,
    p_value,
    fdr = fdr_study,
    model = "Study-specific adjusted model"
  )

pooled_plot <- pooled %>%
  filter(genus %in% genus_order) %>%
  transmute(
    genus,
    source = "Pooled",
    effect_clr = pooled_effect_clr,
    se,
    ci_low,
    ci_high,
    p_value,
    fdr = fdr_meta,
    model = "Random-effects meta-analysis"
  )

d <- bind_rows(study_plot, pooled_plot) %>%
  mutate(
    source = factor(source, levels = source_levels),
    genus = factor(genus, levels = genus_order),
    genus_index = as.numeric(genus),
    source_offset = recode(
      as.character(source),
      Schneider = -0.24,
      Lam = -0.08,
      McCarthy = 0.08,
      Pooled = 0.24
    ),
    y_plot = genus_index + source_offset,
    significant = !is.na(fdr) & fdr < 0.05,
    effect_status = case_when(
      significant & effect_clr > 0 ~ "Significant increase",
      significant & effect_clr < 0 ~ "Significant decrease",
      TRUE ~ "Not significant"
    ),
    significance_mark = if_else(significant, "*", "")
  ) %>%
  arrange(genus, source)

x_span <- diff(range(c(d$ci_low, d$ci_high), finite = TRUE))
d$star_x <- d$ci_high + 0.012 * x_span

fwrite(
  d %>% mutate(genus = as.character(genus), source = as.character(source)),
  file.path(out_dir, "hsl_vs_hv_study_effect_forest_data.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

status_palette <- c(
  `Significant increase` = "#C51B29",
  `Significant decrease` = "#2166AC",
  `Not significant` = "#A9A9A9"
)
source_shapes <- c(Schneider = 16, Lam = 15, McCarthy = 3, Pooled = 18)

p <- ggplot(d, aes(x = effect_clr, y = y_plot)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.45, color = "grey50") +
  geom_errorbar(
    aes(xmin = ci_low, xmax = ci_high, color = effect_status),
    orientation = "y", width = 0, linewidth = 0.43, alpha = 0.78
  ) +
  geom_point(
    aes(color = effect_status, shape = source),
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
  scale_shape_manual(values = source_shapes, drop = FALSE) +
  labs(
    x = "CLR difference with 95% CI\n(HSL - healthy volunteer)",
    y = NULL,
    color = NULL,
    shape = NULL
  ) +
  guides(
    color = guide_legend(
      order = 1, ncol = 1,
      override.aes = list(shape = 16, size = 2.6)
    ),
    shape = guide_legend(
      order = 2, ncol = 1,
      override.aes = list(color = "#333333", size = 2.6)
    )
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(size = 13, margin = margin(t = 5)),
    axis.text.x = element_text(size = 10.5, color = "black"),
    axis.text.y = element_text(size = 9.8, color = "black", face = "italic", margin = margin(r = 2)),
    axis.ticks.y = element_blank(),
    legend.position = "right",
    legend.box = "vertical",
    legend.text = element_text(size = 8.7),
    legend.key.width = unit(0.72, "lines"),
    legend.key.height = unit(0.72, "lines"),
    legend.spacing.y = unit(0.05, "lines"),
    plot.margin = margin(4, 7, 2, 3)
  )

ggsave(
  file.path(out_dir, "figure_hsl_vs_hv_study_effect_forest.png"),
  p, width = 6.2, height = 8.4, units = "in", dpi = 300, bg = "white"
)
ggsave(
  file.path(out_dir, "figure_hsl_vs_hv_study_effect_forest.pdf"),
  p, width = 6.2, height = 8.4, units = "in", bg = "white"
)

message("Rendered HSL-vs-HV study-specific and pooled 95% CI forest plot")

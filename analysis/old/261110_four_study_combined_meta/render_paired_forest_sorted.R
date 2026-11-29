#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_paired_forest_sorted.R"
out_dir <- if (dirname(script_path) == ".") getwd() else dirname(normalizePath(script_path))

meta <- fread(file.path(out_dir, "paired_hsl_hsn_random_effects_meta.tsv"), data.table = FALSE)
d <- meta %>%
  arrange(fdr_meta, p_value) %>%
  slice_head(n = min(15, nrow(meta))) %>%
  arrange(pooled_effect_clr)
d$genus <- factor(d$genus, levels = d$genus)

p <- ggplot(d, aes(pooled_effect_clr, genus, color = pooled_effect_clr > 0)) +
  geom_vline(xintercept = 0, color = "grey65", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = ci_low, xmax = ci_high),
    orientation = "y", width = 0.18, linewidth = 0.5
  ) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
  labs(
    x = "Pooled within-subject CLR difference (HSL - HSN)",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank())

ggsave(file.path(out_dir, "figure_paired_hsl_hsn_forest.pdf"), p, width = 8, height = 7)
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_forest.png"), p, width = 8, height = 7, dpi = 220, bg = "white")

fwrite(
  d %>% mutate(genus = as.character(genus)),
  file.path(out_dir, "paired_hsl_hsn_forest_display_data.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

message("Rendered paired pooled forest ordered by CLR difference")

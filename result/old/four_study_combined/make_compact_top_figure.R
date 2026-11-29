#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "make_compact_top_figure.R"
out_dir <- dirname(normalizePath(script_path))

mixed <- fread(file.path(out_dir, "combined_mixed_model_hs_case_vs_hc.tsv"), data.table = FALSE)
top <- mixed %>%
  arrange(fdr, p_value) %>%
  slice_head(n = min(25, nrow(mixed))) %>%
  mutate(genus = factor(genus, levels = rev(genus)))

p <- ggplot(top, aes(effect_clr, genus, color = fdr < 0.05)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.45, color = "grey55") +
  geom_errorbar(
    aes(xmin = ci_low, xmax = ci_high),
    orientation = "y", width = 0.14, linewidth = 0.55
  ) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#666666"), guide = "none") +
  labs(
    x = "Adjusted CLR difference\n(HS case - healthy control)",
    y = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(size = 13, margin = margin(t = 5)),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_text(size = 10.5, color = "black", margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    plot.margin = margin(5, 5, 4, 4)
  )

ggsave(
  file.path(out_dir, "figure_top_combined_mixed_model.png"),
  p, width = 4.15, height = 3.6, units = "in", dpi = 300, bg = "white"
)
ggsave(
  file.path(out_dir, "figure_top_combined_mixed_model.pdf"),
  p, width = 4.15, height = 3.6, units = "in", bg = "white"
)

message("Rebuilt compact title-free mixed-model figure")

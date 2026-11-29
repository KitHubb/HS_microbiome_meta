#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_paired_effect_heatmap_previous_style.R"
out_dir <- dirname(normalizePath(script_path))

study <- fread(file.path(out_dir, "paired_hsl_hsn_study_effects.tsv"), data.table = FALSE)
pooled <- fread(file.path(out_dir, "paired_hsl_hsn_random_effects_meta.tsv"), data.table = FALSE)

# Match the earlier heatmap selection approach, then order the displayed taxa
# strictly by the pooled HSL-HSN CLR difference.
selected <- pooled %>%
  arrange(fdr_meta, p_value) %>%
  slice_head(n = min(25, nrow(pooled))) %>%
  arrange(pooled_effect_clr)
selected_genera <- selected$genus

heat_study <- study %>%
  filter(genus %in% selected_genera) %>%
  transmute(
    genus,
    source = sub("_2020$|_2021$", "", study_id),
    effect_clr,
    p_value,
    fdr = fdr_within_study
  )
heat_pooled <- pooled %>%
  filter(genus %in% selected_genera) %>%
  transmute(
    genus,
    source = "Pooled",
    effect_clr = pooled_effect_clr,
    p_value,
    fdr = fdr_meta
  )

hdat <- bind_rows(heat_study, heat_pooled) %>%
  complete(source = c("Schneider", "Lam", "Pooled"), genus = selected_genera) %>%
  mutate(
    source = factor(source, levels = c("Schneider", "Lam", "Pooled")),
    genus = factor(genus, levels = selected_genera),
    significance = case_when(
      !is.na(fdr) & fdr < 0.05 ~ "*",
      !is.na(p_value) & p_value < 0.05 ~ "\u2020",
      TRUE ~ ""
    )
  )

fwrite(
  hdat %>% mutate(source = as.character(source), genus = as.character(genus)),
  file.path(out_dir, "paired_hsl_hsn_effect_heatmap_data.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

limit <- max(abs(hdat$effect_clr), na.rm = TRUE)
p <- ggplot(hdat, aes(source, genus, fill = effect_clr)) +
  geom_tile(color = "white") +
  geom_text(aes(label = significance), size = 4, fontface = "bold") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-limit, limit), oob = squish,
    na.value = "grey90"
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "CLR effect\n(HSL - HSN)",
    title = "Paired lesion versus non-lesion effects",
    subtitle = "Taxa ordered by pooled CLR difference; * FDR < 0.05, \u2020 nominal p < 0.05"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black", face = "italic"),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "figure_paired_hsl_hsn_effect_heatmap.pdf"), p, width = 7, height = 7)
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_effect_heatmap.png"), p, width = 7, height = 7, dpi = 220, bg = "white")

# Replace the earlier mismatched viridis composition figure with the requested
# previous-style taxa effect heatmap while retaining the explicit effect name.
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_taxa_composition_heatmap.pdf"), p, width = 7, height = 7)
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_taxa_composition_heatmap.png"), p, width = 7, height = 7, dpi = 220, bg = "white")

message("Rendered paired CLR-effect heatmap in the previous blue-white-red style")

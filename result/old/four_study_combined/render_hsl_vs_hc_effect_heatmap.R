#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_hsl_vs_hc_effect_heatmap.R"
out_dir <- dirname(normalizePath(script_path))
project_dir <- normalizePath(file.path(out_dir, "..", ".."))
meta_dir <- file.path(project_dir, "04_Analysis", "four_study_preliminary")

study <- fread(file.path(meta_dir, "study_effects_hsl_vs_hc_sensitivity.tsv"), data.table = FALSE)
pooled <- fread(file.path(meta_dir, "meta_effects_hsl_vs_hc_sensitivity.tsv"), data.table = FALSE)

# Match the paired heatmap: leading 24 meta-ranked taxa plus Lawsonella, then
# order rows strictly by the pooled CLR difference for this contrast.
selected <- pooled %>%
  arrange(fdr_meta, p_value) %>%
  slice_head(n = min(24, nrow(pooled))) %>%
  bind_rows(pooled %>% filter(genus == "Lawsonella")) %>%
  distinct(genus, .keep_all = TRUE) %>%
  arrange(pooled_effect_clr)
selected_genera <- selected$genus

heat_study <- study %>%
  filter(genus %in% selected_genera) %>%
  transmute(
    genus,
    source = sub("_2020$|_2021$|_2022$", "", study_id),
    effect_clr,
    p_value,
    fdr = fdr_study
  )
heat_pooled <- pooled %>%
  filter(genus %in% selected_genera) %>%
  transmute(genus, source = "Pooled", effect_clr = pooled_effect_clr, p_value, fdr = fdr_meta)

hdat <- bind_rows(heat_study, heat_pooled) %>%
  complete(source = c("Schneider", "Lam", "McCarthy", "Pooled"), genus = selected_genera) %>%
  mutate(
    source = factor(source, levels = c("Schneider", "Lam", "McCarthy", "Pooled")),
    genus = factor(genus, levels = selected_genera),
    genus_order = as.integer(genus),
    significance = case_when(
      !is.na(fdr) & fdr < 0.05 ~ "*",
      !is.na(p_value) & p_value < 0.05 ~ "+",
      TRUE ~ ""
    )
  ) %>%
  arrange(genus_order, source)

fwrite(
  hdat %>% mutate(source = as.character(source), genus = as.character(genus)),
  file.path(out_dir, "hsl_vs_hc_effect_heatmap_data.tsv"),
  sep = "\t", quote = FALSE, na = "NA"
)

limit <- max(abs(hdat$effect_clr), na.rm = TRUE)
p <- ggplot(hdat, aes(source, genus, fill = effect_clr)) +
  geom_tile(color = "white") +
  geom_text(aes(label = significance), size = 4, fontface = "bold") +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-limit, limit), oob = squish, na.value = "grey90"
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "CLR effect\n(HSL - HC)",
    title = "Lesional HS versus healthy-control effects",
    subtitle = "Taxa ordered by pooled CLR difference; Lawsonella retained; * FDR < 0.05, + nominal p < 0.05"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black", face = "italic"),
    legend.position = "right"
  )

ggsave(file.path(out_dir, "figure_hsl_vs_hc_effect_heatmap.pdf"), p, width = 7, height = 7)
ggsave(file.path(out_dir, "figure_hsl_vs_hc_effect_heatmap.png"), p, width = 7, height = 7, dpi = 220, bg = "white")

# Compact Lawsonella-only table across both requested contrasts.
paired_study <- fread(file.path(out_dir, "paired_hsl_hsn_study_effects.tsv"), data.table = FALSE)
paired_meta <- fread(file.path(out_dir, "paired_hsl_hsn_random_effects_meta.tsv"), data.table = FALSE)
lawsonella <- bind_rows(
  study %>% filter(genus == "Lawsonella") %>% transmute(
    contrast = "HSL_vs_HC", source = sub("_2020$|_2021$|_2022$", "", study_id),
    effect_clr, p_value, fdr = fdr_study
  ),
  pooled %>% filter(genus == "Lawsonella") %>% transmute(
    contrast = "HSL_vs_HC", source = "Pooled", effect_clr = pooled_effect_clr, p_value, fdr = fdr_meta
  ),
  paired_study %>% filter(genus == "Lawsonella") %>% transmute(
    contrast = "HSL_vs_HSN_paired", source = sub("_2020$|_2021$", "", study_id),
    effect_clr, p_value, fdr = fdr_within_study
  ),
  paired_meta %>% filter(genus == "Lawsonella") %>% transmute(
    contrast = "HSL_vs_HSN_paired", source = "Pooled", effect_clr = pooled_effect_clr, p_value, fdr = fdr_meta
  )
)
fwrite(lawsonella, file.path(out_dir, "lawsonella_contrast_summary.tsv"), sep = "\t", quote = FALSE, na = "NA")

message("Rendered HSL-HC effect heatmap and Lawsonella contrast summary")

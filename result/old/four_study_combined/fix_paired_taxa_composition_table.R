#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "fix_paired_taxa_composition_table.R"
out_dir <- dirname(normalizePath(script_path))

md <- fread(file.path(out_dir, "combined_all_sample_metadata.tsv"), data.table = FALSE)
count_df <- fread(file.path(out_dir, "combined_all_genus_counts.tsv"), data.table = FALSE, check.names = FALSE)
genera <- setdiff(names(count_df), "sample_uid")
counts <- t(as.matrix(count_df[, genera, drop = FALSE]))
colnames(counts) <- count_df$sample_uid
storage.mode(counts) <- "numeric"

valid_site <- function(x) {
  !is.na(x) & !grepl("not-recovered|not-applicable|not-specified|^nr$|^na$|^blank$", x, ignore.case = TRUE)
}

candidate <- md %>%
  filter(
    study_id %in% c("Schneider_2020", "Lam_2021"),
    is_biological,
    analysis_group %in% c("HSL", "HSN"),
    sampling_method == "Swab",
    genus_library_size >= 1000,
    valid_site(body_site_harmonized)
  ) %>%
  mutate(pair_id = paste(subject_uid, body_site_harmonized, sep = "::"))

pair_keys <- candidate %>%
  distinct(study_id, pair_id, subject_uid, body_site_harmonized, analysis_group) %>%
  count(study_id, pair_id, subject_uid, body_site_harmonized, name = "n_groups") %>%
  filter(n_groups == 2)
paired_md <- candidate %>%
  semi_join(pair_keys, by = c("study_id", "pair_id", "subject_uid", "body_site_harmonized"))

paired_counts <- counts[, paired_md$sample_uid, drop = FALSE]
paired_ra <- sweep(paired_counts, 2, pmax(colSums(paired_counts), 1), "/")
top_taxa <- names(sort(rowMeans(paired_ra), decreasing = TRUE))[seq_len(min(20, nrow(paired_ra)))]

composition <- as.data.frame(t(paired_ra[top_taxa, , drop = FALSE]), check.names = FALSE) %>%
  mutate(sample_uid = rownames(.)) %>%
  pivot_longer(cols = all_of(top_taxa), names_to = "genus", values_to = "relative_abundance") %>%
  left_join(paired_md %>% select(sample_uid, study_id, analysis_group), by = "sample_uid") %>%
  group_by(study_id, analysis_group, genus) %>%
  summarise(mean_relative_abundance = mean(relative_abundance), .groups = "drop") %>%
  mutate(
    mean_percent = 100 * mean_relative_abundance,
    column_id = paste(sub("_2020$|_2021$", "", study_id), analysis_group, sep = "_")
  )

fwrite(composition, file.path(out_dir, "paired_hsl_hsn_taxa_composition.tsv"), sep = "\t", quote = FALSE, na = "NA")

column_levels <- c("Schneider_HSN", "Schneider_HSL", "Lam_HSN", "Lam_HSL")
column_labels <- c("Schneider\nHSN", "Schneider\nHSL", "Lam\nHSN", "Lam\nHSL")
taxon_order <- composition %>%
  group_by(genus) %>% summarise(overall = mean(mean_percent), .groups = "drop") %>%
  arrange(overall) %>% pull(genus)
composition$column_id <- factor(composition$column_id, levels = column_levels)
composition$genus <- factor(composition$genus, levels = taxon_order)
composition$label <- ifelse(composition$mean_percent >= 0.05, sprintf("%.1f", composition$mean_percent), "<0.1")

p <- ggplot(composition, aes(column_id, genus, fill = mean_percent)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = label), size = 2.7, color = "black") +
  scale_x_discrete(labels = setNames(column_labels, column_levels)) +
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
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_taxa_composition_heatmap.png"), p, width = 6.0, height = 6.8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "figure_paired_hsl_hsn_taxa_composition_heatmap.pdf"), p, width = 6.0, height = 6.8, bg = "white")

message("Rewrote valid paired composition TSV and heatmap")

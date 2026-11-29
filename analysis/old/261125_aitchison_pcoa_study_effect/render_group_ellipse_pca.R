#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_group_ellipse_pca.R"
out_dir <- dirname(normalizePath(script_path))

md <- fread(file.path(out_dir, "combined_primary_sample_metadata.tsv"), data.table = FALSE)
md$model_group <- factor(md$model_group, levels = c("HC", "HS_case"))
md$study_id <- factor(
  md$study_id,
  levels = c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022"),
  labels = c("Schneider", "Naik", "Lam", "McCarthy")
)

group_colors <- c(HC = "#2C7FB8", HS_case = "#D95F0E")
group_labels <- c(HC = "Healthy control", HS_case = "HS case")
study_shapes <- c(Schneider = 16, Naik = 17, Lam = 15, McCarthy = 18)
study_colors <- c(Schneider = "#1B9E77", Naik = "#D95F02", Lam = "#7570B3", McCarthy = "#E7298A")
group_shapes <- c(HC = 16, HS_case = 17)

read_clr <- function(path) {
  x <- fread(path, data.table = FALSE, check.names = FALSE)
  stopifnot(identical(x$sample_uid, md$sample_uid))
  mat <- t(as.matrix(x[, setdiff(names(x), "sample_uid"), drop = FALSE]))
  colnames(mat) <- x$sample_uid
  mat
}

make_aitchison_pcoa <- function(mat) {
  # Euclidean distance in CLR space is Aitchison distance.
  fit <- cmdscale(dist(t(mat), method = "euclidean"), k = 2, eig = TRUE, add = TRUE)
  positive_eigenvalues <- fit$eig[fit$eig > 0]
  variance <- 100 * fit$eig[1:2] / sum(positive_eigenvalues)
  scores <- as.data.frame(fit$points[, 1:2, drop = FALSE])
  names(scores)[1:2] <- c("PCoA1", "PCoA2")
  scores$sample_uid <- rownames(scores)
  scores <- left_join(
    scores,
    md %>% select(sample_uid, model_group, study_id),
    by = "sample_uid"
  )
  list(scores = scores, variance = variance)
}

render_aitchison_pcoa <- function(obj, filename_stub) {
  p <- ggplot(obj$scores, aes(PCoA1, PCoA2)) +
    stat_ellipse(
      aes(group = model_group, fill = model_group),
      geom = "polygon", type = "norm", level = 0.95,
      alpha = 0.12, color = NA, show.legend = FALSE
    ) +
    stat_ellipse(
      aes(group = model_group, color = model_group),
      type = "norm", level = 0.95,
      linewidth = 0.9, alpha = 0.9, show.legend = FALSE
    ) +
    geom_point(
      aes(color = model_group, shape = study_id),
      size = 2.35, alpha = 0.82, stroke = 0.65
    ) +
    scale_color_manual(values = group_colors, labels = group_labels, drop = FALSE) +
    scale_fill_manual(values = group_colors, labels = group_labels, drop = FALSE) +
    scale_shape_manual(values = study_shapes, drop = FALSE) +
    labs(
      x = sprintf("Aitchison PCoA1 (%.1f%%)", obj$variance[1]),
      y = sprintf("Aitchison PCoA2 (%.1f%%)", obj$variance[2]),
      color = NULL,
      shape = NULL
    ) +
    guides(
      color = guide_legend(order = 1, override.aes = list(shape = 16, size = 2.8, alpha = 1)),
      shape = guide_legend(order = 2, override.aes = list(color = "#333333", size = 2.8, alpha = 1))
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11, color = "black"),
      legend.position = "right",
      legend.text = element_text(size = 9.5),
      legend.key.height = unit(0.8, "lines"),
      legend.spacing.y = unit(0.1, "lines"),
      plot.margin = margin(4, 4, 4, 4)
    )

  ggsave(
    file.path(out_dir, paste0(filename_stub, ".png")),
    p, width = 4.6, height = 3.8, units = "in", dpi = 300, bg = "white"
  )
  ggsave(
    file.path(out_dir, paste0(filename_stub, ".pdf")),
    p, width = 4.6, height = 3.8, units = "in", bg = "white"
  )
}

render_raw_study_effect <- function(obj) {
  p <- ggplot(obj$scores, aes(PCoA1, PCoA2)) +
    stat_ellipse(
      aes(group = study_id, fill = study_id),
      geom = "polygon", type = "norm", level = 0.95,
      alpha = 0.10, color = NA, show.legend = FALSE
    ) +
    stat_ellipse(
      aes(group = study_id, color = study_id),
      type = "norm", level = 0.95,
      linewidth = 0.9, alpha = 0.9, show.legend = FALSE
    ) +
    geom_point(
      aes(color = study_id, shape = model_group),
      size = 2.35, alpha = 0.82, stroke = 0.65
    ) +
    scale_color_manual(values = study_colors, drop = FALSE) +
    scale_fill_manual(values = study_colors, drop = FALSE) +
    scale_shape_manual(values = group_shapes, labels = group_labels, drop = FALSE) +
    labs(
      x = sprintf("Aitchison PCoA1 (%.1f%%)", obj$variance[1]),
      y = sprintf("Aitchison PCoA2 (%.1f%%)", obj$variance[2]),
      color = "Study", shape = "Clinical group"
    ) +
    guides(
      color = guide_legend(order = 1, override.aes = list(shape = 16, size = 2.8, alpha = 1)),
      shape = guide_legend(order = 2, override.aes = list(color = "#333333", size = 2.8, alpha = 1))
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 11, color = "black"),
      legend.position = "right",
      legend.text = element_text(size = 9.5),
      legend.title = element_text(size = 10, face = "bold"),
      legend.key.height = unit(0.8, "lines"),
      legend.spacing.y = unit(0.1, "lines"),
      plot.margin = margin(4, 4, 4, 4)
    )

  ggsave(file.path(out_dir, "figure_combined_aitchison_raw_study_effect.png"),
         p, width = 6.6, height = 4.4, units = "in", dpi = 300, bg = "white")
  ggsave(file.path(out_dir, "figure_combined_aitchison_raw_study_effect.pdf"),
         p, width = 6.6, height = 4.4, units = "in", bg = "white")
}

raw <- make_aitchison_pcoa(read_clr(file.path(out_dir, "combined_primary_genus_clr_core4.tsv")))
adjusted <- make_aitchison_pcoa(read_clr(file.path(out_dir, "combined_primary_genus_clr_core4_study_adjusted_visualization_only.tsv")))

render_aitchison_pcoa(raw, "figure_combined_aitchison_pcoa_raw")
render_aitchison_pcoa(adjusted, "figure_combined_aitchison_pcoa_study_adjusted")
render_raw_study_effect(raw)

message("Rendered CLR-based Aitchison PCoA figures and the raw study-effect view")

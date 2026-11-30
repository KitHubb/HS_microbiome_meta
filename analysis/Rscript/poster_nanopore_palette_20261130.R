# Design proposal only: saved statistics and predictions, no model fitting.
Sys.setlocale("LC_ALL", "English_United States.utf8")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
root <- normalizePath("04_Analysis", winslash = "/")
out <- file.path(root, "result/04_basic_analysis/poster_nanopore_palette_20261130")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
font_family <- "Arial"
windowsFonts(Arial = windowsFont("Arial"))
source(file.path(root, "analysis/Rscript/plot_style.R"), encoding = "UTF-8")
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.0001, "<0.0001", formatC(p, digits = 4, format = "f")))
studies04 <- c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022", "Hsu_2022")
study_colors <- c(Schneider_2020 = "#007CAA", Naik_2020 = "#9FD6E5", Lam_2021 = "#00826C",
                  McCarthy_2022 = "#494999", Hsu_2022 = "#F7A400")
theme_pub <- function(base_size = 14) {
  theme_classic(base_size = 14, base_family = "Arial") +
    theme(text = element_text(colour = "#202A30"), axis.text = element_text(size = 12, colour = "#202A30"),
      axis.title = element_text(size = 14), axis.line = element_line(linewidth = 0.28, colour = "#202A30"),
      axis.ticks = element_line(linewidth = 0.28), axis.ticks.length = unit(1.5, "mm"),
      strip.background = element_blank(), strip.text = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12), legend.title = element_text(size = 13, face = "bold"),
      legend.key.size = unit(4, "mm"), legend.position = "bottom",
      plot.margin = margin(3, 4, 3, 4))
}
save_panel <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 180, device = ragg::agg_png, bg = "white")
}
# Extract only existing plot functions, never analysis or output chunks.
chunk <- function(file, name) {
  s <- readLines(file, encoding = "UTF-8")
  i <- grep(paste0("^```\\{r ", name, "[,}]"), s)[1]
  j <- which(seq_along(s) > i & s == "```")[1]
  s[seq.int(i + 1, j - 1)]
}
file04 <- file.path(root, "analysis/04_basic_analysis_by_site.Rmd")
book04 <- file.path(root, "result/04_basic_analysis/by_site_20261130/04_by_site_tables_20261130.xlsx")
alpha_poster <- readxl::read_xlsx(book04, sheet = "alpha_poster")
studies_keep <- studies04
# Nanopore-inspired design copy: cyan controls, magenta disease, pink nonlesional.
group_colors <- c(HC = "#007CAA", HSN = "#F1B3D4", HSL = "#E6007D")
s <- chunk(file04, "alpha-plots")
s <- s[seq(grep("^poster_alpha <-", s), grep("^print\\(poster_alpha", s) - 1)]
eval(parse(text = s))
poster_alpha <- poster_alpha + labs(fill = "Group") +
  theme(legend.title = element_text(size = 13, face = "bold"), legend.text = element_text(size = 12))
save_panel(poster_alpha, "B_alpha", 316, 145)

gc <- readxl::read_xlsx(book04, sheet = "genus_colors")
genus_colors <- setNames(gc$color, gc$Genus)
genus_colors[] <- c("#00826C", "#9ECCC0", "#00506B", "#007CAA", "#78BAD7", "#AFDEF6",
                    "#494999", "#A41A68", "#CA4E97", "#E895BF", "#F5D3E6", "#585756", "#D9DDE0")
sample_df <- readxl::read_xlsx(book04, sheet = "sample_metadata")
genus_df <- readr::read_tsv(file.path(dirname(book04), "all_genus_sample_abundance.tsv"), show_col_types = FALSE)
s <- chunk(file04, "composition-data")
s <- s[seq(grep("^poster_den <-", s), grep("^theme_taxa_poster", s) - 1)]
# Only the mean rows are required; the earlier site-level intermediate is not needed.
s <- s[seq_len(grep("^sample_plot_df", s) - 1)]
eval(parse(text = s))
mean_plot_df <- poster_means %>% mutate(Genus = poster_taxon(Genus)) %>%
  group_by(study_id, display_group, Genus) %>% summarise(abundance = sum(abundance), .groups = "drop") %>%
  mutate(study_id = factor(study_id, levels = studies04), display_group = factor(display_group, levels = c("HC", "HSN", "HSL", "HS")))
theme_taxa_poster <- function() theme_pub() + theme(legend.position = "right", legend.text = element_text(size = 11, face = "italic"),
  strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 12), panel.spacing.y = unit(2, "mm"))
s <- chunk(file04, "composition-poster")
eval(parse(text = s[seq_len(grep("^print\\(poster_taxa", s) - 1)]))
poster_taxa <- poster_taxa + labs(fill = "Genus") +
  facet_grid(study_id ~ ., scales = "free_y", space = "fixed", switch = "y", labeller = labeller(study_id = function(x) sub("_", "\n", x)))
save_panel(poster_taxa, "A_composition", 230, 145)

# Existing ordination coordinates, exact stored statistics, no site-based filtering.
axes <- readxl::read_xlsx(book04, sheet = "ordination_axes")
before <- list(coords = readxl::read_xlsx(book04, sheet = "pooled_before"), pct = axes$percent[axes$stage == "before"])
after <- list(coords = readxl::read_xlsx(book04, sheet = "pooled_after"), pct = axes$percent[axes$stage == "after"])
before$coords$study_id <- factor(before$coords$study_id, levels = studies04)
after$coords$study_id <- factor(after$coords$study_id, levels = studies04)
pooled_stats <- readxl::read_xlsx(book04, sheet = "beta_pooled")
pooled_stats_adjusted <- readxl::read_xlsx(book04, sheet = "beta_pooled_adjusted")
poster_group_colors <- c(HC = "#007CAA", HSN = "#F1B3D4", HSL = "#E6007D")
site_shapes <- c(Axilla = 16)
s <- chunk(file04, "beta-functions")
s <- s[seq(grep("^beta_panel <-", s), length(s))]
s <- gsub("size = 1.275", "size = 2.0", s, fixed = TRUE)
s <- gsub("linewidth = 0.375", "linewidth = 0.35", s, fixed = TRUE)
s <- gsub("linewidth = 0.4", "linewidth = 0.28", s, fixed = TRUE)
s <- gsub("size = 7,", "size = 14,", s, fixed = TRUE)
s <- gsub("size = 7.5", "size = 13", s, fixed = TRUE)
s <- gsub("size = 6.5", "size = 12", s, fixed = TRUE)
s <- gsub("size = 2.55", "size = 4.6", s, fixed = TRUE)
s <- gsub("base_size = 6.375", "base_size = 11.5", s, fixed = TRUE)
s <- gsub('unit(0.25, "cm")', 'unit(0.4, "cm")', s, fixed = TRUE)
eval(parse(text = s))
s <- chunk(file04, "beta-pooled-poster-no-site")
s <- s[seq_len(grep("^print", s) - 1)]
s <- gsub("size = 7.5", "size = 13", s, fixed = TRUE)
eval(parse(text = s))
save_panel(pooled_poster_no_site, "C_beta", 306.6667, 229.3333)

# Reuse final 05 effects and the final count/metadata export for its same heatmap.
group_colors <- c(HC = "#007CAA", HS = "#E6007D", HSL = "#E6007D", HSN = "#F1B3D4", HSU = "#A41A68")
book05 <- file.path(root, "result/05_meta_analysis/05_meta_analysis_261130.xlsx")
mixed <- readxl::read_xlsx(book05, sheet = "mixed_model")
meta_re <- readxl::read_xlsx(book05, sheet = "random_effects")
study_effects <- readxl::read_xlsx(book05, sheet = "study_effects")
studies_forest <- c("Schneider_2020", "Naik_2020", "McCarthy_2022")
z05 <- readRDS(file.path(root, "result/05_meta_analysis/genus_merged_decontam.rds"))
primary_meta <- z05$metadata
m <- log(z05$counts + 0.5)
clr <- list(Genus = sweep(m, 2, colMeans(m), "-"))
s <- chunk(file.path(root, "analysis/05_meta_analysis.Rmd"), "forest")
s <- s[seq_len(grep("^genus_display <-", s) - 1)]
s <- gsub('linewidth = 0.3)', 'linewidth = 0.28)', s, fixed = TRUE)
s <- gsub('guide_legend(nrow = 1)', 'guide_legend(nrow = 2)', s, fixed = TRUE)
s <- gsub('values = direction_colors, drop = FALSE)', 'values = direction_colors, drop = FALSE, name = "Effect")', s, fixed = TRUE)
s <- gsub('values = study_shapes)', 'values = study_shapes, name = "Study")', s, fixed = TRUE)
s <- gsub('values = annot_colors, breaks = names(annot_colors))', 'values = annot_colors, breaks = names(annot_colors), name = "Annotation")', s, fixed = TRUE)
s <- gsub('low = "#01665E", mid = "#F7F7F7", high = "#8C510A"', 'low = "#007CAA", mid = "#F7F7F7", high = "#E6007D"', s, fixed = TRUE)
eval(parse(text = s))
genus_display <- display_data("Genus")
composition_genus <- composition_data(genus_display)
p_forest <- plot_forest_composition(genus_display, composition_genus, base_size = 14, scale = 1) &
  theme(legend.text = element_text(size = 10.5), legend.title = element_text(size = 11),
    legend.key.size = unit(3, "mm"), legend.spacing.x = unit(1, "mm"),
    plot.margin = margin(2, 2, 2, 2))
save_panel(p_forest, "D_meta_analysis", 316, 196)

# Rebuild plots from saved predictions, retaining all original validation definitions.
book06 <- file.path(root, "result/06_machine_learning/06_machine_learning_v3_20261130.xlsx")
within_cv <- readxl::read_xlsx(book06, sheet = "within_cv")
within_predictions <- readxl::read_xlsx(book06, sheet = "within_predictions")
csv <- readxl::read_xlsx(book06, sheet = "cross_study")
csv_predictions <- readxl::read_xlsx(book06, sheet = "cross_predictions")
loso <- readxl::read_xlsx(book06, sheet = "loso")
loso_predictions <- readxl::read_xlsx(book06, sheet = "loso_predictions")
studies_keep <- studies_forest
studies_hsl <- c("Schneider_2020", "McCarthy_2022")
s <- chunk(file.path(root, "analysis/06_machine_learning.Rmd"), "validation-figure-helper")
# CV cyan and LOSO charcoal are identical in performance and ROC panels.
s <- gsub('#0072B2', '#007CAA', s, fixed = TRUE)
s <- gsub('#F2D21B', '#585756', s, fixed = TRUE)
s <- gsub('c("#E69F00", "#333333")', 'c("#007CAA", "#585756")', s, fixed = TRUE)
s <- gsub('c("#FFF7BC", "#D9EF8B", "#41AB5D", "#006837")', 'c("#F1F8FA", "#BDE1EA", "#4EA6BE", "#006880")', s, fixed = TRUE)
s <- gsub('linewidth = 0.45', 'linewidth = 0.28', s, fixed = TRUE)
s <- gsub('linewidth = 0.95', 'linewidth = 0.5', s, fixed = TRUE)
s <- gsub('size = 3.0', 'size = 3.7', s, fixed = TRUE)
s <- gsub('size = 8)', 'size = 11)', s, fixed = TRUE)
s <- gsub('size = 9)', 'size = 11)', s, fixed = TRUE)
s <- gsub('size = 10)', 'size = 12)', s, fixed = TRUE)
s <- gsub('linewidth = 1.25', 'linewidth = 0.6', s, fixed = TRUE)
eval(parse(text = s))
ml <- make_validation_figure("HSL_vs_HC", "CLR")
save_panel(ml$performance, "E_validation", 160, 132)
save_panel(ml$roc, "F_ROC", 160, 132)
save_panel(ml$matrix, "G_AUROC_matrix", 214, 132)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
writeLines(c("Design-only copies; original reports and plots unchanged.",
  "No model fitting. Data from final 04/05/06 workbooks and 05 merged count export.",
  sprintf("04: alpha observations %d; ordination points %d before and %d after.", nrow(alpha_poster), nrow(before$coords), nrow(after$coords)),
  sprintf("05: %d displayed genera; %d heatmap samples.", nrow(genus_display$pooled), nrow(composition_genus$meta)),
  paste(capture.output(print(ml$roc_auc)), collapse = "\n")), file.path(out, "validation.txt"))

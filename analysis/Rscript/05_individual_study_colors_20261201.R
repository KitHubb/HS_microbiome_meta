# Redraw the saved 05 Genus HSL vs HC result as editable poster artwork.
Sys.setlocale("LC_ALL", "English_United States.utf8")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
root <- normalizePath("04_Analysis", winslash = "/")
analysis_out <- file.path(root, "result/05_meta_analysis/three_study_20261201")
out <- file.path(analysis_out, "for_poster")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "analysis/Rscript/plot_style.R"), encoding = "UTF-8")
font_family <- "Arial"
windowsFonts(Arial = windowsFont("Arial"))
# Reuse the approved palette proof's exact theme and study palette.
palette_code <- parse(file.path(root, "analysis/Rscript/poster_nanopore_palette_20261130.R"), encoding = "UTF-8")
for (expr in palette_code) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c("theme_pub", "study_colors", "chunk")) eval(expr)
}
# Read the exact active beta palette, so annotations cannot drift from 04.
for (expr in parse(text = chunk(file.path(root, "analysis/04_basic_analysis_by_site.Rmd"), "setup"))) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c("group_colors", "study_colors")) eval(expr)
}
group_colors <- group_colors[c("HC", "HSL")]
book <- file.path(analysis_out, "05_meta_analysis_261201.xlsx")
mixed <- readxl::read_xlsx(book, sheet = "mixed_model")
meta_re <- readxl::read_xlsx(book, sheet = "random_effects")
study_effects <- readxl::read_xlsx(book, sheet = "study_effects")
studies_forest <- c("Schneider_2020", "Naik_2020", "McCarthy_2022")
saved <- readRDS(file.path(analysis_out, "genus_merged_decontam.rds"))
primary_meta <- saved$metadata
stopifnot(setequal(unique(primary_meta$study_id), studies_forest),
          nrow(primary_meta) == 192L, dplyr::n_distinct(primary_meta$subject_uid) == 81L)
stopifnot(all(primary_meta$group %in% c("HC", "HSL")))
log_counts <- log(saved$counts + 0.5)
clr <- list(Genus = sweep(log_counts, 2, colMeans(log_counts), "-"))
# Extract plotting functions only: do not refit models or change taxon selection.
s <- chunk(file.path(root, "analysis/05_meta_analysis.Rmd"), "forest")
s <- s[seq_len(grep("^genus_display <-", s) - 1)]
s <- gsub('linewidth = 0.3)', 'linewidth = 0.28)', s, fixed = TRUE)
s <- gsub('guide_legend(nrow = 1)', 'guide_legend(ncol = 1, order = 3)', s, fixed = TRUE)
s <- gsub('values = direction_colors, drop = FALSE)', 'values = direction_colors, drop = FALSE, name = "Effect")', s, fixed = TRUE)
s <- gsub('values = study_shapes)', 'values = study_shapes, name = "Study")', s, fixed = TRUE)
s <- gsub('values = annot_colors, breaks = names(annot_colors))', 'values = annot_colors, breaks = c("HC", "HSL"), name = "Group")', s, fixed = TRUE)
# Study colour describes the heatmap annotation; shape identifies forest estimates.
# Combine both in one key instead of duplicating a grey Study and mixed Annotation key.
s <- gsub('override.aes = list(colour = "grey30", alpha = 1, size = 2)',
          'override.aes = list(colour = unname(study_colors[studies_forest]), alpha = 1, size = 2)', s, fixed = TRUE)
s <- gsub('low = "#01665E", mid = "#F7F7F7", high = "#8C510A"', 'low = unname(group_colors["HC"]), mid = "#F7F7F7", high = unname(group_colors["HSL"])', s, fixed = TRUE)
# Even the continuous legend must be editable, rather than a raster gradient.
s <- gsub('guide_colourbar(title.position = "top", title.hjust = 0.5)',
          'guide_colourbar(title.position = "top", title.hjust = 0, direction = "horizontal", order = 4, barwidth = unit(30, "mm"), barheight = unit(3, "mm"), display = "rectangles", nbin = 64)', s, fixed = TRUE)
eval(parse(text = s))
# Preserve the original poster's 20 genera while replacing all statistics.
original_display <- readr::read_tsv(file.path(root, "result/05_meta_analysis/for_poster/05_genus_HSL_vs_HC_nanopore_editable_20261130_displayed_genera.tsv"), show_col_types = FALSE)
stopifnot(all(original_display$taxon %in% mixed$taxon[mixed$level == "Genus"]))
pick_taxa <- function(level) original_display$taxon
genus_display <- display_data("Genus")

# Refit the existing study models only to recover p values for study-wise BH.
model_warnings <- character()
study_tests <- purrr::map_dfr(studies_forest, function(st) {
  d <- primary_meta[primary_meta$study_id == st, ]
  rhs <- if (dplyr::n_distinct(d$body_site_harmonized) > 1) "model_group + body_site_harmonized" else "model_group"
  repeated <- dplyr::n_distinct(d$subject_uid) < nrow(d)
  purrr::map_dfr(mixed$taxon[mixed$level == "Genus"], function(taxon) {
    d$value <- clr$Genus[taxon, d$sample_uid]
    fit <- withCallingHandlers(
      if (repeated) lmerTest::lmer(as.formula(paste("value ~", rhs, "+ (1 | subject_uid)")), data=d)
      else lm(as.formula(paste("value ~", rhs)), data=d),
      warning=function(w) {model_warnings <<- c(model_warnings, paste(st,taxon,conditionMessage(w)));invokeRestart("muffleWarning")})
    co <- coef(summary(fit))["model_groupHSL", ]
    tibble(study_id=st,taxon=taxon,effect_clr=unname(co["Estimate"]),se=unname(co["Std. Error"]),p=unname(co["Pr(>|t|)"]),singular=if(repeated) lme4::isSingular(fit) else FALSE)
  }) %>% mutate(q=p.adjust(p,"BH"))
})
check <- inner_join(study_tests, study_effects %>% filter(level=="Genus"),by=c("study_id","taxon"),suffix=c("_new","_old"))
stopifnot(nrow(study_tests)==141L, max(abs(check$effect_clr_new-check$effect_clr_old))<1e-6, max(abs(check$se_new-check$se_old))<1e-6)
out <- file.path(analysis_out,"individual_study_colors_20261201")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
readr::write_tsv(study_tests,file.path(out,"individual_study_genus_tests.tsv"))
writeLines(model_warnings,file.path(out,"model_warnings.txt"))
genus_display$studies <- genus_display$studies %>% left_join(study_tests %>% select(study_id,taxon,p,q),by=c("study_id","taxon")) %>%
 mutate(study_id=factor(study_id,levels=studies_forest), direction=factor(case_when(q<0.05 & effect_clr>0 ~ "Higher in HSL",q<0.05 & effect_clr<0 ~ "Higher in HC",TRUE ~ "Not significant"),levels=names(direction_colors)))
readr::write_tsv(genus_display$studies,file.path(out,"displayed_individual_study_tests.tsv"))
composition_genus <- composition_data(genus_display)
stopifnot(nrow(genus_display$pooled) == 20L, nrow(composition_genus$meta) == 192L,
          all(composition_genus$meta$group %in% c("HC", "HSL")))
p <- plot_forest_composition(genus_display, composition_genus, base_size = 14, scale = 1) &
  theme(legend.position = "right", legend.direction = "vertical", legend.box = "vertical",
        legend.box.just = "left", legend.title.position = "top",
        legend.text = element_text(size = 10.5), legend.title = element_text(size = 11, hjust = 0),
        legend.key.size = unit(3, "mm"), legend.spacing.x = unit(1, "mm"),
        legend.spacing.y = unit(3, "mm"), legend.box.spacing = unit(4, "mm"),
        plot.margin = margin(2, 2, 2, 2))
stem <- file.path(out, "color_mapping_reference")
width <- 366 / 25.4; height <- 196 / 25.4
ggsave(paste0(stem, ".png"), p, width = width, height = height, dpi = 300, device = ragg::agg_png, bg = "white")
ggsave(paste0(stem, ".pdf"), p, width = width, height = height, device = cairo_pdf, bg = "white")
deck <- officer::read_pptx()
size <- xml2::xml_find_first(deck$presentation$get(), "p:sldSz")
xml2::xml_set_attrs(size, c(cx = sprintf("%.0f", width * 914400), cy = sprintf("%.0f", height * 914400)))
deck <- officer::add_slide(deck, layout = "Blank", master = "Office Theme")
deck <- officer::ph_with(deck, rvg::dml(ggobj = p, editable = TRUE, fonts = list(sans = "Arial")),
                         location = officer::ph_location_fullsize())
print(deck, target = paste0(stem, ".pptx"))
readr::write_tsv(genus_display$pooled, paste0(stem, "_displayed_genera.tsv"))
message("Saved editable Genus forest + heatmap: ", stem)

readr::write_tsv(genus_display$pooled %>% select(taxon, new_effect = effect_one, new_q = q_one, new_stars = stars) %>% left_join(original_display %>% select(taxon, old_effect = effect_one, old_q = q_one, old_stars = stars), by = "taxon"), paste0(stem, "_star_changes.tsv"))

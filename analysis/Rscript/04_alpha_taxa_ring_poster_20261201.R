# Extend the saved five-study poster plots with Ring biopsy data only.
# User approved Ring decontam 0.5 and rarefaction depth 6,000 on 2026-12-01.
Sys.setlocale("LC_ALL", "English_United States.utf8")
suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork)
})
root <- rprojroot::find_root(rprojroot::has_file("04_Analysis.Rproj"))
old <- file.path(root, "result/04_basic_analysis/by_site_20261130")
out <- file.path(root, "result/04_basic_analysis/with_ring_poster_20261201")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ring_depth <- 6000L
set.seed(42)
font_family <- "Pretendard"
grDevices::windowsFonts(Pretendard = grDevices::windowsFont("Pretendard"))
studies_keep <- c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022", "Hsu_2022", "Ring_2017")
group_colors <- c(HC = "#007CAA", HSN = "#F1B3D4", HSL = "#E6007D")
book <- file.path(old, "04_by_site_tables_20261130.xlsx")
colors <- readxl::read_xlsx(book, sheet = "genus_colors")
genus_colors <- setNames(colors$color, colors$Genus)
alpha_old <- readxl::read_xlsx(book, sheet = "alpha_poster") %>%
  select(study_id, display_group, subject_uid, index, value)
meta_old <- readxl::read_xlsx(book, sheet = "sample_metadata") %>%
  select(sample_id, study_id, subject_uid, display_group, reads)
genus_old <- readr::read_tsv(file.path(old, "all_genus_sample_abundance.tsv"), show_col_types = FALSE) %>%
  select(sample_id, Genus, abundance, study_id, subject_uid, display_group)
input <- file.path(root, "result/07_RingData/phyloseq/phy_Ring_2017_decontam_ASV.rds")
manifest <- readr::read_tsv(file.path(root, "result/07_RingData/tables/final_phyloseq_manifest.tsv"), show_col_types = FALSE)
mr <- manifest %>% filter(study_id == "Ring_2017", rank == "ASV")
stopifnot(nrow(mr) == 1, mr$selected_threshold == 0.5, unname(tools::md5sum(input)) == mr$md5)
ring <- readRDS(input)
rm <- data.frame(sample_data(ring), check.names = FALSE)
ring <- prune_samples(rm$control_type == "true" & rm$group %in% names(group_colors), ring)
ring <- prune_taxa(taxa_sums(ring) > 0, ring)
ring_meta <- data.frame(sample_data(ring), check.names = FALSE) %>% rownames_to_column("sample_id") %>%
  transmute(sample_id, study_id = "Ring_2017", subject_uid, display_group = as.character(group),
            reads = as.numeric(sample_sums(ring)[sample_id]))
stopifnot(nsamples(ring) == 83, n_distinct(ring_meta$subject_uid) == 54,
          all(ring_meta$reads >= ring_depth), !anyNA(ring_meta$subject_uid),
          identical(as.integer(table(factor(ring_meta$display_group, levels = names(group_colors)))), c(24L, 29L, 30L)))
rarefied <- rarefy_even_depth(ring, sample.size = ring_depth, rngseed = 42, replace = FALSE, verbose = FALSE)
ring_alpha <- estimate_richness(rarefied, measures = c("Observed", "Shannon")) %>%
  rownames_to_column("sample_id") %>% pivot_longer(c(Observed, Shannon), names_to = "index", values_to = "value") %>%
  inner_join(ring_meta, by = "sample_id")
alpha_new <- ring_alpha %>% group_by(study_id, display_group, subject_uid, index) %>%
  summarise(value = mean(value), .groups = "drop")
alpha_poster <- bind_rows(alpha_old, alpha_new)
stopifnot(identical(alpha_poster %>% filter(study_id != "Ring_2017"), alpha_old))

# Same genus collapse and equal-subject means as 04 composition-data.
x <- as(otu_table(ring), "matrix")
if (taxa_are_rows(ring)) x <- t(x)
tax <- data.frame(tax_table(ring), check.names = FALSE)
colnames(x) <- tax[colnames(x), "Genus"]
stopifnot(!anyNA(colnames(x)), all(nzchar(colnames(x))))
x <- t(rowsum(t(x), colnames(x)))
x <- x / rowSums(x)
ring_genus <- as_tibble(x, rownames = "sample_id") %>%
  pivot_longer(-sample_id, names_to = "Genus", values_to = "abundance") %>% filter(abundance > 0) %>%
  left_join(ring_meta %>% select(-reads), by = "sample_id")
genus_df <- bind_rows(genus_old, ring_genus)
sample_df <- bind_rows(meta_old, ring_meta)
chunk <- function(name) {
  s <- readLines(file.path(root, "analysis/04_basic_analysis_by_site.Rmd"), encoding = "UTF-8")
  i <- grep(paste0("^```\\{r ", name, "[,}]"), s)[1]
  j <- which(seq_along(s) > i & s == "```")[1]
  s[seq.int(i + 1, j - 1)]
}
s <- chunk("composition-data")
s <- s[seq(grep("^poster_den <-", s), grep("^sample_plot_df", s) - 1)]
eval(parse(text = s))
mean_plot_df <- poster_means %>% mutate(Genus = poster_taxon(Genus)) %>%
  group_by(study_id, display_group, Genus) %>% summarise(abundance = sum(abundance), .groups = "drop")
stopifnot(all(abs((mean_plot_df %>% group_by(study_id, display_group) %>% summarise(s = sum(abundance), .groups = "drop"))$s - 1) < 1e-8))

# v4: Pretendard, alternating pale grey study bands, two horizontal alpha panels,
# horizontal taxonomic bars and a separate italic genus key. HC/HSN/HSL use
# matching vertical positions in both plots; Ring is a labelled biopsy row.
rows <- sample_df %>% distinct(study_id, display_group) %>%
  mutate(study_id = factor(study_id, levels = rev(studies_keep)),
         display_group = factor(display_group, levels = names(group_colors))) %>%
  arrange(study_id, display_group) %>% group_by(study_id) %>%
  mutate(y = as.numeric(study_id) + ((n() + 1) / 2 - row_number()) * 0.23) %>% ungroup()
alpha_poster <- alpha_poster %>%
  mutate(study_id = factor(study_id, levels = rev(studies_keep)), display_group = factor(display_group, levels = names(group_colors))) %>%
  left_join(rows, by = c("study_id", "display_group")) %>%
  group_by(study_id, display_group, index) %>% mutate(n_subjects = n()) %>% ungroup()
mean_plot_df <- mean_plot_df %>%
  mutate(study_id = factor(study_id, levels = rev(studies_keep)), display_group = factor(display_group, levels = names(group_colors))) %>%
  left_join(rows, by = c("study_id", "display_group"))
bands <- tibble(y = c(2, 4, 6), ymin = y - 0.43, ymax = y + 0.43)
study_labels <- c("Ring 2017\n(biopsy)", "Hsu 2022", "McCarthy 2022", "Lam 2021", "Naik 2020", "Schneider 2020")
theme_pub <- function(base_size = 18) {
  theme_classic(base_size = base_size, base_family = font_family) +
    theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 17),
      axis.line = element_line(linewidth = 0.55), axis.ticks = element_line(linewidth = 0.4),
      axis.ticks.length = unit(1.4, "mm"), strip.background = element_blank(),
      strip.text = element_text(size = 20, face = "bold", margin = margin(2, 0, 7, 0)),
      panel.spacing.x = unit(2.5, "mm"), plot.margin = margin(3, 4, 3, 3),
      legend.position = "none", axis.title = element_blank())
}
s <- chunk("alpha-plots")
eval(parse(text = s[seq(grep("^poster_alpha <-", s), grep("^print\\(poster_alpha", s) - 1)]))
poster_alpha$layers <- c(list(geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
  inherit.aes = FALSE, fill = "#F2F2F2", colour = NA)), poster_alpha$layers)
poster_alpha <- poster_alpha +
  facet_wrap(~ index, scales = "free_x", nrow = 1,
    labeller = as_labeller(c(Observed = "Observed\nASV", Shannon = "Shannon\ndiversity"))) +
  scale_y_continuous(limits = c(0.5, 6.5), breaks = 1:6, labels = study_labels, expand = expansion(mult = 0)) +
  geom_hline(yintercept = 1.5, linetype = "dotted", colour = "grey55", linewidth = 0.3) +
  theme_pub() + theme(legend.position = "none", axis.text.y = element_text(size = 17))
poster_taxa <- ggplot(mean_plot_df, aes(abundance, y, fill = Genus)) +
  geom_rect(data = bands, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#F2F2F2") +
  geom_col(orientation = "y", width = 0.20, colour = "white", linewidth = 0.12) +
  facet_wrap(~ "Mean relative\nabundance") +
  scale_fill_manual(values = genus_colors, drop = FALSE) +
  scale_x_continuous(labels = scales::label_percent(), breaks = seq(0, 1, 0.25), expand = expansion(mult = 0)) +
  scale_y_continuous(limits = c(0.5, 6.5), breaks = rows$y, labels = as.character(rows$display_group), expand = expansion(mult = 0)) +
  geom_hline(yintercept = 1.5, linetype = "dotted", colour = "grey55", linewidth = 0.3) +
  theme_pub() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 16))
legend_df <- tibble(Genus = names(genus_colors), y = rev(seq_along(genus_colors)))
legend_plot <- ggplot(legend_df, aes(0, y)) +
  geom_tile(aes(fill = Genus), width = 0.095, height = 0.95, show.legend = FALSE) +
  geom_text(aes(label = Genus, fontface = ifelse(Genus == "Other", "plain", "italic")),
    x = 0.075, hjust = 0, size = 17 / ggplot2::.pt, family = font_family) +
  scale_fill_manual(values = genus_colors) +
  coord_cartesian(xlim = c(-0.05, 1.25), ylim = c(-0.5, 15), clip = "off") +
  theme_void(base_family = font_family) + theme(plot.margin = margin(3, 2, 3, 3))
composite <- (poster_alpha | poster_taxa | legend_plot) + plot_layout(widths = c(1.05, 1.4, 1.05))

new_deck <- function(w, h) {
  deck <- officer::read_pptx()
  xml2::xml_set_attrs(xml2::xml_find_first(deck$presentation$get(), "p:sldSz"),
    c(cx = as.character(round(w * 36000)), cy = as.character(round(h * 36000))))
  deck
}
save_plot <- function(p, stem, w, h) {
  ggsave(file.path(out, paste0(stem, ".png")), p, width = w, height = h, units = "mm", dpi = 240, bg = "white", device = ragg::agg_png)
  ggsave(file.path(out, paste0(stem, ".pdf")), p, width = w, height = h, units = "mm", bg = "white", device = cairo_pdf)
  deck <- new_deck(w, h)
  deck <- officer::add_slide(deck, layout = "Blank", master = "Office Theme")
  deck <- officer::ph_with(deck, rvg::dml(ggobj = p, editable = TRUE, fonts = list(sans = font_family)), location = officer::ph_location_fullsize())
  print(deck, target = file.path(out, paste0(stem, ".pptx")))
}
save_plot(composite, "04_alpha_taxa_with_Ring_editable_20261201", 420, 180)
save_plot(poster_alpha, "04_alpha_with_Ring_editable_20261201", 160, 180)
save_plot((poster_taxa | legend_plot) + plot_layout(widths = c(1.4, 1.05)), "04_taxa_with_Ring_editable_20261201", 260, 180)
depths <- c(Schneider_2020 = 30000, Naik_2020 = 5000, Lam_2021 = 4000, McCarthy_2022 = 8000, Hsu_2022 = 30000, Ring_2017 = ring_depth)
audit <- sample_df %>% group_by(study_id, display_group) %>%
  summarise(samples = n(), subjects = n_distinct(subject_uid), min_reads = min(reads), .groups = "drop") %>%
  mutate(alpha_depth = depths[as.character(study_id)],
    preprocessing = if_else(study_id == "Ring_2017", "decontam prevalence 0.5", "original 04 pre-decontam"))
stopifnot(all(audit$min_reads >= audit$alpha_depth))
writexl::write_xlsx(list(alpha_subject = alpha_poster, ring_alpha_sample = ring_alpha, genus_means_all = poster_means,
  genus_display = mean_plot_df, inclusion_depth = audit, group_colors = tibble(group = names(group_colors), color = group_colors),
  genus_colors = colors), file.path(out, "04_alpha_taxa_with_Ring_values_20261201.xlsx"))
readr::write_tsv(audit, file.path(out, "inclusion_depth.tsv"))
readr::write_tsv(alpha_poster, file.path(out, "alpha_subject.tsv"))
readr::write_tsv(poster_means, file.path(out, "genus_means_all.tsv"))
writeLines(c("Ring added to alpha and taxonomic composition only; beta and 05/06/08 models unchanged.",
  "Ring: 83 biopsy samples from 54 participants (HC 24, HSN 29, HSL 30 samples); negative controls excluded.",
  "Ring uses decontam prevalence threshold 0.5, alpha depth 6,000, seed 42, without replacement.",
  "Existing five-study values are reused from 04 before decontamination; Ring has a different preprocessing status.",
  "Alpha depths differ by study; absolute alpha values are not a controlled between-study comparison.",
  "Genus bars average within subject/group, then equally across subjects. All genera remain in the denominator; unchanged 12 named bins plus Other.",
  "Naik lesion labels remain inferred; Hsu labels remain HSL without assigning treatment timepoints.",
  "v4 poster typography/colors/bands retained; HC/HSN/HSL positions aligned between alpha and taxa.",
  "Suggested caption: Alpha diversity and mean genus composition across five swab cohorts and the Ring biopsy cohort. Ring data were decontaminated (threshold 0.5); the five swab cohorts retain the original descriptive inputs. Rarefaction depths were study-specific (Ring: 6,000 reads)."),
  file.path(out, "README.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("Completed Ring addition; existing alpha rows unchanged; all composition sums equal one.\n")
print(audit)

# Plot-only addition: pool the five swab cohorts, excluding Ring biopsy.
Sys.setlocale("LC_ALL", "English_United States.utf8")
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(tibble); library(ggplot2); library(patchwork)})
root <- rprojroot::find_root(rprojroot::has_file("04_Analysis.Rproj"))
prior <- file.path(root, "result/04_basic_analysis/with_ring_poster_20261201")
out <- file.path(root, "result/04_basic_analysis/pooled_swab_poster_20261201")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
font_family <- "Pretendard"
grDevices::windowsFonts(Pretendard = grDevices::windowsFont("Pretendard"))
studies_keep <- c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022", "Hsu_2022", "Ring_2017")
group_colors <- c(HC = "#007CAA", HSN = "#F1B3D4", HSL = "#E6007D")
colors <- readxl::read_xlsx(file.path(prior, "04_alpha_taxa_with_Ring_values_20261201.xlsx"), sheet = "genus_colors")
genus_colors <- setNames(colors$color, colors$Genus)
alpha_poster <- readr::read_tsv(file.path(prior, "alpha_subject.tsv"), show_col_types = FALSE) %>%
  select(study_id, display_group, subject_uid, index, value)
sample_df <- alpha_poster %>% distinct(study_id, display_group)
means <- readr::read_tsv(file.path(prior, "genus_means_all.tsv"), show_col_types = FALSE)
audit <- readr::read_tsv(file.path(prior, "inclusion_depth.tsv"), show_col_types = FALSE)
swab_n <- audit %>% filter(study_id != "Ring_2017") %>% group_by(display_group) %>%
  summarise(n_subjects = sum(subjects), samples = sum(samples), studies = n(), .groups = "drop")
stopifnot(sum(swab_n$samples) == 319, all(swab_n$n_subjects[match(c("HC", "HSN", "HSL"), swab_n$display_group)] == c(51, 27, 76)))
# Within-study means already give each subject equal weight. Multiply by the
# number of subjects in that study/group, then divide by all swab subjects in
# the group. Absent taxa contribute zero through the full group denominator.
pooled <- means %>% filter(study_id != "Ring_2017") %>%
  left_join(audit %>% select(study_id, display_group, subjects), by = c("study_id", "display_group")) %>%
  group_by(display_group, Genus) %>% summarise(total = sum(abundance * subjects), .groups = "drop") %>%
  left_join(swab_n, by = "display_group") %>% mutate(abundance = total / n_subjects) %>% select(-total)
stopifnot(all(abs((pooled %>% group_by(display_group) %>% summarise(total = sum(abundance), .groups = "drop"))$total - 1) < 1e-8))
poster_taxon <- function(x) factor(ifelse(x %in% names(genus_colors), x, "Other"), levels = rev(names(genus_colors)))
mean_plot_df <- means %>% mutate(Genus = poster_taxon(Genus)) %>%
  group_by(study_id, display_group, Genus) %>% summarise(abundance = sum(abundance), .groups = "drop")
chunk <- function(name) {
  s <- readLines(file.path(root, "analysis/04_basic_analysis_by_site.Rmd"), encoding = "UTF-8")
  i <- grep(paste0("^```\\{r ", name, "[,}]"), s)[1]
  j <- which(seq_along(s) > i & s == "```")[1]
  s[seq.int(i + 1, j - 1)]
}
# Reuse only plot definitions and native PPT export helpers; no rarefaction,
# decontamination, alpha estimation or model fitting is executed.
s <- readLines(file.path(root, "analysis/Rscript/04_alpha_taxa_ring_poster_20261201.R"), encoding = "UTF-8")
i <- grep("^rows <-", s)[1]
j <- grep('^save_plot\\(composite', s)[1]
eval(parse(text = s[seq(i, j - 1)]))
pooled_display <- pooled %>% mutate(Genus = poster_taxon(Genus)) %>%
  group_by(display_group, Genus) %>% summarise(abundance = sum(abundance), .groups = "drop") %>%
  mutate(display_group = factor(display_group, levels = c("HSL", "HSN", "HC")))
pooled_plot <- ggplot(pooled_display, aes(abundance, display_group, fill = Genus)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.12) +
  facet_wrap(~ "Pooled swab") +
  scale_fill_manual(values = genus_colors, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = scales::label_percent(), expand = expansion(mult = 0)) +
  theme_pub() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 16), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.line.x = element_blank(), strip.text = element_text(size = 20, face = "bold"))
combined <- wrap_plots(A = plot_spacer(), B = pooled_plot, C = legend_plot, D = poster_alpha, E = poster_taxa,
  design = "ABC\nDEC", widths = c(1.05, 1.4, 1.05), heights = c(0.24, 1))
taxa <- wrap_plots(A = pooled_plot, B = legend_plot, C = poster_taxa,
  design = "AB\nCB", widths = c(1.4, 1.05), heights = c(0.24, 1))
save_plot(combined, "04_alpha_taxa_Ring_pooled_swab_editable_20261201", 420, 220)
save_plot(taxa, "04_taxa_Ring_pooled_swab_editable_20261201", 260, 220)
save_plot(pooled_plot, "04_pooled_swab_taxa_editable_20261201", 145, 48)
readr::write_tsv(pooled, file.path(out, "pooled_swab_all_genera.tsv"))
readr::write_tsv(pooled_display, file.path(out, "pooled_swab_displayed_genera.tsv"))
readr::write_tsv(swab_n, file.path(out, "pooled_swab_group_counts.tsv"))
writexl::write_xlsx(list(pooled_all_genera = pooled, pooled_display = pooled_display, counts = swab_n,
  study_group_counts = audit %>% filter(study_id != "Ring_2017")), file.path(out, "04_pooled_swab_values_20261201.xlsx"))
writeLines(c("Pooled swab: Schneider, Naik, Lam, McCarthy and Hsu; Ring excluded.",
  "319 samples from 127 unique participants. Group-specific subjects: HC 51, HSN 27, HSL 76; some HS participants occur in both lesion groups.",
  "Composition is averaged within subject/group first, then equally across subjects; cohorts are weighted by their group-specific subject numbers.",
  "This is descriptive pooling, not a study-adjusted estimate. Original pre-decontam swab inputs, inferred Naik labels and all prior plot values are retained.",
  "Ring remains a separate biopsy row using decontam 0.5; no analysis was rerun. No pooled alpha diversity was calculated.",
  "Original poster and previous plot files were not modified."), file.path(out, "README.txt"))
print(swab_n)

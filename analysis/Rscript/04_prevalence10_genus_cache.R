# 5개 연구의 swab true 시료를 genus로 묶고, 재사용할 long table을 저장한다.
# 실행: "C:/Program Files/R/R-4.5.2/bin/Rscript.exe" --vanilla analysis/Rscript/04_prevalence10_genus_cache.R

library(dplyr)

project_root <- rprojroot::find_root(rprojroot::has_file("04_Analysis.Rproj"))
cache_dir <- file.path(project_root, "result", "04_basic_analysis", "cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

studies_keep <- c("Schneider_2020", "Naik_2020", "Lam_2021",
                  "McCarthy_2022", "Hsu_2022")
input_paths <- file.path(project_root, "result", "02_preprocessing", "phyloseq",
                         paste0("phy_", studies_keep, "_filtered.rds"))
genus_paths <- file.path(cache_dir, paste0("phy_", studies_keep, "_genus.rds"))
long_path <- file.path(cache_dir, "genus_long_5studies_raw_swab_min1000.rds")
stopifnot(all(file.exists(input_paths)))

for (i in seq_along(studies_keep)) {
  if (file.exists(genus_paths[i]) &&
      file.info(genus_paths[i])$mtime >= file.info(input_paths[i])$mtime) {
    message("Using genus cache: ", studies_keep[i])
    next
  }
  message("Collapsing to genus with speedyseq: ", studies_keep[i])
  phy <- readRDS(input_paths[i])
  meta <- data.frame(phyloseq::sample_data(phy), check.names = FALSE)
  keep <- meta$control_type == "true" &
    stringr::str_detect(stringr::str_to_lower(meta$sampling_method), "swab") &
    phyloseq::sample_sums(phy) >= 1000
  phy <- phyloseq::prune_samples(keep, phy)
  phy <- phyloseq::prune_taxa(phyloseq::taxa_sums(phy) > 0, phy)
  phy_genus <- speedyseq::tax_glom(phy, taxrank = "Genus", NArm = FALSE)
  stopifnot(phyloseq::nsamples(phy_genus) == phyloseq::nsamples(phy),
            all(phyloseq::sample_sums(phy_genus) == phyloseq::sample_sums(phy)))
  saveRDS(phy_genus, genus_paths[i], compress = "xz")
  rm(phy, phy_genus, meta)
  gc(verbose = FALSE)
}

if (file.exists(long_path) &&
    file.info(long_path)$mtime >= max(file.info(genus_paths)$mtime)) {
  message("Using long-table cache: ", long_path)
} else {
  message("Building long-table cache from saved genus RDS files")
  long_parts <- lapply(seq_along(studies_keep), function(i) {
    phy <- readRDS(genus_paths[i])
    meta <- data.frame(phyloseq::sample_data(phy), check.names = FALSE) %>%
      tibble::rownames_to_column("sample_id") %>%
      dplyr::transmute(study_id = studies_keep[i], sample_id, subject_uid, group,
                       reads = as.numeric(phyloseq::sample_sums(phy)[sample_id]))
    counts <- as(phyloseq::otu_table(phy), "matrix")
    if (!phyloseq::taxa_are_rows(phy)) counts <- t(counts)
    genus <- as.character(phyloseq::tax_table(phy)[rownames(counts), "Genus"])
    stopifnot(!anyNA(genus), !anyDuplicated(colnames(counts)))
    counts <- rowsum(counts, group = genus, reorder = FALSE)
    nz <- which(counts > 0, arr.ind = TRUE)
    tibble::tibble(sample_id = colnames(counts)[nz[, 2]],
                   Genus = rownames(counts)[nz[, 1]],
                   count = as.numeric(counts[nz])) %>%
      dplyr::left_join(meta, by = "sample_id") %>%
      dplyr::mutate(abundance = count / reads) %>%
      dplyr::select(study_id, sample_id, subject_uid, group, reads,
                    Genus, count, abundance)
  })
  genus_long <- dplyr::bind_rows(long_parts)
  sample_totals <- genus_long %>%
    dplyr::group_by(study_id, sample_id) %>%
    dplyr::summarise(count = sum(count), reads = dplyr::first(reads), .groups = "drop")
  stopifnot(nrow(sample_totals) == 319L,
            all(sample_totals$count == sample_totals$reads))
  saveRDS(genus_long, long_path, compress = "xz")
  message("Saved ", nrow(genus_long), " nonzero genus-sample rows: ", long_path)
}

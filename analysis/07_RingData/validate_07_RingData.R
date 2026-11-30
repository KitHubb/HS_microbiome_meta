# Reproducibility / conservation checks on generated artifacts; no re-fitting.
validate07 <- function(project_root) {
  out <- file.path(project_root, "result", "07_RingData")
  checks <- list()
  record <- function(name, ok, detail) {
    stopifnot(isTRUE(ok))
    checks[[length(checks) + 1]] <<- data.frame(check = name, passed = ok, detail = detail)
  }
  for (study in c("Ring_2017", "Hsu_2022")) {
    old <- readRDS(file.path(project_root, "result", "02_preprocessing", "phyloseq", paste0("phy_", study, "_filtered.rds")))
    ps <- readRDS(file.path(out, "phyloseq", paste0("phy_", study, "_preprocessed_ASV.rds")))
    record(paste(study, "matches_02_counts"), identical(as(otu_table(old), "matrix"), as(otu_table(ps), "matrix")), "Fresh QZA import matches existing 02 counts")
    record(paste(study, "matches_02_taxonomy"), identical(as(tax_table(old), "matrix"), as(tax_table(ps), "matrix")), "Existing taxonomy rules reproduced")
  }
  ring <- readRDS(file.path(out, "phyloseq", "phy_Ring_2017_preprocessed_ASV.rds"))
  hsu <- readRDS(file.path(out, "phyloseq", "phy_Hsu_2022_preprocessed_ASV.rds"))
  record("Ring_83_true_9_NC", sum(sample_data(ring)$control_type == "true") == 83 && sum(sample_data(ring)$control_type == "NC") == 9, "All samples retained")
  record("Hsu_33_HSL_10_HC_no_NC", sum(sample_data(hsu)$group == "HSL") == 33 && sum(sample_data(hsu)$group == "HC") == 10 && all(sample_data(hsu)$control_type == "true"), "Healthy NC aliases are not negative controls")
  record("Hsu_alias_provenance", all(sample_data(hsu)$timepoint_source == "alias_derived_unverified") &&
    sum(sample_data(hsu)$alias_subset == "unprefixed_HS") == 17, "No confirmed baseline claim")
  summary <- readr::read_tsv(file.path(out, "tables", "threshold_summary.tsv"), show_col_types = FALSE)
  for (th in summary$threshold) {
    stem <- paste0("phy_Ring_2017_candidate_t", format(th, trim = TRUE), "_")
    p <- readRDS(file.path(out, "phyloseq", paste0(stem, "ASV.rds")))
    record(paste("candidate", th, "sample_preservation"), identical(sample_names(ring), sample_names(p)), "NC and biological samples preserved")
    expected <- summary$retained_features[abs(summary$threshold - th) < 1e-8]
    record(paste("candidate", th, "ASV_count"), ntaxa(p) == expected, as.character(expected))
    for (rank in c("Genus", "Species")) {
      z <- readRDS(file.path(out, "phyloseq", paste0(stem, rank, ".rds")))
      record(paste("candidate", th, rank, "count_conservation"), isTRUE(all.equal(sample_sums(p), sample_sums(z))), "Same library totals after aggregation")
    }
  }
  old <- readRDS(file.path(project_root, "result", "03_decontamination", "phyloseq", "phy_Ring_2017_decontam.rds"))
  candidate <- readRDS(file.path(out, "phyloseq", "phy_Ring_2017_candidate_t0.5_ASV.rds"))
  record("Ring_0.5_matches_prior03", identical(as(otu_table(old), "matrix"), as(otu_table(candidate), "matrix")), "User-selected 0.5 reproduces prior03")
  inv <- readr::read_tsv(file.path(out, "tables", "study_inventory.tsv"), show_col_types = FALSE)
  record("threshold_user_selected", inv$selected_threshold[inv$study_id == "Ring_2017"] == 0.5 &&
    is.na(inv$selected_threshold[inv$study_id == "Hsu_2022"]), "Ring 0.5 confirmed; Hsu not applicable")
  finals <- readr::read_tsv(file.path(out, "tables", "final_phyloseq_manifest.tsv"), show_col_types = FALSE)
  record("six_final_objects", nrow(finals) == 6, "ASV / Genus / Species for each study")
  for (i in seq_len(nrow(finals))) {
    paths <- file.path(out, "phyloseq", c(finals$source_file[i], finals$final_file[i]))
    record(paste("final_export", finals$study_id[i], finals$rank[i]),
      all(unname(tools::md5sum(paths)) == finals$md5[i]), "Final object byte-identical to selected source")
  }
  genus <- readr::read_tsv(file.path(out, "tables", "all_genus_counts_and_relative_abundance.tsv"), show_col_types = FALSE)
  totals <- genus %>% group_by(study_id, scenario, sample_id) %>% summarise(count = sum(count), reads = first(reads), rel = sum(relative_abundance), .groups = "drop")
  record("all_genus_export_conservation", all(totals$count == totals$reads) && all(abs(totals$rel[totals$reads > 0] - 1) < 1e-8), "Counts sum to retained library size; compositions sum to 1")
  result <- bind_rows(checks)
  readr::write_tsv(result, file.path(out, "tables", "validation_checks.tsv"))
  message(nrow(result), " artifact validation checks passed")
  invisible(result)
}

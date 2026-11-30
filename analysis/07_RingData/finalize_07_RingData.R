# User-selected export is separate from computational caches.
finalize07 <- function(res, selected_threshold = 0.5) {
  stopifnot(length(selected_threshold) == 1L, is.finite(selected_threshold),
    any(abs(res$summary$threshold - selected_threshold) < 1e-8))
  rows <- list()
  for (study in c("Ring_2017", "Hsu_2022")) {
    is_ring <- study == "Ring_2017"
    threshold <- if (is_ring) selected_threshold else NA_real_
    status <- if (is_ring) "user_selected_decontam" else "not_assessable_no_negative_controls_or_DNA_concentration"
    for (rank in c("ASV", "Genus", "Species")) {
      source_name <- if (is_ring) paste0("phy_", study, "_candidate_t", format(threshold, trim = TRUE), "_", rank, ".rds") else
        paste0("phy_", study, "_preprocessed_", rank, ".rds")
      final_name <- paste0("phy_", study, if (is_ring) "_decontam_" else "_no_decontam_", rank, ".rds")
      source <- file.path(res$out, "phyloseq", source_name)
      dest <- file.path(res$out, "phyloseq", final_name)
      stopifnot(file.exists(source), file.copy(source, dest, overwrite = TRUE),
        unname(tools::md5sum(source)) == unname(tools::md5sum(dest)))
      p <- readRDS(dest)
      rows[[length(rows) + 1L]] <- tibble::tibble(study_id = study, rank = rank,
        method = if (is_ring) "prevalence" else "not_applied", selected_threshold = threshold,
        status = status, source_file = source_name, final_file = final_name,
        md5 = unname(tools::md5sum(dest)), samples = phyloseq::nsamples(p),
        features = phyloseq::ntaxa(p), reads = sum(phyloseq::sample_sums(p)),
        decision = if (is_ring) "user_confirmed_2026-11-30_threshold_0.5" else "Hsu_has_no_NC_or_DNA_concentration")
    }
    ix <- res$inventory$study_id == study
    res$inventory$selected_threshold[ix] <- threshold
    res$inventory$decontam_status[ix] <- status
    res$states[[study]]$sweep$selected_threshold <- threshold
    res$states[[study]]$sweep$status <- status
  }
  res$final_manifest <- dplyr::bind_rows(rows)
  readr::write_tsv(res$final_manifest, file.path(res$out, "tables", "final_phyloseq_manifest.tsv"), na = "NA")
  readr::write_tsv(res$inventory, file.path(res$out, "tables", "study_inventory.tsv"), na = "NA")
  res
}

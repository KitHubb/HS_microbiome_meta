# Hsu / Ring external-validation preparation. No model fitting or final cutoff.
suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(tidyr); library(tibble)
  library(purrr); library(stringr); library(readr); library(ggplot2)
})

read_chunk07 <- function(path, name) {
  x <- readLines(path, encoding = "UTF-8")
  i <- grep(paste0("^```\\{r ", name, "[,}]"), x)
  stopifnot(length(i) == 1)
  j <- which(seq_along(x) > i & x == "```")[1]
  paste(x[seq.int(i + 1, j - 1)], collapse = "\n")
}

run07 <- function(project_root, thresholds = seq(0.1, 0.9, 0.1)) {
  stopifnot(length(thresholds) > 0, all(is.finite(thresholds)),
            all(thresholds > 0 & thresholds < 1), !anyDuplicated(thresholds))
  out <- file.path(project_root, "result", "07_RingData")
  for (d in c("cache", "phyloseq", "tables", "figures"))
    dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
  source01 <- file.path(project_root, "analysis", "01_import.Rmd")
  source02 <- file.path(project_root, "analysis", "02_preprocessing.Rmd")
  engine <- file.path(project_root, "analysis", "07_RingData", "07_RingData.R")
  adjudication <- file.path(project_root, "data", "metadata", "hsu_hsl_adjudication_20261130.tsv")
  alias_path <- file.path(project_root, "data", "metadata", "PRJNA724864_Hsu_2022_SraRunInfo.csv")
  specs <- tribble(~study_id, ~folder, ~metadata_file,
    "Ring_2017", "Ring2017", "PRJEB15266_skin_blank_qiime_metadata.tsv",
    "Hsu_2022", "Hsu2022", "PRJNA724864_qiime_metadata.tsv") %>%
    mutate(target_region = "V3-V4",
      table_qza = file.path(project_root, "..", "03_Results", "preprocess", folder, "qza_qzv", "feature-table.qza"),
      taxonomy_qza = file.path(dirname(table_qza), "taxonomy-GG2.qza"),
      metadata_path = file.path(dirname(dirname(table_qza)), "metadata", metadata_file))
  packages <- c("phyloseq", "rhdf5", "decontam", "decontamSensitivity", "speedyseq", "dplyr", "tidyr")
  versions <- setNames(vapply(packages, function(p) as.character(packageVersion(p)), ""), packages)
  log <- list(); manifest <- list(); states <- list()
  atomic_rds <- function(x, path) {
    tmp <- paste0(path, ".tmp"); saveRDS(x, tmp)
    stopifnot(file.copy(tmp, path, overwrite = TRUE)); unlink(tmp)
  }
  cached <- function(study, stage, signature, compute) {
    key <- digest::digest(signature, algo = "sha256")
    path <- file.path(out, "cache", paste0(study, "_", stage, "_", key, ".rds"))
    hit <- file.exists(path)
    message(study, " / ", stage, if (hit) " : cache HIT" else " : computing")
    value <- if (hit) readRDS(path) else compute()
    if (!hit) atomic_rds(value, path)
    log[[length(log) + 1]] <<- tibble(study_id = study, stage, key, cache_hit = hit, path)
    list(value = value, key = key)
  }
  aggregate07 <- function(ps) {
    ans <- list(ASV = ps,
      Genus = speedyseq::tax_glom(ps, "Genus", NArm = FALSE),
      Species = speedyseq::tax_glom(ps, "Species", NArm = FALSE))
    for (p in ans) stopifnot(identical(sample_names(ps), sample_names(p)),
      isTRUE(all.equal(unname(sample_sums(ps)), unname(sample_sums(p)))))
    ans
  }
  for (ii in seq_len(nrow(specs))) {
    inputs <- specs[ii, ]; study <- inputs$study_id
    paths <- c(inputs$table_qza, inputs$taxonomy_qza, inputs$metadata_path, source01, source02, engine,
      if (study == "Hsu_2022") c(adjudication, alias_path))
    stopifnot(all(file.exists(paths)))
    hashes <- tibble(study_id = study, path = normalizePath(paths, winslash = "/"), md5 = unname(tools::md5sum(paths)))
    manifest[[study]] <- hashes
    prep <- cached(study, "preprocessing", list(hashes, versions, R = R.version.string,
      remove_archaea = FALSE, remove_unassigned = FALSE), function() {
      e <- new.env(parent = environment())
      e$inputs <- inputs
      invisible(eval(parse(text = read_chunk07(source01, "metadata")), e))
      e$metadata$group_original <- as.character(e$metadata$group)
      e$metadata$label_source <- "source_metadata"
      e$metadata$label_evidence <- "source_metadata"
      e$metadata$label_source_url <- NA_character_
      e$metadata$timepoint_source <- "local_harmonized_metadata_not_independently_verified"
      e$metadata$validation_role <- "external_holdout_preparation"
      if (study == "Hsu_2022") {
        adj <- read_tsv(adjudication, show_col_types = FALSE)
        stopifnot(!anyDuplicated(adj$sample_uid), all(adj$sample_uid %in% e$metadata$sample_uid))
        j <- match(e$metadata$sample_uid, adj$sample_uid); use <- !is.na(j)
        g <- as.character(e$metadata$group); g[use] <- adj$adjudicated_group[j[use]]
        e$metadata$group <- factor(g, levels = c("HC", "HSL", "HSN", "HSU"))
        e$metadata$label_source[use] <- "study_literature_user_confirmed"
        e$metadata$label_evidence[use] <- adj$evidence_level[j[use]]
        e$metadata$label_source_url[use] <- adj$source_url[j[use]]
        aliases <- read_csv(alias_path, show_col_types = FALSE)
        stopifnot(!anyDuplicated(aliases$Run))
        e$metadata$sample_alias <- aliases$SampleName[match(e$metadata$sample_id, aliases$Run)]
        stopifnot(!anyNA(e$metadata$sample_alias))
        e$metadata$alias_subset <- case_when(
          str_detect(e$metadata$sample_alias, "^F[.]HS") ~ "F_HS_unverified",
          str_detect(e$metadata$sample_alias, "^T[.]HS") ~ "T_HS_unverified",
          str_detect(e$metadata$sample_alias, "^HS") ~ "unprefixed_HS",
          str_detect(e$metadata$sample_alias, "^NC") ~ "healthy_control_NC_alias",
          TRUE ~ "unclassified")
        e$metadata$timepoint_source <- "alias_derived_unverified"
        stopifnot(sum(g == "HSL") == 33, sum(g == "HC") == 10,
                  all(e$metadata$control_type == "true"))
      }
      invisible(eval(parse(text = read_chunk07(source01, "import")), e))
      # Check full original table IDs, not merely the intersection used by 01.
      ids <- colnames(e$read_biom_counts(e$qza_data_file(inputs$table_qza, "data/feature-table[.]biom$")))
      stopifnot(!anyDuplicated(e$metadata$sample_id), setequal(ids, e$metadata$sample_id),
                setequal(ids, sample_names(e$phy_list[[1]])))
      e$phy_original <- e$phy_list
      e$remove_archaea <- FALSE; e$remove_unassigned <- FALSE
      invisible(eval(parse(text = read_chunk07(source02, "taxonomy-name")), e))
      invisible(eval(parse(text = read_chunk07(source02, "taxonomy-filter")), e))
      p <- e$phy_filtered[[1]]
      stopifnot(!anyNA(tax_table(p)), all(as(otu_table(p), "matrix") >= 0))
      tax <- as.data.frame(tax_table(e$phy_named[[1]])) %>% rownames_to_column("feature_id") %>%
        mutate(reads = taxa_sums(e$phy_named[[1]])[feature_id],
          kept = feature_id %in% taxa_names(p), study_id = study,
          marker_status = if_else(kept, "taxonomy_retained_not_sequence_marker_verified", "taxonomy_nontarget_removed"))
      list(original = e$phy_original[[1]], preprocessed = aggregate07(p), taxonomy_audit = tax)
    })
    p <- prep$value$preprocessed$ASV
    m <- data.frame(sample_data(p)); eligible <- m$control_type %in% c("true", "NC") & sample_sums(p) > 0
    has_nc <- any(m$control_type == "NC" & sample_sums(p) > 0)
    sweep <- cached(study, "decontam_sweep", list(prep$key, thresholds, method = "prevalence", versions), function() {
      if (!has_nc) return(list(status = "not_assessable_no_negative_controls_or_DNA_concentration",
                              selected_threshold = NA_real_, qc = NULL, candidates = list()))
      ps <- prune_samples(eligible, p); ps <- prune_taxa(taxa_sums(ps) > 0, ps)
      sample_data(ps)$is_NC <- ifelse(sample_data(ps)$control_type == "NC", "control", "biological")
      qc <- decontamSensitivity::run_decontam_qc(ps, control_column = "is_NC", control_label = "control",
        thresholds = thresholds, method = "prevalence", taxonomy = "Genus", progress = FALSE)
      candidates <- setNames(lapply(thresholds, function(th) {
        flags <- qc$result$feature_flags
        bad <- flags$feature_id[abs(flags$threshold - th) < 1e-8 & !is.na(flags$contaminant) & flags$contaminant]
        candidate <- prune_taxa(!taxa_names(p) %in% bad, p)
        stopifnot(identical(sample_names(p), sample_names(candidate)),
                  all(sample_sums(candidate) <= sample_sums(p)))
        aggregate07(candidate)
      }), format(thresholds, trim = TRUE))
      list(status = "sweep_complete_user_selection_pending", selected_threshold = NA_real_, qc = qc, candidates = candidates)
    })
    states[[study]] <- list(prep = prep$value, sweep = sweep$value)
    atomic_rds(prep$value$original, file.path(out, "phyloseq", paste0("phy_", study, "_imported_ASV.rds")))
    for (rank in names(prep$value$preprocessed))
      atomic_rds(prep$value$preprocessed[[rank]], file.path(out, "phyloseq", paste0("phy_", study, "_preprocessed_", rank, ".rds")))
    for (th in names(sweep$value$candidates)) for (rank in names(sweep$value$candidates[[th]]))
      atomic_rds(sweep$value$candidates[[th]][[rank]], file.path(out, "phyloseq", paste0("phy_", study, "_candidate_t", th, "_", rank, ".rds")))
  }
  export <- function(x, name) write_tsv(as_tibble(x), file.path(out, "tables", paste0(name, ".tsv")), na = "NA")
  export(bind_rows(manifest), "input_manifest")
  cache_log <- bind_rows(log); export(cache_log, "cache_log_latest")
  inventory <- imap_dfr(states, function(s, study) {
    p <- s$prep$preprocessed$ASV; m <- data.frame(sample_data(p))
    tibble(study_id = study, samples = nsamples(p), true_samples = sum(m$control_type == "true"),
      true_subjects = n_distinct(m$subject_uid[m$control_type == "true"]), NC = sum(m$control_type == "NC"),
      HSL = sum(m$group == "HSL", na.rm = TRUE), HSN = sum(m$group == "HSN", na.rm = TRUE),
      HC = sum(m$group == "HC", na.rm = TRUE), ASV_before = ntaxa(s$prep$original), ASV_after = ntaxa(p),
      reads_before = sum(sample_sums(s$prep$original)), reads_after = sum(sample_sums(p)),
      retained_archaea_ASV = sum(tax_table(p)[, "Kingdom"] == "Archaea"),
      retained_unassigned_ASV = sum(tax_table(p)[, "Kingdom"] == "Unassigned"),
      selected_threshold = NA_real_, decontam_status = s$sweep$status)
  })
  export(inventory, "study_inventory")
  export(imap_dfr(states, ~.x$prep$taxonomy_audit), "taxonomy_filter_audit")
  sample_reads <- list(); genus_values <- list(); qc_summaries <- list(); flags_all <- list()
  for (study in names(states)) {
    s <- states[[study]]; base <- s$prep$preprocessed$ASV
    scenarios <- c(list(preprocessed = s$prep$preprocessed), s$sweep$candidates)
    for (scenario in names(scenarios)) {
      x <- scenarios[[scenario]]
      meta <- data.frame(sample_data(x$ASV)) %>% rownames_to_column("sample_id") %>%
        mutate(scenario = scenario, reads = sample_sums(x$ASV)[sample_id],
          reads_before_decontam = sample_sums(base)[sample_id],
          retained_pct = if_else(reads_before_decontam > 0, 100 * reads / reads_before_decontam, NA_real_),
          total_reads_ge1000 = reads >= 1000, primary_group_candidate = control_type == "true" & group %in% c("HSL", "HC"))
      sample_reads[[paste(study, scenario)]] <- meta
      mat <- as(otu_table(x$Genus), "matrix")
      if (!taxa_are_rows(x$Genus)) mat <- t(mat)
      genus <- as.character(tax_table(x$Genus)[, "Genus"])
      # Same genus name on distinct taxonomy paths is combined only in this exported genus matrix.
      mat <- rowsum(mat, genus, reorder = FALSE)
      long <- as.data.frame(mat, check.names = FALSE) %>% rownames_to_column("Genus") %>%
        pivot_longer(-Genus, names_to = "sample_id", values_to = "count") %>%
        left_join(meta %>% select(sample_id, study_id, subject_uid, group, control_type, reads), by = "sample_id") %>%
        mutate(scenario = scenario, relative_abundance = if_else(reads > 0, count / reads, NA_real_))
      genus_values[[paste(study, scenario)]] <- long
    }
    if (!is.null(s$sweep$qc)) {
      qc_summaries[[study]] <- s$sweep$qc$result$threshold_summary %>% mutate(study_id = study, .before = 1)
      flags_all[[study]] <- s$sweep$qc$result$feature_flags %>% mutate(study_id = study, .before = 1)
      for (tab in names(s$sweep$qc$tables)) export(s$sweep$qc$tables[[tab]], paste0(study, "_qc_", tab))
      export(rownames_to_column(as.data.frame(s$sweep$qc$result$scores), "feature_id"), paste0(study, "_decontam_scores"))
    }
  }
  sample_reads <- bind_rows(sample_reads); genus_values <- bind_rows(genus_values)
  summary <- bind_rows(qc_summaries); flags <- bind_rows(flags_all)
  export(sample_reads, "sample_metadata_and_retention")
  export(genus_values, "all_genus_counts_and_relative_abundance")
  export(summary, "threshold_summary"); export(flags, "ASV_threshold_flags")
  group_retention <- sample_reads %>% mutate(panel = if_else(control_type == "NC", "NC", as.character(group))) %>%
    group_by(study_id, scenario, panel) %>% summarise(samples = n(), subjects = n_distinct(subject_uid),
      reads = sum(reads), retained_pct = 100 * sum(reads) / sum(reads_before_decontam),
      samples_ge1000_total_reads = sum(total_reads_ge1000), .groups = "drop")
  export(group_retention, "group_read_retention")
  keys <- c("Peptoniphilus", "Porphyromonas", "Prevotella", "Finegoldia", "Anaerococcus", "Ezakiella", "Cutibacterium", "Staphylococcus", "Corynebacterium")
  key_taxa <- genus_values %>% filter(str_detect(Genus, paste0("^(", paste(keys, collapse = "|"), ")(_|$)"))) %>%
    mutate(panel = if_else(control_type == "NC", "NC", as.character(group))) %>%
    group_by(study_id, scenario, panel, Genus) %>% summarise(reads = sum(count), .groups = "drop") %>%
    group_by(study_id, panel, Genus) %>% mutate(before_reads = reads[scenario == "preprocessed"],
      retained_pct = if_else(before_reads > 0, 100 * reads / before_reads, NA_real_)) %>% ungroup()
  export(key_taxa, "key_genera_read_retention")
  stopifnot(all(is.na(inventory$selected_threshold)),
    all(diff(summary$contaminant_features) >= 0), all(diff(summary$biological_reads_retained_pct) <= 1e-8))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  list(out = out, states = states, inventory = inventory, summary = summary,
       group_retention = group_retention, key_taxa = key_taxa, cache_log = cache_log,
       sample_reads = sample_reads, genus_values = genus_values)
}

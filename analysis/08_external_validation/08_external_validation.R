# 08: four final random forests; Hsu / Ring HSL versus HC external validation.
# Sourcing this file defines functions only. No fitting or output writes occur.
config08 <- function(root) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  list(root = root, out = file.path(root, "result", "08_external_validation"),
    train_studies = c("Schneider_2020", "Naik_2020", "McCarthy_2022"),
    train_path = file.path(root, "result", "05_meta_analysis", "genus_merged_decontam.rds"),
    external_paths = c(Hsu_2022 = file.path(root, "result/07_RingData/phyloseq/phy_Hsu_2022_no_decontam_Genus.rds"),
      Ring_2017 = file.path(root, "result/07_RingData/phyloseq/phy_Ring_2017_decontam_Genus.rds")),
    final_manifest = file.path(root, "result/07_RingData/tables/final_phyloseq_manifest.tsv"),
    pseudocount = 0.5, prevalence = 0.10, min_total = 10, num_trees = 500L,
    bootstrap_n = 2000L, model_seed = 81000L, bootstrap_seed = 82000L,
    model_order = c("Schneider_2020", "Naik_2020", "McCarthy_2022", "Pooled"),
    # 2026-11-30 user decision: Hsu primary = unprefixed HS + HC aliases (timing unverified);
    # all time points (incl. F./T. prefixed) become a sensitivity evaluation.
    hsu_primary_alias = c("unprefixed_HS", "healthy_control_NC_alias"),
    ring_drop_taxa = "Bacteria_k")
}

dependencies08 <- function() {
  packages <- c("phyloseq", "ranger", "dplyr", "tidyr", "tibble", "purrr", "readr", "digest",
    "pROC", "ggplot2", "patchwork", "ragg", "officer", "rvg", "xml2", "openxlsx", "rmarkdown", "knitr", "rprojroot")
  absent <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop("Missing packages: ", paste(absent, collapse = ", "))
  invisible(setNames(vapply(packages, function(p) as.character(utils::packageVersion(p)), ""), packages))
}

validate_counts08 <- function(counts, meta) {
  stopifnot(is.matrix(counts), !anyDuplicated(rownames(counts)), !anyDuplicated(meta$sample_uid),
    !anyNA(meta$sample_uid), !anyNA(meta$subject_uid), all(nzchar(meta$subject_uid)),
    identical(colnames(counts), meta$sample_uid), all(is.finite(counts)), all(counts >= 0),
    all(counts == round(counts)), all(colSums(counts) > 0),
    all(meta$control_type == "true"), all(meta$group %in% c("HC", "HSL")))
  groups <- split(as.character(meta$group), meta$subject_uid)
  stopifnot(all(vapply(groups, function(x) length(unique(x)) == 1L, logical(1))))
  invisible(TRUE)
}

load_inputs08 <- function(cfg) {
  dependencies08()
  paths <- c(training = cfg$train_path, cfg$external_paths, manifest = cfg$final_manifest)
  stopifnot(all(file.exists(paths)))
  merged <- readRDS(cfg$train_path)
  meta <- as.data.frame(merged$metadata)
  meta <- meta[meta$study_id %in% cfg$train_studies & meta$group %in% c("HC", "HSL"), , drop = FALSE]
  stopifnot(all(c("group_original", "label_source") %in% names(meta)))
  meta$group <- as.character(meta$group)
  train <- list(counts = merged$counts[, meta$sample_uid, drop = FALSE], meta = meta)
  validate_counts08(train$counts, train$meta)
  stopifnot(nrow(meta) == 192L, length(unique(meta$subject_uid)) == 81L)
  manifest <- readr::read_tsv(cfg$final_manifest, show_col_types = FALSE)
  external <- lapply(names(cfg$external_paths), function(study) {
    path <- cfg$external_paths[[study]]
    row <- manifest[manifest$study_id == study & manifest$rank == "Genus", ]
    stopifnot(nrow(row) == 1L, row$md5 == unname(tools::md5sum(path)))
    if (study == "Ring_2017") stopifnot(row$selected_threshold == 0.5, row$method == "prevalence")
    if (study == "Hsu_2022") stopifnot(is.na(row$selected_threshold), row$method == "not_applied")
    p <- readRDS(path)
    m <- data.frame(phyloseq::sample_data(p), check.names = FALSE); m$sample_id <- rownames(m)
    m$group <- as.character(m$group)
    m$included08 <- m$control_type == "true" & !is.na(m$group) & m$group %in% c("HC", "HSL")
    audit <- m
    m <- m[m$included08, , drop = FALSE]
    mat <- as(phyloseq::otu_table(p), "matrix")
    if (!phyloseq::taxa_are_rows(p)) mat <- t(mat)
    genus <- as.character(phyloseq::tax_table(p)[rownames(mat), "Genus"])
    stopifnot(!anyNA(genus), all(nzchar(genus)))
    mat <- rowsum(mat[, m$sample_id, drop = FALSE], genus, reorder = TRUE)
    colnames(mat) <- m$sample_uid
    validate_counts08(mat, m)
    stopifnot(length(intersect(m$sample_uid, meta$sample_uid)) == 0,
      length(intersect(m$subject_uid, meta$subject_uid)) == 0)
    expected <- if (study == "Hsu_2022") c(43L, 29L, 33L, 10L) else c(54L, 54L, 30L, 24L)
    stopifnot(all(c(nrow(m), length(unique(m$subject_uid)), sum(m$group == "HSL"), sum(m$group == "HC")) == expected))
    if (study == "Hsu_2022") {
      stopifnot("alias_subset" %in% names(m), all(m$alias_subset[m$group == "HC"] == "healthy_control_NC_alias"),
        any(m$alias_subset[m$group == "HSL"] == "unprefixed_HS"))
    }
    list(counts = mat, meta = m, inclusion_audit = audit)
  })
  names(external) <- names(cfg$external_paths)
  cohort <- dplyr::bind_rows(transform(meta, role = "Training"),
    dplyr::bind_rows(lapply(external, function(x) transform(x$meta, role = "External")))) |>
    dplyr::group_by(role, study_id, group) |>
    dplyr::summarise(samples = dplyr::n(), subjects = dplyr::n_distinct(subject_uid), .groups = "drop")
  list(train = train, external = external, cohort = cohort,
    manifest = tibble::tibble(input = names(paths), path = unname(paths), md5 = unname(tools::md5sum(paths))))
}

recipe08 <- function(counts, meta, cfg) {
  # Model-specific CLR universe: only genera present in THIS training dataset.
  universe <- rownames(counts)[rowSums(counts) > 0]
  counts <- counts[universe, , drop = FALSE]
  by_study <- lapply(unique(meta$study_id), function(s) {
    x <- counts[, meta$study_id == s, drop = FALSE]
    rowMeans(x > 0) >= cfg$prevalence & rowSums(x) >= cfg$min_total
  })
  selected <- universe[Reduce(`&`, by_study)]
  stopifnot(length(selected) >= 2)
  list(universe = universe, selected = selected, pseudocount = cfg$pseudocount,
    prevalence = cfg$prevalence, min_total = cfg$min_total,
    feature_ids = setNames(sprintf("F%05d", seq_along(selected)), selected),
    group_levels = c("HC", "HSL"), positive_class = "HSL")
}

align08 <- function(counts, recipe) {
  x <- matrix(0, length(recipe$universe), ncol(counts), dimnames = list(recipe$universe, colnames(counts)))
  shared <- intersect(recipe$universe, rownames(counts))
  x[shared, ] <- counts[shared, , drop = FALSE]
  x
}

transform08 <- function(counts, recipe) {
  x <- log(align08(counts, recipe) + recipe$pseudocount)
  x <- sweep(x, 2, colMeans(x), "-")
  x <- t(x[recipe$selected, , drop = FALSE])
  colnames(x) <- unname(recipe$feature_ids)
  stopifnot(all(is.finite(x)))
  as.data.frame(x)
}

# Sensitivity: label-free filter inside each external dataset. Genera below the
# training thresholds (prevalence, total) in that external dataset are removed
# (aligned to 0) before prediction. The fitted models are not changed.
external_filter08 <- function(counts, cfg) {
  keep <- rowMeans(counts > 0) >= cfg$prevalence & rowSums(counts) >= cfg$min_total
  stopifnot(any(keep))
  x <- counts[keep, , drop = FALSE]
  stopifnot(all(colSums(x) > 0))
  x
}

# Prediction-time variants of one external count matrix. Models are never refit.
external_variants08 <- function(study, counts, cfg) {
  v <- list(as_is = counts, external_prevalence_filter = external_filter08(counts, cfg))
  if (study == "Ring_2017") {
    stopifnot(cfg$ring_drop_taxa %in% rownames(counts))
    v$no_bacteria_k <- counts[!rownames(counts) %in% cfg$ring_drop_taxa, , drop = FALSE]
  }
  v
}

fit08 <- function(counts, meta, cfg, seed) {
  recipe <- recipe08(counts, meta, cfg)
  x <- transform08(counts, recipe)
  set.seed(seed)
  # Same ranger probability-forest engine and fixed parameters used by SIAMCAT.
  # Full training dataset fit, not a mean of internal CV models. No tuning.
  parameters <- list(num.trees = cfg$num_trees, mtry = max(1L, floor(sqrt(ncol(x)))),
    importance = "permutation", probability = TRUE, num.threads = 1L,
    min.node.size = 10L, splitrule = "gini", replace = TRUE, sample.fraction = 1,
    write.forest = TRUE, seed = seed)
  model <- do.call(ranger::ranger, c(list(x = x, y = factor(meta$group, levels = c("HC", "HSL"))), parameters))
  list(model = model, recipe = recipe, parameters = parameters,
    train_metadata = meta, train_counts_hash = digest::digest(counts, algo = "sha256"),
    train_sample_ids = meta$sample_uid, train_subject_ids = unique(meta$subject_uid),
    train_profile_hashes = apply(align08(counts, recipe), 2, digest::digest, algo = "sha256"),
    seed = seed, fit_definition = "full_training_data_single_probability_forest",
    versions = c(R = R.version.string, ranger = as.character(utils::packageVersion("ranger"))))
}

predict08 <- function(bundle, counts) {
  # No phenotype argument: test labels cannot affect predictions.
  x <- transform08(counts, bundle$recipe)
  pred <- predict(bundle$model, data = x, num.threads = 1L)$predictions
  stopifnot("HSL" %in% colnames(pred))
  score <- as.numeric(pred[, "HSL"])
  stopifnot(length(score) == ncol(counts), all(is.finite(score)), all(score >= 0 & score <= 1))
  setNames(score, colnames(counts))
}

auc08 <- function(group, score) {
  positive <- group == "HSL"; n1 <- sum(positive); n0 <- sum(!positive)
  stopifnot(n1 > 0, n0 > 0, all(group %in% c("HC", "HSL")), all(is.finite(score)))
  (sum(rank(score, ties.method = "average")[positive]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

evaluate08 <- function(d, bootstrap_n, seed) {
  stopifnot(!anyDuplicated(d$subject_uid))
  auroc <- auc08(d$group, d$score)
  roc <- pROC::roc(d$group, d$score, levels = c("HC", "HSL"), direction = "<", quiet = TRUE)
  stopifnot(abs(auroc - as.numeric(pROC::auc(roc))) < 1e-12)
  pos <- which(d$group == "HSL"); neg <- which(d$group == "HC")
  set.seed(seed)
  boot <- replicate(bootstrap_n, {
    ix <- c(sample(pos, length(pos), replace = TRUE), sample(neg, length(neg), replace = TRUE))
    auc08(d$group[ix], d$score[ix])
  })
  ci <- quantile(boot, c(.025, .975), names = FALSE)
  list(metrics = tibble::tibble(AUROC = auroc, ci_low = ci[1], ci_high = ci[2],
    n_HSL = length(pos), n_HC = length(neg), degenerate_CI = ci[1] == ci[2]),
    curve = tibble::tibble(FPR = rev(1 - roc$specificities), TPR = rev(roc$sensitivities)), bootstrap = boot)
}

write_rds08 <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(tmpdir = dirname(path), fileext = ".rds")
  on.exit(unlink(temp), add = TRUE)
  saveRDS(object, temp)
  stopifnot(file.copy(temp, path, overwrite = TRUE))
}

run08 <- function(cfg) {
  inputs <- load_inputs08(cfg)
  for (dir in c("models", "cache", "tables", "figures"))
    dir.create(file.path(cfg$out, dir), recursive = TRUE, showWarnings = FALSE)
  logs <- list(); audits <- list(); predictions <- list(); coverage <- list()
  cached <- function(stage, name, key, compute, model = FALSE) {
    path <- file.path(cfg$out, if (model) "models" else "cache", paste0(name, "_", key, ".rds"))
    hit <- file.exists(path)
    message(stage, " / ", name, if (hit) " : cache HIT" else " : computing")
    value <- if (hit) readRDS(path) else compute()
    if (!hit) write_rds08(value, path)
    logs[[length(logs) + 1L]] <<- tibble::tibble(stage, name, key, cache_hit = hit, path)
    list(value = value, path = path)
  }
  model_manifest <- list(); feature_table <- list()
  for (i in seq_along(cfg$model_order)) {
    name <- cfg$model_order[i]
    studies <- if (name == "Pooled") cfg$train_studies else name
    m <- inputs$train$meta[inputs$train$meta$study_id %in% studies, , drop = FALSE]
    cts <- inputs$train$counts[, m$sample_uid, drop = FALSE]
    key <- digest::digest(list(cts, m, cfg[c("pseudocount", "prevalence", "min_total", "num_trees")],
      seed = cfg$model_seed + i, R = R.version.string, ranger = as.character(utils::packageVersion("ranger")),
      functions = lapply(list(recipe08, align08, transform08, fit08), body)), algo = "sha256")
    result <- cached("model", name, key, function() fit08(cts, m, cfg, cfg$model_seed + i), model = TRUE)
    bundle <- result$value
    # Verify actual serialized forest on a fixed training probe, no new fitting.
    probe <- cts[, seq_len(min(12, ncol(cts))), drop = FALSE]
    restored <- readRDS(result$path)
    reload_diff <- max(abs(predict08(bundle, probe) - predict08(restored, probe)))
    stopifnot(reload_diff < 1e-12)
    model_manifest[[name]] <- tibble::tibble(model = name, key, path = result$path,
      md5 = unname(tools::md5sum(result$path)), train_samples = nrow(m), train_subjects = length(unique(m$subject_uid)),
      CLR_universe = length(bundle$recipe$universe), selected_genera = length(bundle$recipe$selected),
      seed = bundle$seed, reload_max_difference = reload_diff)
    feature_table[[name]] <- tibble::tibble(model = name, genus = bundle$recipe$universe,
      selected = bundle$recipe$universe %in% bundle$recipe$selected)
    for (study in names(inputs$external)) {
      ext <- inputs$external[[study]]
      aligned <- align08(ext$counts, bundle$recipe)
      duplicated_profiles <- sum(apply(aligned, 2, digest::digest, algo = "sha256") %in% bundle$train_profile_hashes)
      stopifnot(duplicated_profiles == 0L)
      variants <- external_variants08(study, ext$counts, cfg)
      for (variant in names(variants)) {
        vc <- variants[[variant]]
        pred_key <- digest::digest(list(key, vc, variant, body(predict08), body(transform08), body(align08)), algo = "sha256")
        pv <- cached("prediction", paste(name, study, variant, sep = "_"), pred_key,
          function() predict08(bundle, vc))$value
        stopifnot(identical(names(pv), ext$meta$sample_uid))
        predictions[[paste(name, study, variant)]] <- dplyr::mutate(tibble::as_tibble(ext$meta),
          model = name, variant = variant, genera_in_input = nrow(vc), score = unname(pv))
      }
      pr <- predictions[[paste(name, study, "as_is")]]$score
      names(pr) <- ext$meta$sample_uid
      check <- predict08(restored, ext$counts)
      stopifnot(max(abs(pr - check)) < 1e-12)
      coverage[[paste(name, study)]] <- tibble::tibble(model = name, study_id = study, sample_uid = colnames(ext$counts),
        total_reads = colSums(ext$counts), universe_reads_pct = 100 * colSums(aligned) / colSums(ext$counts),
        detected_selected_genera = colSums(aligned[bundle$recipe$selected, , drop = FALSE] > 0),
        selected_genera = length(bundle$recipe$selected))
      audits[[paste(name, study)]] <- tibble::tibble(model = name, study_id = study,
        sample_ID_overlap = length(intersect(m$sample_uid, ext$meta$sample_uid)),
        subject_ID_overlap = length(intersect(m$subject_uid, ext$meta$subject_uid)),
        identical_aligned_count_profiles = duplicated_profiles, reload_external_max_difference = max(abs(pr - check)))
    }
  }
  sample_predictions <- dplyr::bind_rows(predictions)
  if (!"alias_subset" %in% names(sample_predictions)) sample_predictions$alias_subset <- NA_character_
  # Hsu primary rows: unprefixed HS + HC aliases (alias-derived, not independently verified baseline).
  hsu_primary <- sample_predictions$study_id != "Hsu_2022" |
    sample_predictions$alias_subset %in% cfg$hsu_primary_alias
  subject_mean <- function(d) d |>
    dplyr::group_by(model, study_id, subject_uid, group) |>
    dplyr::summarise(score = mean(score), n_samples = dplyr::n(), .groups = "drop")
  as_is <- sample_predictions$variant == "as_is"
  eval_sets <- list(
    primary_subject_mean = subject_mean(sample_predictions[as_is & hsu_primary, ]),
    hsu_all_timepoints_subject_mean = subject_mean(sample_predictions[as_is & sample_predictions$study_id == "Hsu_2022", ]),
    external_prevalence_filter_subject_mean = subject_mean(
      sample_predictions[sample_predictions$variant == "external_prevalence_filter" & hsu_primary, ]),
    ring_no_bacteria_k_subject_mean = subject_mean(sample_predictions[sample_predictions$variant == "no_bacteria_k", ]),
    sensitivity_sample_level = dplyr::mutate(sample_predictions[as_is & hsu_primary, ], subject_uid = sample_uid))
  subject_predictions <- dplyr::bind_rows(eval_sets[names(eval_sets) != "sensitivity_sample_level"], .id = "evaluation")
  performance <- list(); curves <- list(); counter <- 0L
  for (evaluation in names(eval_sets)) {
    d <- eval_sets[[evaluation]]
    combos <- unique(d[, c("model", "study_id")])
    for (j in seq_len(nrow(combos))) {
      counter <- counter + 1L; name <- combos$model[j]; study <- combos$study_id[j]
      s <- d[d$model == name & d$study_id == study, ]
      # Sample-level AUROC is descriptive only: no independent-sample CI for repeated subjects.
      if (evaluation == "sensitivity_sample_level") {
        met <- tibble::tibble(AUROC = auc08(s$group, s$score), ci_low = NA_real_, ci_high = NA_real_,
          n_HSL = sum(s$group == "HSL"), n_HC = sum(s$group == "HC"), degenerate_CI = NA)
      } else {
        seed <- cfg$bootstrap_seed + counter
        key <- digest::digest(list(s, cfg$bootstrap_n, seed, body(evaluate08), body(auc08),
          pROC = as.character(utils::packageVersion("pROC")), R = R.version.string), algo = "sha256")
        ev <- cached("evaluation", paste(evaluation, name, study, sep = "_"), key,
          function() evaluate08(s, cfg$bootstrap_n, seed))$value
        met <- ev$metrics
        curves[[paste(evaluation, name, study)]] <- dplyr::mutate(ev$curve, evaluation, model = name, study_id = study)
      }
      performance[[paste(evaluation, name, study)]] <- dplyr::mutate(met, evaluation, model = name, study_id = study,
        unit = if (evaluation == "sensitivity_sample_level") "sample" else "subject")
    }
  }
  tables <- list(cohort = inputs$cohort, input_manifest = inputs$manifest,
    model_manifest = dplyr::bind_rows(model_manifest), model_genus_recipe = dplyr::bind_rows(feature_table),
    external_inclusion = dplyr::bind_rows(lapply(inputs$external, `[[`, "inclusion_audit")),
    sample_predictions = sample_predictions, subject_predictions = subject_predictions,
    performance = dplyr::bind_rows(performance), roc_coordinates = dplyr::bind_rows(curves),
    external_coverage = dplyr::bind_rows(coverage), audit = dplyr::bind_rows(audits), cache_log = dplyr::bind_rows(logs))
  for (name in names(tables)) readr::write_tsv(tables[[name]], file.path(cfg$out, "tables", paste0(name, ".tsv")), na = "NA")
  openxlsx::write.xlsx(tables, file.path(cfg$out, "08_external_validation.xlsx"), overwrite = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(cfg$out, "sessionInfo.txt"))
  tables
}

# Genus-level HS pilot. Analysis and plotting are intentionally separate.
read_hs_data <- function(count_path, metadata_path) {
  tab <- read.delim(count_path, check.names = FALSE)
  md <- read.delim(metadata_path, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(tab$sample_uid), !anyDuplicated(md$sample_uid))
  stopifnot(setequal(tab$sample_uid, md$sample_uid))
  x <- as.matrix(tab[, -1, drop = FALSE]); storage.mode(x) <- 'double'
  rownames(x) <- tab$sample_uid
  stopifnot(all(is.finite(x)), all(x >= 0), all(x == round(x)))
  md <- md[match(rownames(x), md$sample_uid), , drop = FALSE]
  stopifnot(all(rowSums(x) > 0), all(rowSums(x) == md$genus_library_size))
  stopifnot(all(md$is_biological), all(md$sampling_method == 'Swab'))
  md$model_group <- factor(md$model_group, levels = c('HC', 'HS_case'))
  md$study_id <- factor(md$study_id, levels = c('Schneider_2020','Naik_2020','Lam_2021','McCarthy_2022'))
  stopifnot(!anyNA(md$model_group), !anyNA(md$study_id))
  x <- x[, colSums(x) > 0, drop = FALSE]
  rownames(md) <- md$sample_uid
  tax <- matrix(colnames(x), ncol = 1, dimnames = list(colnames(x), 'Genus'))
  ps <- phyloseq::phyloseq(phyloseq::otu_table(t(x), taxa_are_rows = TRUE),
                          phyloseq::tax_table(tax), phyloseq::sample_data(md))
  list(counts = x, metadata = md, phyloseq = ps)
}

calculate_alpha <- function(counts, metadata, depth = min(rowSums(counts)), seed = 42) {
  stopifnot(depth > 0, depth <= min(rowSums(counts)))
  set.seed(seed)
  rare <- vegan::rrarefy(counts, sample = depth)
  metrics <- function(x) data.frame(
    Observed_genera = rowSums(x > 0),
    Shannon = vegan::diversity(x, index = 'shannon'),
    Simpson = vegan::diversity(x, index = 'simpson'))
  list(rarefied_counts = rare, depth = depth,
       rarefied = cbind(metadata, metrics(rare)),
       unrarefied = cbind(metadata, metrics(counts)))
}

calculate_beta <- function(relative, metadata, studywise = TRUE) {
  indices <- if (studywise) split(seq_len(nrow(metadata)), metadata$study_id) else list(All_studies = seq_len(nrow(metadata)))
  result <- lapply(names(indices), function(nm) {
    ix <- indices[[nm]]
    dist <- vegan::vegdist(relative[ix, , drop = FALSE], method = 'bray')
    # Bray-Curtis can have negative eigenvalues. Explicit Lingoes correction.
    ord <- ape::pcoa(dist, correction = 'lingoes')
    corrected <- !is.null(ord$vectors.cor)
    coords <- if (corrected) ord$vectors.cor[, 1:2, drop = FALSE] else ord$vectors[, 1:2, drop = FALSE]
    eig <- if (corrected) ord$values$Rel_corr_eig[1:2] else ord$values$Relative_eig[1:2]
    colnames(coords) <- c('PCoA1','PCoA2')
    data <- cbind(metadata[ix, , drop = FALSE], coords)
    list(data = data, distance = dist, ordination = ord,
         axis_pct = 100 * eig, label = nm,
         correction = if (corrected) 'Lingoes' else 'not_needed',
         negative_eigen_sum = sum(abs(ord$values$Eigenvalues[ord$values$Eigenvalues < 0])))
  })
  names(result) <- names(indices)
  result
}

prepare_composition <- function(relative, metadata, top_n = 12) {
  long <- cbind(sample_uid = rownames(relative), as.data.frame(relative, check.names = FALSE)) |>
    tidyr::pivot_longer(-sample_uid, names_to = 'Genus', values_to = 'Abundance') |>
    dplyr::left_join(metadata[, c('sample_uid','study_id','subject_uid','model_group')], by = 'sample_uid')
  # Equal sample weighting within a subject, then equal subject weighting per study/group.
  subjects <- long |> dplyr::group_by(study_id, model_group, subject_uid, Genus) |>
    dplyr::summarise(Abundance = mean(Abundance), .groups = 'drop')
  means <- subjects |> dplyr::group_by(study_id, model_group, Genus) |>
    dplyr::summarise(Abundance = mean(Abundance), .groups = 'drop')
  # Equal study-group weighting to prevent the largest study driving the palette.
  rank <- means |> dplyr::group_by(Genus) |> dplyr::summarise(mean_abundance = mean(Abundance), .groups = 'drop') |>
    dplyr::arrange(dplyr::desc(mean_abundance), Genus)
  top <- head(rank$Genus, top_n)
  collapse <- function(d, keys) {
    d$Genus[!d$Genus %in% top] <- 'Other'
    d |> dplyr::group_by(dplyr::across(dplyr::all_of(c(keys,'Genus')))) |>
      dplyr::summarise(Abundance = sum(Abundance), .groups = 'drop') |>
      dplyr::mutate(Genus = factor(Genus, levels = c(top,'Other')))
  }
  list(group = collapse(means, c('study_id','model_group')),
       sample = collapse(long, c('study_id','model_group','sample_uid')),
       subject_means = subjects, ranking = rank, top = top)
}

calculate_diversity_statistics <- function(relative, alpha, metadata, permutations = 9999, seed = 42) {
  metrics <- c('Shannon', 'Simpson', 'Observed_genera')
  subject_alpha <- alpha |>
    dplyr::group_by(study_id, subject_uid, model_group) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(metrics), mean), .groups = 'drop')
  alpha_wilcox <- tidyr::expand_grid(study_id = levels(metadata$study_id), metric = metrics) |>
    dplyr::rowwise() |>
    dplyr::mutate(result = list({
      d <- subject_alpha[subject_alpha$study_id == study_id, , drop = FALSE]
      x <- d[d$model_group == 'HS_case', metric, drop = TRUE]
      y <- d[d$model_group == 'HC', metric, drop = TRUE]
      fit <- stats::wilcox.test(x, y, exact = FALSE)
      data.frame(n_HS = length(x), n_HC = length(y), W = unname(fit$statistic),
                 rank_biserial = 2 * unname(fit$statistic) / (length(x) * length(y)) - 1,
                 p_value = fit$p.value)
    })) |>
    tidyr::unnest(result) |>
    dplyr::ungroup() |>
    dplyr::group_by(metric) |>
    dplyr::mutate(q_value = p.adjust(p_value, method = 'BH')) |>
    dplyr::ungroup()

  alpha_lmm <- dplyr::bind_rows(lapply(metrics, function(metric) {
    f <- stats::as.formula(paste(metric, '~ model_group + study_id + body_site_code + (1|subject_uid)'))
    fit <- lmerTest::lmer(f, data = alpha, REML = FALSE)
    co <- as.data.frame(summary(fit)$coefficients)
    row <- co['model_groupHS_case', , drop = FALSE]
    data.frame(metric = metric, estimate_HS_minus_HC = row$Estimate,
               std_error = row$`Std. Error`, df = row$df,
               statistic = row$`t value`, p_value = row$`Pr(>|t|)`,
               singular = lme4::isSingular(fit, tol = 1e-4))
  })) |>
    dplyr::mutate(q_value = p.adjust(p_value, method = 'BH'))

  subject_relative <- cbind(sample_uid = rownames(relative), as.data.frame(relative, check.names = FALSE)) |>
    tidyr::pivot_longer(-sample_uid, names_to = 'Genus', values_to = 'Abundance') |>
    dplyr::left_join(metadata[, c('sample_uid','study_id','subject_uid','model_group')], by = 'sample_uid') |>
    dplyr::group_by(study_id, subject_uid, model_group, Genus) |>
    dplyr::summarise(Abundance = mean(Abundance), .groups = 'drop') |>
    tidyr::pivot_wider(names_from = Genus, values_from = Abundance, values_fill = 0)

  set.seed(seed)
  beta_tests <- dplyr::bind_rows(lapply(levels(metadata$study_id), function(study) {
    d <- subject_relative[subject_relative$study_id == study, , drop = FALSE]
    x <- as.matrix(d[, setdiff(names(d), c('study_id','subject_uid','model_group')), drop = FALSE])
    dist <- vegan::vegdist(x, method = 'bray')
    perma <- vegan::adonis2(dist ~ model_group, data = d, permutations = permutations, by = 'margin')
    disp <- vegan::betadisper(dist, group = d$model_group, type = 'centroid', bias.adjust = TRUE)
    disp_test <- vegan::permutest(disp, permutations = permutations)
    data.frame(study_id = study, n_subjects = nrow(d),
               n_HS = sum(d$model_group == 'HS_case'), n_HC = sum(d$model_group == 'HC'),
               permanova_R2 = perma['model_group','R2'], permanova_F = perma['model_group','F'],
               permanova_p = perma['model_group','Pr(>F)'],
               permdisp_F = disp_test$tab[1,'F'], permdisp_p = disp_test$tab[1,'Pr(>F)'])
  }))
  beta_tests$permanova_q <- p.adjust(beta_tests$permanova_p, method = 'BH')
  beta_tests$permdisp_q <- p.adjust(beta_tests$permdisp_p, method = 'BH')

  beta_md <- subject_relative[, c('study_id','subject_uid','model_group')]
  beta_x <- as.matrix(subject_relative[, setdiff(names(subject_relative), c('study_id','subject_uid','model_group')), drop = FALSE])
  zero_replacement <- min(beta_x[beta_x > 0]) / 2
  beta_clr <- log(beta_x + zero_replacement)
  beta_clr <- beta_clr - rowMeans(beta_clr)
  distances <- list(
    `Bray-Curtis` = vegan::vegdist(beta_x, method = 'bray'),
    Jaccard = vegan::vegdist(beta_x, method = 'jaccard', binary = TRUE),
    Aitchison = stats::dist(beta_clr, method = 'euclidean'))
  permutation_design <- permute::how(nperm = permutations, blocks = beta_md$study_id)
  global_beta <- lapply(names(distances), function(distance_name) {
    dist <- distances[[distance_name]]
    perma <- vegan::adonis2(dist ~ study_id + model_group, data = beta_md,
                            permutations = permutation_design, by = 'margin')
    disp <- vegan::betadisper(dist, beta_md$model_group, type = 'centroid', bias.adjust = TRUE)
    disp_test <- vegan::permutest(disp, permutations = permutation_design)
    ord <- ape::pcoa(dist, correction = 'lingoes')
    corrected <- !is.null(ord$vectors.cor)
    coords <- if (corrected) ord$vectors.cor[,1:2,drop=FALSE] else ord$vectors[,1:2,drop=FALSE]
    eig <- if (corrected) ord$values$Rel_corr_eig[1:2] else ord$values$Relative_eig[1:2]
    colnames(coords) <- c('Axis1','Axis2')
    list(name = distance_name, data = cbind(beta_md, coords), axis_pct = 100 * eig,
         statistics = data.frame(distance = distance_name,
           permanova_R2 = perma['model_group','R2'], permanova_F = perma['model_group','F'],
           permanova_p = perma['model_group','Pr(>F)'],
           permdisp_F = disp_test$tab[1,'F'], permdisp_p = disp_test$tab[1,'Pr(>F)']))
  })
  names(global_beta) <- names(distances)
  design <- stats::model.matrix(~ model_group, data = beta_md)
  adjusted_clr <- t(limma::removeBatchEffect(t(beta_clr), batch = beta_md$study_id, design = design))
  adjusted_pca <- stats::prcomp(adjusted_clr, center = TRUE, scale. = FALSE)
  adjusted_data <- cbind(beta_md, Axis1 = adjusted_pca$x[,1], Axis2 = adjusted_pca$x[,2])
  adjusted_pct <- 100 * adjusted_pca$sdev[1:2]^2 / sum(adjusted_pca$sdev^2)
  global_beta$`CLR adjusted` <- list(name = 'CLR adjusted', data = adjusted_data,
    axis_pct = adjusted_pct, statistics = global_beta$Aitchison$statistics)
  global_beta_stats <- dplyr::bind_rows(lapply(global_beta[1:3], `[[`, 'statistics'))
  list(subject_alpha = subject_alpha, alpha_wilcox = alpha_wilcox,
       alpha_lmm = alpha_lmm, subject_relative = subject_relative,
       beta_tests = beta_tests, global_beta = global_beta,
       global_beta_stats = global_beta_stats,
       clr_zero_replacement = zero_replacement, permutations = permutations)
}

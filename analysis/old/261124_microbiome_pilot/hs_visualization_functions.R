# Adapted plotting conventions from KitHubb/Swab_comparison:
# Script/functions.R (.shared_theme, alpha_plot, beta_plot, taxa_plot)
# 02_Main_Supplement_Figure_Tables_script.Rmd (theme_manuscript).
# Do not source the original project globals or import its paired-test design.
hs_group_colors <- c(HC = '#1F78B4', HS_case = '#E31A1C')
theme_hs <- function(base_size = 12) {
  ggplot2::theme_classic(base_size = base_size) + ggplot2::theme(
    text = ggplot2::element_text(colour = 'black'),
    axis.title = ggplot2::element_text(face = 'bold'),
    axis.text = ggplot2::element_text(colour = 'black'),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = 'bold'),
    plot.title = ggplot2::element_text(face = 'bold'),
    panel.grid = ggplot2::element_blank(), legend.title = ggplot2::element_blank(),
    legend.position = 'bottom', plot.caption = ggplot2::element_text(hjust = 0, size = 10),
    plot.margin = ggplot2::margin(9, 12, 9, 9))
}

plot_hs_alpha <- function(alpha, depth) {
  long <- alpha |> tidyr::pivot_longer(c(Shannon, Simpson, Observed_genera), names_to = 'Index', values_to = 'Value')
  long$Index <- factor(long$Index, levels = c('Shannon','Simpson','Observed_genera'), labels = c('Shannon','Simpson (1 - D)','Observed genera'))
  ggplot2::ggplot(long, ggplot2::aes(model_group, Value, colour = model_group)) +
    ggplot2::geom_boxplot(width = .55, outlier.shape = NA, colour = 'black', linewidth = .45) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = .13, height = 0, seed = 42), alpha = .65, size = 1.6) +
    ggplot2::facet_grid(Index ~ study_id, scales = 'free_y') +
    ggplot2::scale_colour_manual(values = hs_group_colors) +
    ggplot2::labs(x = NULL, y = NULL, title = 'Genus-level alpha diversity',
      subtitle = paste('Rarefied to', format(depth, big.mark = ','), 'genus-assigned reads per sample (seed 42)'),
      caption = 'Each point is a sample; subjects can contribute multiple sites. Descriptive pilot: no independent-sample p-values.\nObserved genera is not ASV richness. Study-specific detection and sampling differences remain.') +
    theme_hs() + ggplot2::theme(legend.position = 'none')
}

plot_hs_beta_panel <- function(beta, colour = 'model_group', ellipses = TRUE) {
  d <- beta$data
  p <- ggplot2::ggplot(d, ggplot2::aes(PCoA1, PCoA2, colour = .data[[colour]])) +
    ggplot2::geom_vline(xintercept = 0, colour = 'grey85') +
    ggplot2::geom_hline(yintercept = 0, colour = 'grey85') +
    ggplot2::geom_point(size = 2, alpha = .7)
  # A rank check prevents degenerate ellipses in small groups.
  if (ellipses) {
    groups <- split(d, d[[colour]])
    eligible <- vapply(groups, function(g) nrow(g) >= 4 && qr(as.matrix(g[, c('PCoA1','PCoA2')]))$rank == 2, logical(1))
    e <- d[d[[colour]] %in% names(groups)[eligible], , drop = FALSE]
    if (nrow(e)) p <- p + ggplot2::stat_ellipse(data = e, type = 'norm', level = .95, linewidth = .5)
  }
  if (colour == 'model_group') p <- p + ggplot2::scale_colour_manual(values = hs_group_colors)
  p + ggplot2::labs(title = gsub('_',' ', beta$label),
    x = sprintf('PCoA 1 (%.1f%%)', beta$axis_pct[1]), y = sprintf('PCoA 2 (%.1f%%)', beta$axis_pct[2])) +
    theme_hs() + ggplot2::theme(aspect.ratio = 1)
}

plot_hs_beta <- function(beta) {
  plots <- lapply(beta, plot_hs_beta_panel)
  patchwork::wrap_plots(plots, ncol = 2, guides = 'collect') +
    patchwork::plot_annotation(title = 'Bray-Curtis PCoA by study',
      subtitle = 'Genus relative abundance; Lingoes correction when negative eigenvalues occur',
      caption = 'Each study has its own ordination axes. Ellipses describe sample spread, not a group-difference test.\nRepeated samples are displayed; no naive sample-level PERMANOVA p-values are reported.', theme = theme_hs())
}

hs_taxa_colors <- function(top) {
  c(setNames(grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, 'Paired'))(length(top)), top), Other = '#BDBDBD')
}

plot_hs_composition <- function(comp, samplewise = FALSE) {
  d <- if (samplewise) comp$sample else comp$group
  xvar <- if (samplewise) 'sample_uid' else 'model_group'
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[xvar]], y = Abundance, fill = Genus)) +
    ggplot2::geom_col(width = .9, colour = NA) +
    ggplot2::scale_fill_manual(values = hs_taxa_colors(comp$top), drop = FALSE) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(), expand = ggplot2::expansion(mult = c(0,.02))) +
    ggplot2::labs(x = NULL, y = 'Relative abundance', title = if (samplewise) 'Genus composition by sample' else 'Genus composition by study and group',
      subtitle = if (samplewise) sprintf('All %d primary samples; top %d genera and Other', dplyr::n_distinct(d$sample_uid), length(comp$top)) else sprintf('Equal subject weighting within each study-group; top %d genera and Other', length(comp$top)),
      caption = 'Denominator: genus-assigned reads. Other retains all remaining genera; no phylum/species assignments are inferred.\nTop genera selected by equal-weight study-group mean. Colours are consistent across panels.') +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 3, byrow = TRUE)) + theme_hs()
  if (samplewise) p + ggplot2::facet_grid(. ~ study_id + model_group, scales = 'free_x', space = 'free_x') +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 9))
  else p + ggplot2::facet_wrap(~study_id, nrow = 1)
}

save_hs_plot <- function(plot, stem, width, height) {
  ggplot2::ggsave(paste0(stem,'.png'), plot, width = width, height = height, dpi = 200, bg = 'white')
  ggplot2::ggsave(paste0(stem,'.pdf'), plot, width = width, height = height, device = grDevices::cairo_pdf, bg = 'white')
}

# MockITS Figure 4 uses officer + rvg for editable manuscript figures.
# Preserve plot proportions when fitting each vector figure to the slide.
save_hs_editable_pptx <- function(plots, dimensions, path) {
  deck <- officer::read_pptx()
  size <- officer::slide_size(deck)
  for (i in seq_along(plots)) {
    scale <- min((size$width - .4) / dimensions[[i]][1],
                 (size$height - .4) / dimensions[[i]][2])
    w <- dimensions[[i]][1] * scale; h <- dimensions[[i]][2] * scale
    deck <- officer::add_slide(deck, layout = 'Blank', master = 'Office Theme')
    deck <- officer::ph_with(deck, rvg::dml(ggobj = plots[[i]]),
      location = officer::ph_location(left = (size$width-w)/2, top = (size$height-h)/2, width = w, height = h))
  }
  print(deck, target = path)
  invisible(path)
}

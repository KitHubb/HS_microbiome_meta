# Plot/export code is independent of fit/prediction cache keys.
plots08 <- function(tables, cfg) {
  library(ggplot2)
  models <- cfg$model_order
  labels <- c(Schneider_2020 = "Schneider", Naik_2020 = "Naik†", McCarthy_2022 = "McCarthy", Pooled = "Pooled")
  perf <- tables$performance[tables$performance$evaluation == "primary_subject_mean", ]
  perf$model <- factor(perf$model, levels = rev(models))
  perf$study_id <- factor(perf$study_id, levels = c("Hsu_2022", "Ring_2017"))
  theme08 <- function() theme_classic(base_size = 11, base_family = "Arial") +
    theme(text = element_text(colour = "#202A30"), axis.line = element_line(linewidth = .28),
      axis.text = element_text(size = 9.5, colour = "#202A30"), axis.title = element_text(size = 11),
      axis.ticks = element_line(linewidth = .28), axis.ticks.length = grid::unit(1, "mm"),
      legend.title = element_text(size = 10), legend.text = element_text(size = 9),
      legend.key.size = grid::unit(3, "mm"), legend.position = "bottom",
      plot.margin = margin(3, 3, 3, 3), plot.title = element_text(size = 11, hjust = .5))
  # Same AUROC heatmap colours as the 06 poster figure (06_ML_poster_editable_20261130).
  auroc_fill <- function() scale_fill_gradientn(colours = c("#F1F8FA", "#BDE1EA", "#4EA6BE", "#006880"),
    limits = c(0, 1), name = "AUROC", breaks = c(0, .5, 1),
    guide = guide_colourbar(title.position = "top", title.hjust = .5, display = "rectangles", nbin = 64,
      barwidth = grid::unit(30, "mm"), barheight = grid::unit(3, "mm")))
  heat <- ggplot(perf, aes(study_id, model, fill = AUROC)) +
    geom_tile(colour = "white", linewidth = .4) +
    geom_tile(data = perf[perf$model == "Pooled", ], fill = NA, colour = "#202A30", linewidth = .6) +
    geom_text(aes(label = sprintf("%.2f", AUROC), colour = AUROC >= .80), size = 3.2) +
    scale_colour_manual(values = c(`FALSE` = "#202A30", `TRUE` = "white"), guide = "none") +
    auroc_fill() +
    scale_x_discrete(labels = c(Hsu_2022 = "Hsu\n(swab)", Ring_2017 = "Ring\n(biopsy)"), position = "top") +
    scale_y_discrete(labels = labels) + labs(x = "Test study", y = "Training model") +
    theme08() + theme(axis.line = element_blank(), axis.ticks = element_blank(),
      legend.key.width = grid::unit(10, "mm"))
  roc_plot <- function(study, title) {
    d <- tables$roc_coordinates
    d <- d[d$evaluation == "primary_subject_mean" & d$study_id == study, ]
    d$model <- factor(d$model, levels = models)
    z <- perf[as.character(perf$model) == "Pooled" & as.character(perf$study_id) == study, ]
    caption <- sprintf("Pooled AUROC = %.3f\n95%% CI %.3f–%.3f\nTest N = %d (HSL %d; HC %d)",
      z$AUROC, z$ci_low, z$ci_high, z$n_HSL + z$n_HC, z$n_HSL, z$n_HC)
    ggplot(d, aes(FPR, TPR, colour = model, linetype = model, linewidth = model)) +
      geom_abline(slope = 1, intercept = 0, colour = "#B7B7B7", linetype = "dashed", linewidth = .3) +
      geom_step(direction = "hv") +
      scale_colour_manual(values = c(Schneider_2020 = "#007CAA", Naik_2020 = "#9FD6E5", McCarthy_2022 = "#494999", Pooled = "#007CAA"), labels = labels, name = "Model") +
      scale_linetype_manual(values = c(Schneider_2020 = "82", Naik_2020 = "13", McCarthy_2022 = "4313", Pooled = "solid"), labels = labels, name = "Model") +
      scale_linewidth_manual(values = c(Schneider_2020 = .65, Naik_2020 = .8, McCarthy_2022 = .65, Pooled = .85), labels = labels, name = "Model") +
      scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1), expand = expansion(mult = .01)) +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, .5, 1), expand = expansion(mult = .01)) +
      annotate("label", x = .98, y = .03, label = caption, hjust = 1, vjust = 0,
        size = 2.8, family = "Arial", linewidth = 0, fill = scales::alpha("white", .5)) +
      coord_fixed() + labs(x = "False positive rate", y = "True positive rate", title = title) + theme08() +
      theme(panel.border = element_rect(colour = "grey35", fill = NA, linewidth = .28), axis.line = element_blank(),
        legend.key.width = grid::unit(14, "mm"))
  }
  b <- roc_plot("Hsu_2022", "Hsu\n(unprefixed HS + HC)")
  c <- roc_plot("Ring_2017", "Ring")
  composite <- patchwork::wrap_plots(heat, b, c, nrow = 1, widths = c(.85, 1, 1), guides = "collect") &
    theme(legend.position = "bottom")
  # Sensitivity heatmap: same models, prediction-time variants of the external data.
  sens_cols <- c(primary_subject_mean.Hsu_2022 = "Hsu\nunprefixed", hsu_all_timepoints_subject_mean.Hsu_2022 = "Hsu\nall aliases",
    external_prevalence_filter_subject_mean.Hsu_2022 = "Hsu\next. filter", primary_subject_mean.Ring_2017 = "Ring",
    external_prevalence_filter_subject_mean.Ring_2017 = "Ring\next. filter", ring_no_bacteria_k_subject_mean.Ring_2017 = "Ring\nno Bacteria_k")
  ps <- tables$performance[tables$performance$evaluation != "sensitivity_sample_level", ]
  ps$column <- paste(ps$evaluation, ps$study_id, sep = ".")
  ps <- ps[ps$column %in% names(sens_cols), ]
  ps$column <- factor(ps$column, levels = names(sens_cols))
  ps$model <- factor(ps$model, levels = rev(models))
  sens <- ggplot(ps, aes(column, model, fill = AUROC)) +
    geom_tile(colour = "white", linewidth = .4) +
    geom_tile(data = ps[ps$model == "Pooled", ], fill = NA, colour = "#202A30", linewidth = .6) +
    geom_text(aes(label = sprintf("%.2f", AUROC), colour = AUROC >= .80), size = 3.2) +
    geom_vline(xintercept = 3.5, colour = "#202A30", linewidth = .4) +
    scale_colour_manual(values = c(`FALSE` = "#202A30", `TRUE` = "white"), guide = "none") +
    auroc_fill() +
    scale_x_discrete(labels = sens_cols, position = "top") +
    scale_y_discrete(labels = labels) + labs(x = NULL, y = NULL) +
    theme08() + theme(axis.line = element_blank(), axis.ticks = element_blank(),
      legend.key.width = grid::unit(10, "mm"))
  list(F08A_external_AUROC = list(plot = heat, width = 3.4, height = 4.2),
    S08_sensitivity_AUROC = list(plot = sens, width = 8.5, height = 4.2),
    F08B_Hsu_ROC = list(plot = b, width = 4.4, height = 4.2),
    F08C_Ring_ROC = list(plot = c, width = 4.4, height = 4.2),
    F08ABC_external_validation = list(plot = composite, width = 280/25.4, height = 125/25.4))
}

export_plots08 <- function(plots, cfg) {
  for (name in names(plots)) {
    x <- plots[[name]]; stem <- file.path(cfg$out, "figures", name)
    ggplot2::ggsave(paste0(stem, ".png"), x$plot, width = x$width, height = x$height, dpi = 300, device = ragg::agg_png)
    ggplot2::ggsave(paste0(stem, ".pdf"), x$plot, width = x$width, height = x$height, device = grDevices::cairo_pdf)
    deck <- officer::read_pptx()
    size <- xml2::xml_find_first(deck$presentation$get(), "p:sldSz")
    xml2::xml_set_attrs(size, c(cx = sprintf("%.0f", x$width * 914400), cy = sprintf("%.0f", x$height * 914400)))
    deck <- officer::add_slide(deck, layout = "Blank", master = "Office Theme")
    deck <- officer::ph_with(deck, rvg::dml(ggobj = x$plot, editable = TRUE, fonts = list(sans = "Arial")),
      location = officer::ph_location(left = 0, top = 0, width = x$width, height = x$height))
    print(deck, target = paste0(stem, ".pptx"))
    entries <- utils::unzip(paste0(stem, ".pptx"), list = TRUE)$Name
    stopifnot(!any(grepl("^ppt/media/", entries)))
  }
}

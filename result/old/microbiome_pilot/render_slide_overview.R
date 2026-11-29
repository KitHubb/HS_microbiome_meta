#!/usr/bin/env Rscript
if (.Platform$OS.type == 'windows') Sys.setlocale('LC_CTYPE', 'Korean_Korea.utf8')
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub('^--file=', '', argv[grepl('^--file=', argv)][1]), winslash = '/')
here <- dirname(script)
source(file.path(here, 'hs_visualization_functions.R'))
obj <- readRDS(file.path(here, 'outputs/pilot_objects.rds'))

a <- obj$alpha$rarefied
aw <- obj$statistics$alpha_wilcox |>
  filter(metric == 'Shannon') |>
  mutate(group1 = 'HC', group2 = 'HS_case',
         y.position = vapply(study_id, function(s) max(a$Shannon[a$study_id == s]) * 1.12, numeric(1)),
         label = sprintf('p = %.3f; q = %.3f', p_value, q_value))
aw$study_id <- factor(aw$study_id, levels = levels(a$study_id))
lmm <- obj$statistics$alpha_lmm[obj$statistics$alpha_lmm$metric == 'Shannon', , drop = FALSE]
p_alpha <- ggplot(a, aes(model_group, Shannon, colour = model_group)) +
  geom_boxplot(width = .55, outlier.shape = NA, colour = 'black', linewidth = .4) +
  geom_point(position = position_jitter(width = .12, seed = 42), alpha = .65, size = 1.25) +
  facet_wrap(~study_id, nrow = 1) + scale_colour_manual(values = hs_group_colors) +
  ggpubr::stat_pvalue_manual(aw, label = 'label', xmin = 'group1', xmax = 'group2',
    y.position = 'y.position', tip.length = .01, bracket.size = .35, size = 3, inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(.02,.18))) +
  labs(x = NULL, y = 'Shannon', tag = 'A') + theme_hs(11) +
  theme(legend.position = 'none', plot.margin = margin(4,5,3,4))

c <- obj$composition
p_comp <- ggplot(c$group, aes(model_group, Abundance, fill = Genus)) +
  geom_col(width = .9) + facet_wrap(~study_id, nrow = 1) +
  scale_fill_manual(values = hs_taxa_colors(c$top), drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0,.01))) +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE)) +
  labs(x = NULL, y = 'Relative abundance', tag = 'B') + theme_hs(10) +
  theme(legend.position = 'bottom', legend.text = element_text(size = 6.5),
        plot.margin = margin(3,5,3,4))

fp <- function(p) ifelse(p < .001, '< 0.001', sprintf('= %.3f', p))
study_shapes <- c(Schneider_2020 = 16, Naik_2020 = 17, Lam_2021 = 15, McCarthy_2022 = 18)
gb <- obj$statistics$global_beta
bplots <- lapply(seq_along(gb), function(i) {
  b <- gb[[i]]; d <- b$data
  if (b$name == 'CLR adjusted') {
    label <- 'CLR-based Aitchison PCoA\nstudy-adjusted; visualization only'
  } else {
    st <- b$statistics
    display_name <- if (b$name == 'Aitchison') 'CLR-based Aitchison PCoA' else b$name
    label <- sprintf('%s\nPERMANOVA R² = %.3f; p %s\nPERMDISP p %s',
                     display_name, st$permanova_R2, fp(st$permanova_p), fp(st$permdisp_p))
  }
  ggplot(d, aes(Axis1, Axis2, colour = model_group, shape = study_id)) +
    geom_vline(xintercept = 0, colour = 'grey88') + geom_hline(yintercept = 0, colour = 'grey88') +
    stat_ellipse(aes(group = model_group), type = 'norm', level = .95, linewidth = .45, show.legend = FALSE) +
    geom_point(size = 1.55, alpha = .7) +
    annotate('text', x = -Inf, y = Inf, label = label, hjust = -.03, vjust = 1.05,
             size = 2.55, lineheight = .93) +
    scale_colour_manual(values = hs_group_colors) + scale_shape_manual(values = study_shapes) +
    labs(x = sprintf('%s1 (%.1f%%)', ifelse(b$name %in% c('Aitchison','CLR adjusted'),'Aitchison PCoA','PCoA'), b$axis_pct[1]),
         y = sprintf('%s2 (%.1f%%)', ifelse(b$name %in% c('Aitchison','CLR adjusted'),'Aitchison PCoA','PCoA'), b$axis_pct[2]),
         tag = if (i == 1) 'C.a' else letters[i]) +
    theme_hs(8) + theme(legend.position = 'none', aspect.ratio = 1,
      axis.title = element_text(size = 7), axis.text = element_text(size = 6.5),
      plot.tag = element_text(size = 11, face = 'bold'), plot.margin = margin(2,2,2,2))
})
p_beta <- wrap_plots(bplots, ncol = 2)

p_lmm <- ggplot() +
  annotate('text', x = 0, y = 0,
    label = sprintf('Pooled LMM: β = %.2f; p = %.3f; q = %.3f',
                    lmm$estimate_HS_minus_HC, lmm$p_value, lmm$q_value),
    hjust = 0, size = 3.3) + xlim(0,1) + ylim(-.2,.2) + theme_void()
overview <- (p_alpha / p_lmm / p_comp + plot_layout(heights = c(.78,.10,1.12))) | p_beta
overview <- overview + plot_layout(widths = c(1.15,1))
ggsave(file.path(here, 'outputs/slide_microbiome_overview.png'), overview,
       width = 13, height = 6.1, dpi = 220, bg = 'white')

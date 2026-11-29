#!/usr/bin/env Rscript
if (.Platform$OS.type == 'windows') Sys.setlocale('LC_CTYPE', 'Korean_Korea.utf8')
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub('^--file=', '', argv[grepl('^--file=', argv)][1]), winslash = '/')
here <- dirname(script); root <- normalizePath(file.path(here, '../..'), winslash = '/')
source(file.path(here, 'hs_visualization_functions.R'))
out <- file.path(here, 'outputs')

fp <- function(p) ifelse(p < .001, '< 0.001', sprintf('= %.3f', p))

ordination_one <- function(x, md, group_col, distance_name, study_name) {
  zr <- min(x[x > 0]) / 2
  clr <- log(x + zr); clr <- clr - rowMeans(clr)
  di <- switch(distance_name,
    `Bray-Curtis` = vegan::vegdist(x, method = 'bray'),
    Jaccard = vegan::vegdist(x, method = 'jaccard', binary = TRUE),
    Aitchison = stats::dist(clr))
  f <- stats::as.formula(paste('di ~', group_col))
  pe <- vegan::adonis2(f, data = md, permutations = 9999, by = 'margin')
  g <- md[[group_col]]
  bd <- vegan::betadisper(di, g, type = 'centroid', bias.adjust = TRUE)
  pd <- vegan::permutest(bd, permutations = 9999)
  po <- ape::pcoa(di, correction = 'lingoes'); corrected <- !is.null(po$vectors.cor)
  co <- if (corrected) po$vectors.cor[,1:2,drop=FALSE] else po$vectors[,1:2,drop=FALSE]
  eig <- if (corrected) po$values$Rel_corr_eig[1:2] else po$values$Relative_eig[1:2]
  colnames(co) <- c('Axis1','Axis2')
  list(data = cbind(md, co), pct = 100 * eig,
       R2 = pe[group_col,'R2'], p = pe[group_col,'Pr(>F)'],
       dp = pd$tab[1,'Pr(>F)'], study = study_name, distance = distance_name)
}

plot_one <- function(b, group_col, cols, tag) {
  d <- b$data
  ggplot(d, aes(x = Axis1, y = Axis2, colour = .data[[group_col]])) +
    geom_vline(xintercept = 0, colour = 'grey88') + geom_hline(yintercept = 0, colour = 'grey88') +
    stat_ellipse(aes(group = .data[[group_col]]), type = 'norm', level = .95,
                 linewidth = .38, show.legend = FALSE, na.rm = TRUE) +
    geom_point(size = 1.65, alpha = .78) +
    annotate('text', x = -Inf, y = Inf,
      label = sprintf('%s\n%s | R² %.3f\nPERMANOVA p %s\nPERMDISP p %s',
                      gsub('_',' ',b$study), b$distance, b$R2, fp(b$p), fp(b$dp)),
      hjust = -.02, vjust = 1.04, size = 3.0, lineheight = .88) +
    scale_colour_manual(values = cols) +
    labs(x = sprintf('%s1 (%.1f%%)', ifelse(b$distance == 'Aitchison','Aitchison PCoA','PCoA'), b$pct[1]),
         y = sprintf('%s2 (%.1f%%)', ifelse(b$distance == 'Aitchison','Aitchison PCoA','PCoA'), b$pct[2]), tag = tag) +
    theme_hs(9.5) + theme(legend.position = 'bottom', aspect.ratio = 1,
      legend.text = element_text(size = 9),
      axis.title = element_text(size = 8.5), axis.text = element_text(size = 7.5),
      plot.tag = element_text(size = 12.5, face = 'bold'), plot.margin = margin(3,3,3,3))
}

# Four-study HS case versus HC.
obj <- readRDS(file.path(out, 'pilot_objects.rds'))
sr <- obj$statistics$subject_relative
taxa <- setdiff(names(sr), c('study_id','subject_uid','model_group'))
studies <- unique(as.character(sr$study_id))
distances <- c('Bray-Curtis','Jaccard','Aitchison')
res2 <- list(); plots2 <- list(); k <- 0
for (st in studies) for (di in distances) {
  k <- k + 1; d <- sr[sr$study_id == st,,drop=FALSE]
  b <- ordination_one(as.matrix(d[,taxa,drop=FALSE]), d[,c('study_id','subject_uid','model_group')],
                       'model_group', di, st)
  res2[[k]] <- data.frame(study_id=st,distance=di,n=nrow(d),R2=b$R2,p=b$p,permdisp_p=b$dp)
  plots2[[k]] <- plot_one(b,'model_group',c(HC='#1F78B4',HS_case='#E31A1C'),
                          paste0(LETTERS[ceiling(k/3)],'.',letters[(k-1)%%3+1]))
}
fig2 <- wrap_plots(plots2, ncol = 3, guides = 'collect') & theme(legend.position = 'bottom')
ggsave(file.path(out,'beta_studywise_hs_vs_hc.png'), fig2, width=13, height=8.1, dpi=220, bg='white')
write.table(bind_rows(res2),file.path(out,'beta_studywise_hs_vs_hc.tsv'),sep='\t',quote=FALSE,row.names=FALSE)

# Three-group analysis in studies containing HC, HSN and HSL.
input <- file.path(root, '05_ppt/04_final_tables')
counts0 <- read.delim(file.path(input,'combined_all_genus_counts.tsv'),check.names=FALSE)
md0 <- read.delim(file.path(input,'combined_all_sample_metadata.tsv'),check.names=FALSE)
rownames(counts0) <- counts0$sample_uid; counts0$sample_uid <- NULL
st3 <- c('Schneider_2020','Lam_2021','McCarthy_2022')
md <- md0 |> filter(study_id %in% st3, sampling_method=='Swab', is_biological,
                    analysis_group %in% c('HC','HSL','HSN'), genus_library_size>=1000)
md$study_id <- factor(md$study_id,levels=st3); md$analysis_group <- factor(md$analysis_group,levels=c('HC','HSN','HSL'))
x <- as.matrix(counts0[md$sample_uid,,drop=FALSE]); storage.mode(x)<-'double'; x <- x[,colSums(x)>0,drop=FALSE]
rel <- x/rowSums(x)
long <- cbind(sample_uid=rownames(rel),as.data.frame(rel,check.names=FALSE)) |>
  pivot_longer(-sample_uid,names_to='Genus',values_to='Abundance') |>
  left_join(md[,c('sample_uid','study_id','subject_uid','analysis_group')],by='sample_uid')
sr3 <- long |> group_by(study_id,subject_uid,analysis_group,Genus) |>
  summarise(Abundance=mean(Abundance),.groups='drop') |> pivot_wider(names_from=Genus,values_from=Abundance,values_fill=0)
taxa3 <- setdiff(names(sr3),c('study_id','subject_uid','analysis_group'))
res3 <- list(); plots3 <- list(); k <- 0
for (st in st3) for (di in distances) {
  k <- k + 1; d <- sr3[sr3$study_id == st,,drop=FALSE]
  b <- ordination_one(as.matrix(d[,taxa3,drop=FALSE]), d[,c('study_id','subject_uid','analysis_group')],
                       'analysis_group', di, st)
  res3[[k]] <- data.frame(study_id=st,distance=di,n=nrow(d),R2=b$R2,p=b$p,permdisp_p=b$dp)
  plots3[[k]] <- plot_one(b,'analysis_group',c(HC='#1F78B4',HSN='#FDBF6F',HSL='#E31A1C'),
                          paste0(LETTERS[ceiling(k/3)],'.',letters[(k-1)%%3+1]))
}
fig3 <- wrap_plots(plots3,ncol=3,guides='collect') & theme(legend.position = 'bottom')
ggsave(file.path(out,'beta_studywise_three_group.png'),fig3,width=13,height=6.2,dpi=220,bg='white')
write.table(bind_rows(res3),file.path(out,'beta_studywise_three_group.tsv'),sep='\t',quote=FALSE,row.names=FALSE)

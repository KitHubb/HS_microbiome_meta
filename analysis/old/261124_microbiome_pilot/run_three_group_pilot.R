#!/usr/bin/env Rscript
if (.Platform$OS.type == 'windows') Sys.setlocale('LC_CTYPE', 'Korean_Korea.utf8')
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(patchwork) })
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub('^--file=', '', argv[grepl('^--file=', argv)][1]), winslash = '/')
here <- dirname(script); root <- normalizePath(file.path(here,'../..'), winslash = '/')
source(file.path(here, 'hs_visualization_functions.R'))
out <- file.path(here, 'outputs'); input <- file.path(root, '05_ppt/04_final_tables')
counts0 <- read.delim(file.path(input, 'combined_all_genus_counts.tsv'), check.names = FALSE)
md0 <- read.delim(file.path(input, 'combined_all_sample_metadata.tsv'), check.names = FALSE)
rownames(counts0) <- counts0$sample_uid; counts0$sample_uid <- NULL
keep_studies <- c('Schneider_2020','Lam_2021','McCarthy_2022')
md <- md0 |> filter(study_id %in% keep_studies, sampling_method == 'Swab', is_biological,
                    analysis_group %in% c('HC','HSL','HSN'), genus_library_size >= 1000)
md$study_id <- factor(md$study_id, levels = keep_studies)
md$analysis_group <- factor(md$analysis_group, levels = c('HC','HSN','HSL'))
counts <- as.matrix(counts0[md$sample_uid, , drop = FALSE]); storage.mode(counts) <- 'integer'
counts <- counts[, colSums(counts) > 0, drop = FALSE]
stopifnot(all(rowSums(counts) == md$genus_library_size))

set.seed(42); depth <- min(rowSums(counts)); rare <- vegan::rrarefy(counts, sample = depth)
alpha <- cbind(md, Shannon = vegan::diversity(rare, 'shannon'),
               Simpson = vegan::diversity(rare, 'simpson'), Observed_genera = rowSums(rare > 0))
subject_alpha <- alpha |> group_by(study_id, subject_uid, analysis_group) |>
  summarise(across(c(Shannon, Simpson, Observed_genera), mean), .groups = 'drop')
kw <- subject_alpha |> group_by(study_id) |> summarise(
  n_subjects = n(), p_value = kruskal.test(Shannon ~ analysis_group)$p.value, .groups = 'drop')
pairwise <- bind_rows(lapply(levels(md$study_id), function(st) {
  d <- filter(subject_alpha, study_id == st)
  pw <- pairwise.wilcox.test(d$Shannon, d$analysis_group, p.adjust.method = 'BH', exact = FALSE)$p.value
  as.data.frame(as.table(pw), responseName = 'p_adjusted') |> filter(!is.na(p_adjusted)) |>
    transmute(study_id = st, group1 = Var1, group2 = Var2, p_adjusted)
}))
lmm <- lmerTest::lmer(Shannon ~ analysis_group + study_id + (1|subject_uid), data = alpha, REML = FALSE)
lmm_p <- as.numeric(as.data.frame(anova(lmm, type = 3))['analysis_group','Pr(>F)'])

relative <- counts / rowSums(counts)
long <- cbind(sample_uid = rownames(relative), as.data.frame(relative, check.names = FALSE)) |>
  pivot_longer(-sample_uid, names_to = 'Genus', values_to = 'Abundance') |>
  left_join(md[,c('sample_uid','study_id','subject_uid','analysis_group')], by = 'sample_uid')
subject_taxa <- long |> group_by(study_id, analysis_group, subject_uid, Genus) |>
  summarise(Abundance = mean(Abundance), .groups = 'drop')
comp <- subject_taxa |> group_by(study_id, analysis_group, Genus) |>
  summarise(Abundance = mean(Abundance), .groups = 'drop')
top <- comp |> group_by(Genus) |> summarise(m = mean(Abundance), .groups = 'drop') |>
  arrange(desc(m)) |> slice_head(n = 12) |> pull(Genus)
comp$Genus[!comp$Genus %in% top] <- 'Other'
comp <- comp |> group_by(study_id, analysis_group, Genus) |> summarise(Abundance = sum(Abundance), .groups = 'drop')
comp$Genus <- factor(comp$Genus, levels = c(top,'Other'))

subject_rel <- long |> group_by(study_id, analysis_group, subject_uid, Genus) |>
  summarise(Abundance = mean(Abundance), .groups = 'drop') |>
  pivot_wider(names_from = Genus, values_from = Abundance, values_fill = 0)
bmd <- subject_rel[,c('study_id','subject_uid','analysis_group')]
bx <- as.matrix(subject_rel[,setdiff(names(subject_rel),c('study_id','subject_uid','analysis_group')),drop=FALSE])
zr <- min(bx[bx > 0]) / 2; clr <- log(bx + zr); clr <- clr - rowMeans(clr)
dists <- list(`Bray-Curtis` = vegan::vegdist(bx,'bray'),
              Jaccard = vegan::vegdist(bx,'jaccard',binary=TRUE), Aitchison = dist(clr))
perm <- permute::how(nperm = 9999, blocks = bmd$study_id)
beta <- lapply(names(dists), function(nm) {
  di <- dists[[nm]]
  pe <- vegan::adonis2(di ~ study_id + analysis_group, data = bmd, permutations = perm, by = 'margin')
  bd <- vegan::betadisper(di, bmd$analysis_group, type = 'centroid', bias.adjust = TRUE)
  pd <- vegan::permutest(bd, permutations = perm)
  po <- ape::pcoa(di, correction = 'lingoes'); corrected <- !is.null(po$vectors.cor)
  co <- if(corrected) po$vectors.cor[,1:2] else po$vectors[,1:2]
  eig <- if(corrected) po$values$Rel_corr_eig[1:2] else po$values$Relative_eig[1:2]
  colnames(co) <- c('Axis1','Axis2')
  list(name=nm,data=cbind(bmd,co),axis_pct=100*eig,statistics=data.frame(distance=nm,
    R2=pe['analysis_group','R2'],F=pe['analysis_group','F'],p=pe['analysis_group','Pr(>F)'],
    permdisp_F=pd$tab[1,'F'],permdisp_p=pd$tab[1,'Pr(>F)']))
}); names(beta) <- names(dists)
design <- model.matrix(~analysis_group, bmd)
adj <- t(limma::removeBatchEffect(t(clr), batch=bmd$study_id, design=design))
pc <- prcomp(adj); pct <- 100*pc$sdev[1:2]^2/sum(pc$sdev^2)
beta$`CLR adjusted` <- list(name='CLR adjusted',data=cbind(bmd,Axis1=pc$x[,1],Axis2=pc$x[,2]),axis_pct=pct,
                            statistics=beta$Aitchison$statistics)
beta_stats <- bind_rows(lapply(beta[1:3], `[[`, 'statistics'))

cols <- c(HC='#1F78B4', HSN='#FDBF6F', HSL='#E31A1C')
shapes <- c(Schneider_2020=16,Lam_2021=15,McCarthy_2022=18)
kw_plot <- kw |> mutate(study_id=factor(study_id,levels=keep_studies),
                        label=sprintf('Kruskal–Wallis p = %.3f',p_value), y=Inf)
p_a <- ggplot(subject_alpha,aes(analysis_group,Shannon,colour=analysis_group))+
  geom_boxplot(colour='black',outlier.shape=NA,width=.55)+geom_point(position=position_jitter(width=.11,seed=42),alpha=.7,size=1.4)+
  facet_wrap(~study_id,nrow=1)+geom_text(data=kw_plot,aes(x=2,y=y,label=label),inherit.aes=FALSE,vjust=1.3,size=3)+
  scale_colour_manual(values=cols)+scale_y_continuous(expand=expansion(mult=c(.02,.16)))+
  labs(x=NULL,y='Shannon',tag='A')+theme_hs(10)+theme(legend.position='none')
p_lmm <- ggplot()+annotate('text',x=0,y=0,label=sprintf('Pooled LMM overall group effect: p = %.3f',lmm_p),hjust=0,size=3.2)+
  xlim(0,1)+ylim(-.2,.2)+theme_void()
p_b <- ggplot(comp,aes(analysis_group,Abundance,fill=Genus))+geom_col(width=.9)+facet_wrap(~study_id,nrow=1)+
  scale_fill_manual(values=hs_taxa_colors(top),drop=FALSE)+scale_y_continuous(labels=scales::label_percent(),expand=expansion(mult=c(0,.01)))+
  guides(fill=guide_legend(nrow=3,byrow=TRUE))+labs(x=NULL,y='Relative abundance',tag='B')+theme_hs(9)+
  theme(legend.position='bottom',legend.text=element_text(size=6.2))
fp <- function(p) ifelse(p<.001,'< 0.001',sprintf('= %.3f',p))
bp <- lapply(seq_along(beta),function(i){b<-beta[[i]];d<-b$data
  lab<-if(b$name=='CLR adjusted')'CLR-based Aitchison PCoA\nstudy-adjusted; visualization only' else sprintf('%s\nPERMANOVA R² = %.3f; p %s\nPERMDISP p %s',ifelse(b$name=='Aitchison','CLR-based Aitchison PCoA',b$name),b$statistics$R2,fp(b$statistics$p),fp(b$statistics$permdisp_p))
  ggplot(d,aes(Axis1,Axis2,colour=analysis_group,shape=study_id))+geom_vline(xintercept=0,colour='grey88')+geom_hline(yintercept=0,colour='grey88')+
    stat_ellipse(aes(group=analysis_group),type='norm',level=.95,linewidth=.4,show.legend=FALSE)+geom_point(size=1.5,alpha=.72)+
    annotate('text',x=-Inf,y=Inf,label=lab,hjust=-.03,vjust=1.05,size=2.5,lineheight=.93)+scale_colour_manual(values=cols)+scale_shape_manual(values=shapes)+
    labs(x=sprintf('%s1 (%.1f%%)',ifelse(b$name %in% c('Aitchison','CLR adjusted'),'Aitchison PCoA','PCoA'),b$axis_pct[1]),
         y=sprintf('%s2 (%.1f%%)',ifelse(b$name %in% c('Aitchison','CLR adjusted'),'Aitchison PCoA','PCoA'),b$axis_pct[2]),tag=if(i==1)'C.a' else letters[i])+
    theme_hs(8)+theme(legend.position='none',aspect.ratio=1,axis.title=element_text(size=7),axis.text=element_text(size=6.5),plot.tag=element_text(size=11,face='bold'),plot.margin=margin(2,2,2,2))})
p_c <- wrap_plots(bp,ncol=2)
fig <- (p_a/p_lmm/p_b+plot_layout(heights=c(.78,.10,1.12)))|p_c
fig <- fig+plot_layout(widths=c(1.15,1))
ggsave(file.path(out,'slide_three_group_overview.png'),fig,width=13,height=6.1,dpi=220,bg='white')
write.table(subject_alpha,file.path(out,'three_group_alpha_subject.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(kw,file.path(out,'three_group_alpha_kruskal.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(pairwise,file.path(out,'three_group_alpha_pairwise_wilcoxon.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(beta_stats,file.path(out,'three_group_beta_permanova_permdisp.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
cat('Three-group pilot complete:',nrow(md),'samples,',dplyr::n_distinct(md$subject_uid),'subjects, depth',depth,'\n')

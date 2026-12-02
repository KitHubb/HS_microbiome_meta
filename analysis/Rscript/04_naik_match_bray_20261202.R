args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
out <- file.path(root, "result/04_basic_analysis/naik_match_bray_20261202")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(phyloseq))
suppressPackageStartupMessages(library(ggplot2))
if (length(args) < 2 || args[2] == "extract") {
  p <- readRDS(file.path(root, "result/03_decontamination/phyloseq/phy_Naik_2020_decontam.rds"))
  m <- data.frame(sample_data(p), check.names = FALSE)
  p <- prune_samples(m$control_type == "true", p)
  m <- data.frame(sample_data(p), check.names = FALSE)
  x <- as(otu_table(p), "matrix")
  if (!taxa_are_rows(p)) x <- t(x)
  tax <- data.frame(tax_table(p), check.names = FALSE)
  # Mapping only for comparison to the eight historical genus labels in Fig. 1a.
  # Original taxonomy remains unchanged.
  major <- c("Corynebacterium", "Cutibacterium", "Staphylococcus", "Anaerococcus", "Finegoldia", "Peptoniphilus", "Prevotella", "Porphyromonas")
  genus <- sub("_.*$", "", tax$Genus)
  bins <- ifelse(genus %in% major, genus, "Other")
  z <- t(rowsum(x, bins))
  z <- z / rowSums(z)
  stopifnot(nrow(z) == 68, max(abs(rowSums(z)-1)) < 1e-12)
  tab <- cbind(m[rownames(z), c("sample_uid", "subject_id", "group", "body_site_harmonized")], z)
  write.table(tab, file.path(out, "local_compositions.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
} else {
  a <- read.delim(file.path(out,"per_bar_summary.tsv"))
  d <- rbind(data.frame(a[,c("site","bar_id")], comparison="Within (assigned)",distance=a$within),
             data.frame(a[,c("site","bar_id")], comparison="Between (median)",distance=a$between_median),
             data.frame(a[,c("site","bar_id")], comparison="Between (nearest)",distance=a$between_min))
  d$comparison <- factor(d$comparison, levels=c("Within (assigned)","Between (nearest)","Between (median)"))
  d$site <- factor(d$site, levels=c("Ic","Gc","Ax","Im"), labels=c("Inguinal crease","Gluteal crease","Axilla","Inframammary"))
  p <- ggplot(d,aes(comparison,distance,fill=comparison)) +
    geom_line(aes(group=bar_id),colour="grey75",linewidth=.25,alpha=.6) +
    geom_boxplot(width=.45,outlier.shape=NA,alpha=.8,linewidth=.4) +
    geom_point(size=1.3,shape=21,stroke=.25,position=position_jitter(width=.035,height=0,seed=42)) +
    facet_wrap(~site,nrow=1) +
    scale_fill_manual(values=c("#007CAA","#9FD6E5","#494999")) +
    scale_x_discrete(labels=c("Within","Nearest\nbetween","Median\nbetween")) +
    scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.2)) +
    labs(x=NULL,y="Bray-Curtis dissimilarity") +
    theme_classic(base_size=11,base_family="Arial") +
    theme(legend.position="none",strip.background=element_blank(),strip.text=element_text(face="bold"),axis.line=element_line(linewidth=.35))
  # ragg on this Windows installation needs an ASCII absolute output path.
  png_tmp <- tempfile("naik_bray_",tmpdir="C:/Users/Public/Documents/ESTsoft/CreatorTemp",fileext=".png")
  ragg::agg_png(png_tmp,width=12,height=4,units="in",res=300,background="white")
  print(p)
  dev.off()
  stopifnot(file.copy(png_tmp,file.path(out,"within_between.png"),overwrite=TRUE))
  ggsave(file.path(out,"within_between.pdf"),p,width=12,height=4,device=cairo_pdf)
  f <- read.delim(file.path(out,"digitized_compositions.tsv"))
  l <- read.delim(file.path(out,"local_compositions.tsv"))
  bins <- c("Corynebacterium","Cutibacterium","Staphylococcus","Anaerococcus","Finegoldia","Peptoniphilus","Prevotella","Porphyromonas","Other")
  x <- rbind(as.matrix(f[,bins]),as.matrix(l[,bins]))
  rownames(x) <- c(f$bar_id,l$sample_uid)
  dd <- as.matrix(vegan::vegdist(x,method="bray"))
  pairs <- read.delim(file.path(out,"all_pairs_bray_curtis.tsv"))
  check <- dd[cbind(match(pairs$bar_id,rownames(dd)),match(pairs$candidate_uid,colnames(dd)))]
  stopifnot(max(abs(check-pairs$bray_curtis))<1e-12)
  writeLines(paste("Independent vegan::vegdist validation; all 4624 cross-source pairs; max error:",max(abs(check-pairs$bray_curtis))),file.path(out,"validation.txt"))
}

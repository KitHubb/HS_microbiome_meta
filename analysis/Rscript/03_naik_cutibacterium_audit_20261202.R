# Read-only audit of the existing Naik prevalence sweep; no threshold replacement.
suppressPackageStartupMessages(library(phyloseq))
suppressPackageStartupMessages(library(decontam))
out <- 'result/03_decontamination/naik_cutibacterium_audit_20261202'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
p0 <- readRDS('result/02_preprocessing/phyloseq/phy_Naik_2020_filtered.rds')
m0 <- data.frame(sample_data(p0),check.names=FALSE)
p <- prune_samples(m0$control_type %in% c('true','NC') & sample_sums(p0)>0,p0)
p <- prune_taxa(taxa_sums(p)>0,p)
m <- data.frame(sample_data(p),check.names=FALSE)
x <- as(otu_table(p),'matrix'); if(taxa_are_rows(p))x<-t(x)
nc <- m$control_type=='NC'
scores <- decontam::isContaminant(x, method='prevalence',neg=nc,threshold=.5)
tax <- data.frame(tax_table(p),check.names=FALSE)
scores$feature_id <- rownames(scores)
scores$Genus <- tax[scores$feature_id,'Genus']
scores$Species <- tax[scores$feature_id,'Species']
scores$biological_reads <- colSums(x[!nc,,drop=FALSE])[scores$feature_id]
scores$NC_reads <- colSums(x[nc,,drop=FALSE])[scores$feature_id]
scores$biological_positive <- colSums(x[!nc,,drop=FALSE]>0)[scores$feature_id]
scores$NC_positive <- colSums(x[nc,,drop=FALSE]>0)[scores$feature_id]
scores$biological_n <- sum(!nc);scores$NC_n <- sum(nc)
cuti <- grepl('^Cutibacterium(_|$)',scores$Genus)
existing <- readRDS('result/03_decontamination/phyloseq/phy_Naik_2020_decontam.rds')
actual_removed <- setdiff(taxa_names(p0),taxa_names(existing))
stopifnot(setequal(scores$feature_id[scores$contaminant],actual_removed), length(actual_removed)==27)
thresholds <- sort(unique(c(seq(.1,.9,.1),.01,.05)))
summary <- do.call(rbind,lapply(thresholds,function(t){
  s<-decontam::isContaminant(x,method='prevalence',neg=nc,threshold=t)
  flag<-s$contaminant
  data.frame(threshold=t,removed_ASVs=sum(flag),biological_reads_retained_pct=100*sum(scores$biological_reads[!flag])/sum(scores$biological_reads),
             NC_reads_retained_pct=100*sum(scores$NC_reads[!flag])/sum(scores$NC_reads),
             cuti_total_ASVs=sum(cuti),cuti_removed_ASVs=sum(cuti&flag),
             cuti_biological_reads_before=sum(scores$biological_reads[cuti]),
             cuti_biological_reads_removed=sum(scores$biological_reads[cuti&flag]),
             cuti_biological_reads_retained_pct=100*sum(scores$biological_reads[cuti&!flag])/sum(scores$biological_reads[cuti]),
             cuti_NC_reads_removed=sum(scores$NC_reads[cuti&flag]))
}))
write.table(scores,file.path(out,'all_ASV_scores.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(scores[cuti,],file.path(out,'Cutibacterium_ASV_scores.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(summary,file.path(out,'threshold_summary.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(c('Existing 0.5 removal set exactly reproduced (27 ASVs).',paste('Biological samples:',sum(!nc),'Nonzero NC:',sum(nc)),capture.output(sessionInfo())),file.path(out,'validation.txt'))
print(summary)
print(scores[cuti,c('feature_id','Genus','Species','p','contaminant','biological_reads','NC_reads','biological_positive','NC_positive')])
cat('Minimum finite Cutibacterium score:',min(scores$p[cuti],na.rm=TRUE),'\n')
writeLines(deparse(decontam:::.is_contaminant),file.path(out,'decontam_implementation.txt'))
ci <- scores$feature_id[cuti]
per_sample <- data.frame(sample_id=rownames(x),sample_uid=m$sample_uid,group=m$group,body_site=m$body_site_harmonized,
                         total_reads=rowSums(x),cuti_reads_before=rowSums(x[,ci,drop=FALSE]),
                         cuti_reads_after_05=rowSums(x[,scores$feature_id[cuti & !scores$contaminant],drop=FALSE]))
write.table(per_sample,file.path(out,'Cutibacterium_sample_reads.tsv'),sep='\t',quote=FALSE,row.names=FALSE)

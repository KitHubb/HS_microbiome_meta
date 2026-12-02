# Run from the 04_Analysis project directory. No changes to historical 03-08 inputs.
# User-approved prevalence threshold: 0.4 (2026-12-02).
suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
})
stopifnot(requireNamespace('clue', quietly=TRUE), requireNamespace('vegan', quietly=TRUE))
set.seed(42)
threshold <- 0.4
project_root <- '.' # Relative paths avoid Windows locale corruption of the Korean root.
out <- file.path(project_root, 'result/99_Naik_metadata_matching')
dir.create(file.path(out, 'phyloseq'), recursive=TRUE, showWarnings=FALSE)
write_tsv <- function(x, name) write.table(x, file.path(out, name), sep='\t', quote=FALSE, row.names=FALSE, na='NA', fileEncoding='UTF-8')
input <- c(preprocessed='result/02_preprocessing/phyloseq/phy_Naik_2020_filtered.rds',
           historical_05='result/03_decontamination/phyloseq/phy_Naik_2020_decontam.rds',
           digitized='result/04_basic_analysis/naik_match_bray_20261202/digitized_compositions.tsv',
           historical_candidates='data/metadata/naik_figure_status_candidates_20261130.tsv',
           historical_profiles='result/04_basic_analysis/naik_match_bray_20261202/local_compositions.tsv')
hash_before <- tools::md5sum(input)
p0 <- readRDS(input['preprocessed'])
old <- readRDS(input['historical_05'])
m0 <- data.frame(sample_data(p0), check.names=FALSE)
pfit <- prune_samples(m0$control_type %in% c('true', 'NC') & sample_sums(p0)>0, p0)
pfit <- prune_taxa(taxa_sums(pfit)>0, pfit)
mf <- data.frame(sample_data(pfit), check.names=FALSE)
x <- as(otu_table(pfit), 'matrix')
if (taxa_are_rows(pfit)) x <- t(x)
score <- decontam::isContaminant(x, method='prevalence', neg=mf$control_type=='NC', threshold=threshold)
score$feature_id <- rownames(score)
tax <- data.frame(tax_table(pfit), check.names=FALSE)
score$Genus <- tax[score$feature_id, 'Genus']
score$Species <- tax[score$feature_id, 'Species']
score$biological_reads <- colSums(x[mf$control_type=='true',,drop=FALSE])[score$feature_id]
score$NC_reads <- colSums(x[mf$control_type=='NC',,drop=FALSE])[score$feature_id]
score$removed_04 <- score$contaminant
score$removed_05 <- !is.na(score$p) & score$p < 0.5
stopifnot(setequal(score$feature_id[score$removed_05], setdiff(taxa_names(p0), taxa_names(old))))
p04 <- prune_taxa(!taxa_names(p0) %in% score$feature_id[score$removed_04], p0)
stopifnot(nsamples(p04)==83, ntaxa(p04)==2416, sum(score$removed_04)==25,
          identical(sample_names(p04), sample_names(p0)))
write_tsv(score, 'decontam_ASV_scores.tsv')
write_tsv(score[score$removed_04 != score$removed_05,], 'ASVs_restored_vs_05.tsv')
cuti <- grepl('^Cutibacterium(_|$)', score$Genus)
qc <- do.call(rbind, lapply(c(.5, threshold), function(t) {
  flag <- !is.na(score$p) & score$p < t
  data.frame(threshold=t, all_samples=nsamples(p0), biological_samples=sum(mf$control_type=='true'),
             nonzero_NC=sum(mf$control_type=='NC'), removed_ASVs=sum(flag), retained_ASVs=ntaxa(p0)-sum(flag),
             biological_reads=sum(score$biological_reads[!flag]), NC_reads=sum(score$NC_reads[!flag]),
             Cuti_reads=sum(score$biological_reads[cuti & !flag]),
             Cuti_retained_pct=100*sum(score$biological_reads[cuti & !flag])/sum(score$biological_reads[cuti]))
}))
write_tsv(qc, 'decontam_summary.tsv')

# Nine mutually exclusive categories: eight historical genera plus Other.
# Suffix removal is ONLY for comparison to the publication; original taxonomy is preserved.
bins <- c('Corynebacterium','Cutibacterium','Staphylococcus','Anaerococcus','Finegoldia','Peptoniphilus','Prevotella','Porphyromonas','Other')
profiles <- function(p) {
  m <- data.frame(sample_data(p), check.names=FALSE)
  p <- prune_samples(m$control_type=='true', p)
  m <- data.frame(sample_data(p), check.names=FALSE)
  z <- as(otu_table(p), 'matrix')
  if (!taxa_are_rows(p)) z <- t(z)
  genus <- sub('_.*$', '', data.frame(tax_table(p), check.names=FALSE)$Genus)
  cat <- ifelse(!is.na(genus) & genus %in% bins, genus, 'Other')
  z <- t(rowsum(z, cat))[,bins,drop=FALSE]
  stopifnot(all(rowSums(z)>0))
  z <- z/rowSums(z)
  cbind(m[rownames(z),c('sample_uid','subject_id','group','body_site_harmonized')], z)
}
l04 <- profiles(p04)
l05 <- profiles(old)
stopifnot(identical(l04$sample_uid,l05$sample_uid), nrow(l04)==68)
historical_profiles <- read.delim(input['historical_profiles'], check.names=FALSE)
stopifnot(max(abs(as.matrix(l05[,bins])-as.matrix(historical_profiles[match(l05$sample_uid,historical_profiles$sample_uid),bins]))) < 1e-12)
write_tsv(l04, 'local_compositions_04.tsv')
write_tsv(l05, 'local_compositions_05.tsv')
f <- read.delim(input['digitized'], check.names=FALSE)
old_candidates <- read.delim(input['historical_candidates'], check.names=FALSE)
f$original_group <- ifelse(f$figure_status=='HV','HC','HS')
stopifnot(all(f$figure_status %in% c('HV','HS(A)','HS(U)')))
f$predicted_group <- c('HV'='HC','HS(A)'='HSL','HS(U)'='HSN')[f$figure_status]
site_map <- c(Ic='Groin', Gc='Gluteal', Ax='Axilla', Im='Inframammary')
f$site_local <- unname(site_map[f$site])
local_group <- ifelse(l04$group=='HC','HC','HS')
eligible <- outer(f$site_local,l04$body_site_harmonized,'==') & outer(f$original_group,local_group,'==')
stopifnot(sum(eligible)==676, all(table(f$site)==17), all(table(l04$body_site_harmonized)==17))
write_tsv(f, 'digitized_compositions.tsv')
old_idx <- match(f$local_sample_uid,l04$sample_uid)
stopifnot(!anyNA(old_idx), !anyDuplicated(old_idx), all(eligible[cbind(seq_len(68),old_idx)]))

distances <- function(local) {
  z <- rbind(as.matrix(f[,bins]),as.matrix(local[,bins]))
  d <- as.matrix(vegan::vegdist(z,method='bray'))[seq_len(68),68+seq_len(68)]
  # Independent normalized L1 verification of every cross-source distance.
  manual <- sapply(seq_len(68),function(j) rowSums(abs(sweep(as.matrix(f[,bins]),2,as.numeric(local[j,bins]),'-')))/2)
  stopifnot(max(abs(d-manual))<1e-12)
  d
}
d04 <- distances(l04)
d05 <- distances(l05)
assign_blockwise <- function(d) {
  ix <- integer(68)
  gap <- numeric(68)
  for (block in unique(paste(f$site,f$original_group))) {
    rows <- which(paste(f$site,f$original_group)==block)
    cols <- which(eligible[rows[1],])
    stopifnot(length(rows)==length(cols),all(eligible[rows,cols]))
    cost <- d[rows,cols,drop=FALSE]
    pick <- as.integer(clue::solve_LSAP(cost))
    ix[rows] <- cols[pick]
    best <- sum(cost[cbind(seq_along(rows),pick)])
    # Cost increase of the best complete assignment that excludes this particular pair.
    # A zero gap denotes equally good complete assignments, not a validated identity.
    for (k in seq_along(rows)) {
      alt <- cost
      alt[k,pick[k]] <- 100
      ap <- as.integer(clue::solve_LSAP(alt))
      gap[rows[k]] <- sum(alt[cbind(seq_along(rows),ap)])-best
    }
  }
  stopifnot(!anyDuplicated(ix),all(eligible[cbind(seq_len(68),ix)]),all(gap>=-1e-10))
  list(index=ix, gap=pmax(0,gap))
}
a04 <- assign_blockwise(d04)
a05 <- assign_blockwise(d05)
per_bar <- function(d,idx,scenario,gap=rep(NA_real_,68)) {
  do.call(rbind,lapply(seq_len(68),function(i) {
    other <- which(eligible[i,] & seq_len(68)!=idx[i])
    near <- other[which.min(d[i,other])]
    data.frame(scenario=scenario,bar_id=f$bar_id[i],site=f$site[i],figure_status=f$figure_status[i],
               predicted_group=f$predicted_group[i],sample_uid=l04$sample_uid[idx[i]],subject_id=l04$subject_id[idx[i]],
               within=d[i,idx[i]],between_min=d[i,near],between_median=median(d[i,other]),
               nearest_other_uid=l04$sample_uid[near],rank=1+sum(d[i,which(eligible[i,])]<d[i,idx[i]]-1e-12),
               local_margin=d[i,near]-d[i,idx[i]],alternative_assignment_gap=gap[i])
  }))
}
bars <- rbind(per_bar(d05,old_idx,'old_mapping_t05'),per_bar(d04,old_idx,'old_mapping_t04'),
              per_bar(d05,a05$index,'rematched_t05',a05$gap),per_bar(d04,a04$index,'rematched_t04',a04$gap))
write_tsv(bars,'per_bar_all_scenarios.tsv')
summary_tab <- do.call(rbind,lapply(split(bars,bars$scenario),function(b) data.frame(
  scenario=unique(b$scenario),n=nrow(b),median_within=median(b$within),mean_within=mean(b$within),
  total_within=sum(b$within),nearest_rank1=sum(b$rank==1),median_local_margin=median(b$local_margin),
  nonpositive_margin=sum(b$local_margin<=1e-12),small_margin_002=sum(b$local_margin<=.02))))
stopifnot(nrow(summary_tab)==4,!anyDuplicated(summary_tab$scenario))
write_tsv(summary_tab,'matching_summary.tsv')
stopifnot(sum(bars$within[bars$scenario=='rematched_t04'])<=sum(bars$within[bars$scenario=='old_mapping_t04'])+1e-12,
          abs(median(bars$within[bars$scenario=='old_mapping_t05'])-.062577)<1e-6)
pairs <- expand.grid(bar_index=seq_len(68),sample_index=seq_len(68))
pairs$bar_id <- f$bar_id[pairs$bar_index]
pairs$sample_uid <- l04$sample_uid[pairs$sample_index]
ij <- as.matrix(pairs[,c('bar_index','sample_index')])
pairs$eligible <- eligible[ij]
pairs$bray_05 <- d05[ij]
pairs$bray_04 <- d04[ij]
pairs$old_assigned <- pairs$sample_index==old_idx[pairs$bar_index]
pairs$new_assigned <- pairs$sample_index==a04$index[pairs$bar_index]
write_tsv(pairs,'all_pairs_bray_curtis.tsv')
comparison <- data.frame(bar_id=f$bar_id,site=f$site,figure_status=f$figure_status,
                         old_sample_uid=f$local_sample_uid,rematched_05_uid=l04$sample_uid[a05$index],
                         new_sample_uid=l04$sample_uid[a04$index],
                         changed_vs_old=f$local_sample_uid!=l04$sample_uid[a04$index],
                         changed_threshold_only=a05$index!=a04$index)
write_tsv(comparison,'bar_assignment_comparison.tsv')
b <- bars[bars$scenario=='rematched_t04',]
new <- data.frame(study_id='Naik_2020',sample_uid=b$sample_uid,subject_id=b$subject_id,
                  original_group=l04$group[match(b$sample_uid,l04$sample_uid)],predicted_group=b$predicted_group,
                  figure_site=b$site,figure_bar_index=f$figure_bar_index,bar_id=b$bar_id,
                  match_bray_curtis=b$within,match_l1_complete=2*b$within,nearest_rank=b$rank,
                  local_margin=b$local_margin,alternative_assignment_gap=b$alternative_assignment_gap,
                  decontam_threshold=threshold,provenance='Fig1a JPEG composition; 8 genera + Other; site and HS/HC constrained one-to-one assignment',
                  validation_status=ifelse(b$predicted_group=='HC','known_HC_figure_match_inferred','unverified_candidate'))
new$old_predicted_group <- old_candidates$predicted_group[match(new$sample_uid,old_candidates$sample_uid)]
new$label_changed <- new$predicted_group!=new$old_predicted_group
stopifnot(!anyNA(new$old_predicted_group),!anyDuplicated(new$sample_uid),
          identical(as.integer(table(factor(new$predicted_group,levels=c('HC','HSL','HSN')))),c(20L,27L,21L)),
          all((new$original_group=='HC')==(new$predicted_group=='HC')))
write_tsv(new,'99_naik_figure_status_candidates_t04.tsv')
write_tsv(new[new$label_changed,], 'sample_label_changes.tsv')
write_tsv(new[new$nearest_rank>1 | new$local_margin<=.02,], 'ambiguous_candidate_review.tsv')
write_tsv(as.data.frame(table(Old=new$old_predicted_group,New=new$predicted_group)), 'label_transition.tsv')

# Preserve the public group and add inferred metadata in explicit columns.
# Do not replace HSU with an apparently confirmed HSL/HSN label in the source group.
md <- data.frame(sample_data(p04),check.names=FALSE)
j <- match(md$sample_uid,new$sample_uid)
md$group_public <- md$group
md$group_figure_candidate <- new$predicted_group[j]
md$figure_match_status <- new$validation_status[j]
md$figure_bar_id <- new$bar_id[j]
md$figure_match_bray <- new$match_bray_curtis[j]
md$figure_match_margin <- new$local_margin[j]
md$decontam_threshold <- threshold
sample_data(p04) <- sample_data(md)
saveRDS(p04,file.path(out,'phyloseq/phy_Naik_2020_decontam_t04_metadata_candidates.rds'))
write_tsv(md,'99_Naik_metadata_t04.tsv')
reloaded <- readRDS(file.path(out,'phyloseq/phy_Naik_2020_decontam_t04_metadata_candidates.rds'))
stopifnot(identical(sample_sums(reloaded),sample_sums(p04)),
          identical(data.frame(sample_data(reloaded))$group,m0$group),
          identical(as(tax_table(reloaded),'matrix'),as(tax_table(p0),'matrix')[taxa_names(reloaded),,drop=FALSE]))

plotdata <- rbind(data.frame(b[,c('site','bar_id')],comparison='Within',distance=b$within),
                  data.frame(b[,c('site','bar_id')],comparison='Nearest between',distance=b$between_min),
                  data.frame(b[,c('site','bar_id')],comparison='Median between',distance=b$between_median))
plotdata$comparison <- factor(plotdata$comparison,levels=c('Within','Nearest between','Median between'))
plotdata$site <- factor(plotdata$site,levels=c('Ic','Gc','Ax','Im'),labels=c('Inguinal crease','Gluteal crease','Axilla','Inframammary'))
p <- ggplot(plotdata,aes(comparison,distance,fill=comparison))+
  geom_line(aes(group=bar_id),colour='grey75',linewidth=.25,alpha=.6)+
  geom_boxplot(width=.45,outlier.shape=NA,alpha=.8,linewidth=.4)+
  geom_point(size=1.3,shape=21,stroke=.25,position=position_jitter(width=.035,height=0,seed=42))+
  facet_wrap(~site,nrow=1)+scale_fill_manual(values=c('#007CAA','#9FD6E5','#494999'))+
  scale_x_discrete(labels=c('Within','Nearest\nbetween','Median\nbetween'))+
  scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.2))+
  labs(x=NULL,y='Bray-Curtis dissimilarity')+theme_classic(base_size=11,base_family='Arial')+
  theme(legend.position='none',strip.background=element_blank(),strip.text=element_text(face='bold'),axis.line=element_line(linewidth=.35))
png_tmp <- tempfile('naik99_',tmpdir='C:/Users/Public/Documents/ESTsoft/CreatorTemp',fileext='.png')
ragg::agg_png(png_tmp,width=12,height=4,units='in',res=300,background='white')
print(p)
dev.off()
stopifnot(file.copy(png_tmp,file.path(out,'within_between_t04.png'),overwrite=TRUE))
ggsave(file.path(out,'within_between_t04.pdf'),p,width=12,height=4,device=cairo_pdf)

stopifnot(identical(hash_before, tools::md5sum(input)))
manifest <- data.frame(input=names(input),path=unname(input),MD5=unname(hash_before))
write_tsv(manifest,'input_manifest.tsv')
writeLines(c('PASS: historical inputs unchanged.', 'PASS: all 4624 distances independently verified at both thresholds.',
             'PASS: 68 unique one-to-one assignments; 676 eligible pairs; site and public HS/HC preserved.',
             'PASS: historical 0.5 removal set (27 ASVs) and profile vectors reproduced.',
             'PASS: threshold 0.4 removes 25 ASVs; 83 samples and 2416 ASVs saved and reloaded.',
             'PASS: 20 HC / 27 inferred HSL / 21 inferred HSN; public labels and original taxonomy preserved.',
             capture.output(sessionInfo())),file.path(out,'validation.txt'))
print(qc)
print(summary_tab)
print(new[new$label_changed,c('sample_uid','old_predicted_group','predicted_group','figure_site','local_margin')])
cat('Changed bar assignments vs old:',sum(comparison$changed_vs_old),'\n')
cat('Changed bar assignments t05 -> t04, same matching method:',sum(comparison$changed_threshold_only),'\n')

# Threshold review only; run from 04_Analysis. Historical inputs/scripts are read-only.
# User request 2026-12-02: four independent studies including Ring, animations,
# changed distinguishable genus colors, caches, no automatic cutoff selection.
if (.Platform$OS.type=='windows') invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
suppressPackageStartupMessages({library(phyloseq); library(ggplot2)})
set.seed(42)
thresholds <- seq(.1,.9,.1)
out <- 'result/03_decontamination_sweep_20261202'
for (d in c('cache','tables','figures')) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
studies <- c('Schneider_2020','Naik_2020','McCarthy_2022','Ring_2017')
inputs <- setNames(paste0('result/02_preprocessing/phyloseq/phy_',studies,'_filtered.rds'),studies)
inputs['Ring_2017'] <- 'result/07_RingData/phyloseq/phy_Ring_2017_preprocessed_ASV.rds'
protected <- unique(c(inputs,'analysis/03_decontamination.Rmd',
  list.files('result/03_decontamination/phyloseq',full.names=TRUE),
  list.files('result/07_RingData/phyloseq',full.names=TRUE),
  list.files('result/99_Naik_metadata_matching/phyloseq',full.names=TRUE)))
before_hash <- tools::md5sum(protected)
tsv <- function(x, name) write.table(x,file.path(out,'tables',name),sep='\t',quote=FALSE,row.names=FALSE,na='NA',fileEncoding='UTF-8')
inventory <- list(); objects <- list(); cache_log <- list()
for (study in studies) {
  p0 <- readRDS(inputs[study])
  m0 <- data.frame(sample_data(p0),check.names=FALSE)
  depth <- sample_sums(p0)
  keep <- m0$control_type %in% c('true','NC') & depth>0
  p <- prune_samples(keep,p0)
  p <- prune_taxa(taxa_sums(p)>0,p)
  m <- data.frame(sample_data(p),check.names=FALSE)
  z <- as(otu_table(p),'matrix'); if(taxa_are_rows(p)) z<-t(z)
  tx <- data.frame(tax_table(p),check.names=FALSE)
  tx <- tx[colnames(z),,drop=FALSE]
  genus <- as.character(tx$Genus)
  genus[is.na(genus)|!nzchar(genus)] <- 'Unclassified'
  nc <- m$control_type=='NC'
  stopifnot(sum(nc)>0, all(rowSums(z)>0), identical(rownames(z),rownames(m)), all(z>=0))
  if(study=='Ring_2017') {
    old02<-readRDS('result/02_preprocessing/phyloseq/phy_Ring_2017_filtered.rds')
    stopifnot(identical(as(otu_table(p0),'matrix'),as(otu_table(old02),'matrix')))
  }
  key <- digest::digest(list(file=digest::digest(file=inputs[study],algo='sha256'),
    decontam=as.character(packageVersion('decontam')),method='prevalence',thresholds=thresholds,
    sample_ids=rownames(z),zero_read_excluded=TRUE,mock_excluded=TRUE),algo='sha256')
  cache_path <- file.path(out,'cache',paste0(study,'_sweep_',key,'.rds'))
  hit <- file.exists(cache_path)
  message(study,if(hit) ' : cache HIT' else ' : computing prevalence sweep')
  if(hit) {
    score <- readRDS(cache_path)
  } else {
    score <- decontam::isContaminant(z,method='prevalence',neg=nc,threshold=.5)
    flags <- sapply(thresholds,function(th) !is.na(score$p)&score$p<th)
    for(k in seq_along(thresholds)) {
      direct<-decontam::isContaminant(z,method='prevalence',neg=nc,threshold=thresholds[k])
      stopifnot(identical(unname(flags[,k]),unname(direct$contaminant)))
    }
    score$feature_id<-rownames(score)
    saveRDS(score,cache_path)
  }
  stopifnot(identical(score$feature_id,colnames(z)))
  actual05<-readRDS(paste0('result/03_decontamination/phyloseq/phy_',study,'_decontam.rds'))
  stopifnot(setequal(score$feature_id[!is.na(score$p)&score$p<.5],setdiff(taxa_names(p0),taxa_names(actual05))))
  sc <- cbind(score,tx[score$feature_id,,drop=FALSE])
  sc$biological_reads <- colSums(z[!nc,,drop=FALSE])
  sc$NC_reads <- colSums(z[nc,,drop=FALSE])
  sc$biological_positive <- colSums(z[!nc,,drop=FALSE]>0)
  sc$NC_positive <- colSums(z[nc,,drop=FALSE]>0)
  sc$biological_prevalence <- sc$biological_positive/sum(!nc)
  sc$NC_prevalence <- sc$NC_positive/sum(nc)
  sc$first_flagged_grid <- vapply(score$p,function(v) {
    a<-thresholds[!is.na(v)&thresholds>v]; if(length(a)) min(a) else NA_real_
  },numeric(1))
  tsv(sc,paste0(study,'_ASV_scores.tsv'))
  tsv(sc[grepl('^(Cutibacterium|Staphylococcus)(_|$)',genus),],paste0(study,'_Cuti_Staph_ASVs.tsv'))
  gen_before <- t(rowsum(t(z),genus,reorder=FALSE))
  rank_gen <- sort(colMeans(gen_before/rowSums(gen_before)),decreasing=TRUE)
  top <- unique(c(names(head(rank_gen,15)),grep('^(Cutibacterium|Staphylococcus)(_|$)',names(rank_gen),value=TRUE)))
  order_columns <- intersect(c('group','body_site_harmonized','sample_type','subject_id'),names(m))
  ord <- do.call(order,c(list(nc),lapply(order_columns,function(k) as.character(m[[k]])),list(rownames(m),na.last=TRUE)))
  m$plot_index <- match(seq_len(nrow(m)),ord)
  m$sample_id <- rownames(m)
  m$reads_before <- rowSums(z)
  tsv(m[ord,],paste0(study,'_sample_order.tsv'))
  inventory[[study]] <- data.frame(study=study,input=unname(inputs[study]),all_samples=nsamples(p0),
    biological_total=sum(m0$control_type=='true'),biological_used=sum(!nc),
    NC_total=sum(m0$control_type=='NC'),NC_used=sum(nc),
    excluded_zero=sum(m0$control_type %in% c('true','NC') & depth==0),
    excluded_mock=sum(m0$control_type=='mock'),ASVs=ntaxa(p),display_genera=length(top),
    selected_threshold=NA_real_)
  cache_log[[study]]<-data.frame(study=study,cache_hit=hit,path=cache_path,key=key)
  objects[[study]]<-list(z=z,m=m,genus=genus,top=top,score=score,nc=nc,gen_before=gen_before,ord=ord)
}
tsv(do.call(rbind,inventory),'study_inventory.tsv')
tsv(do.call(rbind,cache_log),'cache_log.tsv')

# Exact genus labels (including GG2 suffixes) retained. One mapping across all studies.
# Strongly contrasting colors for the user's primary comparison.
all_gen <- sort(unique(unlist(lapply(objects,`[[`,'top'))))
fixed <- c(Cutibacterium='#E69F00',Staphylococcus='#6A3D9A',Corynebacterium='#009E73',
  Anaerococcus='#0072B2',Finegoldia='#CC79A7',Peptoniphilus='#D55E00',Peptoniphilus_A='#A65628',
  Peptoniphilus_B='#E31A1C',Porphyromonas_A='#17BECF',Porphyromonas='#007F8B',Prevotella='#BCBD22',
  Streptococcus='#332288',Bacteria_k='#333333',Lawsonella='#56B4E9',Acinetobacter='#8C564B',
  Sphingomonas='#F781BF',Ezakiella='#999933',Other='#D9D9D9')
extra <- setdiff(all_gen,names(fixed))
palette <- c(fixed,if(length(extra)) setNames(grDevices::hcl.colors(length(extra),'Dynamic'),extra))
palette <- palette[unique(c(all_gen,'Other'))]
stopifnot(palette['Cutibacterium']!=palette['Staphylococcus'])
tsv(data.frame(Genus=names(palette),Hex=unname(palette)),'genus_palette.tsv')

summaries<-list(); key_taxa<-list(); sample_retention<-list(); plot_values<-list(); report<-list()
for(study in studies) {
  o<-objects[[study]]; z<-o$z; m<-o$m; nc<-o$nc
  figdir<-file.path(out,'figures',study)
  dir.create(figdir,recursive=TRUE,showWarnings=FALSE)
  ord<-o$ord; sample_levels<-rownames(m)[ord]
  display <- ifelse(o$genus %in% o$top,o$genus,'Other')
  lev<-c(o$top,if(any(display=='Other')) 'Other')
  rows<-list(); sums<-list(); sample_rows<-list(); key_rows<-list()
  before_totals<-rowSums(z)
  zbefore<-t(rowsum(t(z),display,reorder=FALSE))
  for(k in seq_along(thresholds)) {
    th<-thresholds[k]
    removed<-!is.na(o$score$p)&o$score$p<th
    after<-z; after[,removed]<-0
    after_total<-rowSums(after)
    sums[[k]]<-data.frame(study=study,threshold=th,ASV_removed=sum(removed),ASV_retained=sum(!removed),
      biological_reads_before=sum(before_totals[!nc]),biological_reads_after=sum(after_total[!nc]),
      biological_retained_pct=100*sum(after_total[!nc])/sum(before_totals[!nc]),
      NC_reads_before=sum(before_totals[nc]),NC_reads_after=sum(after_total[nc]),
      NC_retained_pct=100*sum(after_total[nc])/sum(before_totals[nc]),
      biological_zero_after=sum(after_total[!nc]==0),NC_zero_after=sum(after_total[nc]==0),
      biological_sample_median_retained_pct=median(100*after_total[!nc]/before_totals[!nc]))
    sample_rows[[k]]<-data.frame(study=study,threshold=th,sample_id=rownames(m),
      control_type=m$control_type,reads_before=before_totals,reads_after=after_total,
      retained_pct=100*after_total/before_totals)
    for(g in c('Cutibacterium','Staphylococcus','Corynebacterium','Peptoniphilus','Porphyromonas','Prevotella','Finegoldia','Anaerococcus')) {
      select<-grepl(paste0('^',g,'(_|$)'),o$genus)
      rb<-sum(z[!nc,select,drop=FALSE]); ra<-sum(after[!nc,select,drop=FALSE])
      cb<-sum(z[nc,select,drop=FALSE]); ca<-sum(after[nc,select,drop=FALSE])
      key_rows[[length(key_rows)+1]]<-data.frame(study=study,threshold=th,Genus_family=g,
        biological_before=rb,biological_after=ra,biological_retained_pct=if(rb>0) 100*ra/rb else NA_real_,
        NC_before=cb,NC_after=ca,NC_retained_pct=if(cb>0) 100*ca/cb else NA_real_)
    }
    zafter<-t(rowsum(t(after),display,reorder=FALSE))
    stopifnot(max(abs(rowSums(zbefore)-before_totals))==0,max(abs(rowSums(zafter)-after_total))==0)
    for(state in c('Before','After')) {
      counts<-if(state=='Before') zbefore else zafter
      d<-expand.grid(sample_id=rownames(counts),Genus=colnames(counts),stringsAsFactors=FALSE)
      d$reads<-as.numeric(counts)
      d$total<-rep(rowSums(counts),ncol(counts))
      d$relative_pct<-ifelse(d$total>0,100*d$reads/pmax(d$total,1),0)
      d$panel<-ifelse(nc[match(d$sample_id,rownames(m))],'Negative controls','Biological samples')
      d$state<-state;d$threshold<-th
      rows[[length(rows)+1]]<-d
    }
  }
  d<-do.call(rbind,rows)
  d$sample_id<-factor(d$sample_id,levels=sample_levels)
  d$Genus<-factor(d$Genus,levels=lev)
  d$state<-factor(d$state,levels=c('Before','After'))
  d$panel<-factor(d$panel,levels=c('Biological samples','Negative controls'))
  s<-do.call(rbind,sums); kt<-do.call(rbind,key_rows)
  stopifnot(all(diff(s$ASV_removed)>=0),all(diff(s$biological_reads_after)<=0),all(diff(s$NC_reads_after)<=0))
  summaries[[study]]<-s;key_taxa[[study]]<-kt;sample_retention[[study]]<-do.call(rbind,sample_rows)
  tsv(d,paste0(study,'_plot_values.tsv'))
  tsv(s,paste0(study,'_threshold_summary.tsv'))
  tsv(kt,paste0(study,'_key_taxa_retention.tsv'))
  maxreads<-max(before_totals)*1.03
  frames<-list(raw=character(),relative=character())
  for(view in c('raw','relative')) {
    message(study,' : rendering ',view,' frames')
    for(k in seq_along(thresholds)) {
      th<-thresholds[k]
      dd<-d[abs(d$threshold-th)<1e-8,]
      dd$value<-if(view=='raw') dd$reads else dd$relative_pct
      subtitle<-sprintf('Threshold %.1f   |   Biological reads retained %.2f%%   |   NC reads retained %.2f%%',
        th,s$biological_retained_pct[k],s$NC_retained_pct[k])
      p<-ggplot(dd,aes(sample_id,value,fill=Genus))+
        geom_col(width=1)+facet_grid(state~panel,scales='free_x')+
        scale_fill_manual(values=palette[lev],drop=FALSE)+
        scale_y_continuous(
          labels=if(view=='raw') scales::label_comma() else scales::label_number(suffix='%'),
          expand=expansion(mult=c(0,0)))+
        coord_cartesian(ylim=c(0,if(view=='raw') maxreads else 100))+
        labs(x='Samples (fixed order)',y=if(view=='raw') 'Raw read count' else 'Within-sample composition',
          fill='Genus',title=gsub('_',' ',study),subtitle=subtitle)+
        guides(fill=guide_legend(ncol=5,byrow=TRUE))+
        theme_classic(base_size=12,base_family='Arial')+
        theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
          axis.line=element_line(linewidth=.35),strip.background=element_rect(fill='#F1F5F6',colour=NA),
          strip.text=element_text(face='bold'),strip.text.y.right=element_text(angle=0),
          plot.margin=margin(10,15,10,10),legend.position='bottom',
          legend.text=element_text(size=9.5),legend.key.size=grid::unit(3.5,'mm'),
          legend.spacing.y=grid::unit(1,'mm'),panel.spacing=grid::unit(5,'mm'),
          plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=11))
      dest<-file.path(figdir,sprintf('%s_t%.1f.png',view,th))
      tmp<-tempfile('sweep_',tmpdir='C:/Users/Public/Documents/ESTsoft/CreatorTemp',fileext='.png')
      ragg::agg_png(tmp,width=1440,height=900,units='px',res=120,background='white')
      print(p);dev.off()
      stopifnot(file.copy(tmp,dest,overwrite=TRUE))
      unlink(tmp)
      frames[[view]]<-c(frames[[view]],dest)
    }
    # Exact threshold frames only: no synthetic intermediate decontam states.
    gif_tmp<-tempfile('sweep_',tmpdir='C:/Users/Public/Documents/ESTsoft/CreatorTemp',fileext='.gif')
    gifski::gifski(frames[[view]],gif_file=gif_tmp,width=1440,height=900,delay=1.4,loop=TRUE,progress=FALSE)
    stopifnot(file.copy(gif_tmp,file.path(figdir,paste0(study,'_',view,'_20261202.gif')),overwrite=TRUE))
    unlink(gif_tmp)
  }
  report[[study]]<-list(study=study,inventory=inventory[[study]],summary=s,key_taxa=kt,
    genera=data.frame(Genus=lev,Hex=unname(palette[lev])),
    frames=lapply(frames,function(x) substring(x,nchar(out)+2)),
    gifs=as.list(setNames(paste0('figures/',study,'/',study,'_',c('raw','relative'),'_20261202.gif'),c('raw','relative'))))
}
summary_all<-do.call(rbind,summaries)
key_all<-do.call(rbind,key_taxa)
tsv(summary_all,'threshold_summary_all.tsv')
tsv(key_all,'key_taxa_retention_all.tsv')
tsv(do.call(rbind,sample_retention),'sample_retention_all.tsv')
# Regression check against the previously audited Naik values.
naik<-subset(key_all,study=='Naik_2020' & Genus_family=='Cutibacterium')
stopifnot(abs(naik$biological_retained_pct[abs(naik$threshold-.4)<1e-8]-99.936049)<1e-5,
          abs(naik$biological_retained_pct[abs(naik$threshold-.5)<1e-8]-6.047083)<1e-5)
stopifnot(identical(before_hash,tools::md5sum(protected)))
tsv(data.frame(path=protected,MD5_before=unname(before_hash),MD5_after=unname(tools::md5sum(protected))), 'protected_input_hashes.tsv')
jsonlite::write_json(list(date='2026-12-02',thresholds=thresholds,studies=report),
  file.path(out,'report_data.json'),pretty=TRUE,auto_unbox=TRUE,na='null',digits=12)
writeLines(c('PASS: existing scripts and all protected phyloseq inputs unchanged.',
 'PASS: four independent prevalence sweeps; all 0.5 removal sets match previous saved objects.',
 'PASS: threshold flags agree with direct decontam calls; NA scores are not removed.',
 'PASS: raw plot values conserve sample read totals; relative values use retained reads as denominator.',
 'PASS: all thresholds use fixed sample order, genus selection and colors; original GG2 names retained.',
 'PASS: removal monotonic across thresholds; Naik Cuti 0.4 and 0.5 match the previous audit.',
 'PASS: no final cutoff selected; no new finalized phyloseq or downstream model outputs.',
 capture.output(sessionInfo())),file.path(out,'validation.txt'))
print(summary_all[,c('study','threshold','ASV_removed','biological_retained_pct','NC_retained_pct')])
python_candidates <- c(Sys.getenv('HS_SWEEP_PYTHON'),
  'C:/Users/default.DESKTOP-0JSHDU3/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe',
  unname(Sys.which('python')))
python_candidates <- python_candidates[nzchar(python_candidates)&file.exists(python_candidates)]
stopifnot(length(python_candidates)>0)
stopifnot(system2(python_candidates[1],
  shQuote('analysis/Rscript/03_decontamination_sweep_20261202.py'))==0)

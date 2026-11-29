#!/usr/bin/env Rscript
if (.Platform$OS.type == 'windows') Sys.setlocale('LC_CTYPE', 'Korean_Korea.utf8')
suppressPackageStartupMessages({ library(ggplot2); library(grid) })
argv <- commandArgs(trailingOnly = FALSE)
script <- normalizePath(sub('^--file=', '', argv[grepl('^--file=', argv)][1]), winslash = '/')
here <- dirname(script); out <- file.path(here,'outputs')

box <- function(xmin,xmax,ymin,ymax,fill,label,size=4.2) {
  list(annotate('rect',xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,fill=fill,colour=NA),
       annotate('text',x=(xmin+xmax)/2,y=(ymin+ymax)/2,label=label,size=size,lineheight=.98))
}

p <- ggplot() + xlim(0,12) + ylim(0,6) + theme_void() +
  annotate('text',x=1.9,y=4.8,label='Healthy skin niche',size=5,fontface='bold') +
  annotate('text',x=1.9,y=3.0,label='Cutibacterium / commensals\nsite-specific community\nbarrier-associated homeostasis',size=4.4,lineheight=1.15) +
  annotate('text',x=6,y=4.8,label='HS-associated dysbiosis',size=5,fontface='bold') +
  annotate('text',x=6,y=3.0,label='Peptoniphilus · Porphyromonas\nPrevotella · Finegoldia · Anaerococcus\nlesional + nonlesional skin',size=4.4,lineheight=1.15) +
  annotate('text',x=10.1,y=4.8,label='Biological hypothesis',size=5,fontface='bold') +
  annotate('text',x=10.1,y=3.0,label='anaerobic / polymicrobial niche\naltered microbial metabolism\ntryptophan–AHR signaling ↓\nchronic inflammatory feedback',size=4.4,lineheight=1.15) +
  annotate('segment',x=3.55,xend=4.3,y=3.2,yend=3.2,arrow=arrow(length=unit(.22,'cm')),linewidth=1,colour='#666666') +
  annotate('segment',x=7.75,xend=8.5,y=3.2,yend=3.2,arrow=arrow(length=unit(.22,'cm')),linewidth=1,colour='#666666') +
  annotate('text',x=3.92,y=3.6,label='Cutibacterium ↓\nanaerobes ↑',size=3.2) +
  annotate('text',x=8.12,y=3.6,label='association,\nnot proven causality',size=3.0,colour='#666666') +
  annotate('text',x=6,y=.35,label='Evidence synthesis: Ring 2017 · Schneider 2020 · Naik 2020 · Guenin-Macé 2020',size=3.1,colour='#555555')
ggsave(file.path(out,'literature_biological_synthesis.png'),p,width=13,height=5.8,dpi=220,bg='white')

q <- ggplot() + xlim(0,12) + ylim(0,6) + theme_void() +
  annotate('text',x=1.9,y=4.8,label='Published studies',size=5,fontface='bold') +
  annotate('text',x=1.9,y=2.9,label='HS vs healthy beta shift\nCutibacterium ↓ · anaerobes ↑\nnonlesional changes reported\nalpha results inconsistent',size=4.2,lineheight=1.18) +
  annotate('text',x=6,y=4.8,label='Current reanalysis',size=5,fontface='bold') +
  annotate('text',x=6,y=2.9,label='13/17 genera FDR < 0.05\n16/17 directions concordant with meta\nbeta significant across metrics\nHSL–HSN: no pooled taxa signal',size=4.2,lineheight=1.18) +
  annotate('text',x=10.1,y=4.8,label='Interpretation',size=5,fontface='bold') +
  annotate('text',x=10.1,y=2.9,label='cross-study ecological signal\nstronger for HS vs healthy\nthan lesion vs nonlesion\nfield dysbiosis remains plausible\nmechanism requires validation',size=4.2,lineheight=1.18) +
  annotate('segment',x=3.6,xend=4.25,y=3.1,yend=3.1,arrow=arrow(length=unit(.22,'cm')),linewidth=1,colour='#666666') +
  annotate('segment',x=7.7,xend=8.35,y=3.1,yend=3.1,arrow=arrow(length=unit(.22,'cm')),linewidth=1,colour='#666666') +
  annotate('text',x=6,y=.35,label='Limits: study/site/primer heterogeneity · incomplete controls · compositional data · sparse HSN · Aitchison PERMDISP',size=3.2,colour='#555555')
ggsave(file.path(out,'discussion_concordance_flow.png'),q,width=13,height=5.8,dpi=220,bg='white')

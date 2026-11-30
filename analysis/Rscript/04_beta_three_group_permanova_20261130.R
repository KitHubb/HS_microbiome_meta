# Read-only recalculation of a three-group exploratory PERMANOVA; no plots.
Sys.setlocale("LC_ALL", "English_United States.utf8")
root <- normalizePath("04_Analysis", winslash = "/")
suppressPackageStartupMessages({library(phyloseq);library(dplyr);library(tidyr);library(tibble);library(purrr);library(vegan)})
project_root <- root
studies_keep <- c("Schneider_2020", "Naik_2020", "Lam_2021", "McCarthy_2022", "Hsu_2022")
group_colors <- c(HC="#007CAA", HSN="#F1B3D4", HSL="#E6007D")
site_shapes <- c(Axilla=16, Groin=17, Gluteal=15, Inframammary=18, Back=8, `Unknown (McCarthy)`=4, `Unknown (Hsu)`=3)
otu_matrix <- function(p) { x <- as(otu_table(p),"matrix"); if(taxa_are_rows(p)) x <- t(x); x }
mean_rows <- function(x,key) { z <- rowsum(x,key,reorder=TRUE); z / as.vector(table(key)[rownames(z)]) }
clr_counts <- function(x) { z <- log(x+0.5); z-rowMeans(z) }
chunk <- function(name) {
 s <- readLines(file.path(root,"analysis/04_basic_analysis_by_site.Rmd"),encoding="UTF-8")
 i <- grep(paste0("^```\\{r ",name,"[,}]"),s)[1];j <- which(seq_along(s)>i & s=="```")[1]
 s[seq.int(i+1,j-1)]
}
s <- chunk("import");eval(parse(text=s[!grepl("^knitr::kable",s)]))
eval(parse(text=chunk("beta-functions")))
s <- chunk("beta-pooled-data");eval(parse(text=s[seq_len(grep("^primary <-",s)-1)]))
# Match the already-published plot reconstruction before testing full CLR distances.
book <- file.path(root,"result/04_basic_analysis/by_site_20261130/04_by_site_tables_20261130.xlsx")
for (stage in c("before","after")) {
 stored <- readxl::read_xlsx(book,sheet=paste0("pooled_",stage))
 current <- get(stage)$coords
 at <- match(stored$point_id,current$point_id)
 stopifnot(max(abs(as.matrix(stored[,c("Axis1","Axis2")])-as.matrix(current[at,c("Axis1","Axis2")])))<1e-8)
}
# Average all sites/timepoints inside subject x group. Paired subjects still occur twice.
key <- paste(sample_df$subject_uid,sample_df$group,sep="::")
y <- mean_rows(all_clr,key)
m <- sample_df %>% mutate(profile=key) %>% distinct(profile,subject_uid,study_id,group)
m <- m[match(rownames(y),m$profile),];m$group <- factor(m$group,levels=c("HC","HSN","HSL"))
b <- model.matrix(~study_id,m,contrasts.arg=list(study_id="contr.sum"))[, -1,drop=FALSE]
ya <- y-b %*% fit$coefficients[colnames(b),,drop=FALSE]
run_test <- function(mat,stage) {
 d <- dist(mat)
 set.seed(42)
 st <- adonis2(d~study_id+group,data=m,by="margin",permutations=9999)
 set.seed(42)
 gr <- adonis2(d~study_id+group,data=m,by="margin",permutations=permute::how(nperm=9999,blocks=m$study_id))
 tibble(stage=stage,term=c("Study","HSL vs HSN vs HC"),R2=c(st["study_id","R2"],gr["group","R2"]),
        pseudo_F=c(st["study_id","F"],gr["group","F"]),p=c(st["study_id","Pr(>F)"],gr["group","Pr(>F)"]))
}
results <- bind_rows(run_test(y,"before"),run_test(ya,"study_adjusted")) %>%
 group_by(stage) %>% mutate(q_BH=p.adjust(p,"BH")) %>% ungroup()
print(results,width=Inf,digits=12)
print(table(m$study_id,m$group))
cat("Samples:",nrow(sample_df),"Unique subjects:",n_distinct(m$subject_uid),"Subject-group profiles:",nrow(m),
    "Subjects with multiple groups:",sum(table(m$subject_uid)>1),"\n")
write.table(results,file.path(root,"result/04_basic_analysis/by_site_20261130/three_group_permanova_exploratory_20261130.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("Exploratory only: study-restricted permutations do not fully account for subjects shared by HSL and HSN. Adjusted test holds the fitted study shift fixed. All sites included; no three-way common-site filter.\n")

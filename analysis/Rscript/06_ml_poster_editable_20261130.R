# Poster-sized editable ML panels, using saved predictions only.
Sys.setlocale("LC_ALL", "English_United States.utf8")
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(purrr);library(ggplot2);library(patchwork)})
root <- normalizePath("04_Analysis",winslash="/")
out <- file.path(root,"result/06_machine_learning/for_poster")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
font_family <- "Arial"
windowsFonts(Arial=windowsFont("Arial"))
theme_pub <- function(base_size=11) theme_classic(base_size=11,base_family=font_family)+
  theme(text=element_text(colour="#202A30"),axis.text=element_text(size=9.5,colour="#202A30"),
        axis.title=element_text(size=11),axis.line=element_line(linewidth=0.28),
        axis.ticks=element_line(linewidth=0.28),axis.ticks.length=unit(1,"mm"),
        legend.position="bottom",legend.text=element_text(size=9),legend.title=element_text(size=10),
        legend.key.size=unit(3,"mm"),legend.spacing.x=unit(1,"mm"),
        plot.margin=margin(3,3,3,3))
book <- file.path(root,"result/06_machine_learning/06_machine_learning_v3_20261130.xlsx")
for (entry in list(c("within_cv","within_cv"),c("within_predictions","within_predictions"),
                   c("csv","cross_study"),c("csv_predictions","cross_predictions"),
                   c("loso","loso"),c("loso_predictions","loso_predictions")))
  assign(entry[1],readxl::read_xlsx(book,sheet=entry[2]))
studies_keep <- c("Schneider_2020","Naik_2020","McCarthy_2022")
studies_hsl <- c("Schneider_2020","McCarthy_2022")
s <- readLines(file.path(root,"analysis/06_machine_learning.Rmd"),encoding="UTF-8")
i <- grep("^```\\{r validation-figure-helper",s)[1]
j <- which(seq_along(s)>i & s=="```")[1]
s <- s[seq.int(i+1,j-1)]
s <- gsub('#0072B2','#007CAA',s,fixed=TRUE)
s <- gsub('#F2D21B','#585756',s,fixed=TRUE)
s <- gsub('c("#E69F00", "#333333")','c("#007CAA", "#585756")',s,fixed=TRUE)
s <- gsub('c("#FFF7BC", "#D9EF8B", "#41AB5D", "#006837")','c("#F1F8FA", "#BDE1EA", "#4EA6BE", "#006880")',s,fixed=TRUE)
s <- gsub('linewidth = 0.45','linewidth = 0.28',s,fixed=TRUE)
s <- gsub('linewidth = 0.95','linewidth = 0.55',s,fixed=TRUE)
s <- gsub('linewidth = 1.25','linewidth = 0.6',s,fixed=TRUE)
s <- gsub('size = 3.2','size = 2.6',s,fixed=TRUE)
s <- gsub('size = 2.8','size = 2.3',s,fixed=TRUE)
s <- gsub('size = 4,','size = 3.6,',s,fixed=TRUE)
s <- gsub('gsub("_", " ", selected_studies)','gsub("_", "\\n", selected_studies)',s,fixed=TRUE)
eval(parse(text=s))
ml <- make_validation_figure("HSL_vs_HC","CLR")
auc <- ml$roc_auc %>% group_by(method) %>% summarise(AUROC=mean(AUROC),.groups="drop")
roc_text <- sprintf("CV (OOF) AUC = %.3f\nLOSO AUC = %.3f\nN = 81",
                    auc$AUROC[auc$method=="CV (mean OOF)"],auc$AUROC[auc$method=="LOSO"])
for (k in seq_along(ml$roc$layers)) if (inherits(ml$roc$layers[[k]]$geom,"GeomText")) {
  ml$roc$layers[[k]]$data$label <- roc_text
  ml$roc$layers[[k]]$aes_params$label <- roc_text
  ml$roc$layers[[k]]$aes_params$size <- 3.0
}
ml$performance <- ml$performance +
  scale_y_continuous(limits=c(0.2,1.02),breaks=seq(0.2,1,0.2),expand=expansion(mult=0)) +
  scale_fill_manual(values=c(`Within-study CV`="#007CAA",`CSV mean`="#A6A6A6",LOSO="#585756"),
                    breaks=c("Within-study CV","CSV mean","LOSO"),labels=c("CV","CSV mean","LOSO"),name=NULL) +
  scale_shape_manual(values=c(`Within-study CV`=21,`CSV mean`=21,LOSO=24),
                     breaks=c("Within-study CV","CSV mean","LOSO"),labels=c("CV","CSV mean","LOSO"),name=NULL) +
  theme(axis.text.x=element_text(size=9),legend.position="bottom") +
  guides(fill=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE))
ml$roc <- ml$roc + scale_colour_manual(values=c(`CV (mean OOF)`="#007CAA",LOSO="#585756"),
                                      labels=c(`CV (mean OOF)`="CV",LOSO="LOSO"),name=NULL) +
  theme(legend.position="bottom",axis.text=element_text(size=9))
ml$matrix <- ml$matrix +
  theme(axis.text.x=element_text(angle=35,hjust=0,size=9),axis.text.y=element_text(size=9),
        axis.title=element_text(size=10),legend.position="bottom",legend.title=element_text(size=10)) +
  guides(fill=guide_colourbar(title.position="top",title.hjust=0.5,display="rectangles",nbin=64,
                              barwidth=unit(40,"mm"),barheight=unit(3,"mm")))
composite <- wrap_plots(ml$performance,ml$roc,ml$matrix,nrow=1,widths=c(1,1,1.55)) &
  theme(plot.margin=margin(2,3,2,3),legend.margin=margin(1,0,0,0))
stem <- file.path(out,"06_ML_poster_editable_20261130")
w <- 280/25.4;h <- 125/25.4
# Resolve the original panel width with the same font/device used for PNG.
# Remove one third of the left plotting area from both its width and the canvas,
# preserving the middle/right panels, all heights, and text/point sizes.
ragg::agg_capture(width=w,height=h,units="in",res=300)
original_grob <- patchwork::patchworkGrob(composite)
grid::grid.newpage();grid::grid.draw(original_grob);grid::grid.force()
panel_viewports <- grid::grid.ls(viewports=TRUE,grobs=FALSE,print=FALSE)$name
grid::seekViewport(panel_viewports[grepl("^panel-1\\.",panel_viewports)][1])
original_left_width_mm <- grid::convertWidth(grid::unit(1,"npc"),"mm",valueOnly=TRUE)
grDevices::dev.off()
w <- (280-original_left_width_mm/3)/25.4
composite <- wrap_plots(ml$performance,ml$roc,ml$matrix,nrow=1,widths=c(2/3,1,1.55)) &
  theme(plot.margin=margin(2,3,2,3),legend.margin=margin(1,0,0,0))
ggsave(paste0(stem,".png"),composite,width=w,height=h,dpi=300,device=ragg::agg_png,bg="white")
ggsave(paste0(stem,".pdf"),composite,width=w,height=h,device=cairo_pdf,bg="white")
deck <- officer::read_pptx()
node <- xml2::xml_find_first(deck$presentation$get(),"p:sldSz")
xml2::xml_set_attrs(node,c(cx=sprintf("%.0f",w*914400),cy=sprintf("%.0f",h*914400)))
deck <- officer::add_slide(deck,layout="Blank",master="Office Theme")
deck <- officer::ph_with(deck,rvg::dml(ggobj=composite,editable=TRUE,fonts=list(sans="Arial")),
                         location=officer::ph_location_fullsize())
print(deck,target=paste0(stem,".pptx"))
writexl::write_xlsx(list(performance=ml$performance_data,roc_by_study=ml$roc_auc,
                       macro_auc=auc,AUROC_matrix=ml$matrix_data),paste0(stem,"_values.xlsx"))
print(auc)
message(sprintf("Saved %.2f x 125 mm editable poster ML artwork (left panel 2/3): %s",w*25.4,stem))

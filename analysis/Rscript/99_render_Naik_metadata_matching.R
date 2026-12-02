# Execute from 04_Analysis. Run the analysis and render its self-contained report.
if (.Platform$OS.type=='windows') Sys.setlocale('LC_CTYPE','English_United States.utf8')
source('analysis/Rscript/99_Naik_metadata_matching.R', encoding='UTF-8')
if (!nzchar(Sys.getenv('RSTUDIO_PANDOC'))) {
  candidates_pandoc <- c('C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools',
                        'C:/Program Files/Positron/resources/app/quarto/bin/tools')
  found <- candidates_pandoc[file.exists(file.path(candidates_pandoc,'pandoc.exe'))]
  if (length(found)) Sys.setenv(RSTUDIO_PANDOC=found[1])
}
rmarkdown::render('analysis/99_Naik_metadata_matching.Rmd',
                  output_file='99_Naik_metadata_matching.html',
                  output_dir='result/99_Naik_metadata_matching',
                  knit_root_dir=getwd(), encoding='UTF-8', quiet=TRUE)

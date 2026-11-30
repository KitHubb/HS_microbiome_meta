Sys.setlocale("LC_ALL", "English_United States.utf8")
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
project_root <- normalizePath(file.path(dirname(script), "..", ".."), winslash = "/")
pandoc <- "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
if (dir.exists(pandoc)) Sys.setenv(RSTUDIO_PANDOC = pandoc)
out <- file.path(project_root, "result", "07_RingData")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rmarkdown::render(file.path(project_root, "analysis", "07_RingData", "07_RingData.Rmd"),
  output_file = "07_RingData.html", output_dir = out,
  knit_root_dir = project_root, envir = new.env(), quiet = FALSE)
source(file.path(project_root, "analysis", "07_RingData", "validate_07_RingData.R"), encoding = "UTF-8")
validate07(project_root)

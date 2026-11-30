Sys.setlocale("LC_ALL", "English_United States.utf8")
project <- if (file.exists("04_Analysis/04_Analysis.Rproj")) normalizePath("04_Analysis", winslash = "/") else
  rprojroot::find_root(rprojroot::has_file("04_Analysis.Rproj"))
if (!nzchar(Sys.getenv("RSTUDIO_PANDOC")))
  Sys.setenv(RSTUDIO_PANDOC = "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools")
destination <- file.path(project, "result/06_machine_learning/hsu_external_20261130")
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
report <- rmarkdown::render(file.path(project, "analysis/06_hsu_external_validation.Rmd"),
  output_file = "06_Hsu_external_validation_20261130.html", output_dir = destination, quiet = TRUE)
stopifnot(normalizePath(dirname(report)) == normalizePath(destination))
message("Published report: ", report)

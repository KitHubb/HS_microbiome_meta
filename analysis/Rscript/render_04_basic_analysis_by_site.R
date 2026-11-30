# Run from the repository root or 04_Analysis. Always publish to the linked report.
Sys.setlocale("LC_ALL", "English_United States.utf8")
project <- if (file.exists("04_Analysis/04_Analysis.Rproj")) normalizePath("04_Analysis", winslash = "/") else
  rprojroot::find_root(rprojroot::has_file("04_Analysis.Rproj"))
if (!nzchar(Sys.getenv("RSTUDIO_PANDOC")) && dir.exists("C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"))
  Sys.setenv(RSTUDIO_PANDOC = "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools")
destination <- file.path(project, "result/04_basic_analysis/by_site_20261130")
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
report <- rmarkdown::render(file.path(project, "analysis/04_basic_analysis_by_site.Rmd"),
  output_file = "04_basic_analysis_by_site_20261130.html", output_dir = destination, quiet = TRUE)
stopifnot(normalizePath(dirname(report)) == normalizePath(destination))
message("Published report: ", report)

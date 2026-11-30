# Default/--check: read-only checks. --run: analysis. --plots: saved tables only.
Sys.setlocale("LC_ALL", "English_United States.utf8")
argv <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", argv[grepl("^--file=", argv)])
root <- normalizePath(file.path(dirname(script), "..", ".."), winslash = "/")
args08 <- commandArgs(trailingOnly = TRUE)
if (length(args08) > 1 || (length(args08) == 1 && !args08 %in% c("--check", "--run", "--plots")))
  stop("Usage: Rscript render_08_external_validation.R [--check | --run | --plots]")
source(file.path(root, "analysis/08_external_validation/08_external_validation.R"), encoding = "UTF-8")
cfg <- config08(root)
if (!identical(args08, "--run") && !identical(args08, "--plots")) {
  for (file in list.files(file.path(root, "analysis/08_external_validation"), pattern = "[.]R$", full.names = TRUE)) parse(file)
  inputs <- load_inputs08(cfg)
  print(inputs$cohort)
  for (name in cfg$model_order) {
    meta <- inputs$train$meta
    if (name != "Pooled") meta <- meta[meta$study_id == name, , drop = FALSE]
    counts <- inputs$train$counts[, meta$sample_uid, drop = FALSE]
    rec <- recipe08(counts, meta, cfg)
    x <- transform08(counts, rec)
    cat(name, ": training", nrow(x), "samples /", length(rec$universe), "CLR genera /", ncol(x), "selected genera\n")
    for (ext in inputs$external) stopifnot(ncol(transform08(ext$counts, rec)) == ncol(x))
  }
  cat("CHECK PASSED: no model fitting, predictions, figures, or result writes performed.\n")
} else {
  pandoc <- "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
  if (dir.exists(pandoc)) Sys.setenv(RSTUDIO_PANDOC = pandoc)
  dir.create(cfg$out, recursive = TRUE, showWarnings = FALSE)
  rmarkdown::render(file.path(root, "analysis/08_external_validation/08_external_validation.Rmd"),
    params = list(run_analysis = TRUE, use_saved_results = identical(args08, "--plots")), output_file = "08_external_validation.html", output_dir = cfg$out,
    knit_root_dir = root, envir = new.env(), quiet = FALSE)
}

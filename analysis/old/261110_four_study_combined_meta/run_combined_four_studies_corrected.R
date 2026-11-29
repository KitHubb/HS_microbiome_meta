#!/usr/bin/env Rscript

# Compatibility wrapper for the installed dplyr version. The analysis source is
# evaluated unchanged except that slice_head() receives a precomputed constant.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
wrapper_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_combined_four_studies_corrected.R"
source_path <- file.path(dirname(normalizePath(wrapper_path)), "analyze_combined_four_studies.R")
code <- readLines(source_path, warn = FALSE)
code <- sub(
  "slice_head\\(n = min\\(25, n\\(\\)\\)\\)",
  "slice_head(n = min(25, nrow(mixed)))",
  code
)
eval(parse(text = code), envir = globalenv())

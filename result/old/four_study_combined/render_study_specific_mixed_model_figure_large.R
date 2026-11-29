#!/usr/bin/env Rscript

# Re-render the study-specific mixed-model figure at exactly 1.3x the
# previous width and 1.8x the previous height, keeping text/point sizes fixed.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
runner_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_study_specific_mixed_model_figure_large.R"
source_path <- file.path(dirname(normalizePath(runner_path)), "render_study_specific_mixed_model_figure.R")
code <- readLines(source_path, warn = FALSE)
code <- sub(
  "width = 4.5, height = 4.85",
  "width = 5.85, height = 8.73",
  code,
  fixed = TRUE
)
eval(parse(text = code), envir = globalenv())

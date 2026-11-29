#!/usr/bin/env Rscript

# Final poster layout: 1.3x width, 1.4x height, legends on the right.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
runner_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_study_specific_mixed_model_figure_final.R"
source_path <- file.path(dirname(normalizePath(runner_path)), "render_study_specific_mixed_model_figure.R")
code <- readLines(source_path, warn = FALSE)
code <- sub(
  "width = 4.5, height = 4.85",
  "width = 5.85, height = 6.79",
  code,
  fixed = TRUE
)
code <- gsub("nrow = 2, byrow = TRUE", "ncol = 1, byrow = TRUE", code, fixed = TRUE)
code <- sub('legend.position = "bottom"', 'legend.position = "right"', code, fixed = TRUE)
eval(parse(text = code), envir = globalenv())

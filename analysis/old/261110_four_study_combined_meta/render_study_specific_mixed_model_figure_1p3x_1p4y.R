#!/usr/bin/env Rscript

# Final poster size: 1.3x original width and 1.4x original height.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
runner_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_study_specific_mixed_model_figure_1p3x_1p4y.R"
source_path <- file.path(dirname(normalizePath(runner_path)), "render_study_specific_mixed_model_figure.R")
code <- readLines(source_path, warn = FALSE)
code <- sub(
  "width = 4.5, height = 4.85",
  "width = 5.85, height = 6.79",
  code,
  fixed = TRUE
)
eval(parse(text = code), envir = globalenv())

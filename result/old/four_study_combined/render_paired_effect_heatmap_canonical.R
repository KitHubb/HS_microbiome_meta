#!/usr/bin/env Rscript

# Canonical locale-safe renderer. The source keeps the earlier styling; this
# entry point replaces the escaped dagger marker before parsing.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
runner_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "render_paired_effect_heatmap_canonical.R"
source_path <- file.path(dirname(normalizePath(runner_path)), "render_paired_effect_heatmap_previous_style.R")
code <- readLines(source_path, warn = FALSE)
code <- gsub("\\u2020", "+", code, fixed = TRUE)
code <- sub(
  "Taxa ordered by pooled CLR difference; * FDR < 0.05, + nominal p < 0.05",
  "Taxa ordered by pooled CLR difference; no pooled p < 0.05",
  code,
  fixed = TRUE
)
eval(parse(text = code), envir = globalenv())

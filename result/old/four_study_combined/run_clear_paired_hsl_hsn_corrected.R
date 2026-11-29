#!/usr/bin/env Rscript

# Canonical corrected entry point. It fixes dplyr data masking so each study is
# fitted independently rather than comparing the study_id column to itself.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
runner_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_clear_paired_hsl_hsn_corrected.R"
source_path <- file.path(dirname(normalizePath(runner_path)), "analyze_clear_paired_hsl_hsn.R")
code <- readLines(source_path, warn = FALSE)
code <- sub("fit_study <- function(study_id) {", "fit_study <- function(study_name) {", code, fixed = TRUE)
code <- sub(
  "smd <- paired_md %>% filter(.data$study_id == study_id)",
  "smd <- paired_md %>% filter(.data$study_id == .env$study_name)",
  code,
  fixed = TRUE
)
code <- sub("study_id = study_id,", "study_id = study_name,", code, fixed = TRUE)
eval(parse(text = code), envir = globalenv())

#!/usr/bin/env Rscript

# Canonical compatibility entry point for this environment. It evaluates the
# documented analysis source with two small compatibility/name corrections.
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
runner_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else "run_combined_four_studies.R"
source_path <- file.path(dirname(normalizePath(runner_path)), "analyze_combined_four_studies.R")
code <- readLines(source_path, warn = FALSE)
code <- sub(
  "slice_head\\(n = min\\(25, n\\(\\)\\)\\)",
  "slice_head(n = min(25, nrow(mixed)))",
  code
)
code <- sub(
  'meta_effect_col <- if \\(\"pooled_effect\" %in% names\\(meta\\)\\) \"pooled_effect\" else if \\(\"effect_clr\" %in% names\\(meta\\)\\) \"effect_clr\" else NA_character_',
  'meta_effect_col <- if ("pooled_effect_clr" %in% names(meta)) "pooled_effect_clr" else if ("pooled_effect" %in% names(meta)) "pooled_effect" else if ("effect_clr" %in% names(meta)) "effect_clr" else NA_character_',
  code
)
eval(parse(text = code), envir = globalenv())

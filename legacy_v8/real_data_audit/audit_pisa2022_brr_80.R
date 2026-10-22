#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "real_data_audit", "output", "pisa_brr_80")
weights <- readRDS(file.path(
  output_dir, "pisa2022_aus_replicate_weights_internal.rds"
))
fits <- read.csv(
  file.path(output_dir, "replicate_fit_results.csv"), stringsAsFactors = FALSE
)
items <- read.csv(
  file.path(output_dir, "replicate_item_estimates.csv"), stringsAsFactors = FALSE
)
summary <- read.csv(
  file.path(output_dir, "difficulty_variance_summary.csv"),
  stringsAsFactors = FALSE
)
diagnostics <- read.csv(
  file.path(output_dir, "replicate_fit_diagnostics.csv"),
  stringsAsFactors = FALSE
)
matrices <- readRDS(file.path(output_dir, "pisa_variance_matrices.rds"))

stopifnot(
  identical(dim(weights$replicate_weights), c(12527L, 80L)),
  all(is.finite(weights$replicate_weights)),
  all(weights$replicate_weights > 0),
  nrow(fits) == 80L, !anyDuplicated(fits$replicate),
  identical(sort(fits$replicate), seq_len(80L)),
  all(fits$converged),
  all(fits$boundary_count <= ceiling(0.02 * 2L * 152L)),
  sum(fits$boundary_count) / (80L * 2L * 152L) <= 0.02,
  all(is.finite(fits$objective)),
  nrow(items) == 80L * 152L,
  !anyDuplicated(items[c("replicate", "item")]),
  all(is.finite(items$difficulty)), all(is.finite(items$discrimination)),
  nrow(summary) == 152L,
  all(is.finite(summary$brr_population_se)),
  all(summary$brr_population_se > 0),
  all(is.finite(summary$computational_subsampling_se)),
  all(summary$computational_subsampling_se > 0),
  all(abs(matrices$brr_difficulty - t(matrices$brr_difficulty)) < 1e-10),
  all(abs(matrices$combined_difficulty -
            t(matrices$combined_difficulty)) < 1e-10),
  nrow(diagnostics) == 1L,
  diagnostics$boundary_gate_pass
)
cat("PISA_BRR_80_AUDIT_OK\n")

#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "real_data_audit", "output", "pisa_hybrid_3pl")
summary <- read.csv(file.path(output_dir, "full_hybrid_summary.csv"),
                    stringsAsFactors = FALSE)
items <- read.csv(file.path(output_dir, "full_hybrid_items.csv"),
                  stringsAsFactors = FALSE)
fit <- readRDS(file.path(output_dir, "full_hybrid_fit.rds"))
stopifnot(
  nrow(summary) == 1L, summary$n == 12527L, summary$items == 152L,
  summary$free_guessing_items == 112L,
  summary$fixed_zero_guessing_items == 40L,
  summary$parameter_count == 416L,
  summary$converged, summary$boundary_count == 0L,
  nrow(items) == 152L, !anyDuplicated(items$item),
  sum(items$free_guessing) == 112L,
  all(items$guessing[!items$free_guessing] == 0),
  all(items$guessing[items$free_guessing] > 0),
  all(items$guessing[items$free_guessing] < 0.40),
  all(is.finite(items$difficulty)),
  all(is.finite(items$discrimination)),
  fit$spec$parameter_count == 416L
)
cat("PISA_HYBRID_3PL_FULL_AUDIT_OK\n")

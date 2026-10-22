#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "application_target_scale_30" else
  "application_target_scale_smoke"
output_dir <- file.path(root, "real_data_audit", "output", output_name)
x <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
items <- read.csv(file.path(output_dir, "item_results.csv"), stringsAsFactors = FALSE)
expected_reps <- if (mode == "formal") 30L else 1L

stopifnot(
  nrow(x) == 3L * expected_reps,
  nrow(items) == 3L * expected_reps * 152L,
  !anyDuplicated(x[c("replication", "method")]),
  !anyDuplicated(items[c("replication", "method", "item")]),
  all(table(x$method) == expected_reps),
  all(x$converged), all(x$boundary_count <= ceiling(0.02 * 2L * 152L)),
  all(is.finite(x$difficulty_mse_full)), all(is.finite(x$difficulty_mae_full)),
  all(is.finite(x$difficulty_correlation_full)),
  all(x$min_probability > 0), all(x$max_probability < 1),
  all(x$stratum_mass_max_error[!is.na(x$stratum_mass_max_error)] <= 1e-10),
  all(is.finite(items$difficulty_estimate)),
  all(is.finite(items$discrimination_estimate))
)
cat(if (mode == "formal") "PISA_TARGET_SCALE_30_AUDIT_OK\n" else
      "PISA_TARGET_SCALE_SMOKE_AUDIT_OK\n")

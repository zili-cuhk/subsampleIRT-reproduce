#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "application_path_matched_uniform_30" else
  "application_path_matched_uniform_smoke"
output_dir <- file.path(root, "real_data_audit", "output", output_name)
expected_reps <- if (mode == "formal") 30L else 1L

fit_results <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
item_results <- read.csv(file.path(output_dir, "item_results.csv"), stringsAsFactors = FALSE)
paired <- read.csv(file.path(
  output_dir, "paired_path_matched_summary.csv"
), stringsAsFactors = FALSE)
gate <- read.csv(file.path(output_dir, "gate_status.csv"), stringsAsFactors = FALSE)

stopifnot(
  nrow(fit_results) == expected_reps,
  nrow(item_results) == expected_reps * 152L,
  !anyDuplicated(fit_results$replication),
  !anyDuplicated(item_results[c("replication", "item")]),
  identical(sort(fit_results$replication), seq_len(expected_reps)),
  all(fit_results$method == "path_matched_uniform"),
  all(fit_results$converged),
  all(fit_results$boundary_count <= ceiling(0.02 * 2L * 152L)),
  all(is.finite(fit_results$difficulty_mse_full)),
  all(is.finite(fit_results$difficulty_mae_full)),
  all(is.finite(fit_results$difficulty_correlation_full)),
  all(fit_results$min_probability >= fit_results$epsilon / fit_results$n - 1e-12),
  all(fit_results$max_probability < 1),
  all(fit_results$stratum_mass_max_error <= 1e-12),
  all(is.finite(item_results$difficulty_estimate)),
  all(is.finite(item_results$discrimination_estimate)),
  all(paired$paired_repetitions == expected_reps),
  isTRUE(gate$complete),
  isTRUE(gate$numerical_pass)
)

cat(if (mode == "formal") "PISA_PATH_MATCHED_UNIFORM_30_AUDIT_OK\n" else
  "PISA_PATH_MATCHED_UNIFORM_SMOKE_AUDIT_OK\n")

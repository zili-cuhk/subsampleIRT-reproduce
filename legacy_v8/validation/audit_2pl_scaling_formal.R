# Structural audit for the formal or smoke scaling experiment.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "2pl_scaling_formal_v5_fixed_ht" else "2pl_scaling_smoke_v5_fixed_ht"
output_dir <- file.path(root, "validation", "output", output_name)
x <- read.csv(file.path(output_dir, "scaling_results.csv"), stringsAsFactors = FALSE)
expected_n <- if (mode == "formal") c(5000L, 10000L, 20000L, 40000L) else c(2500L, 5000L)
expected_reps <- if (mode == "formal") 10L else 1L

stopifnot(
  nrow(x) == length(expected_n) * expected_reps,
  identical(sort(unique(x$n)), sort(expected_n)),
  all(table(x$n) == expected_reps),
  !anyDuplicated(x[c("n", "dataset_rep")]),
  all(x$full_converged), all(x$final_converged),
  all(x$full_boundary_count == 0), all(x$final_boundary_count == 0),
  all(x$variance_available), all(x$probability_valid),
  all(x$covariance_implementation == "fixed_rW_centered_r_rminus1"),
  all(is.finite(x$ht_normalizer_ratio)), all(x$ht_normalizer_ratio > 0),
  all(x$stratum_mass_max_error <= 1e-10),
  all(is.finite(x$difficulty_mse_full)),
  all(is.finite(x$target_total_seconds)), all(x$target_total_seconds > 0),
  all(is.finite(x$pilot_seconds + x$score_opg_seconds +
                  x$probability_seconds + x$final_seconds)),
  all(is.finite(x$approximate_peak_r_heap_mb)),
  all(is.finite(x$principal_object_mb))
)
cat(if (mode == "formal") "SCALING_FORMAL_AUDIT_OK\n" else
      "SCALING_SMOKE_AUDIT_OK\n")

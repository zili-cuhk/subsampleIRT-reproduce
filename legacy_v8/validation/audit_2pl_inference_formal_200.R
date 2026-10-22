# Structural audit for the formal or smoke inference experiment.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") {
  "2pl_inference_formal_200_v5_fixed_ht"
} else "2pl_inference_smoke_v5_fixed_ht"
output_dir <- file.path(root, "validation", "output", output_name)
fits <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
intervals <- read.csv(file.path(output_dir, "interval_results.csv"), stringsAsFactors = FALSE)
expected_datasets <- if (mode == "formal") 200L else 2L

stopifnot(
  nrow(fits) == 2L * expected_datasets,
  nrow(intervals) == 2L * expected_datasets * 20L,
  !anyDuplicated(fits[c("dataset_rep", "design")]),
  !anyDuplicated(intervals[c("dataset_rep", "design", "item")]),
  all(table(fits$design) == expected_datasets),
  all(fits$converged), all(fits$variance_available),
  all(fits$boundary_count == 0),
  all(is.finite(fits$difficulty_mse_full)),
  all(is.finite(fits$ht_normalizer_ratio)),
  all(fits$ht_normalizer_ratio > 0),
  all(fits$implementation == "fixed_rW_centered_r_rminus1"),
  all(is.finite(intervals$standard_error)),
  all(intervals$standard_error >= 0),
  all(is.finite(intervals$error)),
  all(intervals$covered %in% c(TRUE, FALSE))
)
cat(if (mode == "formal") "INFERENCE_FORMAL_200_AUDIT_OK\n" else
      "INFERENCE_SMOKE_AUDIT_OK\n")

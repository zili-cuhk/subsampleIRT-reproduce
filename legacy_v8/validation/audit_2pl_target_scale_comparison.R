# Structural audit for formal or smoke target-scale comparison output.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "2pl_target_scale_comparison" else "2pl_target_scale_smoke"
output_dir <- file.path(root, "validation", "output", output_name)
results <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
items <- read.csv(file.path(output_dir, "item_results.csv"), stringsAsFactors = FALSE)

dataset_reps <- if (mode == "formal") 200L else 2L
subsample_reps <- if (mode == "formal") 2L else 1L
expected_fits <- 3L * dataset_reps * subsample_reps * 2L
expected_item_rows <- dataset_reps * subsample_reps * 2L * (20L + 20L + 40L)
stopifnot(
  nrow(results) == expected_fits,
  nrow(items) == expected_item_rows,
  !anyDuplicated(results[c("cell", "dataset_rep", "subsample_rep", "method")]),
  !anyDuplicated(items[c("cell", "dataset_rep", "subsample_rep", "method", "item")]),
  all(results$converged), all(results$boundary_count == 0L),
  all(is.finite(results$difficulty_mse_full)),
  all(is.finite(results$difficulty_mse_true)),
  all(is.finite(results$discrimination_mse_full)),
  all(results$min_probability >= results$epsilon / results$n - 1e-10),
  all(results$regularization == "lower_bound"),
  all(results$curvature == "opg")
)
cat(if (mode == "formal") "TARGET_SCALE_AUDIT_OK\n" else "TARGET_SCALE_SMOKE_AUDIT_OK\n")

# Structural audit for the completed repeated-data Monte Carlo checkpoint.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_repeated_data_mc")

datasets <- read.csv(file.path(output_dir, "dataset_results.csv"))
subsamples <- read.csv(file.path(output_dir, "subsample_results.csv"))
items <- read.csv(file.path(output_dir, "item_results.csv"))
fit_files <- list.files(file.path(output_dir, "full_fits"), pattern = "[.]rds$")

stopifnot(
  nrow(datasets) == 600L,
  nrow(subsamples) == 2400L,
  nrow(items) == 80000L,
  !anyDuplicated(datasets[c("cell", "dataset_rep")]),
  !anyDuplicated(subsamples[c("cell", "dataset_rep", "subsample_rep", "method")]),
  all(datasets$converged),
  all(subsamples$converged),
  all(datasets$boundary_count == 0L),
  all(subsamples$boundary_count == 0L),
  all(is.finite(datasets$difficulty_mse_true)),
  all(is.finite(datasets$discrimination_mse_true)),
  all(is.finite(subsamples$difficulty_mse_full)),
  all(is.finite(subsamples$difficulty_mse_true)),
  all(is.finite(subsamples$discrimination_mse_full)),
  all(is.finite(subsamples$discrimination_mse_true)),
  length(fit_files) == 600L
)

cat("REPEATED_DATA_AUDIT_OK\n")

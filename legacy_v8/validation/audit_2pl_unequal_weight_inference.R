# Structural and numerical audit for unequal-base-weight validation.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_unequal_weights")
fits <- read.csv(file.path(output_dir, "fit_results.csv"))
intervals <- read.csv(file.path(output_dir, "interval_results.csv"))
summary <- read.csv(file.path(output_dir, "summary.csv"))
target <- summary[summary$design == "target_optimal", ]
uniform <- summary[summary$design == "uniform", ]

stopifnot(
  nrow(fits) == 20L, nrow(intervals) == 240L, nrow(summary) == 2L,
  !anyDuplicated(fits[c("dataset_rep", "design")]),
  !anyDuplicated(intervals[c("dataset_rep", "design", "item")]),
  all(fits$converged),
  all(is.finite(intervals$standard_error)), all(intervals$standard_error > 0),
  all(fits$min_probability > 0), all(fits$max_probability < 1),
  target$coverage_95 >= 0.90, target$coverage_95 <= 0.99,
  target$mean_item_ese_ase_ratio >= 0.75,
  target$mean_item_ese_ase_ratio <= 1.25,
  target$mean_difficulty_mse_full < uniform$mean_difficulty_mse_full
)
cat("UNEQUAL_WEIGHT_INFERENCE_AUDIT_OK\n")

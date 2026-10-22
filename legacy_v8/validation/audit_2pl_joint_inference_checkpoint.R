# Structural audit for the completed joint-target and inference checkpoint.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_joint_inference")
full <- read.csv(file.path(output_dir, "full_results.csv"))
fits <- read.csv(file.path(output_dir, "fit_results.csv"))
intervals <- read.csv(file.path(output_dir, "interval_results.csv"))
fit_files <- list.files(file.path(output_dir, "full_fits"), pattern = "[.]rds$")

stopifnot(
  nrow(full) == 10L, nrow(fits) == 30L, nrow(intervals) == 1000L,
  length(fit_files) == 10L,
  !anyDuplicated(full["dataset_rep"]),
  !anyDuplicated(fits[c("dataset_rep", "design")]),
  !anyDuplicated(intervals[c("dataset_rep", "design", "component", "item")]),
  all(full$converged), all(fits$converged),
  all(is.finite(fits$difficulty_mse_full)),
  all(is.finite(fits$log_discrimination_mse_full)),
  all(is.finite(fits$joint_loss_full)),
  all(is.finite(intervals$standard_error)),
  all(intervals$standard_error >= 0)
)
cat("JOINT_INFERENCE_AUDIT_OK\n")

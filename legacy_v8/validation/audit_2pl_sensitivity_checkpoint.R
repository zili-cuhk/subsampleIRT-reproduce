# Structural audit for the completed sensitivity checkpoint.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "validation", "output", "2pl_sensitivity")
full <- read.csv(file.path(output_dir, "full_results.csv"))
subsamples <- read.csv(file.path(output_dir, "subsample_results.csv"))
fit_files <- list.files(file.path(output_dir, "full_fits"), pattern = "[.]rds$")

stopifnot(
  nrow(full) == 100L,
  nrow(subsamples) == 400L,
  length(fit_files) == 100L,
  !anyDuplicated(full[c("setting", "dataset_rep")]),
  !anyDuplicated(subsamples[c(
    "setting", "dataset_rep", "subsample_rep", "method"
  )]),
  all(full$converged), all(subsamples$converged),
  all(is.finite(full$difficulty_mse_true)),
  all(is.finite(subsamples$difficulty_mse_full)),
  all(is.finite(subsamples$difficulty_mse_true)),
  all(is.finite(subsamples$effective_probability_n))
)
cat("SENSITIVITY_AUDIT_OK\n")

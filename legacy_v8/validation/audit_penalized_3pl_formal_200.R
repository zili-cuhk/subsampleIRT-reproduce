# Structural audit for the formal penalized-3PL evidence.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_dir <- file.path(
  root, "validation", "output",
  if (mode == "formal") "penalized_3pl_formal_200_v2" else
    "penalized_3pl_formal_smoke_v2"
)
full <- read.csv(file.path(output_dir, "full_results.csv"), stringsAsFactors = FALSE)
fits <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
inference <- read.csv(file.path(output_dir, "inference_results.csv"),
                      stringsAsFactors = FALSE)
expected <- if (mode == "formal") 200L else 1L
expected_inference <- expected * 2L * (2L * 36L)
stopifnot(
  nrow(full) == 3L * expected,
  nrow(fits) == 3L * 5L * expected,
  !anyDuplicated(full[c("cell", "dataset_rep")]),
  !anyDuplicated(fits[c("cell", "dataset_rep", "method")]),
  all(table(full$cell) == expected),
  all(table(fits$cell, fits$method) == expected),
  all(full$converged), all(fits$converged),
  all(is.finite(full$boundary_count)),
  all(is.finite(fits$boundary_count)),
  all(is.finite(fits$difficulty_mse_full)),
  all(is.finite(fits$discrimination_mse_full)),
  all(is.finite(fits$guessing_mse_full)),
  all(is.finite(fits$reported_joint_mse_full)),
  all(is.finite(fits$native_mse_full)),
  all(fits$min_probability > 0), all(fits$max_probability < 1),
  all(fits$stratum_mass_max_error[!is.na(fits$stratum_mass_max_error)] <= 1e-10),
  nrow(inference) == expected_inference,
  !anyDuplicated(inference[c(
    "cell", "dataset_rep", "method", "family", "item_number"
  )]),
  all(is.finite(inference$error)),
  all(is.finite(inference$standard_error)),
  all(inference$standard_error > 0)
)
cat(if (mode == "formal") "PENALIZED_3PL_FORMAL_200_AUDIT_OK\n" else
      "PENALIZED_3PL_FORMAL_SMOKE_AUDIT_OK\n")

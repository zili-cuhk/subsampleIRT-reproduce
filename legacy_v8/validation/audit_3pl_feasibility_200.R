# Structural audit for formal or smoke 3PL feasibility output.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "3pl_feasibility_200" else "3pl_feasibility_smoke"
output_dir <- file.path(root, "validation", "output", output_name)
full <- read.csv(file.path(output_dir, "full_results.csv"), stringsAsFactors = FALSE)
fits <- read.csv(file.path(output_dir, "fit_results.csv"), stringsAsFactors = FALSE)
expected <- if (mode == "formal") 200L else 2L
fit_files <- list.files(file.path(output_dir, "full_fits"), pattern = "[.]rds$")

stopifnot(
  nrow(full) == expected, nrow(fits) == 2L * expected,
  length(fit_files) == expected,
  !anyDuplicated(full$dataset_rep),
  !anyDuplicated(fits[c("dataset_rep", "method")]),
  all(table(fits$method) == expected),
  all(full$converged), all(fits$converged),
  all(is.finite(full$boundary_count)), all(full$boundary_count >= 0),
  all(is.finite(fits$boundary_count)), all(fits$boundary_count >= 0),
  all(is.finite(full$difficulty_mse_true)),
  all(is.finite(full$discrimination_mse_true)),
  all(is.finite(full$guessing_mse_true)),
  all(is.finite(fits$difficulty_mse_full)),
  all(is.finite(fits$discrimination_mse_full)),
  all(is.finite(fits$guessing_mse_full)),
  all(fits$min_probability > 0), all(fits$max_probability < 1)
)
if (mode == "formal") {
  stopifnot(all(full$boundary_count <= 2L), all(fits$boundary_count <= 2L))
}
cat(if (mode == "formal") "THREE_PL_FEASIBILITY_200_AUDIT_OK\n" else
      "THREE_PL_FEASIBILITY_SMOKE_AUDIT_OK\n")

#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(
  root, "real_data_audit", "output", "pisa_exact_conditional_variance_v5"
)

diagnostics <- read.csv(
  file.path(output_dir, "run_diagnostics.csv"), stringsAsFactors = FALSE
)
components <- read.csv(
  file.path(output_dir, "variance_component_summary.csv"),
  stringsAsFactors = FALSE
)
items <- read.csv(
  file.path(output_dir, "difficulty_variance_summary.csv"),
  stringsAsFactors = FALSE
)
read_matrix <- function(name) {
  x <- read.csv(file.path(output_dir, name), check.names = FALSE)
  row_names <- x$item
  matrix_value <- as.matrix(x[, -1L, drop = FALSE])
  storage.mode(matrix_value) <- "double"
  rownames(matrix_value) <- row_names
  matrix_value
}
brr <- read_matrix("brr_difficulty_matrix.csv")
conditional <- read_matrix("conditional_difficulty_matrix.csv")
combined <- read_matrix("combined_difficulty_matrix.csv")

dimension_pass <- nrow(items) == 152L &&
  identical(dim(brr), c(152L, 152L)) &&
  identical(dim(conditional), c(152L, 152L)) &&
  identical(dim(combined), c(152L, 152L))
finite_pass <- all(is.finite(brr)) && all(is.finite(conditional)) &&
  all(is.finite(combined)) && all(is.finite(items$combined_se))
symmetry_error <- max(
  abs(brr - t(brr)), abs(conditional - t(conditional)),
  abs(combined - t(combined))
)
addition_error <- max(abs(combined - brr - conditional))
minimum_eigenvalue <- min(
  eigen(brr, symmetric = TRUE, only.values = TRUE)$values,
  eigen(conditional, symmetric = TRUE, only.values = TRUE)$values,
  eigen(combined, symmetric = TRUE, only.values = TRUE)$values
)
design_pass <- nrow(diagnostics) == 1L &&
  diagnostics$implementation ==
    "fixed_rW_centered_r_rminus1_exact_path_mass" &&
  diagnostics$final_converged &&
  diagnostics$stratum_mass_max_error <= 1e-10 &&
  diagnostics$probability_sum_error <= 1e-10 &&
  diagnostics$min_probability >= diagnostics$lower_bound - 1e-12 &&
  diagnostics$max_abs_difference_from_frozen_exact_point_fit <= 1e-3
component_pass <- identical(
  components$component,
  c("BRR population", "conditional subsampling", "combined")
)

gate <- data.frame(
  dimension_pass = dimension_pass,
  finite_pass = finite_pass,
  symmetry_error = symmetry_error,
  addition_error = addition_error,
  minimum_eigenvalue = minimum_eigenvalue,
  design_pass = design_pass,
  component_pass = component_pass,
  overall_pass = dimension_pass && finite_pass && symmetry_error <= 1e-10 &&
    addition_error <= 1e-10 && minimum_eigenvalue >= -1e-8 &&
    design_pass && component_pass,
  stringsAsFactors = FALSE
)
write.csv(gate, file.path(output_dir, "gate_status.csv"), row.names = FALSE)
print(gate)
if (!gate$overall_pass) stop("The corrected PISA variance audit failed.")
cat("PISA_EXACT_CONDITIONAL_VARIANCE_V5_AUDIT_OK\n")

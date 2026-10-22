#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(root, "real_data_audit", "output", "pisa_brr_80")
results <- read.csv(
  file.path(output_dir, "replicate_fit_results.csv"), stringsAsFactors = FALSE
)
items <- read.csv(
  file.path(output_dir, "replicate_item_estimates.csv"), stringsAsFactors = FALSE
)
analysis <- readRDS(file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
))
benchmark <- readRDS(file.path(
  root, "real_data_audit", "output", "application_all_items", "fits",
  "primary_weighted.rds"
))
subsample <- readRDS(file.path(
  root, "real_data_audit", "output", "application_all_items", "fits",
  "primary_target_optimal_rep01.rds"
))

if (nrow(results) != 80L || anyDuplicated(results$replicate) ||
    !all(results$converged) || nrow(items) != 80L * ncol(analysis$Y_primary) ||
    anyDuplicated(items[c("replicate", "item")])) {
  stop("The 80 exact BRR refits are not complete and valid.", call. = FALSE)
}
fit_diagnostics <- data.frame(
  replicate_fits = nrow(results),
  convergence_rate = mean(results$converged),
  total_boundary_coordinates = sum(results$boundary_count),
  boundary_coordinate_rate = sum(results$boundary_count) /
    (nrow(results) * 2L * ncol(analysis$Y_primary)),
  maximum_boundaries_in_one_fit = max(results$boundary_count),
  per_fit_two_percent_limit = ceiling(0.02 * 2L * ncol(analysis$Y_primary)),
  boundary_gate_pass = max(results$boundary_count) <=
    ceiling(0.02 * 2L * ncol(analysis$Y_primary)) &&
    sum(results$boundary_count) /
      (nrow(results) * 2L * ncol(analysis$Y_primary)) <= 0.02,
  stringsAsFactors = FALSE
)
write.csv(
  fit_diagnostics, file.path(output_dir, "replicate_fit_diagnostics.csv"),
  row.names = FALSE
)
ordered_items <- colnames(analysis$Y_primary)
difficulty_matrix <- matrix(NA_real_, 80L, length(ordered_items))
discrimination_matrix <- matrix(NA_real_, 80L, length(ordered_items))
for (replicate_index in seq_len(80L)) {
  rows <- items[items$replicate == replicate_index, , drop = FALSE]
  rows <- rows[match(ordered_items, rows$item), , drop = FALSE]
  if (anyNA(rows$item)) stop("BRR item ordering is incomplete.")
  difficulty_matrix[replicate_index, ] <- rows$difficulty
  discrimination_matrix[replicate_index, ] <- rows$discrimination
}
difficulty_delta <- sweep(
  difficulty_matrix, 2L, benchmark$difficulty, "-"
)
discrimination_delta <- sweep(
  discrimination_matrix, 2L, benchmark$discrimination, "-"
)
fay_coefficient <- 0.05
brr_difficulty <- fay_coefficient * crossprod(difficulty_delta)
brr_discrimination <- fay_coefficient * crossprod(discrimination_delta)
brr_difficulty <- (brr_difficulty + t(brr_difficulty)) / 2
brr_discrimination <- (brr_discrimination + t(brr_discrimination)) / 2

if (is.null(subsample$covariance_target) ||
    !identical(dim(subsample$covariance_target), dim(brr_difficulty))) {
  stop("Frozen computational-subsampling covariance is unavailable.")
}
computational <- (subsample$covariance_target +
                    t(subsample$covariance_target)) / 2
total <- brr_difficulty + computational
eigen_brr <- eigen(brr_difficulty, symmetric = TRUE, only.values = TRUE)$values
eigen_computational <- eigen(
  computational, symmetric = TRUE, only.values = TRUE
)$values
eigen_total <- eigen(total, symmetric = TRUE, only.values = TRUE)$values
if (min(eigen_brr) < -1e-8 || min(eigen_computational) < -1e-8 ||
    min(eigen_total) < -1e-8) {
  stop("A PISA variance component is not positive semidefinite.")
}

brr_se <- sqrt(pmax(diag(brr_difficulty), 0))
computational_se <- sqrt(pmax(diag(computational), 0))
total_se <- sqrt(pmax(diag(total), 0))
item_summary <- data.frame(
  item = ordered_items,
  full_difficulty = benchmark$difficulty,
  subsample_difficulty = subsample$difficulty,
  brr_population_se = brr_se,
  computational_subsampling_se = computational_se,
  combined_se = total_se,
  computational_variance_fraction = diag(computational) / diag(total),
  stringsAsFactors = FALSE
)
write.csv(
  item_summary, file.path(output_dir, "difficulty_variance_summary.csv"),
  row.names = FALSE
)
component_summary <- data.frame(
  component = c("BRR population", "computational subsampling", "combined"),
  median_se = c(median(brr_se), median(computational_se), median(total_se)),
  mean_se = c(mean(brr_se), mean(computational_se), mean(total_se)),
  minimum_se = c(min(brr_se), min(computational_se), min(total_se)),
  maximum_se = c(max(brr_se), max(computational_se), max(total_se)),
  minimum_eigenvalue = c(
    min(eigen_brr), min(eigen_computational), min(eigen_total)
  ),
  stringsAsFactors = FALSE
)
write.csv(
  component_summary, file.path(output_dir, "variance_component_summary.csv"),
  row.names = FALSE
)
saveRDS(list(
  fay_brr_coefficient = fay_coefficient,
  brr_difficulty = brr_difficulty,
  brr_discrimination = brr_discrimination,
  computational_difficulty = computational,
  combined_difficulty = total
), file.path(output_dir, "pisa_variance_matrices.rds"))
print(component_summary)
print(fit_diagnostics)
cat("PISA_BRR_80_SUMMARY_OK\n")

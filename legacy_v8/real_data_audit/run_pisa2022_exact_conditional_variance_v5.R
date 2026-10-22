#!/usr/bin/env Rscript

# Recomputes the designated PISA conditional covariance using the same exact
# lower-bounded path-mass design as the 30-repetition point-estimation table.
# Private person-level data and checkpoints remain outside the release tree.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

default_private_root <- normalizePath(
  file.path(root, "..", "..", ".."), mustWork = TRUE
)
private_root <- Sys.getenv("PISA_PRIVATE_PROJECT_ROOT", default_private_root)
analysis_path <- file.path(
  private_root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
)
benchmark_path <- file.path(
  private_root, "real_data_audit", "output", "application_all_items", "fits",
  "primary_weighted.rds"
)
if (!file.exists(analysis_path) || !file.exists(benchmark_path)) {
  stop("Private PISA analysis data or the frozen full-data fit is unavailable.")
}

public_output <- file.path(
  root, "real_data_audit", "output", "pisa_exact_conditional_variance_v5"
)
private_checkpoint <- file.path(
  private_root, "theory_closure_runs_20260825",
  "pisa_exact_conditional_variance_v5"
)
dir.create(public_output, recursive = TRUE, showWarnings = FALSE)
dir.create(private_checkpoint, recursive = TRUE, showWarnings = FALSE)

analysis <- readRDS(analysis_path)
benchmark <- readRDS(benchmark_path)
if (!isTRUE(benchmark$converged)) stop("Frozen PISA full-data fit did not converge.")
Y <- analysis$Y_primary
weights <- analysis$SENWT
strata <- analysis$BOOKID
n <- nrow(Y)
items <- ncol(Y)
r0 <- 2500L
r <- 5000L
epsilon <- 0.10
quadrature <- normal_gauss_quadrature(11L)
pilot_seed <- 202829701L
final_seed <- 202839709L
core_path <- file.path(root, "R", "irt_2pl_mml_core.R")
core_md5 <- unname(tools::md5sum(core_path))

design_path <- file.path(private_checkpoint, "design_checkpoint.rds")
if (file.exists(design_path)) {
  design <- readRDS(design_path)
  if (!identical(design$core_md5, core_md5) ||
      design$pilot_seed != pilot_seed || design$final_seed != final_seed) {
    stop("Existing private design checkpoint belongs to a different code or seed plan.")
  }
} else {
  set.seed(pilot_seed)
  pilot_index <- sample.int(n, r0, replace = TRUE)
  pilot_fit <- fit_2pl_mml(
    Y[pilot_index, , drop = FALSE], case_weights = weights[pilot_index],
    quadrature = quadrature
  )
  if (!isTRUE(pilot_fit$converged)) stop("Exact-design PISA pilot did not converge.")
  probability <- sampling_probabilities_2pl(
    Y, pilot_fit, method = "target_optimal", target = "difficulty",
    floor_mixture = epsilon, strata = strata, base_weights = weights,
    regularization = "lower_bound", curvature = "opg"
  )
  expected_mass <- tapply(weights, strata, sum) / sum(weights)
  mass_error <- max(abs(tapply(probability, strata, sum) - expected_mass))
  if (abs(sum(probability) - 1) > 1e-10 ||
      min(probability) < epsilon / n - 1e-10 || mass_error > 1e-10) {
    stop("The exact PISA probability map failed its constraints.")
  }
  set.seed(final_seed)
  final_index <- sample.int(n, r, replace = TRUE, prob = probability)
  design <- list(
    core_md5 = core_md5, pilot_seed = pilot_seed, final_seed = final_seed,
    pilot_fit = pilot_fit, probability = probability,
    final_index = final_index, mass_error = mass_error
  )
  saveRDS(design, design_path)
}

fit_path <- file.path(private_checkpoint, "fixed_ht_final_fit.rds")
if (file.exists(fit_path)) {
  fit_checkpoint <- readRDS(fit_path)
  if (!identical(fit_checkpoint$core_md5, core_md5)) {
    stop("Existing private final-fit checkpoint belongs to different code.")
  }
  final_fit <- fit_checkpoint$fit
  final_seconds <- fit_checkpoint$elapsed_seconds
} else {
  final_seconds <- system.time(final_fit <- fit_2pl_mml(
    Y[design$final_index, , drop = FALSE],
    case_weights = weights[design$final_index] /
      design$probability[design$final_index],
    likelihood_normalizer = r * sum(weights),
    start = design$pilot_fit$parameter, quadrature = quadrature
  ))["elapsed"]
  if (!isTRUE(final_fit$converged)) stop("Fixed-HT PISA final fit did not converge.")
  saveRDS(list(
    core_md5 = core_md5, elapsed_seconds = as.numeric(final_seconds),
    fit = final_fit
  ), fit_path)
}

covariance_path <- file.path(private_checkpoint, "centered_covariance.rds")
if (file.exists(covariance_path)) {
  covariance_checkpoint <- readRDS(covariance_path)
  if (!identical(covariance_checkpoint$core_md5, core_md5)) {
    stop("Existing private covariance checkpoint belongs to different code.")
  }
  covariance <- covariance_checkpoint$covariance
  covariance_seconds <- covariance_checkpoint$elapsed_seconds
} else {
  covariance_seconds <- system.time(covariance <-
    estimate_2pl_two_stage_covariance(
      Y[design$final_index, , drop = FALSE], final_fit,
      sampled_probability = design$probability[design$final_index],
      full_n = n, target = "difficulty",
      sampled_base_weights = weights[design$final_index],
      full_weight_sum = sum(weights)
    ))["elapsed"]
  saveRDS(list(
    core_md5 = core_md5, elapsed_seconds = as.numeric(covariance_seconds),
    covariance = covariance
  ), covariance_path)
}

conditional <- (covariance$covariance_target +
                  t(covariance$covariance_target)) / 2
conditional_eigen <- eigen(conditional, symmetric = TRUE, only.values = TRUE)$values
if (any(!is.finite(conditional)) || min(conditional_eigen) < -1e-8) {
  stop("Corrected PISA conditional covariance is invalid.")
}

# Reconstruct the 80-replicate BRR component from released item summaries.
replicate_items <- read.csv(file.path(
  root, "real_data_audit", "output", "pisa_brr_80",
  "replicate_item_estimates.csv"
), stringsAsFactors = FALSE)
ordered_items <- colnames(Y)
difficulty_matrix <- matrix(NA_real_, 80L, items)
for (replicate_index in seq_len(80L)) {
  rows <- replicate_items[
    replicate_items$replicate == replicate_index, , drop = FALSE
  ]
  rows <- rows[match(ordered_items, rows$item), , drop = FALSE]
  if (anyNA(rows$item)) stop("BRR item ordering is incomplete.")
  difficulty_matrix[replicate_index, ] <- rows$difficulty
}
difficulty_delta <- sweep(
  difficulty_matrix, 2L, benchmark$difficulty, "-"
)
brr <- 0.05 * crossprod(difficulty_delta)
brr <- (brr + t(brr)) / 2
combined <- brr + conditional

brr_se <- sqrt(pmax(diag(brr), 0))
conditional_se <- sqrt(pmax(diag(conditional), 0))
combined_se <- sqrt(pmax(diag(combined), 0))

reference_items <- read.csv(file.path(
  root, "real_data_audit", "output", "application_target_scale_30",
  "item_results.csv"
), stringsAsFactors = FALSE)
reference_items <- reference_items[
  reference_items$replication == 1L &
    reference_items$method == "difficulty_constrained", , drop = FALSE
]
reference_items <- reference_items[
  match(ordered_items, reference_items$item), , drop = FALSE
]
if (anyNA(reference_items$item)) stop("The exact-design reference fit is incomplete.")
reference_difference <- max(abs(
  final_fit$difficulty - reference_items$difficulty_estimate
))

boundary_count <-
  sum(abs(final_fit$intercept + 6) <= 1e-5 |
        abs(final_fit$intercept - 6) <= 1e-5) +
  sum(abs(final_fit$discrimination - 0.2) <= 1e-5 |
        abs(final_fit$discrimination - 3.0) <= 1e-5)

item_summary <- data.frame(
  item = ordered_items,
  full_difficulty = benchmark$difficulty,
  exact_subsample_difficulty = final_fit$difficulty,
  brr_population_se = brr_se,
  conditional_subsampling_se = conditional_se,
  combined_se = combined_se,
  conditional_variance_fraction = diag(conditional) / diag(combined),
  stringsAsFactors = FALSE
)
component_summary <- data.frame(
  component = c("BRR population", "conditional subsampling", "combined"),
  median_se = c(median(brr_se), median(conditional_se), median(combined_se)),
  mean_se = c(mean(brr_se), mean(conditional_se), mean(combined_se)),
  minimum_se = c(min(brr_se), min(conditional_se), min(combined_se)),
  maximum_se = c(max(brr_se), max(conditional_se), max(combined_se)),
  minimum_eigenvalue = c(
    min(eigen(brr, symmetric = TRUE, only.values = TRUE)$values),
    min(conditional_eigen),
    min(eigen(combined, symmetric = TRUE, only.values = TRUE)$values)
  ),
  stringsAsFactors = FALSE
)
diagnostics <- data.frame(
  implementation = "fixed_rW_centered_r_rminus1_exact_path_mass",
  pilot_seed = pilot_seed, final_seed = final_seed,
  n = n, items = items, r0 = r0, r = r,
  lower_bound = epsilon / n,
  stratum_mass_max_error = design$mass_error,
  probability_sum_error = abs(sum(design$probability) - 1),
  min_probability = min(design$probability),
  max_probability = max(design$probability),
  effective_probability_n = 1 / sum(design$probability^2),
  ht_normalizer_ratio = covariance$ht_normalizer_ratio,
  final_converged = final_fit$converged,
  boundary_count = boundary_count,
  final_seconds = as.numeric(final_seconds),
  covariance_seconds = as.numeric(covariance_seconds),
  max_abs_difference_from_frozen_exact_point_fit = reference_difference,
  core_md5 = core_md5,
  stringsAsFactors = FALSE
)

write.csv(
  item_summary, file.path(public_output, "difficulty_variance_summary.csv"),
  row.names = FALSE
)
write.csv(
  component_summary, file.path(public_output, "variance_component_summary.csv"),
  row.names = FALSE
)
write.csv(
  diagnostics, file.path(public_output, "run_diagnostics.csv"),
  row.names = FALSE
)
matrix_bundle <- list(
  fay_brr_coefficient = 0.05,
  brr_difficulty = brr,
  conditional_difficulty = conditional,
  combined_difficulty = combined,
  diagnostics = diagnostics
)
saveRDS(
  matrix_bundle,
  file.path(private_checkpoint, "pisa_variance_matrices.rds")
)
write.csv(
  data.frame(item = ordered_items, brr, check.names = FALSE),
  file.path(public_output, "brr_difficulty_matrix.csv"), row.names = FALSE
)
write.csv(
  data.frame(item = ordered_items, conditional, check.names = FALSE),
  file.path(public_output, "conditional_difficulty_matrix.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(item = ordered_items, combined, check.names = FALSE),
  file.path(public_output, "combined_difficulty_matrix.csv"), row.names = FALSE
)

print(component_summary)
print(diagnostics)
cat("PISA_EXACT_CONDITIONAL_VARIANCE_V5_OK\n")

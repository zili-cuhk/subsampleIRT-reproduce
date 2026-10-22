#!/usr/bin/env Rscript

# Thirty PISA repetitions for a path-matched uniform comparator.
#
# The comparator assigns the base-weight share of each retained response path
# to that path and samples uniformly within the path.  It therefore has the
# same path-mass constraints as the difficulty-targeted design while removing
# within-path influence weighting.  Existing application results are read-only.
# AO_MODE=smoke uses one repetition in a separate output directory.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "application_path_matched_uniform_30" else
  "application_path_matched_uniform_smoke"
output_dir <- file.path(root, "real_data_audit", "output", output_name)
task_dir <- file.path(output_dir, "tasks")
dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)

analysis <- readRDS(file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
))
benchmark <- readRDS(file.path(
  root, "real_data_audit", "output", "application_all_items", "fits",
  "primary_weighted.rds"
))
if (!isTRUE(benchmark$converged)) stop("Frozen PISA benchmark did not converge.")

Y <- analysis$Y_primary
weights <- analysis$SENWT
strata <- as.character(analysis$BOOKID)
n <- nrow(Y)
items <- ncol(Y)
r0 <- 2500L
r <- 5000L
epsilon <- 0.10
quadrature <- normal_gauss_quadrature(11L)
repetitions <- if (mode == "formal") 30L else 1L
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}
seed_base <- 202819000L

stratum_mass <- tapply(weights, strata, sum) / sum(weights)
stratum_size <- table(strata)
probability <- as.numeric(stratum_mass[strata] / stratum_size[strata])
names(probability) <- NULL
realized_mass <- tapply(probability, strata, sum)
mass_error <- max(abs(realized_mass[names(stratum_mass)] - stratum_mass))

if (abs(sum(probability) - 1) > 1e-12 ||
    min(probability) < epsilon / n - 1e-12 ||
    mass_error > 1e-12) {
  stop("Invalid path-matched uniform probabilities.")
}

boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance | abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}

new_tasks <- 0L
for (replication in seq_len(repetitions)) {
  task_path <- file.path(task_dir, sprintf("rep%02d.rds", replication))
  if (file.exists(task_path)) next
  if (new_tasks >= max_new_tasks) break

  pilot_seed <- seed_base + 10000L * replication + 701L
  set.seed(pilot_seed)
  pilot_index <- sample.int(n, r0, replace = TRUE)
  pilot_seconds <- system.time(pilot_fit <- fit_2pl_mml(
    Y[pilot_index, , drop = FALSE], case_weights = weights[pilot_index],
    quadrature = quadrature
  ))["elapsed"]
  if (!isTRUE(pilot_fit$converged)) stop("PISA shared pilot did not converge.")

  final_seed <- seed_base + 20000L * replication + 709L
  set.seed(final_seed)
  final_index <- sample.int(n, r, replace = TRUE, prob = probability)
  final_seconds <- system.time(fit <- tryCatch(
    fit_2pl_mml(
      Y[final_index, , drop = FALSE],
      case_weights = weights[final_index] / probability[final_index],
      start = pilot_fit$parameter, quadrature = quadrature
    ),
    error = function(e) list(
      converged = FALSE, convergence_code = NA_integer_,
      message = conditionMessage(e)
    )
  ))["elapsed"]

  difficulty_error <- if (isTRUE(fit$converged)) {
    fit$difficulty - benchmark$difficulty
  } else rep(NA_real_, items)

  result <- list(
    mode = mode,
    replication = replication,
    method = "path_matched_uniform",
    pilot_seed = pilot_seed,
    final_seed = final_seed,
    n = n,
    items = items,
    r0 = r0,
    r = r,
    epsilon = epsilon,
    regularization = "path_mass_matched_uniform",
    converged = isTRUE(fit$converged),
    convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else
      fit$convergence_code,
    boundary_count = boundary_count(fit),
    difficulty_mse_full = mean(difficulty_error^2),
    difficulty_mae_full = mean(abs(difficulty_error)),
    difficulty_correlation_full = if (isTRUE(fit$converged)) {
      cor(fit$difficulty, benchmark$difficulty)
    } else NA_real_,
    pilot_seconds = as.numeric(pilot_seconds),
    final_seconds = as.numeric(final_seconds),
    total_seconds = as.numeric(pilot_seconds + final_seconds),
    min_probability = min(probability),
    max_probability = max(probability),
    effective_probability_n = 1 / sum(probability^2),
    stratum_mass_max_error = mass_error,
    difficulty_full = benchmark$difficulty,
    difficulty_estimate = if (isTRUE(fit$converged)) fit$difficulty else
      rep(NA_real_, items),
    discrimination_full = benchmark$discrimination,
    discrimination_estimate = if (isTRUE(fit$converged)) fit$discrimination else
      rep(NA_real_, items),
    item = colnames(Y),
    message = if (is.null(fit$message)) "" else fit$message
  )

  temporary_path <- paste0(task_path, ".tmp")
  saveRDS(result, temporary_path)
  if (!file.rename(temporary_path, task_path)) {
    unlink(temporary_path)
    stop("Could not atomically install PISA task result: ", task_path)
  }
  new_tasks <- new_tasks + 1L
  message("Completed path-matched uniform PISA repetition: ", replication,
          ", new tasks=", new_tasks)
}

message("New path-matched uniform tasks completed: ", new_tasks)
message("Checkpoint directory: ", task_dir)

#!/usr/bin/env Rscript

# Thirty paired PISA design repetitions using the exact constrained map.
# Existing application outputs are read-only. AO_MODE=smoke uses one repetition.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "application_target_scale_30" else
  "application_target_scale_smoke"
output_dir <- file.path(root, "real_data_audit", "output", output_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
result_path <- file.path(output_dir, "fit_results.csv")
item_path <- file.path(output_dir, "item_results.csv")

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
strata <- analysis$BOOKID
n <- nrow(Y)
items <- ncol(Y)
r0 <- 2500L
r <- 5000L
epsilon <- 0.10
quadrature <- normal_gauss_quadrature(11L)
repetitions <- if (mode == "formal") 30L else 1L
methods <- c("difficulty_constrained", "native_constrained", "uniform")
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}
seed_base <- 202819000L

read_csv_or_empty <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE) else data.frame()
}
append_csv <- function(rows, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, rows), path, row.names = FALSE)
}
boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance | abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}

results <- read_csv_or_empty(result_path)
new_tasks <- 0L
for (replication in seq_len(repetitions)) {
  completed <- if (nrow(results)) results$method[results$replication == replication] else character()
  if (all(methods %in% completed)) next
  if (length(completed)) stop("Partially written PISA paired task detected.")
  if (new_tasks >= max_new_tasks) break

  pilot_seed <- seed_base + 10000L * replication + 701L
  set.seed(pilot_seed)
  pilot_index <- sample.int(n, r0, replace = TRUE)
  pilot_seconds <- system.time(pilot_fit <- fit_2pl_mml(
    Y[pilot_index, , drop = FALSE], case_weights = weights[pilot_index],
    quadrature = quadrature
  ))["elapsed"]
  if (!isTRUE(pilot_fit$converged)) stop("PISA shared pilot did not converge.")

  rows <- list()
  item_rows <- list()
  for (method_index in seq_along(methods)) {
    method <- methods[method_index]
    probability_seconds <- system.time(probability <- if (method == "uniform") {
      rep(1 / n, n)
    } else {
      sampling_probabilities_2pl(
        Y, pilot_fit, method = "target_optimal",
        target = if (method == "difficulty_constrained") "difficulty" else "native",
        floor_mixture = epsilon, strata = strata, base_weights = weights,
        regularization = "lower_bound", curvature = "opg"
      )
    })["elapsed"]
    expected_mass <- tapply(weights, strata, sum) / sum(weights)
    mass_error <- if (method == "uniform") NA_real_ else max(abs(
      tapply(probability, strata, sum) - expected_mass
    ))
    if (abs(sum(probability) - 1) > 1e-10 ||
        min(probability) < epsilon / n - 1e-10 ||
        (!is.na(mass_error) && mass_error > 1e-10)) {
      stop("Invalid PISA constrained probabilities.")
    }

    final_seed <- seed_base + 20000L * replication + 709L
    set.seed(final_seed)
    final_index <- sample.int(n, r, replace = TRUE, prob = probability)
    final_seconds <- system.time(fit <- tryCatch(
      fit_2pl_mml(
        Y[final_index, , drop = FALSE],
        case_weights = weights[final_index] / probability[final_index],
        start = pilot_fit$parameter, quadrature = quadrature,
        likelihood_normalizer = r * sum(weights)
      ),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]
    error <- if (isTRUE(fit$converged)) fit$difficulty - benchmark$difficulty else
      rep(NA_real_, items)
    rows[[method_index]] <- data.frame(
      mode = mode, replication = replication, method = method,
      pilot_seed = pilot_seed, final_seed = final_seed,
      n = n, items = items, r0 = r0, r = r, epsilon = epsilon,
      regularization = if (method == "uniform") "uniform" else "lower_bound",
      converged = isTRUE(fit$converged),
      convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
      boundary_count = boundary_count(fit),
      difficulty_mse_full = mean(error^2), difficulty_mae_full = mean(abs(error)),
      difficulty_correlation_full = if (isTRUE(fit$converged)) {
        cor(fit$difficulty, benchmark$difficulty)
      } else NA_real_,
      pilot_seconds = as.numeric(pilot_seconds),
      probability_seconds = as.numeric(probability_seconds),
      final_seconds = as.numeric(final_seconds),
      total_seconds = as.numeric(pilot_seconds + probability_seconds + final_seconds),
      min_probability = min(probability), max_probability = max(probability),
      effective_probability_n = 1 / sum(probability^2),
      stratum_mass_max_error = mass_error,
      message = if (is.null(fit$message)) "" else fit$message,
      stringsAsFactors = FALSE
    )
    if (isTRUE(fit$converged)) {
      item_rows[[method_index]] <- data.frame(
        mode = mode, replication = replication, method = method,
        item = colnames(Y), difficulty_full = benchmark$difficulty,
        difficulty_estimate = fit$difficulty,
        discrimination_full = benchmark$discrimination,
        discrimination_estimate = fit$discrimination,
        stringsAsFactors = FALSE
      )
    }
  }
  append_csv(do.call(rbind, rows), result_path)
  append_csv(do.call(rbind, item_rows), item_path)
  results <- read_csv_or_empty(result_path)
  new_tasks <- new_tasks + 1L
  message("Completed paired PISA target-scale repetition: ", replication,
          ", new tasks=", new_tasks)
}

message("New PISA paired tasks completed: ", new_tasks)
message("Checkpoint: ", result_path)

# Frozen computational scaling experiment for the exact constrained design.
# AO_MODE=smoke uses N={2500,5000} with one dataset per size.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "2pl_scaling_formal_v5_fixed_ht" else "2pl_scaling_smoke_v5_fixed_ht"
output_dir <- file.path(root, "validation", "output", output_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
result_path <- file.path(output_dir, "scaling_results.csv")
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

n_grid <- if (mode == "formal") c(5000L, 10000L, 20000L, 40000L) else c(2500L, 5000L)
dataset_reps <- if (mode == "formal") 10L else 1L
items <- 20L
epsilon <- 0.10
quadrature <- normal_gauss_quadrature(11L)
seed_base <- 202719000L

apply_four_forms <- function(Y, form) {
  administered <- list(1:12, 5:16, 9:20, c(1:4, 13:20))
  keep <- matrix(FALSE, nrow(Y), ncol(Y))
  for (level in seq_along(administered)) {
    index <- which(form == level)
    if (length(index)) keep[index, administered[[level]]] <- TRUE
  }
  Y[!keep] <- NA
  Y
}

read_csv_or_empty <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE) else data.frame()
}

append_csv <- function(row, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, row), path, row.names = FALSE)
}

boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance | abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}

results <- read_csv_or_empty(result_path)
new_tasks <- 0L
for (n in n_grid) {
  r0 <- as.integer(ceiling(0.15 * n))
  r <- as.integer(ceiling(0.30 * n))
  for (dataset_rep in seq_len(dataset_reps)) {
    done <- nrow(results) && any(results$n == n & results$dataset_rep == dataset_rep)
    if (done) next
    if (new_tasks >= max_new_tasks) break

    data_seed <- seed_base + 100000L * match(n, n_grid) + dataset_rep
    set.seed(data_seed)
    difficulty <- seq(-1.6, 1.6, length.out = items)
    discrimination <- seq(0.65, 1.45, length.out = items)
    Y <- simulate_2pl(n, difficulty, discrimination)
    strata <- sample.int(4L, n, replace = TRUE)
    Y <- apply_four_forms(Y, strata)

    gc(reset = TRUE)
    full_seconds <- system.time(full_fit <- fit_2pl_mml(
      Y, quadrature = quadrature
    ))["elapsed"]

    pilot_seed <- data_seed + 10000000L
    set.seed(pilot_seed)
    pilot_index <- sample.int(n, r0, replace = TRUE)
    pilot_seconds <- system.time(pilot_fit <- fit_2pl_mml(
      Y[pilot_index, , drop = FALSE], quadrature = quadrature
    ))["elapsed"]
    if (!isTRUE(pilot_fit$converged)) stop("Scaling pilot did not converge.")

    score_seconds <- system.time({
      pilot_eval <- evaluate_2pl_mml(
        pilot_fit$parameter, Y, pilot_fit$quadrature,
        keep_individual_scores = TRUE
      )
      information <- crossprod(pilot_eval$individual_scores) / n
    })["elapsed"]

    probability_seconds <- system.time({
      inverse_information <- solve(information)
      G <- target_jacobian_2pl(pilot_fit$parameter, "difficulty")
      target_influence <- pilot_eval$individual_scores %*%
        inverse_information %*% t(G)
      raw <- sqrt(rowSums(target_influence^2))
      probability <- constrained_sampling_probabilities_2pl(
        raw, strata = strata, lower_bound = epsilon / n
      )
    })["elapsed"]
    stratum_error <- max(abs(
      as.numeric(tapply(probability, strata, sum)) -
        as.numeric(table(strata) / n)
    ))
    probability_valid <- abs(sum(probability) - 1) <= 1e-10 &&
      min(probability) >= epsilon / n - 1e-10 && stratum_error <= 1e-10
    if (!probability_valid) stop("Invalid scaling probabilities.")

    final_seed <- data_seed + 20000000L
    set.seed(final_seed)
    final_index <- sample.int(n, r, replace = TRUE, prob = probability)
    final_seconds <- system.time(final_fit <- fit_2pl_mml(
      Y[final_index, , drop = FALSE],
      case_weights = 1 / probability[final_index],
      start = pilot_fit$parameter, quadrature = quadrature,
      likelihood_normalizer = r * n
    ))["elapsed"]

    variance_seconds <- system.time(variance <- if (isTRUE(final_fit$converged)) {
      estimate_2pl_two_stage_covariance(
        Y[final_index, , drop = FALSE], final_fit,
        sampled_probability = probability[final_index], full_n = n,
        target = "difficulty"
      )
    } else NULL)["elapsed"]
    # gc() stores the maximum N-cell and V-cell allocations in column 6,
    # already converted to MiB for each cell class.
    heap_peak_mb <- sum(gc()[, 6L])
    object_mb <- as.numeric(object.size(list(
      Y = Y, scores = pilot_eval$individual_scores,
      probability = probability, final_Y = Y[final_index, , drop = FALSE]
    ))) / 1024^2

    row <- data.frame(
      mode = mode, n = n, items = items, dataset_rep = dataset_rep,
      r0 = r0, r = r, data_seed = data_seed, pilot_seed = pilot_seed,
      final_seed = final_seed, epsilon = epsilon, quadrature_nodes = 11L,
      full_converged = isTRUE(full_fit$converged),
      final_converged = isTRUE(final_fit$converged),
      full_boundary_count = boundary_count(full_fit),
      final_boundary_count = boundary_count(final_fit),
      variance_available = !is.null(variance) &&
        all(is.finite(variance$standard_error_target)),
      covariance_implementation = "fixed_rW_centered_r_rminus1",
      ht_normalizer_ratio = if (is.null(variance)) NA_real_ else
        variance$ht_normalizer_ratio,
      probability_valid = probability_valid,
      stratum_mass_max_error = stratum_error,
      min_probability = min(probability), max_probability = max(probability),
      effective_probability_n = 1 / sum(probability^2),
      difficulty_mse_full = if (isTRUE(full_fit$converged) &&
                                  isTRUE(final_fit$converged)) {
        mean((final_fit$difficulty - full_fit$difficulty)^2)
      } else NA_real_,
      full_seconds = as.numeric(full_seconds),
      pilot_seconds = as.numeric(pilot_seconds),
      score_opg_seconds = as.numeric(score_seconds),
      probability_seconds = as.numeric(probability_seconds),
      final_seconds = as.numeric(final_seconds),
      variance_seconds = as.numeric(variance_seconds),
      target_total_seconds = as.numeric(
        pilot_seconds + score_seconds + probability_seconds +
          final_seconds + variance_seconds
      ),
      approximate_peak_r_heap_mb = heap_peak_mb,
      principal_object_mb = object_mb,
      stringsAsFactors = FALSE
    )
    append_csv(row, result_path)
    results <- read_csv_or_empty(result_path)
    new_tasks <- new_tasks + 1L
    message("Completed scaling task: N=", n, ", dataset=", dataset_rep,
            ", new tasks=", new_tasks)
  }
  if (new_tasks >= max_new_tasks) break
}

message("New scaling tasks completed: ", new_tasks)
message("Checkpoint: ", result_path)

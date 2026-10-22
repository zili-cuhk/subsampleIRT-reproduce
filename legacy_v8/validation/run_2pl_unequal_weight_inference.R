# Unequal-base-weight fixed-full-target inference validation.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

output_dir <- file.path(root, "validation", "output", "2pl_unequal_weights")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fit_path <- file.path(output_dir, "fit_results.csv")
interval_path <- file.path(output_dir, "interval_results.csv")

n <- 6000L
items <- 12L
r0 <- 1000L
r <- 2000L
dataset_reps <- 10L
floor_mixture <- 0.10
quadrature <- normal_gauss_quadrature(11L)
seed_base <- 202621700L
difficulty <- seq(-1.5, 1.5, length.out = items)
discrimination <- seq(0.65, 1.45, length.out = items)
forms <- list(1:7, 4:9, 6:12, c(1:3, 10:12))

fit_rows <- list()
interval_rows <- list()
row_index <- 0L
interval_index <- 0L

for (dataset_rep in seq_len(dataset_reps)) {
  set.seed(seed_base + 1000L * dataset_rep)
  theta <- rnorm(n)
  form <- sample.int(length(forms), n, replace = TRUE)
  probability <- plogis(
    outer(theta, discrimination) -
      matrix(discrimination * difficulty, n, items, byrow = TRUE)
  )
  Y <- matrix(rbinom(n * items, 1, probability), n, items)
  observed <- matrix(FALSE, n, items)
  for (level in seq_along(forms)) {
    index <- which(form == level)
    observed[index, forms[[level]]] <- TRUE
  }
  Y[!observed] <- NA
  base_weights <- exp(
    0.35 * theta + 0.25 * (form == 4L) + rnorm(n, sd = 0.15)
  )

  full_fit <- fit_2pl_mml(
    Y, case_weights = base_weights, quadrature = quadrature
  )
  stopifnot(full_fit$converged)

  for (design in c("target_optimal", "uniform")) {
    set.seed(seed_base + 100000L * dataset_rep + match(design, c("target_optimal", "uniform")))
    elapsed <- system.time(fit <- fit_2pl_mml_two_stage(
      Y, r0 = r0, r = r,
      method = if (design == "target_optimal") "target_optimal" else "uniform",
      target = "difficulty", floor_mixture = floor_mixture,
      quadrature = quadrature, compute_variance = TRUE,
      strata = form, base_weights = base_weights
    ))["elapsed"]
    error <- fit$difficulty - full_fit$difficulty
    row_index <- row_index + 1L
    fit_rows[[row_index]] <- data.frame(
      dataset_rep = dataset_rep, design = design,
      converged = fit$converged,
      difficulty_mse_full = mean(error^2),
      difficulty_mae_full = mean(abs(error)),
      elapsed_seconds = as.numeric(elapsed),
      min_probability = fit$min_probability,
      max_probability = fit$max_probability,
      effective_probability_n = fit$effective_probability_n,
      weight_min = min(base_weights), weight_max = max(base_weights),
      weight_cv = sd(base_weights) / mean(base_weights),
      stringsAsFactors = FALSE
    )
    interval_index <- interval_index + 1L
    interval_rows[[interval_index]] <- data.frame(
      dataset_rep = dataset_rep, design = design, item = seq_len(items),
      estimate = fit$difficulty, full_target = full_fit$difficulty,
      error = error, standard_error = fit$standard_error_target,
      covered = abs(error) <= qnorm(0.975) * fit$standard_error_target,
      stringsAsFactors = FALSE
    )
  }
}

write.csv(do.call(rbind, fit_rows), fit_path, row.names = FALSE)
write.csv(do.call(rbind, interval_rows), interval_path, row.names = FALSE)
cat("UNEQUAL_WEIGHT_RUN_OK\n")

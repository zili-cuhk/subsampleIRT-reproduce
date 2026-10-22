# Checkpointed 200-dataset design-conditional inference experiment.
# The frozen J20 four-form datasets and full fits are reused. New results are
# isolated from every prior experiment. AO_MODE=smoke uses two datasets.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") {
  "2pl_inference_formal_200_v5_fixed_ht"
} else "2pl_inference_smoke_v5_fixed_ht"
output_dir <- file.path(root, "validation", "output", output_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
default_private_root <- normalizePath(
  file.path(root, "..", "..", ".."), mustWork = TRUE
)
fit_dir <- Sys.getenv(
  "AO_FROZEN_FULL_FIT_DIR",
  file.path(
    default_private_root, "validation", "output",
    "2pl_repeated_data_mc", "full_fits"
  )
)
fit_path <- file.path(output_dir, "fit_results.csv")
interval_path <- file.path(output_dir, "interval_results.csv")

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "2"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

n <- 10000L
items <- 20L
r0 <- 1500L
r <- 3000L
epsilon <- 0.10
dataset_reps <- if (mode == "formal") 200L else 2L
quadrature <- normal_gauss_quadrature(11L)
seed_base <- 202617020L
designs <- data.frame(
  design = c("difficulty_constrained", "uniform"),
  method = c("target_optimal", "uniform"),
  stringsAsFactors = FALSE
)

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

make_dataset <- function(dataset_rep) {
  data_seed <- seed_base + 1000L * dataset_rep
  set.seed(data_seed)
  difficulty <- seq(-1.6, 1.6, length.out = items)
  discrimination <- seq(0.65, 1.45, length.out = items)
  Y <- simulate_2pl(n, difficulty, discrimination)
  strata <- sample.int(4L, n, replace = TRUE)
  Y <- apply_four_forms(Y, strata)
  list(Y = Y, strata = strata, data_seed = data_seed)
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

fits <- read_csv_or_empty(fit_path)
new_tasks <- 0L
for (dataset_rep in seq_len(dataset_reps)) {
  bundle <- make_dataset(dataset_rep)
  frozen_path <- file.path(
    fit_dir, sprintf("J20_four_forms_dataset_%03d.rds", dataset_rep)
  )
  if (!file.exists(frozen_path)) stop("Missing frozen full fit: ", frozen_path)
  full_fit <- readRDS(frozen_path)$fit
  if (!isTRUE(full_fit$converged)) stop("Frozen full fit did not converge.")

  for (design_index in seq_len(nrow(designs))) {
    cfg <- designs[design_index, ]
    done <- nrow(fits) && any(
      fits$dataset_rep == dataset_rep & fits$design == cfg$design
    )
    if (done) next
    if (new_tasks >= max_new_tasks) break

    method_seed <- seed_base + 4000000L * dataset_rep + design_index * 101L
    set.seed(method_seed)
    elapsed <- system.time(fit <- tryCatch(
      fit_2pl_mml_two_stage(
        bundle$Y, r0 = r0, r = r, method = cfg$method,
        target = "difficulty", floor_mixture = epsilon,
        quadrature = quadrature, compute_variance = TRUE,
        strata = bundle$strata, regularization = "lower_bound",
        curvature = "opg"
      ),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]

    se_ok <- isTRUE(fit$converged) &&
      length(fit$standard_error_target) == items &&
      all(is.finite(fit$standard_error_target)) &&
      all(fit$standard_error_target >= 0)
    row <- data.frame(
      mode = mode, dataset_rep = dataset_rep, design = cfg$design,
      method = cfg$method, target = "difficulty", data_seed = bundle$data_seed,
      method_seed = method_seed, n = n, items = items, r0 = r0, r = r,
      epsilon = epsilon, regularization = "lower_bound", curvature = "opg",
      converged = isTRUE(fit$converged),
      convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
      boundary_count = boundary_count(fit), variance_available = se_ok,
      difficulty_mse_full = if (isTRUE(fit$converged)) {
        mean((fit$difficulty - full_fit$difficulty)^2)
      } else NA_real_,
      elapsed_seconds = as.numeric(elapsed),
      min_probability = if (isTRUE(fit$converged)) fit$min_probability else NA_real_,
      max_probability = if (isTRUE(fit$converged)) fit$max_probability else NA_real_,
      effective_probability_n = if (isTRUE(fit$converged)) {
        fit$effective_probability_n
      } else NA_real_,
      ht_normalizer_ratio = if (isTRUE(fit$converged)) {
        fit$ht_normalizer_ratio
      } else NA_real_,
      implementation = "fixed_rW_centered_r_rminus1",
      message = if (is.null(fit$message)) "" else fit$message,
      stringsAsFactors = FALSE
    )
    append_csv(row, fit_path)

    if (se_ok) {
      error <- fit$difficulty - full_fit$difficulty
      interval_rows <- data.frame(
        mode = mode, dataset_rep = dataset_rep, design = cfg$design,
        item = seq_len(items), estimate = fit$difficulty,
        full_target = full_fit$difficulty, error = error,
        standard_error = fit$standard_error_target,
        covered = abs(error) <= qnorm(0.975) * fit$standard_error_target,
        stringsAsFactors = FALSE
      )
      append_csv(interval_rows, interval_path)
    }
    fits <- read_csv_or_empty(fit_path)
    new_tasks <- new_tasks + 1L
    message("Completed inference task: dataset=", dataset_rep,
            ", design=", cfg$design, ", new tasks=", new_tasks)
  }
  if (new_tasks >= max_new_tasks) break
}

message("New inference tasks completed: ", new_tasks)
message("Checkpoint: ", fit_path)

# Frozen one-factor-at-a-time sensitivity checkpoint for target-aware 2PL MML.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

output_dir <- file.path(root, "validation", "output", "2pl_sensitivity")
fit_dir <- file.path(output_dir, "full_fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
full_path <- file.path(output_dir, "full_results.csv")
subsample_path <- file.path(output_dir, "subsample_results.csv")

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "5"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

settings <- data.frame(
  setting = c(
    "primary", "floor_05", "floor_20", "pilot_50", "pilot_150",
    "sample_75", "sample_125", "quadrature_7", "quadrature_21",
    "bounds_wide"
  ),
  factor = c(
    "primary", "floor", "floor", "pilot", "pilot", "sample",
    "sample", "quadrature", "quadrature", "bounds"
  ),
  level = c(
    "reference", "0.05", "0.20", "0.50", "1.50", "0.75", "1.25",
    "7", "21", "[0.1,4.0]"
  ),
  r0 = c(1500L, 1500L, 1500L, 750L, 2250L, 1500L, 1500L, 1500L,
         1500L, 1500L),
  r = c(3000L, 3000L, 3000L, 3000L, 3000L, 2250L, 3750L, 3000L,
        3000L, 3000L),
  floor_mixture = c(0.10, 0.05, 0.20, 0.10, 0.10, 0.10, 0.10, 0.10,
                    0.10, 0.10),
  quadrature_nodes = c(11L, 11L, 11L, 11L, 11L, 11L, 11L, 7L, 21L, 11L),
  discrimination_lower = c(rep(0.2, 9L), 0.1),
  discrimination_upper = c(rep(3.0, 9L), 4.0),
  stringsAsFactors = FALSE
)

n <- 10000L
items <- 20L
dataset_reps <- 10L
subsample_reps <- 2L
methods <- c("uniform", "target_optimal")
data_seed_base <- 202617500L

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
  data_seed <- data_seed_base + 1000L * dataset_rep
  set.seed(data_seed)
  difficulty <- seq(-1.6, 1.6, length.out = items)
  discrimination <- seq(0.65, 1.45, length.out = items)
  Y <- simulate_2pl(n, difficulty, discrimination)
  strata <- sample.int(4L, n, replace = TRUE)
  Y <- apply_four_forms(Y, strata)
  list(
    Y = Y, strata = strata, difficulty = difficulty,
    discrimination = discrimination, data_seed = data_seed
  )
}

read_csv_or_empty <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE) else data.frame()
}

append_csv <- function(row, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, row), path, row.names = FALSE)
}

boundary_count <- function(fit, lower, upper, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance |
        abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - lower) <= tolerance |
          abs(fit$discrimination - upper) <= tolerance)
}

full_results <- read_csv_or_empty(full_path)
subsample_results <- read_csv_or_empty(subsample_path)
new_tasks <- 0L

for (setting_index in seq_len(nrow(settings))) {
  cfg <- as.list(settings[setting_index, ])
  quadrature <- normal_gauss_quadrature(cfg$quadrature_nodes)
  bounds <- c(cfg$discrimination_lower, cfg$discrimination_upper)
  for (dataset_rep in seq_len(dataset_reps)) {
    bundle <- NULL
    full_record <- NULL
    fit_path <- file.path(
      fit_dir, sprintf("%s_dataset_%03d.rds", cfg$setting, dataset_rep)
    )
    full_done <- nrow(full_results) > 0L && any(
      full_results$setting == cfg$setting &
        full_results$dataset_rep == dataset_rep
    )
    if (!full_done) {
      if (new_tasks >= max_new_tasks) break
      bundle <- make_dataset(dataset_rep)
      elapsed <- system.time(full_fit <- tryCatch(
        fit_2pl_mml(
          bundle$Y, quadrature = quadrature,
          discrimination_bounds = bounds
        ),
        error = function(e) list(
          converged = FALSE, convergence_code = NA_integer_,
          message = conditionMessage(e)
        )
      ))["elapsed"]
      full_record <- list(fit = full_fit, elapsed_seconds = as.numeric(elapsed))
      saveRDS(full_record, fit_path)
      row <- data.frame(
        setting = cfg$setting, factor = cfg$factor, level = cfg$level,
        dataset_rep = dataset_rep, data_seed = bundle$data_seed,
        n = n, items = items, r0 = cfg$r0, r = cfg$r,
        floor_mixture = cfg$floor_mixture,
        quadrature_nodes = cfg$quadrature_nodes,
        discrimination_lower = cfg$discrimination_lower,
        discrimination_upper = cfg$discrimination_upper,
        converged = isTRUE(full_fit$converged),
        convergence_code = if (is.null(full_fit$convergence_code)) NA_integer_ else full_fit$convergence_code,
        boundary_count = boundary_count(
          full_fit, cfg$discrimination_lower, cfg$discrimination_upper
        ),
        difficulty_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$difficulty - bundle$difficulty)^2)
        } else NA_real_,
        discrimination_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$discrimination - bundle$discrimination)^2)
        } else NA_real_,
        elapsed_seconds = as.numeric(elapsed),
        message = if (is.null(full_fit$message)) "" else full_fit$message,
        stringsAsFactors = FALSE
      )
      append_csv(row, full_path)
      full_results <- read_csv_or_empty(full_path)
      new_tasks <- new_tasks + 1L
      message("Completed sensitivity full fit: ", cfg$setting,
              ", dataset=", dataset_rep, ", new tasks=", new_tasks)
    }
    if (new_tasks >= max_new_tasks) break
    if (is.null(bundle)) bundle <- make_dataset(dataset_rep)
    if (is.null(full_record)) full_record <- readRDS(fit_path)
    if (!isTRUE(full_record$fit$converged)) next

    for (subsample_rep in seq_len(subsample_reps)) {
      for (method in methods) {
        done <- nrow(subsample_results) > 0L && any(
          subsample_results$setting == cfg$setting &
            subsample_results$dataset_rep == dataset_rep &
            subsample_results$subsample_rep == subsample_rep &
            subsample_results$method == method
        )
        if (done) next
        if (new_tasks >= max_new_tasks) break
        # Common seeds across settings reduce noise in one-factor comparisons.
        method_seed <- data_seed_base + 1000000L * dataset_rep +
          1000L * subsample_rep + match(method, methods)
        set.seed(method_seed)
        elapsed <- system.time(fit <- tryCatch(
          fit_2pl_mml_two_stage(
            bundle$Y, r0 = cfg$r0, r = cfg$r, method = method,
            target = "difficulty", floor_mixture = cfg$floor_mixture,
            quadrature = quadrature, compute_variance = FALSE,
            strata = bundle$strata,
            discrimination_bounds = bounds
          ),
          error = function(e) list(
            converged = FALSE, convergence_code = NA_integer_,
            message = conditionMessage(e)
          )
        ))["elapsed"]
        full_fit <- full_record$fit
        row <- data.frame(
          setting = cfg$setting, factor = cfg$factor, level = cfg$level,
          dataset_rep = dataset_rep, subsample_rep = subsample_rep,
          method = method, data_seed = bundle$data_seed,
          method_seed = method_seed, n = n, items = items,
          r0 = cfg$r0, r = cfg$r,
          floor_mixture = cfg$floor_mixture,
          quadrature_nodes = cfg$quadrature_nodes,
          discrimination_lower = cfg$discrimination_lower,
          discrimination_upper = cfg$discrimination_upper,
          converged = isTRUE(fit$converged),
          convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
          boundary_count = boundary_count(
            fit, cfg$discrimination_lower, cfg$discrimination_upper
          ),
          difficulty_mse_full = if (isTRUE(fit$converged)) {
            mean((fit$difficulty - full_fit$difficulty)^2)
          } else NA_real_,
          difficulty_mse_true = if (isTRUE(fit$converged)) {
            mean((fit$difficulty - bundle$difficulty)^2)
          } else NA_real_,
          discrimination_mse_full = if (isTRUE(fit$converged)) {
            mean((fit$discrimination - full_fit$discrimination)^2)
          } else NA_real_,
          discrimination_mse_true = if (isTRUE(fit$converged)) {
            mean((fit$discrimination - bundle$discrimination)^2)
          } else NA_real_,
          elapsed_seconds = as.numeric(elapsed),
          full_fit_seconds = full_record$elapsed_seconds,
          effective_probability_n = if (isTRUE(fit$converged)) {
            fit$effective_probability_n
          } else NA_real_,
          min_probability = if (isTRUE(fit$converged)) fit$min_probability else NA_real_,
          max_probability = if (isTRUE(fit$converged)) fit$max_probability else NA_real_,
          message = if (is.null(fit$message)) "" else fit$message,
          stringsAsFactors = FALSE
        )
        append_csv(row, subsample_path)
        subsample_results <- read_csv_or_empty(subsample_path)
        new_tasks <- new_tasks + 1L
        message("Completed sensitivity subsample fit: ", cfg$setting,
                ", dataset=", dataset_rep, ", replication=", subsample_rep,
                ", method=", method, ", new tasks=", new_tasks)
      }
      if (new_tasks >= max_new_tasks) break
    }
    if (new_tasks >= max_new_tasks) break
  }
  if (new_tasks >= max_new_tasks) break
}

message("New tasks completed: ", new_tasks)
message("Sensitivity checkpoint: ", output_dir)

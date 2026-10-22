# Joint-target and fixed-full-target inference checkpoint.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

output_dir <- file.path(root, "validation", "output", "2pl_joint_inference")
fit_dir <- file.path(output_dir, "full_fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
full_path <- file.path(output_dir, "full_results.csv")
fit_path_csv <- file.path(output_dir, "fit_results.csv")
interval_path <- file.path(output_dir, "interval_results.csv")

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "2"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

designs <- data.frame(
  design = c("uniform_joint", "difficulty_optimal", "joint_optimal"),
  method = c("uniform", "target_optimal", "target_optimal"),
  target = c("joint", "difficulty", "joint"),
  stringsAsFactors = FALSE
)
n <- 10000L
items <- 20L
r0 <- 1500L
r <- 3000L
dataset_reps <- 10L
floor_mixture <- 0.10
quadrature_nodes <- 11L
quadrature <- normal_gauss_quadrature(quadrature_nodes)
seed_base <- 202618500L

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

boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance |
        abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}

full_results <- read_csv_or_empty(full_path)
fit_results <- read_csv_or_empty(fit_path_csv)
new_tasks <- 0L

for (dataset_rep in seq_len(dataset_reps)) {
  bundle <- NULL
  full_record <- NULL
  saved_full_path <- file.path(fit_dir, sprintf("dataset_%03d.rds", dataset_rep))
  full_done <- nrow(full_results) > 0L && any(
    full_results$dataset_rep == dataset_rep
  )
  if (!full_done) {
    if (new_tasks >= max_new_tasks) break
    bundle <- make_dataset(dataset_rep)
    elapsed <- system.time(full_fit <- tryCatch(
      fit_2pl_mml(bundle$Y, quadrature = quadrature),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]
    full_record <- list(fit = full_fit, elapsed_seconds = as.numeric(elapsed))
    saveRDS(full_record, saved_full_path)
    row <- data.frame(
      dataset_rep = dataset_rep, data_seed = bundle$data_seed,
      converged = isTRUE(full_fit$converged),
      convergence_code = if (is.null(full_fit$convergence_code)) NA_integer_ else full_fit$convergence_code,
      boundary_count = boundary_count(full_fit),
      difficulty_mse_true = if (isTRUE(full_fit$converged)) {
        mean((full_fit$difficulty - bundle$difficulty)^2)
      } else NA_real_,
      log_discrimination_mse_true = if (isTRUE(full_fit$converged)) {
        mean((full_fit$log_discrimination - log(bundle$discrimination))^2)
      } else NA_real_,
      elapsed_seconds = as.numeric(elapsed),
      message = if (is.null(full_fit$message)) "" else full_fit$message,
      stringsAsFactors = FALSE
    )
    append_csv(row, full_path)
    full_results <- read_csv_or_empty(full_path)
    new_tasks <- new_tasks + 1L
    message("Completed joint checkpoint full fit: dataset=", dataset_rep,
            ", new tasks=", new_tasks)
  }
  if (new_tasks >= max_new_tasks) break
  if (is.null(bundle)) bundle <- make_dataset(dataset_rep)
  if (is.null(full_record)) full_record <- readRDS(saved_full_path)
  if (!isTRUE(full_record$fit$converged)) next

  for (design_index in seq_len(nrow(designs))) {
    cfg <- as.list(designs[design_index, ])
    done <- nrow(fit_results) > 0L && any(
      fit_results$dataset_rep == dataset_rep &
        fit_results$design == cfg$design
    )
    if (done) next
    if (new_tasks >= max_new_tasks) break
    method_seed <- seed_base + 1000000L * dataset_rep + design_index
    set.seed(method_seed)
    elapsed <- system.time(fit <- tryCatch(
      fit_2pl_mml_two_stage(
        bundle$Y, r0 = r0, r = r, method = cfg$method,
        target = cfg$target, floor_mixture = floor_mixture,
        quadrature = quadrature, compute_variance = TRUE,
        strata = bundle$strata
      ),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]
    full_fit <- full_record$fit
    difficulty_error <- if (isTRUE(fit$converged)) {
      fit$difficulty - full_fit$difficulty
    } else rep(NA_real_, items)
    lambda_error <- if (isTRUE(fit$converged)) {
      fit$log_discrimination - full_fit$log_discrimination
    } else rep(NA_real_, items)
    row <- data.frame(
      dataset_rep = dataset_rep, design = cfg$design,
      method = cfg$method, target = cfg$target,
      data_seed = bundle$data_seed, method_seed = method_seed,
      converged = isTRUE(fit$converged),
      convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
      boundary_count = boundary_count(fit),
      difficulty_mse_full = mean(difficulty_error^2),
      log_discrimination_mse_full = mean(lambda_error^2),
      joint_loss_full = mean(c(difficulty_error^2, lambda_error^2)),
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
    append_csv(row, fit_path_csv)

    if (isTRUE(fit$converged)) {
      target_estimate <- if (cfg$target == "difficulty") {
        fit$difficulty
      } else c(fit$difficulty, fit$log_discrimination)
      target_full <- if (cfg$target == "difficulty") {
        full_fit$difficulty
      } else c(full_fit$difficulty, full_fit$log_discrimination)
      component <- if (cfg$target == "difficulty") {
        rep("difficulty", items)
      } else c(rep("difficulty", items), rep("log_discrimination", items))
      item <- if (cfg$target == "difficulty") {
        seq_len(items)
      } else rep(seq_len(items), 2L)
      standard_error <- fit$standard_error_target
      interval_rows <- data.frame(
        dataset_rep = dataset_rep, design = cfg$design,
        target = cfg$target, component = component, item = item,
        estimate = target_estimate, full_target = target_full,
        error = target_estimate - target_full,
        standard_error = standard_error,
        covered = abs(target_estimate - target_full) <=
          qnorm(0.975) * standard_error,
        stringsAsFactors = FALSE
      )
      append_csv(interval_rows, interval_path)
    }
    fit_results <- read_csv_or_empty(fit_path_csv)
    new_tasks <- new_tasks + 1L
    message("Completed joint checkpoint fit: dataset=", dataset_rep,
            ", design=", cfg$design, ", new tasks=", new_tasks)
  }
  if (new_tasks >= max_new_tasks) break
}

message("New tasks completed: ", new_tasks)
message("Joint/inference checkpoint: ", output_dir)

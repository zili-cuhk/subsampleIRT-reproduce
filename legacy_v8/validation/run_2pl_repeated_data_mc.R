# Checkpointed repeated-data Monte Carlo validation for target-aware 2PL MML.
#
# The formal design uses 200 independently generated datasets per
# cell and two independent second-stage samples per method and dataset. The
# dataset is the Monte Carlo independent unit. By default, at most two new fits
# are performed per invocation. Override with AO_MAX_NEW_TASKS.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

output_dir <- file.path(root, "validation", "output", "2pl_repeated_data_mc")
fit_dir <- file.path(output_dir, "full_fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
dataset_path <- file.path(output_dir, "dataset_results.csv")
subsample_path <- file.path(output_dir, "subsample_results.csv")
item_path <- file.path(output_dir, "item_results.csv")

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "2"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

grid <- data.frame(
  cell = c("J20_complete", "J20_four_forms", "J40_four_forms"),
  n = c(8000L, 10000L, 15000L),
  items = c(20L, 20L, 40L),
  r0 = c(1200L, 1500L, 2500L),
  r = c(2500L, 3000L, 5000L),
  design = c("complete", "four_forms", "four_forms"),
  seed_base = c(202617010L, 202617020L, 202617040L),
  stringsAsFactors = FALSE
)
methods <- c("uniform", "target_optimal")
dataset_reps <- 200L
subsample_reps <- 2L
floor_mixture <- 0.10
quadrature_nodes <- 11L
quadrature <- normal_gauss_quadrature(quadrature_nodes)

apply_four_forms <- function(Y, form) {
  items <- ncol(Y)
  administered <- if (items == 20L) {
    list(1:12, 5:16, 9:20, c(1:4, 13:20))
  } else if (items == 40L) {
    list(1:22, 9:30, 19:40, c(1:10, 29:40))
  } else {
    stop("No frozen form design for this item count.", call. = FALSE)
  }
  keep <- matrix(FALSE, nrow(Y), items)
  for (level in seq_along(administered)) {
    index <- which(form == level)
    if (length(index)) keep[index, administered[[level]]] <- TRUE
  }
  Y[!keep] <- NA
  Y
}

make_dataset <- function(cfg, dataset_rep) {
  data_seed <- cfg$seed_base + 1000L * dataset_rep
  set.seed(data_seed)
  difficulty <- seq(-1.6, 1.6, length.out = cfg$items)
  discrimination <- seq(0.65, 1.45, length.out = cfg$items)
  Y <- simulate_2pl(cfg$n, difficulty, discrimination)
  strata <- NULL
  if (cfg$design == "four_forms") {
    strata <- sample.int(4L, cfg$n, replace = TRUE)
    Y <- apply_four_forms(Y, strata)
  }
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

boundary_count <- function(fit, discrimination_bounds = c(0.2, 3.0),
                           intercept_bounds = c(-6, 6), tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept - intercept_bounds[1]) <= tolerance |
        abs(fit$intercept - intercept_bounds[2]) <= tolerance) +
    sum(abs(fit$discrimination - discrimination_bounds[1]) <= tolerance |
          abs(fit$discrimination - discrimination_bounds[2]) <= tolerance)
}

dataset_results <- read_csv_or_empty(dataset_path)
subsample_results <- read_csv_or_empty(subsample_path)
new_tasks <- 0L

for (cell_index in seq_len(nrow(grid))) {
  cfg <- as.list(grid[cell_index, ])
  for (dataset_rep in seq_len(dataset_reps)) {
    bundle <- NULL
    full_record <- NULL
    full_fit_path <- file.path(
      fit_dir, sprintf("%s_dataset_%03d.rds", cfg$cell, dataset_rep)
    )
    full_done <- nrow(dataset_results) > 0L && any(
      dataset_results$cell == cfg$cell &
        dataset_results$dataset_rep == dataset_rep
    )
    if (!full_done) {
      if (new_tasks >= max_new_tasks) break
      bundle <- make_dataset(cfg, dataset_rep)
      elapsed <- system.time(full_fit <- tryCatch(
        fit_2pl_mml(bundle$Y, quadrature = quadrature),
        error = function(e) list(
          converged = FALSE, convergence_code = NA_integer_,
          message = conditionMessage(e)
        )
      ))["elapsed"]
      full_record <- list(fit = full_fit, elapsed_seconds = as.numeric(elapsed))
      saveRDS(full_record, full_fit_path)
      dataset_row <- data.frame(
        cell = cfg$cell, dataset_rep = dataset_rep,
        data_seed = bundle$data_seed, n = cfg$n, items = cfg$items,
        design = cfg$design, quadrature_nodes = quadrature_nodes,
        converged = isTRUE(full_fit$converged),
        convergence_code = if (is.null(full_fit$convergence_code)) NA_integer_ else full_fit$convergence_code,
        boundary_count = boundary_count(full_fit),
        difficulty_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$difficulty - bundle$difficulty)^2)
        } else NA_real_,
        discrimination_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$discrimination - bundle$discrimination)^2)
        } else NA_real_,
        objective = if (isTRUE(full_fit$converged)) full_fit$objective else NA_real_,
        elapsed_seconds = as.numeric(elapsed),
        message = if (is.null(full_fit$message)) "" else full_fit$message,
        stringsAsFactors = FALSE
      )
      append_csv(dataset_row, dataset_path)
      if (isTRUE(full_fit$converged)) {
        full_items <- data.frame(
          cell = cfg$cell, dataset_rep = dataset_rep, subsample_rep = 0L,
          method = "full", item = seq_len(cfg$items),
          difficulty_true = bundle$difficulty,
          difficulty_estimate = full_fit$difficulty,
          discrimination_true = bundle$discrimination,
          discrimination_estimate = full_fit$discrimination,
          stringsAsFactors = FALSE
        )
        append_csv(full_items, item_path)
      }
      dataset_results <- read_csv_or_empty(dataset_path)
      new_tasks <- new_tasks + 1L
      message("Completed full fit: ", cfg$cell, ", dataset=", dataset_rep,
              ", new tasks=", new_tasks)
    }
    if (new_tasks >= max_new_tasks) break

    if (is.null(bundle)) bundle <- make_dataset(cfg, dataset_rep)
    if (is.null(full_record)) full_record <- readRDS(full_fit_path)
    if (!isTRUE(full_record$fit$converged)) next

    for (subsample_rep in seq_len(subsample_reps)) {
      for (method in methods) {
        task_done <- nrow(subsample_results) > 0L && any(
          subsample_results$cell == cfg$cell &
            subsample_results$dataset_rep == dataset_rep &
            subsample_results$subsample_rep == subsample_rep &
            subsample_results$method == method
        )
        if (task_done) next
        if (new_tasks >= max_new_tasks) break
        method_seed <- cfg$seed_base + 1000000L * dataset_rep +
          1000L * subsample_rep + match(method, methods)
        set.seed(method_seed)
        elapsed <- system.time(fit <- tryCatch(
          fit_2pl_mml_two_stage(
            bundle$Y, r0 = cfg$r0, r = cfg$r, method = method,
            target = "difficulty", floor_mixture = floor_mixture,
            quadrature = quadrature, compute_variance = FALSE,
            strata = bundle$strata
          ),
          error = function(e) list(
            converged = FALSE, convergence_code = NA_integer_,
            message = conditionMessage(e)
          )
        ))["elapsed"]
        full_fit <- full_record$fit
        row <- data.frame(
          cell = cfg$cell, dataset_rep = dataset_rep,
          subsample_rep = subsample_rep, method = method,
          data_seed = bundle$data_seed, method_seed = method_seed,
          n = cfg$n, items = cfg$items, r0 = cfg$r0, r = cfg$r,
          design = cfg$design, target = "difficulty",
          floor_mixture = floor_mixture,
          quadrature_nodes = quadrature_nodes,
          converged = isTRUE(fit$converged),
          convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
          boundary_count = boundary_count(fit),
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
        if (isTRUE(fit$converged)) {
          item_rows <- data.frame(
            cell = cfg$cell, dataset_rep = dataset_rep,
            subsample_rep = subsample_rep, method = method,
            item = seq_len(cfg$items),
            difficulty_true = bundle$difficulty,
            difficulty_estimate = fit$difficulty,
            discrimination_true = bundle$discrimination,
            discrimination_estimate = fit$discrimination,
            stringsAsFactors = FALSE
          )
          append_csv(item_rows, item_path)
        }
        subsample_results <- read_csv_or_empty(subsample_path)
        new_tasks <- new_tasks + 1L
        message("Completed subsample fit: ", cfg$cell, ", dataset=",
                dataset_rep, ", replication=", subsample_rep,
                ", method=", method, ", new tasks=", new_tasks)
      }
      if (new_tasks >= max_new_tasks) break
    }
    if (new_tasks >= max_new_tasks) break
  }
  if (new_tasks >= max_new_tasks) break
}

message("New tasks completed: ", new_tasks)
message("Dataset checkpoint: ", dataset_path)
message("Subsample checkpoint: ", subsample_path)

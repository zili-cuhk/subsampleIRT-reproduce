# Checkpointed validation grid for the candidate 2PL-MML method.
#
# Default invocation performs at most four new method-replication tasks:
#   Rscript validation/run_2pl_checkpoint_grid.R
# Override with AO_MAX_NEW_TASKS, e.g.:
#   $env:AO_MAX_NEW_TASKS="8"; Rscript validation/run_2pl_checkpoint_grid.R
#
# The grid is frozen for validation. Outputs are not formal manuscript results.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

checkpoint_dir <- file.path(root, "validation", "output", "2pl_checkpoint_grid")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
result_path <- file.path(checkpoint_dir, "task_results.csv")
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "4"))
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
  seed = c(20260801L, 20260802L, 20260803L),
  stringsAsFactors = FALSE
)
methods <- c("uniform", "target_optimal")
formal_reps <- 20L
quadrature <- normal_gauss_quadrature(11L)

apply_four_forms <- function(Y, form) {
  items <- ncol(Y)
  if (items == 20L) {
    administered <- list(1:12, 5:16, 9:20, c(1:4, 13:20))
  } else if (items == 40L) {
    administered <- list(1:22, 9:30, 19:40, c(1:10, 29:40))
  } else {
    stop("No frozen form design for this item count.", call. = FALSE)
  }
  keep <- matrix(FALSE, nrow(Y), items)
  for (i in seq_len(nrow(Y))) keep[i, administered[[form[i]]]] <- TRUE
  Y[!keep] <- NA
  Y
}

prepare_cell <- function(cfg) {
  data_path <- file.path(checkpoint_dir, paste0(cfg$cell, "_data.rds"))
  target_path <- file.path(checkpoint_dir, paste0(cfg$cell, "_full_fit.rds"))
  if (file.exists(data_path)) {
    bundle <- readRDS(data_path)
  } else {
    set.seed(cfg$seed)
    difficulty <- seq(-1.6, 1.6, length.out = cfg$items)
    discrimination <- seq(0.65, 1.45, length.out = cfg$items)
    Y <- simulate_2pl(cfg$n, difficulty, discrimination)
    strata <- NULL
    if (cfg$design == "four_forms") {
      strata <- sample(1:4, cfg$n, replace = TRUE)
      Y <- apply_four_forms(Y, strata)
    }
    bundle <- list(
      Y = Y,
      strata = strata,
      difficulty = difficulty,
      discrimination = discrimination,
      config = cfg
    )
    saveRDS(bundle, data_path)
  }
  if (file.exists(target_path)) {
    full_record <- readRDS(target_path)
  } else {
    elapsed <- system.time(full_fit <- fit_2pl_mml(
      bundle$Y, quadrature = quadrature
    ))["elapsed"]
    if (!full_fit$converged) stop("Full fit failed for ", cfg$cell)
    full_record <- list(fit = full_fit, seconds = as.numeric(elapsed))
    saveRDS(full_record, target_path)
  }
  list(bundle = bundle, full_record = full_record)
}

existing <- if (file.exists(result_path)) read.csv(result_path) else data.frame()
new_rows <- list()
new_count <- 0L

for (cell_index in seq_len(nrow(grid))) {
  cfg <- as.list(grid[cell_index, ])
  prepared <- NULL
  for (replication in seq_len(formal_reps)) {
    for (method in methods) {
      already_done <- nrow(existing) > 0L && any(
        existing$cell == cfg$cell &
          existing$replication == replication &
          existing$method == method
      )
      if (already_done) next
      if (new_count >= max_new_tasks) break
      if (is.null(prepared)) prepared <- prepare_cell(cfg)
      Y <- prepared$bundle$Y
      full_fit <- prepared$full_record$fit
      set.seed(cfg$seed + 10000L * replication + match(method, methods))
      elapsed <- system.time(fit <- tryCatch(
        fit_2pl_mml_two_stage(
          Y, r0 = cfg$r0, r = cfg$r, method = method,
          target = "difficulty", floor_mixture = 0.10,
          quadrature = quadrature, compute_variance = FALSE,
          strata = prepared$bundle$strata
        ),
        error = function(e) list(converged = FALSE, message = conditionMessage(e))
      ))["elapsed"]
      row <- data.frame(
        cell = cfg$cell,
        n = cfg$n,
        items = cfg$items,
        r0 = cfg$r0,
        r = cfg$r,
        design = cfg$design,
        replication = replication,
        method = method,
        converged = isTRUE(fit$converged),
        difficulty_squared_error_full = if (isTRUE(fit$converged)) {
          sum((fit$difficulty - full_fit$difficulty)^2)
        } else NA_real_,
        discrimination_squared_error_full = if (isTRUE(fit$converged)) {
          sum((fit$discrimination - full_fit$discrimination)^2)
        } else NA_real_,
        elapsed_seconds = as.numeric(elapsed),
        full_fit_seconds = prepared$full_record$seconds,
        effective_probability_n = if (isTRUE(fit$converged)) {
          fit$effective_probability_n
        } else NA_real_,
        min_probability = if (isTRUE(fit$converged)) fit$min_probability else NA_real_,
        max_probability = if (isTRUE(fit$converged)) fit$max_probability else NA_real_,
        message = if (is.null(fit$message)) "" else fit$message,
        stringsAsFactors = FALSE
      )
      new_rows[[length(new_rows) + 1L]] <- row
      new_count <- new_count + 1L
      combined <- rbind(existing, do.call(rbind, new_rows))
      write.csv(combined, result_path, row.names = FALSE)
      message("Completed ", cfg$cell, ", replication=", replication,
              ", method=", method, ", new tasks=", new_count)
    }
    if (new_count >= max_new_tasks) break
  }
  if (new_count >= max_new_tasks) break
}

results <- if (file.exists(result_path)) read.csv(result_path) else data.frame()
if (nrow(results) > 0L) {
  summary <- do.call(rbind, lapply(
    split(results, interaction(results$cell, results$method, drop = TRUE)),
    function(x) data.frame(
      cell = x$cell[1],
      method = x$method[1],
      completed = nrow(x),
      converged = sum(x$converged),
      mean_difficulty_mse = mean(x$difficulty_squared_error_full, na.rm = TRUE),
      median_difficulty_mse = median(x$difficulty_squared_error_full, na.rm = TRUE),
      median_elapsed_seconds = median(x$elapsed_seconds),
      full_fit_seconds = x$full_fit_seconds[1]
    )
  ))
  rownames(summary) <- NULL
  write.csv(summary, file.path(checkpoint_dir, "interim_summary.csv"), row.names = FALSE)
  print(summary)
}

message("New tasks completed: ", new_count)
message("Checkpoint: ", result_path)

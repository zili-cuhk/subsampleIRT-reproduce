# Checkpointed pre-formal penalty pilot. AO_MODE=smoke uses two datasets per
# cell/penalty at reduced N; AO_MODE=pilot uses 10 datasets at formal N.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_unified_penalized_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "smoke"), c("smoke", "pilot"))
output_dir <- file.path(
  root, "validation", "output",
  if (mode == "smoke") "penalized_3pl_penalty_smoke" else
    "penalized_3pl_penalty_pilot"
)
fit_dir <- file.path(output_dir, "fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
result_path <- file.path(output_dir, "full_fit_results.csv")
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be positive.")
}

cells <- data.frame(
  cell = c("identified_complete", "identified_incomplete", "weak_stress"),
  n = c(6000L, 6000L, 5000L),
  items = c(12L, 12L, 10L),
  stringsAsFactors = FALSE
)
if (mode == "smoke") cells$n <- c(1500L, 1500L, 1200L)
penalty_strengths <- c(0.002, 0.005, 0.010)
dataset_reps <- if (mode == "smoke") 2L else 10L
quadrature <- normal_gauss_quadrature(11L)
seed_base <- 202721100L

apply_forms <- function(Y, cell, form) {
  if (cell == "identified_complete") return(Y)
  items <- ncol(Y)
  if (cell == "identified_incomplete") {
    administered <- list(1:9, 4:12, c(1:3, 7:12))
  } else {
    administered <- list(1:6, 3:8, 5:10, c(1:2, 7:10))
  }
  keep <- matrix(FALSE, nrow(Y), items)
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
append_csv <- function(rows, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, rows), path, row.names = FALSE)
}

results <- read_csv_or_empty(result_path)
new_tasks <- 0L
for (cell_index in seq_len(nrow(cells))) {
  cfg <- cells[cell_index, , drop = FALSE]
  for (dataset_rep in seq_len(dataset_reps)) {
    data_seed <- seed_base + 100000L * cell_index + 1000L * dataset_rep
    set.seed(data_seed)
    difficulty <- seq(-1.5, 1.5, length.out = cfg$items)
    discrimination <- seq(0.75, 1.35, length.out = cfg$items)
    guessing <- seq(0.08, 0.22, length.out = cfg$items)
    Y <- simulate_unified_irt(
      cfg$n, difficulty, discrimination, guessing
    )
    form_count <- if (cfg$cell == "identified_incomplete") 3L else 4L
    form <- sample.int(form_count, cfg$n, replace = TRUE)
    Y <- apply_forms(Y, cfg$cell, form)
    parameter_truth <- c(
      -difficulty * discrimination, log(discrimination), qlogis(guessing)
    )
    for (strength in penalty_strengths) {
      task_id <- paste(cfg$cell, dataset_rep, format(strength, nsmall = 3),
                       sep = "__")
      if (nrow(results) && task_id %in% results$task_id) next
      if (new_tasks >= max_new_tasks) break
      penalty <- default_3pl_penalty(guessing_strength = strength)
      elapsed <- system.time(fit <- tryCatch(
        fit_unified_mml(
          Y, start = parameter_truth, penalty = penalty,
          quadrature = quadrature
        ),
        error = function(e) list(
          converged = FALSE, convergence_code = NA_integer_,
          message = conditionMessage(e)
        )
      ))["elapsed"]
      if (isTRUE(fit$converged)) {
        saveRDS(fit, file.path(fit_dir, paste0(task_id, ".rds")))
      }
      row <- data.frame(
        task_id = task_id, mode = mode, cell = cfg$cell,
        dataset_rep = dataset_rep, data_seed = data_seed,
        n = cfg$n, items = cfg$items, quadrature_nodes = 11L,
        guessing_penalty_strength = strength,
        guessing_prior_alpha = penalty$guessing_alpha,
        guessing_prior_beta = penalty$guessing_beta,
        converged = isTRUE(fit$converged),
        convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else
          fit$convergence_code,
        boundary_count = if (isTRUE(fit$converged)) {
          unified_boundary_count(fit)
        } else NA_integer_,
        difficulty_mse_true = if (isTRUE(fit$converged)) {
          mean((fit$difficulty - difficulty)^2)
        } else NA_real_,
        discrimination_mse_true = if (isTRUE(fit$converged)) {
          mean((fit$discrimination - discrimination)^2)
        } else NA_real_,
        guessing_mse_true = if (isTRUE(fit$converged)) {
          mean((fit$guessing - guessing)^2)
        } else NA_real_,
        mean_guessing_bias = if (isTRUE(fit$converged)) {
          mean(fit$guessing - guessing)
        } else NA_real_,
        maximum_guessing = if (isTRUE(fit$converged)) max(fit$guessing) else
          NA_real_,
        elapsed_seconds = as.numeric(elapsed),
        message = if (is.null(fit$message)) "" else fit$message,
        stringsAsFactors = FALSE
      )
      append_csv(row, result_path)
      results <- read_csv_or_empty(result_path)
      new_tasks <- new_tasks + 1L
      message("Completed penalty-pilot task: ", task_id,
              "; new tasks=", new_tasks)
    }
    if (new_tasks >= max_new_tasks) break
  }
  if (new_tasks >= max_new_tasks) break
}
message("New penalty-pilot tasks completed: ", new_tasks)
message("Checkpoint: ", result_path)


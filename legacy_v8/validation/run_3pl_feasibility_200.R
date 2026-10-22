# Checkpointed 3PL feasibility gate. AO_MODE=smoke uses two datasets;
# formal mode uses 200 independent datasets and one paired final draw each.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_3pl_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") "3pl_feasibility_200" else
  "3pl_feasibility_smoke"
output_dir <- file.path(root, "validation", "output", output_name)
fit_dir <- file.path(output_dir, "full_fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
full_path <- file.path(output_dir, "full_results.csv")
fit_path <- file.path(output_dir, "fit_results.csv")

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "2"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}
n <- 5000L
items <- 10L
r0 <- 1000L
r <- 2000L
epsilon <- 0.10
dataset_reps <- if (mode == "formal") 200L else 2L
quadrature <- normal_gauss_quadrature(11L)
seed_base <- 202719300L
methods <- c("difficulty_constrained", "uniform")

apply_four_forms <- function(Y, form) {
  administered <- list(1:6, 3:8, 5:10, c(1:2, 7:10))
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
  difficulty <- seq(-1.5, 1.5, length.out = items)
  discrimination <- seq(0.75, 1.35, length.out = items)
  guessing <- seq(0.10, 0.22, length.out = items)
  Y <- simulate_3pl(n, difficulty, discrimination, guessing)
  strata <- sample.int(4L, n, replace = TRUE)
  Y <- apply_four_forms(Y, strata)
  list(
    Y = Y, strata = strata, difficulty = difficulty,
    discrimination = discrimination, guessing = guessing,
    data_seed = data_seed
  )
}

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
          abs(fit$discrimination - 3.0) <= tolerance) +
    sum(abs(fit$guessing - 0.01) <= tolerance |
          abs(fit$guessing - 0.35) <= tolerance)
}

full_results <- read_csv_or_empty(full_path)
fit_results <- read_csv_or_empty(fit_path)
new_tasks <- 0L
for (dataset_rep in seq_len(dataset_reps)) {
  bundle <- make_dataset(dataset_rep)
  saved_path <- file.path(fit_dir, sprintf("dataset_%03d.rds", dataset_rep))
  full_done <- nrow(full_results) && any(full_results$dataset_rep == dataset_rep)
  if (!full_done) {
    if (new_tasks >= max_new_tasks) break
    elapsed <- system.time(full_fit <- tryCatch(
      fit_3pl_mml(bundle$Y, quadrature = quadrature),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]
    saveRDS(full_fit, saved_path)
    row <- data.frame(
      mode = mode, dataset_rep = dataset_rep, data_seed = bundle$data_seed,
      n = n, items = items, quadrature_nodes = 11L,
      converged = isTRUE(full_fit$converged),
      convergence_code = if (is.null(full_fit$convergence_code)) NA_integer_ else full_fit$convergence_code,
      boundary_count = boundary_count(full_fit),
      difficulty_mse_true = if (isTRUE(full_fit$converged)) {
        mean((full_fit$difficulty - bundle$difficulty)^2)
      } else NA_real_,
      discrimination_mse_true = if (isTRUE(full_fit$converged)) {
        mean((full_fit$discrimination - bundle$discrimination)^2)
      } else NA_real_,
      guessing_mse_true = if (isTRUE(full_fit$converged)) {
        mean((full_fit$guessing - bundle$guessing)^2)
      } else NA_real_,
      elapsed_seconds = as.numeric(elapsed),
      message = if (is.null(full_fit$message)) "" else full_fit$message,
      stringsAsFactors = FALSE
    )
    append_csv(row, full_path)
    full_results <- read_csv_or_empty(full_path)
    new_tasks <- new_tasks + 1L
    message("Completed 3PL full fit: dataset=", dataset_rep,
            ", new tasks=", new_tasks)
  }
  if (new_tasks >= max_new_tasks) break
  full_fit <- readRDS(saved_path)
  if (!isTRUE(full_fit$converged)) next

  completed <- if (nrow(fit_results)) {
    fit_results$method[fit_results$dataset_rep == dataset_rep]
  } else character()
  if (all(methods %in% completed)) next
  if (length(completed)) stop("Partially written paired 3PL task detected.")
  if (new_tasks >= max_new_tasks) break

  pilot_seed <- seed_base + 2000000L * dataset_rep + 701L
  set.seed(pilot_seed)
  pilot_index <- sample.int(n, r0, replace = TRUE)
  pilot_seconds <- system.time(pilot_fit <- fit_3pl_mml(
    bundle$Y[pilot_index, , drop = FALSE], quadrature = quadrature
  ))["elapsed"]
  if (!isTRUE(pilot_fit$converged)) stop("Shared 3PL pilot did not converge.")

  rows <- list()
  for (method_index in seq_along(methods)) {
    method <- methods[method_index]
    probability_seconds <- system.time(probability <- if (method == "uniform") {
      rep(1 / n, n)
    } else {
      sampling_probabilities_3pl(
        bundle$Y, pilot_fit, target = "difficulty",
        lower_bound = epsilon / n, strata = bundle$strata
      )
    })["elapsed"]
    if (abs(sum(probability) - 1) > 1e-10 ||
        min(probability) < epsilon / n - 1e-10) {
      stop("Invalid 3PL probabilities.")
    }
    final_seed <- seed_base + 3000000L * dataset_rep + 709L
    set.seed(final_seed)
    final_index <- sample.int(n, r, replace = TRUE, prob = probability)
    final_seconds <- system.time(fit <- tryCatch(
      fit_3pl_mml(
        bundle$Y[final_index, , drop = FALSE],
        case_weights = 1 / probability[final_index],
        start = pilot_fit$parameter, quadrature = quadrature
      ),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]
    rows[[method_index]] <- data.frame(
      mode = mode, dataset_rep = dataset_rep, method = method,
      data_seed = bundle$data_seed, pilot_seed = pilot_seed,
      final_seed = final_seed, n = n, items = items, r0 = r0, r = r,
      epsilon = epsilon, converged = isTRUE(fit$converged),
      convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
      boundary_count = boundary_count(fit),
      difficulty_mse_full = if (isTRUE(fit$converged)) {
        mean((fit$difficulty - full_fit$difficulty)^2)
      } else NA_real_,
      discrimination_mse_full = if (isTRUE(fit$converged)) {
        mean((fit$discrimination - full_fit$discrimination)^2)
      } else NA_real_,
      guessing_mse_full = if (isTRUE(fit$converged)) {
        mean((fit$guessing - full_fit$guessing)^2)
      } else NA_real_,
      pilot_seconds = as.numeric(pilot_seconds),
      probability_seconds = as.numeric(probability_seconds),
      final_seconds = as.numeric(final_seconds),
      min_probability = min(probability), max_probability = max(probability),
      effective_probability_n = 1 / sum(probability^2),
      message = if (is.null(fit$message)) "" else fit$message,
      stringsAsFactors = FALSE
    )
  }
  append_csv(do.call(rbind, rows), fit_path)
  fit_results <- read_csv_or_empty(fit_path)
  new_tasks <- new_tasks + 1L
  message("Completed paired 3PL task: dataset=", dataset_rep,
          ", new tasks=", new_tasks)
}

message("New 3PL tasks completed: ", new_tasks)
message("Checkpoint: ", output_dir)

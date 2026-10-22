# Formal checkpointed penalized-3PL experiment. The settings were frozen in
# PENALIZED_3PL_FROZEN_DECISION.md before this output directory was created.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
source(file.path(root, "R", "irt_unified_penalized_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_dir <- file.path(
  root, "validation", "output",
  if (mode == "formal") "penalized_3pl_formal_200_v2" else
    "penalized_3pl_formal_smoke_v2"
)
cell_filter <- Sys.getenv("AO_CELL", "all")
allowed_cells <- c(
  "all", "identified_complete", "identified_incomplete", "weak_stress"
)
if (!cell_filter %in% allowed_cells) stop("Invalid AO_CELL value.")
if (mode == "formal" && cell_filter != "all") {
  output_dir <- file.path(output_dir, paste0("worker_", cell_filter))
}
fit_dir <- file.path(output_dir, "full_fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
full_path <- file.path(output_dir, "full_results.csv")
fit_path <- file.path(output_dir, "fit_results.csv")
inference_path <- file.path(output_dir, "inference_results.csv")
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be positive.")
}

cells <- data.frame(
  cell_code = 1:3,
  cell = c("identified_complete", "identified_incomplete", "weak_stress"),
  n = c(6000L, 6000L, 5000L),
  items = c(12L, 12L, 10L),
  r0 = c(1200L, 1200L, 1000L),
  r = c(2500L, 2500L, 2000L),
  stringsAsFactors = FALSE
)
if (cell_filter != "all") {
  cells <- cells[cells$cell == cell_filter, , drop = FALSE]
}
if (mode == "smoke") {
  cells$n <- c(1500L, 1500L, 1200L)
  cells$r0 <- c(400L, 400L, 350L)
  cells$r <- c(800L, 800L, 700L)
}
dataset_reps <- if (mode == "formal") 200L else 1L
methods <- c(
  "difficulty_targeted", "guessing_targeted", "reported_joint_targeted",
  "native_targeted", "uniform"
)
penalty <- default_3pl_penalty(guessing_strength = 0.005)
quadrature <- normal_gauss_quadrature(11L)
epsilon <- 0.10
target_scales <- c(difficulty = 1, discrimination = 0.5, guessing = 0.1)
seed_base <- 202721500L

apply_forms <- function(Y, cell, form) {
  if (cell == "identified_complete") return(Y)
  if (cell == "identified_incomplete") {
    administered <- list(1:9, 4:12, c(1:3, 7:12))
  } else {
    administered <- list(1:6, 3:8, 5:10, c(1:2, 7:10))
  }
  keep <- matrix(FALSE, nrow(Y), ncol(Y))
  for (level in seq_along(administered)) {
    index <- which(form == level)
    if (length(index)) keep[index, administered[[level]]] <- TRUE
  }
  Y[!keep] <- NA
  Y
}
target_for_method <- function(method) {
  switch(method,
    difficulty_targeted = "difficulty",
    guessing_targeted = "guessing",
    reported_joint_targeted = "reported_joint",
    native_targeted = "native",
    uniform = "reported_joint"
  )
}
reported_joint_value <- function(fit) {
  c(
    fit$difficulty / target_scales[["difficulty"]],
    fit$discrimination / target_scales[["discrimination"]],
    fit$guessing[fit$spec$free_index] / target_scales[["guessing"]]
  )
}
read_csv_or_empty <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE) else data.frame()
}
append_csv <- function(rows, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, rows), path, row.names = FALSE)
}

full_results <- read_csv_or_empty(full_path)
fit_results <- read_csv_or_empty(fit_path)
new_tasks <- 0L
for (cell_index in seq_len(nrow(cells))) {
  cfg <- cells[cell_index, , drop = FALSE]
  for (dataset_rep in seq_len(dataset_reps)) {
    data_seed <- seed_base + 1000000L * cfg$cell_code + 1000L * dataset_rep
    set.seed(data_seed)
    difficulty <- seq(-1.5, 1.5, length.out = cfg$items)
    discrimination <- seq(0.75, 1.35, length.out = cfg$items)
    guessing <- seq(0.08, 0.22, length.out = cfg$items)
    Y <- simulate_unified_irt(cfg$n, difficulty, discrimination, guessing)
    form_count <- if (cfg$cell == "identified_incomplete") 3L else 4L
    form <- sample.int(form_count, cfg$n, replace = TRUE)
    Y <- apply_forms(Y, cfg$cell, form)
    truth_parameter <- c(
      -difficulty * discrimination, log(discrimination), qlogis(guessing)
    )
    full_file <- file.path(
      fit_dir, sprintf("%s__dataset_%03d.rds", cfg$cell, dataset_rep)
    )
    full_done <- nrow(full_results) && any(
      full_results$cell == cfg$cell &
        full_results$dataset_rep == dataset_rep
    )
    if (!full_done) {
      if (new_tasks >= max_new_tasks) break
      elapsed <- system.time(full_fit <- tryCatch(
        fit_unified_mml(
          Y, start = truth_parameter, penalty = penalty,
          quadrature = quadrature
        ),
        error = function(e) list(
          converged = FALSE, convergence_code = NA_integer_,
          message = conditionMessage(e)
        )
      ))["elapsed"]
      if (isTRUE(full_fit$converged)) saveRDS(full_fit, full_file)
      append_csv(data.frame(
        mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
        data_seed = data_seed, n = cfg$n, items = cfg$items,
        r0 = cfg$r0, r = cfg$r, quadrature_nodes = 11L,
        guessing_penalty_strength = penalty$guessing_strength,
        converged = isTRUE(full_fit$converged),
        convergence_code = if (is.null(full_fit$convergence_code)) NA_integer_ else
          full_fit$convergence_code,
        boundary_count = if (isTRUE(full_fit$converged)) {
          unified_boundary_count(full_fit)
        } else NA_integer_,
        difficulty_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$difficulty - difficulty)^2)
        } else NA_real_,
        discrimination_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$discrimination - discrimination)^2)
        } else NA_real_,
        guessing_mse_true = if (isTRUE(full_fit$converged)) {
          mean((full_fit$guessing - guessing)^2)
        } else NA_real_,
        elapsed_seconds = as.numeric(elapsed),
        message = if (is.null(full_fit$message)) "" else full_fit$message,
        stringsAsFactors = FALSE
      ), full_path)
      full_results <- read_csv_or_empty(full_path)
      new_tasks <- new_tasks + 1L
      message("Completed full penalized-3PL task: ", cfg$cell, "/", dataset_rep)
    }
    if (new_tasks >= max_new_tasks) break
    if (!file.exists(full_file)) next
    full_fit <- readRDS(full_file)
    completed <- if (nrow(fit_results)) {
      fit_results$method[
        fit_results$cell == cfg$cell & fit_results$dataset_rep == dataset_rep
      ]
    } else character()
    if (all(methods %in% completed)) next
    if (length(completed)) stop("Partially written paired formal task detected.")
    if (new_tasks >= max_new_tasks) break

    pilot_seed <- seed_base + 200000000L +
      1000000L * cfg$cell_code + 1000L * dataset_rep + 701L
    set.seed(pilot_seed)
    pilot_index <- sample.int(cfg$n, cfg$r0, replace = TRUE)
    pilot_seconds <- system.time(pilot_fit <- fit_unified_mml(
      Y[pilot_index, , drop = FALSE], penalty = penalty,
      quadrature = quadrature
    ))["elapsed"]
    if (!isTRUE(pilot_fit$converged)) {
      stop("Shared formal penalized-3PL pilot did not converge.")
    }
    rows <- list()
    inference_rows <- list()
    for (method_index in seq_along(methods)) {
      method <- methods[method_index]
      probability_seconds <- system.time(probability <- if (method == "uniform") {
        rep(1 / cfg$n, cfg$n)
      } else {
        sampling_probabilities_unified(
          Y, pilot_fit, target = target_for_method(method),
          floor_mixture = epsilon,
          strata = if (cfg$cell == "identified_complete") NULL else form,
          target_scales = target_scales
        )
      })["elapsed"]
      expected_mass <- table(form) / length(form)
      mass_error <- if (method == "uniform" ||
                        cfg$cell == "identified_complete") NA_real_ else
        max(abs(tapply(probability, form, sum) - expected_mass))
      if (abs(sum(probability) - 1) > 1e-10 ||
          min(probability) < epsilon / cfg$n - 1e-10 ||
          (!is.na(mass_error) && mass_error > 1e-10)) {
        stop("Invalid formal penalized-3PL probabilities.")
      }
      final_seed <- seed_base + 400000000L +
        1000000L * cfg$cell_code + 1000L * dataset_rep + 709L
      set.seed(final_seed)
      final_index <- sample.int(
        cfg$n, cfg$r, replace = TRUE, prob = probability
      )
      final_seconds <- system.time(fit <- tryCatch(
        fit_unified_mml(
          Y[final_index, , drop = FALSE],
          case_weights = 1 / probability[final_index],
          likelihood_normalizer = cfg$r * cfg$n,
          start = pilot_fit$parameter, penalty = penalty,
          quadrature = quadrature
        ),
        error = function(e) list(
          converged = FALSE, convergence_code = NA_integer_,
          message = conditionMessage(e)
        )
      ))["elapsed"]
      covariance_seconds <- 0
      covariance_valid <- NA
      if (isTRUE(fit$converged) &&
          cfg$cell != "weak_stress" &&
          method %in% c("reported_joint_targeted", "uniform")) {
        covariance_seconds <- system.time(covariance <- tryCatch(
          estimate_unified_subsampling_covariance(
            Y[final_index, , drop = FALSE], fit,
            sampled_probability = probability[final_index],
            full_n = cfg$n, target = "reported_joint",
            target_scales = target_scales
          ), error = function(e) e
        ))["elapsed"]
        covariance_valid <- !inherits(covariance, "error") &&
          all(is.finite(covariance$standard_error_target)) &&
          all(covariance$standard_error_target > 0) &&
          covariance$minimum_eigenvalue > -1e-8
        if (isTRUE(covariance_valid)) {
          estimate <- reported_joint_value(fit)
          target_value <- reported_joint_value(full_fit)
          family <- rep(
            c("difficulty", "discrimination", "guessing"),
            c(cfg$items, cfg$items, cfg$items)
          )
          item_number <- rep(seq_len(cfg$items), 3L)
          standard_error <- covariance$standard_error_target
          inference_rows[[length(inference_rows) + 1L]] <- data.frame(
            mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
            method = method, family = family, item_number = item_number,
            estimate = estimate, full_target = target_value,
            error = estimate - target_value,
            standard_error = standard_error,
            covered_95 = abs(estimate - target_value) <=
              qnorm(0.975) * standard_error,
            stringsAsFactors = FALSE
          )
        }
      }
      difficulty_error <- if (isTRUE(fit$converged)) {
        fit$difficulty - full_fit$difficulty
      } else rep(NA_real_, cfg$items)
      discrimination_error <- if (isTRUE(fit$converged)) {
        fit$discrimination - full_fit$discrimination
      } else rep(NA_real_, cfg$items)
      guessing_error <- if (isTRUE(fit$converged)) {
        fit$guessing - full_fit$guessing
      } else rep(NA_real_, cfg$items)
      rows[[method_index]] <- data.frame(
        mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
        method = method, data_seed = data_seed,
        pilot_seed = pilot_seed, final_seed = final_seed,
        n = cfg$n, items = cfg$items, r0 = cfg$r0, r = cfg$r,
        epsilon = epsilon,
        converged = isTRUE(fit$converged),
        convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else
          fit$convergence_code,
        boundary_count = if (isTRUE(fit$converged)) {
          unified_boundary_count(fit)
        } else NA_integer_,
        difficulty_mse_full = mean(difficulty_error^2),
        discrimination_mse_full = mean(discrimination_error^2),
        guessing_mse_full = mean(guessing_error^2),
        reported_joint_mse_full = mean(c(
          difficulty_error / target_scales[["difficulty"]],
          discrimination_error / target_scales[["discrimination"]],
          guessing_error / target_scales[["guessing"]]
        )^2),
        native_mse_full = if (isTRUE(fit$converged)) {
          mean((fit$parameter - full_fit$parameter)^2)
        } else NA_real_,
        pilot_seconds = as.numeric(pilot_seconds),
        probability_seconds = as.numeric(probability_seconds),
        final_seconds = as.numeric(final_seconds),
        covariance_seconds = as.numeric(covariance_seconds),
        covariance_valid = covariance_valid,
        min_probability = min(probability),
        max_probability = max(probability),
        effective_probability_n = 1 / sum(probability^2),
        stratum_mass_max_error = mass_error,
        message = if (is.null(fit$message)) "" else fit$message,
        stringsAsFactors = FALSE
      )
    }
    append_csv(do.call(rbind, rows), fit_path)
    if (length(inference_rows)) {
      append_csv(do.call(rbind, inference_rows), inference_path)
    }
    fit_results <- read_csv_or_empty(fit_path)
    new_tasks <- new_tasks + 1L
    message("Completed paired penalized-3PL task: ", cfg$cell, "/", dataset_rep)
  }
  if (new_tasks >= max_new_tasks) break
}
message("New formal penalized-3PL tasks completed: ", new_tasks)
message("Checkpoint: ", output_dir)

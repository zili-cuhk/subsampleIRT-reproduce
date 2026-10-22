#!/usr/bin/env Rscript

# Checkpointed OPG-versus-observed-Hessian sensitivity experiment.
# This is separate from the completed 200-dataset formal campaign.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
experiment_dir <- normalizePath(dirname(script_path), mustWork = TRUE)
project_root <- normalizePath(file.path(experiment_dir, "..", ".."), mustWork = TRUE)
source(file.path(project_root, "R", "irt_2pl_mml_core.R"))

mode <- match.arg(Sys.getenv("CSDA_CURVATURE_MODE", "smoke"), c("smoke", "formal"))
dataset_reps <- if (mode == "formal") 30L else 2L
subsample_reps <- if (mode == "formal") 2L else 1L
max_new_tasks <- as.integer(Sys.getenv("CSDA_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("CSDA_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

output_dir <- file.path(experiment_dir, "output", mode)
checkpoint_dir <- file.path(output_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
fit_path <- file.path(output_dir, "fit_results.csv")
pair_path <- file.path(output_dir, "pair_results.csv")
item_path <- file.path(output_dir, "item_results.csv")
full_fit_dir <- file.path(
  project_root, "validation", "output", "2pl_repeated_data_mc", "full_fits"
)

grid <- data.frame(
  cell = c("J20_complete", "J40_four_forms"),
  n = c(8000L, 15000L),
  items = c(20L, 40L),
  r0 = c(1200L, 2500L),
  r = c(2500L, 5000L),
  design = c("complete", "four_forms"),
  seed_base = c(202617010L, 202617040L),
  stringsAsFactors = FALSE
)
curvatures <- c("opg", "hessian")
epsilon <- 0.10
quadrature <- normal_gauss_quadrature(11L)

apply_four_forms <- function(Y, form) {
  administered <- list(1:22, 9:30, 19:40, c(1:10, 29:40))
  keep <- matrix(FALSE, nrow(Y), ncol(Y))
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

boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance |
        abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}

valid_probability <- function(probability, n, strata) {
  if (length(probability) != n || any(!is.finite(probability)) ||
      any(probability <= 0) || abs(sum(probability) - 1) > 1e-10 ||
      min(probability) < epsilon / n - 1e-10) return(FALSE)
  if (!is.null(strata)) {
    observed <- as.numeric(tapply(probability, strata, sum))
    expected <- as.numeric(table(strata) / n)
    if (max(abs(observed - expected)) > 1e-10) return(FALSE)
  }
  TRUE
}

checkpoint_path <- function(cell, dataset_rep, subsample_rep) {
  file.path(
    checkpoint_dir,
    sprintf("%s_dataset_%03d_draw_%02d.rds", cell, dataset_rep, subsample_rep)
  )
}

rebuild_outputs <- function() {
  paths <- sort(list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE))
  if (!length(paths)) return(invisible(NULL))
  payloads <- lapply(paths, readRDS)
  fit_rows <- do.call(rbind, lapply(payloads, function(x) x$fit_rows))
  pair_rows <- do.call(rbind, lapply(payloads, function(x) x$pair_row))
  item_rows <- do.call(rbind, lapply(payloads, function(x) x$item_rows))
  write.csv(fit_rows, fit_path, row.names = FALSE)
  write.csv(pair_rows, pair_path, row.names = FALSE)
  write.csv(item_rows, item_path, row.names = FALSE)
  invisible(list(fit = fit_rows, pair = pair_rows, item = item_rows))
}

new_tasks <- 0L
for (cell_index in seq_len(nrow(grid))) {
  cfg <- as.list(grid[cell_index,])
  for (dataset_rep in seq_len(dataset_reps)) {
    for (subsample_rep in seq_len(subsample_reps)) {
      target <- checkpoint_path(cfg$cell, dataset_rep, subsample_rep)
      if (file.exists(target)) next
      if (new_tasks >= max_new_tasks) break

      bundle <- make_dataset(cfg, dataset_rep)
      full_path <- file.path(
        full_fit_dir, sprintf("%s_dataset_%03d.rds", cfg$cell, dataset_rep)
      )
      if (!file.exists(full_path)) stop("Missing frozen full fit: ", full_path)
      full_record <- readRDS(full_path)
      full_fit <- full_record$fit
      if (!isTRUE(full_fit$converged)) stop("Frozen full fit did not converge.")

      pilot_seed <- cfg$seed_base + 5000000L * dataset_rep +
        5000L * subsample_rep + 811L
      final_seed <- cfg$seed_base + 6000000L * dataset_rep +
        6000L * subsample_rep + 823L
      started <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
      error <- ""
      fit_rows <- NULL
      pair_row <- NULL
      item_rows <- NULL

      tryCatch({
        set.seed(pilot_seed)
        pilot_index <- sample.int(cfg$n, cfg$r0, replace = TRUE)
        pilot_seconds <- system.time(pilot_fit <- fit_2pl_mml(
          bundle$Y[pilot_index, , drop = FALSE], quadrature = quadrature
        ))["elapsed"]
        if (!isTRUE(pilot_fit$converged)) stop("Shared pilot did not converge.")

        probabilities <- list()
        design_seconds <- numeric(length(curvatures))
        names(design_seconds) <- curvatures
        design_order <- if ((dataset_rep + subsample_rep) %% 2L) {
          curvatures
        } else rev(curvatures)
        for (curvature in design_order) {
          design_seconds[curvature] <- system.time({
            probabilities[[curvature]] <- sampling_probabilities_2pl(
              bundle$Y, pilot_fit,
              method = "target_optimal", target = "difficulty",
              floor_mixture = epsilon, strata = bundle$strata,
              regularization = "lower_bound", curvature = curvature
            )
          })["elapsed"]
          if (!valid_probability(
            probabilities[[curvature]], cfg$n, bundle$strata
          )) stop("Invalid ", curvature, " probability vector.")
        }

        opg_probability <- probabilities$opg
        hessian_probability <- probabilities$hessian
        top_count <- max(1L, ceiling(0.10 * cfg$n))
        top_opg <- order(opg_probability, decreasing = TRUE)[seq_len(top_count)]
        top_hessian <- order(hessian_probability, decreasing = TRUE)[seq_len(top_count)]
        pair_row <- data.frame(
          mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
          subsample_rep = subsample_rep, data_seed = bundle$data_seed,
          pilot_seed = pilot_seed, final_seed = final_seed,
          n = cfg$n, items = cfg$items, r0 = cfg$r0, r = cfg$r,
          design = cfg$design, epsilon = epsilon, quadrature_nodes = 11L,
          probability_pearson = cor(opg_probability, hessian_probability),
          probability_spearman = cor(
            opg_probability, hessian_probability, method = "spearman"
          ),
          probability_l1 = sum(abs(opg_probability - hessian_probability)),
          probability_max_abs = max(abs(opg_probability - hessian_probability)),
          top10_overlap = length(intersect(top_opg, top_hessian)) / top_count,
          pilot_seconds = as.numeric(pilot_seconds),
          complete = TRUE, error = "", started = started,
          finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
          stringsAsFactors = FALSE
        )

        fit_list <- vector("list", length(curvatures))
        item_list <- vector("list", length(curvatures))
        for (method_index in seq_along(curvatures)) {
          curvature <- curvatures[method_index]
          probability <- probabilities[[curvature]]
          set.seed(final_seed)
          final_index <- sample.int(
            cfg$n, cfg$r, replace = TRUE, prob = probability
          )
          final_seconds <- system.time(fit <- tryCatch(
            fit_2pl_mml(
              bundle$Y[final_index, , drop = FALSE],
              case_weights = 1 / probability[final_index],
              start = pilot_fit$parameter, quadrature = quadrature,
              likelihood_normalizer = cfg$r * cfg$n
            ),
            error = function(e) list(
              converged = FALSE, convergence_code = NA_integer_,
              message = conditionMessage(e)
            )
          ))["elapsed"]
          fit_list[[method_index]] <- data.frame(
            mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
            subsample_rep = subsample_rep, curvature = curvature,
            data_seed = bundle$data_seed, pilot_seed = pilot_seed,
            final_seed = final_seed, n = cfg$n, items = cfg$items,
            r0 = cfg$r0, r = cfg$r, design = cfg$design,
            epsilon = epsilon, quadrature_nodes = 11L,
            regularization = "lower_bound", target = "difficulty",
            converged = isTRUE(fit$converged),
            convergence_code = if (is.null(fit$convergence_code)) {
              NA_integer_
            } else fit$convergence_code,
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
            pilot_seconds = as.numeric(pilot_seconds),
            design_seconds = as.numeric(design_seconds[curvature]),
            final_seconds = as.numeric(final_seconds),
            total_seconds = as.numeric(
              pilot_seconds + design_seconds[curvature] + final_seconds
            ),
            min_probability = min(probability),
            max_probability = max(probability),
            effective_probability_n = 1 / sum(probability^2),
            full_fit_seconds = full_record$elapsed_seconds,
            message = if (is.null(fit$message)) "" else fit$message,
            stringsAsFactors = FALSE
          )
          if (isTRUE(fit$converged)) {
            item_list[[method_index]] <- data.frame(
              mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
              subsample_rep = subsample_rep, curvature = curvature,
              item = seq_len(cfg$items), difficulty_true = bundle$difficulty,
              difficulty_full = full_fit$difficulty,
              difficulty_estimate = fit$difficulty,
              discrimination_true = bundle$discrimination,
              discrimination_full = full_fit$discrimination,
              discrimination_estimate = fit$discrimination,
              stringsAsFactors = FALSE
            )
          }
        }
        fit_rows <- do.call(rbind, fit_list)
        item_rows <- do.call(rbind, item_list)
      }, error = function(e) {
        error <<- conditionMessage(e)
        pair_row <<- data.frame(
          mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
          subsample_rep = subsample_rep, data_seed = bundle$data_seed,
          pilot_seed = pilot_seed, final_seed = final_seed,
          n = cfg$n, items = cfg$items, r0 = cfg$r0, r = cfg$r,
          design = cfg$design, epsilon = epsilon, quadrature_nodes = 11L,
          probability_pearson = NA_real_, probability_spearman = NA_real_,
          probability_l1 = NA_real_, probability_max_abs = NA_real_,
          top10_overlap = NA_real_, pilot_seconds = NA_real_,
          complete = FALSE, error = error, started = started,
          finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
          stringsAsFactors = FALSE
        )
        fit_rows <<- data.frame()
        item_rows <<- data.frame()
      })

      saveRDS(
        list(
          complete = isTRUE(pair_row$complete), error = error,
          fit_rows = fit_rows, pair_row = pair_row, item_rows = item_rows
        ),
        target
      )
      new_tasks <- new_tasks + 1L
      message(
        "Completed curvature task: ", cfg$cell, ", dataset=", dataset_rep,
        ", draw=", subsample_rep, ", error=", nzchar(error)
      )
    }
    if (new_tasks >= max_new_tasks) break
  }
  if (new_tasks >= max_new_tasks) break
}

rebuild_outputs()
message("New paired tasks completed: ", new_tasks)
message("Checkpoint directory: ", checkpoint_dir)

# Checkpointed comparison of native-parameter and difficulty-targeted designs.
# The completed primary outputs are read-only. New formal results are written
# to a separate directory. AO_MODE=smoke uses two datasets per cell and one
# paired replication; formal mode uses 200 and two, respectively.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

mode <- match.arg(Sys.getenv("AO_MODE", "formal"), c("formal", "smoke"))
output_name <- if (mode == "formal") {
  "2pl_target_scale_comparison"
} else {
  "2pl_target_scale_smoke"
}
output_dir <- file.path(root, "validation", "output", output_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fit_dir <- file.path(
  root, "validation", "output", "2pl_repeated_data_mc", "full_fits"
)
result_path <- file.path(output_dir, "fit_results.csv")
item_path <- file.path(output_dir, "item_results.csv")

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "2"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.", call. = FALSE)
}

grid <- data.frame(
  cell = c("J20_complete", "J20_four_forms", "J40_four_forms"),
  n = c(8000L, 10000L, 15000L), items = c(20L, 20L, 40L),
  r0 = c(1200L, 1500L, 2500L), r = c(2500L, 3000L, 5000L),
  design = c("complete", "four_forms", "four_forms"),
  seed_base = c(202617010L, 202617020L, 202617040L),
  stringsAsFactors = FALSE
)
dataset_reps <- if (mode == "formal") 200L else 2L
subsample_reps <- if (mode == "formal") 2L else 1L
epsilon <- 0.10
quadrature <- normal_gauss_quadrature(11L)
methods <- c("difficulty_constrained", "native_constrained")

apply_four_forms <- function(Y, form) {
  items <- ncol(Y)
  administered <- if (items == 20L) {
    list(1:12, 5:16, 9:20, c(1:4, 13:20))
  } else if (items == 40L) {
    list(1:22, 9:30, 19:40, c(1:10, 29:40))
  } else stop("No frozen form design.", call. = FALSE)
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
  list(Y = Y, strata = strata, difficulty = difficulty,
       discrimination = discrimination, data_seed = data_seed)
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

results <- read_csv_or_empty(result_path)
new_tasks <- 0L
for (cell_index in seq_len(nrow(grid))) {
  cfg <- as.list(grid[cell_index, ])
  for (dataset_rep in seq_len(dataset_reps)) {
    bundle <- make_dataset(cfg, dataset_rep)
    full_path <- file.path(
      fit_dir, sprintf("%s_dataset_%03d.rds", cfg$cell, dataset_rep)
    )
    if (!file.exists(full_path)) stop("Missing frozen full fit: ", full_path)
    full_fit <- readRDS(full_path)$fit
    if (!isTRUE(full_fit$converged)) stop("Frozen full fit did not converge.")

    for (subsample_rep in seq_len(subsample_reps)) {
      completed_methods <- if (nrow(results)) {
        results$method[results$cell == cfg$cell &
                         results$dataset_rep == dataset_rep &
                         results$subsample_rep == subsample_rep]
      } else character()
      if (all(methods %in% completed_methods)) next
      if (length(completed_methods)) {
        stop("Partially written paired target-scale task detected.", call. = FALSE)
      }
      if (new_tasks >= max_new_tasks) break

      pilot_seed <- cfg$seed_base + 2000000L * dataset_rep +
        2000L * subsample_rep + 701L
      set.seed(pilot_seed)
      pilot_index <- sample.int(cfg$n, cfg$r0, replace = TRUE)
      pilot_seconds <- system.time(pilot_fit <- fit_2pl_mml(
        bundle$Y[pilot_index, , drop = FALSE], quadrature = quadrature
      ))["elapsed"]
      if (!pilot_fit$converged) stop("Shared pilot did not converge.")

      for (method in methods) {
        target <- if (method == "difficulty_constrained") "difficulty" else "native"
        probability_seconds <- system.time(probability <-
          sampling_probabilities_2pl(
            bundle$Y, pilot_fit, method = "target_optimal", target = target,
            floor_mixture = epsilon, strata = bundle$strata,
            regularization = "lower_bound", curvature = "opg"
          ))["elapsed"]
        if (abs(sum(probability) - 1) > 1e-10 ||
            min(probability) < epsilon / cfg$n - 1e-10) {
          stop("Invalid constrained probabilities.", call. = FALSE)
        }
        if (!is.null(bundle$strata)) {
          observed_mass <- tapply(probability, bundle$strata, sum)
          expected_mass <- table(bundle$strata) / cfg$n
          if (max(abs(observed_mass - expected_mass)) > 1e-10) {
            stop("Stratum masses were not preserved.", call. = FALSE)
          }
        }

        final_seed <- cfg$seed_base + 3000000L * dataset_rep +
          3000L * subsample_rep + 709L
        set.seed(final_seed)
        final_index <- sample.int(cfg$n, cfg$r, replace = TRUE, prob = probability)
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
        row <- data.frame(
          mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
          subsample_rep = subsample_rep, method = method, target = target,
          data_seed = bundle$data_seed, pilot_seed = pilot_seed,
          final_seed = final_seed, n = cfg$n, items = cfg$items,
          r0 = cfg$r0, r = cfg$r, design = cfg$design,
          epsilon = epsilon, quadrature_nodes = 11L,
          regularization = "lower_bound", curvature = "opg",
          converged = isTRUE(fit$converged),
          convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
          boundary_count = boundary_count(fit),
          difficulty_mse_full = if (isTRUE(fit$converged)) mean(
            (fit$difficulty - full_fit$difficulty)^2
          ) else NA_real_,
          difficulty_mse_true = if (isTRUE(fit$converged)) mean(
            (fit$difficulty - bundle$difficulty)^2
          ) else NA_real_,
          discrimination_mse_full = if (isTRUE(fit$converged)) mean(
            (fit$discrimination - full_fit$discrimination)^2
          ) else NA_real_,
          discrimination_mse_true = if (isTRUE(fit$converged)) mean(
            (fit$discrimination - bundle$discrimination)^2
          ) else NA_real_,
          pilot_seconds = as.numeric(pilot_seconds),
          probability_seconds = as.numeric(probability_seconds),
          final_seconds = as.numeric(final_seconds),
          total_seconds = as.numeric(pilot_seconds + probability_seconds + final_seconds),
          min_probability = min(probability), max_probability = max(probability),
          effective_probability_n = 1 / sum(probability^2),
          message = if (is.null(fit$message)) "" else fit$message,
          stringsAsFactors = FALSE
        )
        append_csv(row, result_path)
        if (isTRUE(fit$converged)) {
          item_rows <- data.frame(
            mode = mode, cell = cfg$cell, dataset_rep = dataset_rep,
            subsample_rep = subsample_rep, method = method,
            item = seq_len(cfg$items),
            difficulty_true = bundle$difficulty,
            difficulty_full = full_fit$difficulty,
            difficulty_estimate = fit$difficulty,
            discrimination_true = bundle$discrimination,
            discrimination_full = full_fit$discrimination,
            discrimination_estimate = fit$discrimination,
            stringsAsFactors = FALSE
          )
          append_csv(item_rows, item_path)
        }
      }
      results <- read_csv_or_empty(result_path)
      new_tasks <- new_tasks + 1L
      message("Completed paired target task: ", cfg$cell, ", dataset=",
              dataset_rep, ", replication=", subsample_rep,
              ", new tasks=", new_tasks)
    }
    if (new_tasks >= max_new_tasks) break
  }
  if (new_tasks >= max_new_tasks) break
}

message("New paired tasks completed: ", new_tasks)
message("Checkpoint: ", result_path)

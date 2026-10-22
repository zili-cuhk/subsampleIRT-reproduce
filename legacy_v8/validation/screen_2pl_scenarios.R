# Multi-scenario reduced screen for the candidate 2PL-MML method.
# This is a go/no-go diagnostic, not a formal Monte Carlo study.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
output_dir <- file.path(root, "validation", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

scenarios <- list(
  list(name = "J6_complete", n = 3000L, items = 6L, r0 = 400L, r = 1000L,
       missing = FALSE),
  list(name = "J10_complete", n = 5000L, items = 10L, r0 = 600L, r = 1500L,
       missing = FALSE),
  list(name = "J12_three_forms", n = 6000L, items = 12L, r0 = 800L, r = 2000L,
       missing = TRUE)
)
quadrature <- normal_gauss_quadrature(11L)
replications <- 10L
methods <- c("uniform", "target_optimal")
rows <- list()
counter <- 1L

for (scenario_index in seq_along(scenarios)) {
  cfg <- scenarios[[scenario_index]]
  set.seed(20260720 + scenario_index)
  difficulty <- seq(-1.4, 1.4, length.out = cfg$items)
  discrimination <- seq(0.7, 1.4, length.out = cfg$items)
  Y <- simulate_2pl(cfg$n, difficulty, discrimination)
  sampling_strata <- NULL
  if (cfg$missing) {
    form <- sample(1:3, cfg$n, replace = TRUE)
    administered <- list(`1` = 1:8, `2` = 3:10, `3` = 5:12)
    keep <- matrix(FALSE, cfg$n, cfg$items)
    for (i in seq_len(cfg$n)) keep[i, administered[[as.character(form[i])]]] <- TRUE
    Y[!keep] <- NA
    sampling_strata <- form
  }
  full_fit <- fit_2pl_mml(Y, quadrature = quadrature)
  if (!full_fit$converged) stop("Full fit failed in ", cfg$name)

  for (method in methods) {
    for (b in seq_len(replications)) {
      elapsed <- system.time(fit <- tryCatch(
        fit_2pl_mml_two_stage(
          Y, cfg$r0, cfg$r, method = method,
          target = "difficulty", quadrature = quadrature,
          compute_variance = FALSE, floor_mixture = 0.10,
          strata = sampling_strata
        ),
        error = function(e) list(converged = FALSE, message = conditionMessage(e))
      ))["elapsed"]
      rows[[counter]] <- data.frame(
        scenario = cfg$name,
        n = cfg$n,
        items = cfg$items,
        r0 = cfg$r0,
        r = cfg$r,
        method = method,
        replication = b,
        converged = isTRUE(fit$converged),
        difficulty_squared_error_full = if (isTRUE(fit$converged)) {
          sum((fit$difficulty - full_fit$difficulty)^2)
        } else NA_real_,
        discrimination_squared_error_full = if (isTRUE(fit$converged)) {
          sum((fit$discrimination - full_fit$discrimination)^2)
        } else NA_real_,
        elapsed_seconds = as.numeric(elapsed)
      )
      counter <- counter + 1L
    }
  }
}

raw <- do.call(rbind, rows)
by_method <- do.call(rbind, lapply(
  split(raw, interaction(raw$scenario, raw$method, drop = TRUE)),
  function(x) data.frame(
    scenario = x$scenario[1],
    method = x$method[1],
    attempted = nrow(x),
    converged = sum(x$converged),
    mean_difficulty_mse = mean(x$difficulty_squared_error_full, na.rm = TRUE),
    median_difficulty_mse = median(x$difficulty_squared_error_full, na.rm = TRUE),
    mean_discrimination_mse = mean(
      x$discrimination_squared_error_full, na.rm = TRUE
    ),
    median_seconds = median(x$elapsed_seconds)
  )
))
rownames(by_method) <- NULL

comparison <- do.call(rbind, lapply(split(by_method, by_method$scenario), function(x) {
  uniform <- x[x$method == "uniform", ]
  optimal <- x[x$method == "target_optimal", ]
  data.frame(
    scenario = x$scenario[1],
    mean_difficulty_mse_reduction_percent = 100 *
      (uniform$mean_difficulty_mse - optimal$mean_difficulty_mse) /
      uniform$mean_difficulty_mse,
    median_difficulty_mse_reduction_percent = 100 *
      (uniform$median_difficulty_mse - optimal$median_difficulty_mse) /
      uniform$median_difficulty_mse,
    optimal_to_uniform_time_ratio = optimal$median_seconds / uniform$median_seconds
  )
}))
rownames(comparison) <- NULL

write.csv(raw, file.path(output_dir, "2pl_scenario_screen_raw.csv"), row.names = FALSE)
write.csv(by_method, file.path(output_dir, "2pl_scenario_screen_by_method.csv"), row.names = FALSE)
write.csv(comparison, file.path(output_dir, "2pl_scenario_screen_comparison.csv"), row.names = FALSE)
print(by_method)
print(comparison)
if (any(by_method$converged < by_method$attempted)) stop("Scenario screen has failures.")
message("2PL multi-scenario screen written to: ", output_dir)

# One-day timing pilot: calibrates per-evaluation and per-score-pass costs and
# full-fit pass counts, then extrapolates to the Study C grid.
#   Rscript studies/run_timing_pilot.R <task_id 1..6>
# Tasks: (D, nodes per dimension) in {(1,11), (2,11), (3,7), (3,11)} at
# N = 20,000 with one full fit, plus (2,11) and (3,7) at N = 100,000
# (evaluation and score-pass timing only).

source("R/mirt_subsampling_core.R")
source("studies/config.R")
task <- as.integer(commandArgs(trailingOnly = TRUE)[1])
grid <- data.frame(D = c(1, 2, 3, 3, 2, 3), nodes = c(11, 11, 7, 11, 11, 7),
                   N = c(2e4, 2e4, 2e4, 2e4, 1e5, 1e5), full_fit = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
g <- grid[task, ]
set.seed(study_seed("C", 90L + task, 1L, "data"))
items <- study_items(g$D)
sim <- simulate_mirt(g$N, items, study_correlation(g$D), study_booklets(g$D))
resp <- prepare_responses(sim$Y)
spec <- mirt_spec(items$dim, items$free, D = g$D)
quad <- gh_normal_product(g$nodes, g$D)
pen <- study_penalty()
eta0 <- true_eta(items, study_correlation(g$D), spec)
omega <- rep(1, resp$n)

t_eval <- system.time(for (k in 1:5) evaluate_mirt(eta0, resp, omega, resp$n, spec, quad, pen))[["elapsed"]] / 5
t_score <- system.time(person_scores(eta0, resp, spec, quad))[["elapsed"]]
fit_secs <- NA; fit_evals <- NA; fit_pg <- NA
if (g$full_fit) {
  fit <- do.call(fit_mirt, c(list(resp, spec, quad, pen), fit_controls))
  fit_secs <- fit$elapsed; fit_evals <- fit$evaluations; fit_pg <- fit$projected_gradient_inf
}
person_node_item <- sum(resp$M) * length(quad$weight)
row <- data.frame(task = task, D = g$D, nodes_per_dim = g$nodes,
                  nodes = length(quad$weight), N = g$N, J = spec$J, p = spec$p,
                  seconds_per_evaluation = t_eval, seconds_score_pass = t_score,
                  seconds_per_unit = t_eval / person_node_item,
                  full_fit_seconds = fit_secs, full_fit_evaluations = fit_evals,
                  full_fit_projected_gradient = fit_pg,
                  blas = paste(extSoftVersion()[["BLAS"]], collapse = ""),
                  host = Sys.info()[["nodename"]])
dir.create("output/timing_pilot", recursive = TRUE, showWarnings = FALSE)
write.csv(row, sprintf("output/timing_pilot/task_%02d.csv", task), row.names = FALSE)
print(row)

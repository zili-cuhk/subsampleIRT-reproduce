# Study B: two-stage precision rule and coverage of the population target.
#   Rscript studies/run_studyB.R reference <D>             (once per D)
#   Rscript studies/run_studyB.R run <cell 1..8> <rep_first> <rep_last>
# Cells: D in {1,2} x N in {1e5, 1e6} x epsilon_b in {0.04, 0.02}.
# The population penalized target tau_Q is approximated by one fit with
# N_ref = 5e6 (difficulty SE about sqrt(sigma^2 / 5e6), i.e. small relative to
# the tolerances studied).

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
pen <- study_penalty()
dir.create("output/studyB", recursive = TRUE, showWarnings = FALSE)

setup <- function(D) {
  items <- study_items(D)
  list(items = items, R = study_correlation(D),
       spec = mirt_spec(items$dim, items$free, D = D),
       quad = gh_normal_product(study_nodes(D), D))
}

if (mode == "reference") {
  D <- as.integer(args[2]); s <- setup(D)
  set.seed(study_seed("B", 90L + D, 1L, "data"))
  sim <- simulate_mirt(5e6, s$items, s$R, study_booklets(D))
  resp <- prepare_responses(sim$Y)
  rm(sim); gc()
  fit <- do.call(fit_mirt, c(list(resp, s$spec, s$quad, pen,
                                  start = true_eta(s$items, s$R, s$spec),
                                  chunk = 50000L), fit_controls))
  saveRDS(list(eta = fit$eta, converged = fit$converged,
               projected_gradient = fit$projected_gradient_inf,
               seconds = fit$elapsed, N_ref = 5e6),
          sprintf("output/studyB/reference_D%d.rds", D))
  quit(save = "no")
}

cell <- as.integer(args[2]); reps <- as.integer(args[3]):as.integer(args[4])
cells <- expand.grid(eps = c(0.04, 0.02), N = c(1e5, 1e6), D = 1:2)
D <- cells$D[cell]; N <- cells$N[cell]; eps_b <- cells$eps[cell]
eps_c <- 0.01; r0 <- 2000L; r1 <- 1000L
s <- setup(D)
ref <- readRDS(sprintf("output/studyB/reference_D%d.rds", D))
out_dir <- sprintf("output/studyB/cell_%d", cell)
dir.create(out_dir, showWarnings = FALSE)
rules <- list(difficulty = eps_b, guessing = eps_c)

for (rep in reps) {
  path <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(path)) next
  set.seed(study_seed("B", cell, rep, "data"))
  sim <- simulate_mirt(N, s$items, s$R, study_booklets(D))
  resp <- prepare_responses(sim$Y)
  w <- rep(1, N)
  set.seed(study_seed("B", cell, rep, "pilot"))
  idx0 <- sample.int(N, r0, replace = TRUE)
  sub0 <- subset_resp(resp, idx0)
  pilot <- do.call(fit_mirt_multistart, c(list(sub0, s$spec, s$quad, pen,
    starts = deterministic_starts(sub0, rep(1, r0), s$spec, pen)), fit_controls))
  des <- design_from_pilot(pilot$eta, resp, s$spec, s$quad, pen, w,
                           names(rules), strata = sim$form)
  rows <- list()
  for (tg in names(rules)) {
    for (m in c("stratified_uniform", "optimal")) {
      prob <- if (m == "optimal") des$designs[[tg]]$probability else des$stratified_uniform
      set.seed(study_seed("B", cell, rep, "final"))
      ts <- do.call(two_stage_fit, c(list(resp, prob, w, s$spec, s$quad, pen,
                                          target = tg, epsilon = rules[[tg]],
                                          r1 = r1, start = pilot$eta,
                                          r_max = 50L * N,
                                          final_bread = "recompute"), fit_controls))
      f <- ts$final
      est <- target_value(f$eta, s$spec, tg)
      tau_Q <- target_value(ref$eta, s$spec, tg)
      V_s <- target_covariance(f, ts$sandwich, s$spec, tg)          # final-draw
      G <- target_jacobian(f$eta, s$spec, tg)
      Ainv <- solve(ts$sandwich$bread)
      V_0 <- G %*% Ainv %*% des$S0 %*% t(Ainv) %*% t(G) / N          # original sample
      se_s <- sqrt(pmax(diag(V_s), 0)); se_tot <- sqrt(pmax(diag(V_s + V_0), 0))
      z <- qnorm(0.975)
      rows[[length(rows) + 1L]] <- data.frame(
        rep = rep, target = tg, method = m, item = seq_along(est),
        epsilon = rules[[tg]], r_hat = ts$r_hat, r1 = r1,
        error_pop = est - tau_Q, se_sub = se_s, se_total = se_tot,
        within_tolerance = abs(est - tau_Q) <= z * rules[[tg]],
        covered_total = abs(est - tau_Q) <= z * se_tot,
        nu2_stage1 = ts$nu2_stage1,
        planning_nu2 = if (m == "optimal") des$designs[[tg]]$planning_nu2 else
          des$designs[[tg]]$planning_nu2_stratified_uniform,
        contacts = f$boundary_contacts, converged = f$converged)
    }
  }
  saveRDS(list(cell = cells[cell, ], rep = rep, rows = do.call(rbind, rows),
               pilot_converged = pilot$converged,
               score_seconds = des$score_seconds), path)
  cat(sprintf("cell %d rep %d done\n", cell, rep))
}

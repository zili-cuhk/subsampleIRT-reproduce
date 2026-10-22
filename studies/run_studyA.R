# Study A: accuracy and conditional inference for target-specific designs in
# penalized mixed 2PL/3PL models with D = 1, 2, 3 latent dimensions.
#   Rscript studies/run_studyA.R <cell 1..6> <rep_first> <rep_last>
# Cells: (D, design) = (1,complete) (1,booklet) (2,complete) (2,booklet)
#                      (3,complete) (3,booklet). N = 50,000, r0 = 2,000,
# r in {5,000, 10,000}; one RDS file per replicate.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; reps <- args[2]:args[3]
cells <- data.frame(D = rep(1:3, each = 2), design = rep(c("complete", "booklet"), 3))
D <- cells$D[cell]; booklet <- cells$design[cell] == "booklet"
N <- 50000L; r0 <- 2000L; r_grid <- c(5000L, 10000L)
out_dir <- sprintf("output/studyA/cell_%d", cell)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

items <- study_items(D)
R <- study_correlation(D)
spec <- mirt_spec(items$dim, items$free, D = D)
quad <- gh_normal_product(study_nodes(D), D)
pen <- study_penalty()
targets <- c("difficulty", "guessing", if (D > 1L) "correlation", "joint")
families <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation")
inference_methods <- c("uniform", if (booklet) "stratified_uniform", "joint")

for (rep in reps) {
  path <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(path)) next
  set.seed(study_seed("A", cell, rep, "data"))
  sim <- simulate_mirt(N, items, R, if (booklet) study_booklets(D) else NULL)
  resp <- prepare_responses(sim$Y)
  w <- rep(1, N)

  full <- do.call(fit_mirt_multistart, c(list(resp, spec, quad, pen,
    starts = deterministic_starts(resp, w, spec, pen)), fit_controls))

  set.seed(study_seed("A", cell, rep, "pilot"))
  idx0 <- sample.int(N, r0, replace = TRUE)
  sub0 <- subset_resp(resp, idx0)
  pilot <- do.call(fit_mirt_multistart, c(list(sub0, spec, quad, pen,
    starts = deterministic_starts(sub0, rep(1, r0), spec, pen)), fit_controls))

  des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, targets,
                           strata = if (booklet) sim$form else NULL)
  probs <- c(list(uniform = des$uniform),
             if (booklet) list(stratified_uniform = des$stratified_uniform),
             lapply(des$designs, `[[`, "probability"))

  rows <- list(); infer <- list()
  for (ri in seq_along(r_grid)) {
    r <- r_grid[ri]
    for (m in names(probs)) {
      set.seed(study_seed("A", cell, rep, "final") + ri)   # common final stream
      idx <- draw_indices(r, probs[[m]])
      f <- do.call(fit_ipw, c(list(resp, idx, probs[[m]], w, spec, quad, pen,
                                   pilot$eta), fit_controls))
      for (fam in families) {
        err <- target_value(f$eta, spec, fam) - target_value(full$eta, spec, fam)
        rows[[length(rows) + 1L]] <- data.frame(
          rep = rep, r = r, method = m, family = fam, mse = mean(err^2),
          converged = f$converged, contacts = f$boundary_contacts,
          projected_gradient = f$projected_gradient_inf, seconds = f$elapsed,
          evaluations = f$evaluations, ht_ratio = f$ht_ratio)
      }
      jt <- sum((target_value(f$eta, spec, "joint") -
                   target_value(full$eta, spec, "joint"))^2) /
        length(target_value(full$eta, spec, "joint"))
      rows[[length(rows) + 1L]] <- data.frame(
        rep = rep, r = r, method = m, family = "joint", mse = jt,
        converged = f$converged, contacts = f$boundary_contacts,
        projected_gradient = f$projected_gradient_inf, seconds = f$elapsed,
        evaluations = f$evaluations, ht_ratio = f$ht_ratio)
      if (m %in% inference_methods) {
        sw <- sandwich_ipw(f, resp, spec, quad, pen)
        for (fam in families) {
          V <- target_covariance(f, sw, spec, fam)
          est <- target_value(f$eta, spec, fam)
          ref <- target_value(full$eta, spec, fam)
          se <- sqrt(pmax(diag(V), 0))
          infer[[length(infer) + 1L]] <- data.frame(
            rep = rep, r = r, method = m, family = fam, item = seq_along(est),
            error = est - ref, se = se, covered = abs(est - ref) <= qnorm(0.975) * se)
        }
      }
    }
  }
  planning <- do.call(rbind, lapply(names(des$designs), function(tg) data.frame(
    rep = rep, target = tg,
    trace_optimal = sum(des$designs[[tg]]$planning_nu2),
    trace_uniform = sum(des$designs[[tg]]$planning_nu2_uniform),
    trace_stratified_uniform = sum(des$designs[[tg]]$planning_nu2_stratified_uniform))))
  saveRDS(list(
    cell = cells[cell, ], rep = rep, loss = do.call(rbind, rows),
    inference = do.call(rbind, infer), planning = planning,
    full = list(eta = full$eta, converged = full$converged,
                contacts = full$boundary_contacts,
                projected_gradient = full$projected_gradient_inf,
                seconds = full$elapsed_total, start_objectives = full$start_objectives),
    pilot = list(eta = pilot$eta, converged = pilot$converged,
                 contacts = pilot$boundary_contacts, seconds = pilot$elapsed_total),
    design_seconds = c(score = des$score_seconds, probability = des$probability_seconds),
    truth = true_eta(items, R, spec), session = sessionInfo()$R.version$version.string
  ), path)
  cat(sprintf("cell %d rep %d done\n", cell, rep))
}

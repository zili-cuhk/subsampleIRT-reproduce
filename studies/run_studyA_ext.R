# Study A extension: (i) target-agnostic optimal designs as comparators and
# (ii) conditional coverage and weight diagnostics for every design.
#   Rscript studies/run_studyA_ext.R <cell 1..6> <rep_first> <rep_last>
# Cells, data, preliminary subsample and final random-number streams are those
# of Study A, so the uniform and target-specific fits reproduce Study A exactly.
# Added designs, built from the same preliminary estimate and score pass:
#   aopt  A-optimal for the native parameter eta: h_i = w_i ||A0^{-1} u_i||
#   lopt  L-optimal (score-norm, "mVc" type):     h_i = w_i ||u_i||
# Both use the same stratum masses and lower bound 0.10/N as the other designs.
# For every design and r, sandwich intervals are computed for every family.
# Full-data and preliminary estimates are read from the Study A output when
# present (output/studyA/cell_<k>/rep_<rep>.rds) and refitted otherwise.
# Set TEST=1 for a small smoke test (N = 5,000) written to output_test/.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; reps <- args[2]:args[3]
test <- identical(Sys.getenv("TEST"), "1")
cells <- data.frame(D = rep(1:3, each = 2), design = rep(c("complete", "booklet"), 3))
D <- cells$D[cell]; booklet <- cells$design[cell] == "booklet"
N <- if (test) 5000L else 50000L
r0 <- if (test) 500L else 2000L
r_grid <- if (test) c(1000L, 2000L) else c(5000L, 10000L)
root <- if (test) "output_test" else "output"
out_dir <- sprintf("%s/studyA_ext/cell_%d", root, cell)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

items <- study_items(D)
R <- study_correlation(D)
spec <- mirt_spec(items$dim, items$free, D = D)
quad <- gh_normal_product(study_nodes(D), D)
pen <- study_penalty()
targets <- c("difficulty", "guessing", if (D > 1L) "correlation", "joint")
families <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation")
z <- qnorm(0.975)

for (rep in reps) {
  path <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(path)) next
  set.seed(study_seed("A", cell, rep, "data"))
  sim <- simulate_mirt(N, items, R, if (booklet) study_booklets(D) else NULL)
  resp <- prepare_responses(sim$Y)
  w <- rep(1, N)
  strata <- if (booklet) sim$form else NULL

  saved_file <- sprintf("output/studyA/cell_%d/rep_%03d.rds", cell, rep)
  saved <- if (!test && file.exists(saved_file)) readRDS(saved_file) else NULL
  if (!is.null(saved)) {
    full_eta <- saved$full$eta
    pilot_eta <- saved$pilot$eta
    reused <- TRUE
  } else {
    full <- do.call(fit_mirt_multistart, c(list(resp, spec, quad, pen,
      starts = deterministic_starts(resp, w, spec, pen)), fit_controls))
    set.seed(study_seed("A", cell, rep, "pilot"))
    idx0 <- sample.int(N, r0, replace = TRUE)
    sub0 <- subset_resp(resp, idx0)
    pilot <- do.call(fit_mirt_multistart, c(list(sub0, spec, quad, pen,
      starts = deterministic_starts(sub0, rep(1, r0), spec, pen)), fit_controls))
    full_eta <- full$eta; pilot_eta <- pilot$eta
    reused <- FALSE
  }

  # One score pass at the preliminary estimate gives every design.
  t0 <- proc.time()[["elapsed"]]
  des <- design_from_pilot(pilot_eta, resp, spec, quad, pen, w,
                           c(targets, "native"), strata = strata)
  U0 <- person_scores(pilot_eta, resp, spec, quad)
  lb <- 0.10 / N
  p_lopt <- stratified_probabilities(w * sqrt(rowSums(U0^2)), strata, w, lb)
  design_seconds <- proc.time()[["elapsed"]] - t0
  probs <- c(list(uniform = des$uniform),
             if (booklet) list(stratified_uniform = des$stratified_uniform),
             lapply(des$designs[targets], `[[`, "probability"),
             list(aopt = des$designs$native$probability, lopt = p_lopt))

  # Design-level weight diagnostics (base weights equal):
  # design effect for a mean, sum_i 1/(N^2 pi_i), and the largest weight
  # relative to uniform, 1/(N min pi).
  wdiag <- do.call(rbind, lapply(names(probs), function(m) data.frame(
    rep = rep, method = m, deff = sum(1 / (N^2 * probs[[m]])),
    max_rel_weight = 1 / (N * min(probs[[m]])))))

  rows <- list(); infer <- list(); sdiag <- list()
  for (ri in seq_along(r_grid)) {
    r <- r_grid[ri]
    for (m in names(probs)) {
      set.seed(study_seed("A", cell, rep, "final") + ri)   # common stream, as in Study A
      idx <- draw_indices(r, probs[[m]])
      f <- do.call(fit_ipw, c(list(resp, idx, probs[[m]], w, spec, quad, pen,
                                   pilot_eta), fit_controls))
      for (fam in c(families, "joint")) {
        err <- target_value(f$eta, spec, fam) - target_value(full_eta, spec, fam)
        rows[[length(rows) + 1L]] <- data.frame(
          rep = rep, r = r, method = m, family = fam, mse = mean(err^2),
          converged = f$converged, contacts = f$boundary_contacts,
          projected_gradient = f$projected_gradient_inf)
      }
      om <- f$omega
      sdiag[[length(sdiag) + 1L]] <- data.frame(
        rep = rep, r = r, method = m,
        kish_fraction = sum(om)^2 / (length(om) * sum(om^2)),
        max_weight_share = max(om) / sum(om))
      sw <- tryCatch(sandwich_ipw(f, resp, spec, quad, pen), error = function(e) e)
      if (inherits(sw, "error")) {
        infer[[length(infer) + 1L]] <- data.frame(
          rep = rep, r = r, method = m, family = NA, item = NA, error = NA,
          se = NA, covered = NA, min_eig_bread = NA, failed = TRUE)
        next
      }
      for (fam in families) {
        V <- target_covariance(f, sw, spec, fam)
        err <- target_value(f$eta, spec, fam) - target_value(full_eta, spec, fam)
        se <- sqrt(pmax(diag(V), 0))
        infer[[length(infer) + 1L]] <- data.frame(
          rep = rep, r = r, method = m, family = fam, item = seq_along(err),
          error = err, se = se, covered = abs(err) <= z * se,
          min_eig_bread = sw$min_eig_bread, failed = FALSE)
      }
    }
  }
  loss <- do.call(rbind, rows)
  check <- NULL
  if (!is.null(saved)) {             # the reproduced fits must match Study A
    a <- merge(loss, saved$loss[, c("r", "method", "family", "mse")],
               by = c("r", "method", "family"), suffixes = c("", "_studyA"))
    check <- data.frame(rep = rep, compared = nrow(a),
                        max_rel_diff = max(abs(a$mse - a$mse_studyA) / pmax(a$mse_studyA, 1e-300)))
  }
  planning <- do.call(rbind, lapply(names(des$designs), function(tg) data.frame(
    rep = rep, target = tg,
    trace_optimal = sum(des$designs[[tg]]$planning_nu2),
    trace_uniform = sum(des$designs[[tg]]$planning_nu2_uniform))))
  saveRDS(list(cell = cells[cell, ], rep = rep, N = N, r_grid = r_grid,
               reused_full_and_pilot = reused, reproduction_check = check,
               loss = loss, inference = do.call(rbind, infer),
               sample_weights = do.call(rbind, sdiag), design_weights = wdiag,
               planning = planning, design_seconds = design_seconds), path)
  cat(sprintf("cell %d rep %d done\n", cell, rep))
}

# Accuracy of design reuse along the Study C specification path.
#   Rscript studies/run_path_reuse.R <cell 1|4|7> <rep>
# Cells as in Study C (cell 1: D = 1, cell 4: D = 2, cell 7: D = 3; all
# N = 10^5, booklet design); data, hold-out split and preliminary subsample
# are those of Study C. For every specification l of the six-fit path:
#   full      full-data fit at l (warm-started along the path, as in Study C)
#   reuse     IPW fit at l on a draw from the reference design pi_0
#             (difficulty-optimal at the mixed model, lambda_c = 0.005);
#             the same draw serves all six specifications
#   redesign  IPW fit at l on a draw from a design built at l: preliminary fit
#             at l on the same preliminary subsample, score pass, difficulty-
#             optimal probabilities
#   uniform   IPW fit at l on a draw from booklet-stratified uniform sampling
# All draws have r = 10,000 and share the random-number stream within a
# draw index; V_DRAWS (default 10) independent draws per dataset. Errors are
# measured against the full-data fit at the same specification. Exact
# efficiency ratios Phi(pi; h_l)/Phi(pi_l^*; h_l) use full-data scores at the
# full-data estimate of specification l.
# Set TEST=1 for a small smoke test (N = 10,000, 2 draws) in output_test/.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; rep <- args[2]
test <- identical(Sys.getenv("TEST"), "1")
cells <- expand.grid(N = c(1e5, 5e5, 1e6), D = 1:3)
D <- cells$D[cell]; N <- if (test) 10000L else as.integer(cells$N[cell])
stopifnot(test || N == 1e5)
r0 <- 2000L; r <- if (test) 2000L else 10000L
n_draws <- if (test) 2L else as.integer(Sys.getenv("V_DRAWS", "10"))
root <- if (test) "output_test" else "output"
out_dir <- sprintf("%s/path_reuse", root)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file <- file.path(out_dir, sprintf("cell_%d_rep_%03d.rds", cell, rep))
if (file.exists(file)) quit(save = "no")

items <- study_items(D)
R <- study_correlation(D)
quad <- gh_normal_product(study_nodes(D), D)
spec_mixed <- mirt_spec(items$dim, items$free, D = D)
spec_2pl <- mirt_spec(items$dim, rep(FALSE, nrow(items)), D = D)
spec_3pl <- mirt_spec(items$dim, rep(TRUE, nrow(items)), D = D)
path <- list(
  list(label = "mixed_0.005", spec = spec_mixed, penalty = study_penalty(0.005)),
  list(label = "mixed_0.002", spec = spec_mixed, penalty = study_penalty(0.002)),
  list(label = "mixed_0.010", spec = spec_mixed, penalty = study_penalty(0.010)),
  list(label = "mixed_0.020", spec = spec_mixed, penalty = study_penalty(0.020)),
  list(label = "2pl", spec = spec_2pl, penalty = study_penalty(0.005)),
  list(label = "3pl_all", spec = spec_3pl, penalty = study_penalty(0.005)))
pen0 <- path[[1]]$penalty
fams <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation")
same_dim <- function(a, b) identical(a$p, b$p) && identical(a$free_index, b$free_index)

set.seed(study_seed("C", cell, rep, "data"))
sim <- simulate_mirt(N, items, R, study_booklets(D))
hold <- sample.int(N, round(0.05 * N))
resp_all <- prepare_responses(sim$Y)
resp <- subset_resp(resp_all, setdiff(seq_len(N), hold))
form <- sim$form[-hold]
rm(sim, resp_all); gc()
n <- resp$n; w <- rep(1, n)

set.seed(study_seed("C", cell, rep, "pilot"))
idx0 <- sample.int(n, r0, replace = TRUE)
sub0 <- subset_resp(resp, idx0)
pilot0 <- do.call(fit_mirt, c(list(sub0, spec_mixed, quad, pen0), fit_controls))
full0 <- do.call(fit_mirt, c(list(resp, spec_mixed, quad, pen0, start = pilot0$eta),
                             fit_controls))
des0 <- design_from_pilot(pilot0$eta, resp, spec_mixed, quad, pen0, w, "difficulty",
                          strata = form)
pi0 <- des0$designs$difficulty$probability
pi_su <- des0$stratified_uniform

# Full-data path, warm-started in sequence as in Study C.
full_path <- fit_path(resp, NULL, NULL, w, quad, path, full0$eta, spec_mixed,
                      factr = fit_controls$factr, pgtol = fit_controls$pgtol,
                      maxit = fit_controls$maxit)

# Preliminary fits and designs at every specification (same preliminary subsample).
pilots <- list(); pis <- list(); eff <- list()
prev <- pilot0
for (l in seq_along(path)) {
  sp <- path[[l]]$spec; pl <- path[[l]]$penalty
  st <- if (same_dim(sp, spec_mixed)) prev$eta else NULL
  pilots[[l]] <- if (l == 1L) pilot0 else
    do.call(fit_mirt, c(list(sub0, sp, quad, pl, start = st), fit_controls))
  if (same_dim(sp, spec_mixed)) prev <- pilots[[l]]
  dl <- if (l == 1L) des0 else
    design_from_pilot(pilots[[l]]$eta, resp, sp, quad, pl, w, "difficulty", strata = form)
  pis[[l]] <- dl$designs$difficulty$probability
  # oracle influence norms at the full-data estimate of specification l
  do <- design_from_pilot(full_path[[l]]$eta, resp, sp, quad, pl, w, "difficulty",
                          strata = form)
  h <- do$designs$difficulty$h; p_star <- do$designs$difficulty$probability
  phi <- function(p) sum(h^2 / p)
  eff[[l]] <- data.frame(rep = rep, label = path[[l]]$label,
                         eff_reuse = phi(pi0) / phi(p_star),
                         eff_redesign = phi(pis[[l]]) / phi(p_star),
                         eff_uniform = phi(pi_su) / phi(p_star))
}

rows <- list()
for (d in seq_len(n_draws)) {
  seed <- study_seed("C", cell, rep, "final") + 1000L * d
  set.seed(seed); idx_reuse <- draw_indices(r, pi0)
  set.seed(seed); idx_unif <- draw_indices(r, pi_su)
  for (l in seq_along(path)) {
    sp <- path[[l]]$spec; pl <- path[[l]]$penalty
    set.seed(seed); idx_red <- draw_indices(r, pis[[l]])
    draws <- list(reuse = list(idx = idx_reuse, p = pi0),
                  redesign = list(idx = idx_red, p = pis[[l]]),
                  uniform = list(idx = idx_unif, p = pi_su))
    for (m in names(draws)) {
      f <- do.call(fit_ipw, c(list(resp, draws[[m]]$idx, draws[[m]]$p, w, sp, quad, pl,
                                   pilots[[l]]$eta), fit_controls))
      for (fam in fams) {
        err <- target_value(f$eta, sp, fam) - target_value(full_path[[l]]$eta, sp, fam)
        if (!length(err)) next
        rows[[length(rows) + 1L]] <- data.frame(
          rep = rep, draw = d, label = path[[l]]$label, method = m, family = fam,
          mse = mean(err^2), converged = f$converged, contacts = f$boundary_contacts,
          projected_gradient = f$projected_gradient_inf)
      }
    }
  }
}
saveRDS(list(cell = cells[cell, ], rep = rep, N = N, r = r, n_draws = n_draws,
             loss = do.call(rbind, rows), efficiency = do.call(rbind, eff),
             full = lapply(full_path, function(f) list(converged = f$converged,
                                                       contacts = f$boundary_contacts,
                                                       pg = f$projected_gradient_inf))),
        file)
cat(sprintf("path reuse cell %d rep %d done\n", cell, rep))

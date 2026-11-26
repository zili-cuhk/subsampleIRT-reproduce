# Quadrature refinement at fixed optimizer settings.
#   Rscript validation/run_quadrature.R sim <D> <dataset>
#     Study A booklet data (N = 50,000; same seeds as Study A cell 2D);
#     full-data fits with 11 nodes per dimension and with a finer rule
#     (41 nodes for D = 1, 21 for D = 2, 15 for D = 3), started at the
#     11-node fit.
#   Rscript validation/run_quadrature.R timss <grade>
#     The five smallest TIMSS countries (sum-to-zero means), 11 and 21 nodes.
# Reports the differences on the target scale (difficulty, discrimination,
# guessing, correlation, country means) between the two rules.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
out_dir <- "output/validation/quadrature"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pen <- study_penalty(0.005)

compare <- function(e1, e2, spec, fams) {
  do.call(rbind, lapply(fams, function(f) {
    d <- target_value(e2, spec, f) - target_value(e1, spec, f)
    if (!length(d)) return(NULL)
    data.frame(family = f, max_abs = max(abs(d)), rms = sqrt(mean(d^2)))
  }))
}

if (mode == "sim") {
  D <- as.integer(args[2]); ds <- as.integer(args[3])
  file <- file.path(out_dir, sprintf("sim_D%d_ds_%03d.rds", D, ds))
  if (file.exists(file)) quit(save = "no")
  cell <- 2L * D                                   # booklet cell of Study A
  items <- study_items(D); R <- study_correlation(D)
  spec <- mirt_spec(items$dim, items$free, D = D)
  set.seed(study_seed("A", cell, ds, "data"))
  sim <- simulate_mirt(50000L, items, R, study_booklets(D))
  resp <- prepare_responses(sim$Y); w <- rep(1, resp$n)
  fine <- c(41L, 21L, 15L)[D]
  q11 <- gh_normal_product(11L, D); qf <- gh_normal_product(fine, D)
  f11 <- do.call(fit_mirt_multistart, c(list(resp, spec, q11, pen,
                 starts = deterministic_starts(resp, w, spec, pen)), fit_controls))
  ff <- do.call(fit_mirt, c(list(resp, spec, qf, pen, start = f11$eta), fit_controls))
  fams <- c("difficulty", "discrimination", "guessing", "correlation")
  saveRDS(list(D = D, dataset = ds, nodes = c(11L, fine),
               diff = compare(f11$eta, ff$eta, spec, fams),
               objective = c(f11$objective, ff$objective),
               converged = c(f11$converged, ff$converged),
               contacts = c(f11$boundary_contacts, ff$boundary_contacts),
               seconds = c(f11$elapsed_total, ff$elapsed)), file)
}

if (mode == "timss") {
  grade <- as.integer(args[2]); gtag <- paste0("G", grade)
  file <- file.path(out_dir, sprintf("timss_%s.rds", gtag))
  if (file.exists(file)) quit(save = "no")
  dat <- readRDS(sprintf("output/timss/timss2023_%s_2domain.rds", gtag))
  pick <- order(tabulate(dat$group))[1:5]
  rows <- which(dat$group %in% pick)
  grp <- match(dat$group[rows], sort(pick)); G <- 5L
  Y <- dat$Y[rows, , drop = FALSE]
  keep <- colSums(!is.na(Y)) > 0                  # items administered in these countries
  Y <- Y[, keep, drop = FALSE]
  w <- dat$weight[rows]
  resp <- prepare_responses(Y, group = grp, block = dat$block[rows])
  spec <- mirt_spec(dat$dimension[keep], dat$free_guessing[keep], D = 2L, G = G,
                    mean_constraint = "sum_zero", group_mass = tapply(w, grp, sum))
  q11 <- gh_normal_product(11L, 2L); q21 <- gh_normal_product(21L, 2L)
  f11 <- do.call(fit_mirt, c(list(resp, spec, q11, pen, omega = w), fit_controls))
  f21 <- do.call(fit_mirt, c(list(resp, spec, q21, pen, omega = w, start = f11$eta), fit_controls))
  fams <- c("difficulty", "discrimination", "guessing", "correlation", "mean")
  saveRDS(list(grade = grade, N = resp$n, J = sum(keep), G = G, nodes = c(11L, 21L),
               diff = compare(f11$eta, f21$eta, spec, fams),
               objective = c(f11$objective, f21$objective),
               converged = c(f11$converged, f21$converged),
               contacts = c(f11$boundary_contacts, f21$boundary_contacts),
               seconds = c(f11$elapsed, f21$elapsed)), file)
}

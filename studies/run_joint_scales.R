# Sensitivity of the joint-target design to its prespecified scales.
#   Rscript studies/run_joint_scales.R <cell 1..6> <rep_first> <rep_last>
# For Study A datasets (same data seeds and saved preliminary estimates), one
# score pass at the preliminary estimate gives, for every parameter family,
# the plug-in trace reduction relative to uniform sampling,
#   1 - sum_k nu_k^2(pi) / sum_k nu_k^2(pi_U),
# the quantity plotted in Figure 1 of the article, under
#   - the joint-target design built with each scale vector in `variants`, and
#   - each family's own target-specific design.
# No subsample fits are run. Families: difficulty, discrimination, guessing,
# correlation (D > 1) and the joint loss with the default scales.
# Set TEST=1 for a smoke test (N = 5,000, preliminary fit refitted) in output_test/.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; reps <- args[2]:args[3]
test <- identical(Sys.getenv("TEST"), "1")
cells <- data.frame(D = rep(1:3, each = 2), design = rep(c("complete", "booklet"), 3))
D <- cells$D[cell]; booklet <- cells$design[cell] == "booklet"
N <- if (test) 5000L else 50000L
r0 <- if (test) 500L else 2000L
root <- if (test) "output_test" else "output"
out_dir <- sprintf("%s/joint_scales/cell_%d", root, cell)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

items <- study_items(D)
R <- study_correlation(D)
spec <- mirt_spec(items$dim, items$free, D = D)
quad <- gh_normal_product(study_nodes(D), D)
pen <- study_penalty()
default_scales <- c(difficulty = 1, discrimination = 0.5, guessing = 0.1, correlation = 0.1)
variants <- list(
  default = default_scales,
  discrimination_half = replace(default_scales, "discrimination", 0.25),
  discrimination_double = replace(default_scales, "discrimination", 1.0),
  guessing_half = replace(default_scales, "guessing", 0.05),
  guessing_double = replace(default_scales, "guessing", 0.2),
  correlation_half = replace(default_scales, "correlation", 0.05),
  correlation_double = replace(default_scales, "correlation", 0.2),
  unit = c(difficulty = 1, discrimination = 1, guessing = 1, correlation = 1))
families <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation")

for (rep in reps) {
  path <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(path)) next
  set.seed(study_seed("A", cell, rep, "data"))
  sim <- simulate_mirt(N, items, R, if (booklet) study_booklets(D) else NULL)
  resp <- prepare_responses(sim$Y)
  w <- rep(1, N)
  strata <- if (booklet) sim$form else NULL
  saved_file <- sprintf("output/studyA/cell_%d/rep_%03d.rds", cell, rep)
  if (!test && file.exists(saved_file)) {
    pilot_eta <- readRDS(saved_file)$pilot$eta
  } else {
    set.seed(study_seed("A", cell, rep, "pilot"))
    idx0 <- sample.int(N, r0, replace = TRUE)
    sub0 <- subset_resp(resp, idx0)
    pilot_eta <- do.call(fit_mirt_multistart, c(list(sub0, spec, quad, pen,
      starts = deterministic_starts(sub0, rep(1, r0), spec, pen)), fit_controls))$eta
  }

  # One score pass; curvature and influence vectors as in design_from_pilot()
  U <- person_scores(pilot_eta, resp, spec, quad)
  pv <- penalty_value(pilot_eta, spec, pen)
  Ainv <- solve(crossprod(U) / N + diag(pv$hessian_diag))
  lb <- 0.10 / N
  pi_U <- rep(1 / N, N)
  trace_nu2 <- function(V, prob) sum((colSums(V^2 / prob) - colSums(V)^2) / N^2)
  infl <- function(G) U %*% t(G %*% Ainv)
  Vfam <- lapply(families, function(f) infl(target_jacobian(pilot_eta, spec, f)))
  names(Vfam) <- families
  Vfam$joint <- infl(target_jacobian(pilot_eta, spec, "joint", scales = default_scales))
  base <- vapply(Vfam, trace_nu2, numeric(1), prob = pi_U)
  pred <- function(prob) 1 - vapply(Vfam, trace_nu2, numeric(1), prob = prob) / base
  design_of <- function(V) stratified_probabilities(sqrt(rowSums(V^2)), strata, w, lb)

  rows <- list()
  for (v in names(variants)) {
    Vj <- infl(target_jacobian(pilot_eta, spec, "joint", scales = variants[[v]]))
    pr <- pred(design_of(Vj))
    rows[[v]] <- data.frame(rep = rep, design = paste0("joint_", v), family = names(pr),
                            predicted_reduction = unname(pr))
  }
  for (f in families) {
    pr <- pred(design_of(Vfam[[f]]))
    rows[[f]] <- data.frame(rep = rep, design = paste0("own_", f), family = names(pr),
                            predicted_reduction = unname(pr))
  }
  saveRDS(list(cell = cells[cell, ], rep = rep, rows = do.call(rbind, rows)), path)
  cat(sprintf("joint scales cell %d rep %d done\n", cell, rep))
}

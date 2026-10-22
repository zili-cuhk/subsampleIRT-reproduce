# Study C addendum: timing of the two-stage precision rule with the cheap final
# variance (stage-one bread) and two size criteria. Regenerates exactly the
# data, hold-out split, pilot and design of run_studyC.R (same seeds and RNG
# order), so timings are directly comparable with the recorded full fits.
#   Rscript studies/run_studyC_twostage.R <cell 1..9> <rep_first> <rep_last>
source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; reps <- args[2]:args[3]
cells <- expand.grid(N = c(1e5, 5e5, 1e6), D = 1:3)
D <- cells$D[cell]; N <- as.integer(cells$N[cell])
r0 <- 2000L; r1 <- 1000L
items <- study_items(D); R <- study_correlation(D)
quad <- gh_normal_product(study_nodes(D), D)
spec <- mirt_spec(items$dim, items$free, D = D)
pen <- study_penalty(0.005)
out_dir <- sprintf("output/studyC_twostage/cell_%d", cell)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
variants <- expand.grid(eps = c(0.04, 0.02), criterion = c("mean", "max"),
                        stringsAsFactors = FALSE)
for (rep in reps) {
  file <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(file)) next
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
  pilot <- do.call(fit_mirt, c(list(subset_resp(resp, idx0), spec, quad, pen), fit_controls))
  des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, "difficulty", strata = form)
  prob <- des$designs$difficulty$probability
  rows <- lapply(seq_len(nrow(variants)), function(v) {
    set.seed(study_seed("C", cell, rep, "stage2"))
    ts <- do.call(two_stage_fit, c(list(resp, prob, w, spec, quad, pen,
                                        target = "difficulty", epsilon = variants$eps[v],
                                        r1 = r1, start = pilot$eta,
                                        criterion = variants$criterion[v],
                                        final_bread = "stage1"), fit_controls))
    data.frame(rep = rep, D = D, N = N, eps = variants$eps[v],
               criterion = variants$criterion[v], r_hat = ts$r_hat,
               t(ts$seconds), pilot_seconds = pilot$elapsed,
               design_seconds = des$score_seconds + des$probability_seconds,
               converged = ts$final$converged)
  })
  saveRDS(do.call(rbind, rows), file)
  cat(sprintf("cell %d rep %d done\n", cell, rep))
}

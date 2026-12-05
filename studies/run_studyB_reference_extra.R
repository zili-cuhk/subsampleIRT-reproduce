# Additional independent reference fits for the Study B population target.
#   Rscript studies/run_studyB_reference_extra.R <D> <k>      (k = 2, 3, ...)
# Same model, sample size (N = 5e6), booklet design, start and settings as
# `run_studyB.R reference <D>` (which is reference k = 1), with an independent
# dataset for each k. studies/summarize_round3.R and analysis/studyB_reference.py
# average the reference fits and recompute attainment and total coverage from the
# saved Study B results, without refitting the Study B datasets.
# Set TEST=1 for a smoke test (N = 20,000) written to output_test/.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
D <- args[1]; k <- args[2]
stopifnot(k >= 2L)
test <- identical(Sys.getenv("TEST"), "1")
N_ref <- if (test) 20000L else 5e6
root <- if (test) "output_test" else "output"
dir.create(file.path(root, "studyB"), recursive = TRUE, showWarnings = FALSE)
file <- file.path(root, "studyB", sprintf("reference_D%d_k%d.rds", D, k))
if (file.exists(file)) quit(save = "no")

pen <- study_penalty()
items <- study_items(D)
R <- study_correlation(D)
spec <- mirt_spec(items$dim, items$free, D = D)
quad <- gh_normal_product(study_nodes(D), D)
set.seed(study_seed("B", 90L + D, k, "data"))
sim <- simulate_mirt(N_ref, items, R, study_booklets(D))
resp <- prepare_responses(sim$Y)
rm(sim); gc()
fit <- do.call(fit_mirt, c(list(resp, spec, quad, pen, start = true_eta(items, R, spec),
                                chunk = 50000L), fit_controls))
saveRDS(list(eta = fit$eta, converged = fit$converged,
             projected_gradient = fit$projected_gradient_inf,
             contacts = fit$boundary_contacts, seconds = fit$elapsed, N_ref = N_ref, k = k),
        file)
cat(sprintf("Study B reference D = %d, k = %d done (%.0f s)\n", D, k, fit$elapsed))

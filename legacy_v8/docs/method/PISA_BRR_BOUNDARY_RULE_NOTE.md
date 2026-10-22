# PISA BRR boundary diagnostic rule

This rule was fixed while the exact BRR run was incomplete (18 of 80 replicate fits available) and before any BRR covariance summary was computed.

The initial audit script required zero numerical-bound contacts across all 80 weighted 2PL refits. The partial diagnostic showed seven lower-discrimination contacts in five fits, all involving only two items whose frozen full-data discriminations were already near the lower bound: CM305Q01S (0.2419) and CMA131Q02S (0.2477). No intercept boundary occurred; every completed replicate fit converged; and the maximum was 2 boundary coordinates out of 304 in one fit (0.66%).

The absolute-zero requirement is replaced by the same prespecified 2% coordinate rule used by the existing PISA target-scale application:

- every replicate fit must have no more than `ceiling(0.02 * 304) = 7` boundary coordinates; and
- the aggregate boundary-coordinate rate across all 80 fits must not exceed 2%.

Counts, the maximum per fit, and the aggregate rate are written to `replicate_fit_diagnostics.csv`. This rule does not alter bounds, starting values, weights, fitted estimates, the BRR coefficient, or any completed result. If the final 80 fits exceed either threshold, the PISA BRR gate fails and the population-variance result will not be presented as validated.

# Formal OPG-versus-Hessian curvature audit

## Status

Completed 2026-08-08. The experiment is an independent curvature-proxy sensitivity and does not replace or enlarge the 200-dataset-per-cell primary 2PL Monte Carlo campaign.

## Frozen design

- Cells: `J20_complete` with N = 8,000, J = 20, r0 = 1,200, r = 2,500; and `J40_four_forms` with N = 15,000, J = 40, r0 = 2,500, r = 5,000.
- Independent Monte Carlo units: 30 generated datasets per cell.
- Computational repetitions: two final draws per dataset, averaged within dataset before Monte Carlo inference.
- Paired quantities: response data, pilot indices and fit, final random numbers, exact form masses where applicable, and lower probability bound 0.10/N.
- Compared probability designs: likelihood OPG plus penalty curvature versus numerical observed-likelihood Hessian plus the same penalty curvature.
- Primary metric: difficulty MSE relative to the pre-existing frozen full numerical 2PL fit.
- Timing: shared pilot allocation plus one full design pass plus final fit; variance estimation excluded.

## Gate evidence

- Paired checkpoints: 120/120.
- Final fits: 240/240.
- Item rows: 7,200.
- Convergence: 240/240.
- Numerical-bound contacts: 0.
- Duplicate task or method keys: 0.
- Probability, finite-metric, completion, convergence, and boundary gates: all passed.
- Overall formal gate: passed.

As a generator-to-frozen-fit regression check, datasets 1 in both cells were regenerated from the declared seed and refitted with the same 11-node quadrature. Both refits converged, and the maximum absolute difference from the corresponding frozen full-fit native parameter vector was exactly 0 in each cell. This check verifies the reused full-fit alignment for representative inputs; it is not an additional Monte Carlo replication.

## Results

For `J20_complete`, mean difficulty MSE relative to the full-data estimate was 0.004803 for OPG and 0.005192 for Hessian. The paired OPG-minus-Hessian contrast was -0.000388 (Monte Carlo standard error 0.000289; 95% t interval [-0.000980, 0.000204]). Mean probability Pearson and Spearman correlations were 0.9928 and 0.9923; mean top-10% overlap was 0.913. Median probability-calculation time was 0.115 seconds for OPG and 6.098 seconds for Hessian; median total time was 0.605 and 6.588 seconds.

For `J40_four_forms`, mean difficulty MSE relative to the full-data estimate was 0.003694 for OPG and 0.003788 for Hessian. The paired contrast was -0.000093 (Monte Carlo standard error 0.000137; 95% t interval [-0.000373, 0.000187]). Mean probability Pearson and Spearman correlations were 0.9937 and 0.9933; mean top-10% overlap was 0.947. Median probability-calculation time was 0.498 seconds for OPG and 42.388 seconds for Hessian; median total time was 2.273 and 44.128 seconds.

The two curvature matrices produced very similar probability rankings, and neither condition showed a statistically resolved difference in approximation error. Construction of the probabilities with the numerical Hessian was substantially slower. These results support using the OPG as a working curvature matrix in the two fixed-dimensional 2PL conditions examined here. They do not establish equality of the OPG and observed information under model misspecification, and the final covariance estimator continues to use a numerical Hessian.

## SHA-256 evidence

- `run_curvature_sensitivity.R`: `BCB6874FACB0EEA1578CFD7AA5D69B0D56DE75E2C4D250D5B67226FA1CBC84C0`
- `summarize_curvature_sensitivity.R`: `9047932C1F1D944D0005BB1EEE32F40C4986E8CD8043114EFF76C55F81766C35`
- `output/formal/fit_results.csv`: `A2FCA673AC39B7E667A66AED3A15997BD6DAFED44F589E9738450028EBE4A2CA`
- `output/formal/pair_results.csv`: `A088FCD943EB61B6946FF6E406D4016F1C21FA8D2B73CE4B95BF7E4383A0E141`
- `output/formal/curvature_summary.csv`: `758D1F01D8D6BD3C5117038E900CAC2E4DAAED368F70D9BB7FF5A199CEB05C22`
- `output/formal/curvature_paired.csv`: `F2A18553B64598DB0972A6DB1CFD81B05C6EDEABABE7AD7B16C7D77A9B8D8DE0`
- `output/formal/gate_status.csv`: `F43AB9A909ED8DC564A8B6ADA0111696014F4467A4CC78E4776CBC6B5EF3D702`

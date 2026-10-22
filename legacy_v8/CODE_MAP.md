# Code map and status

## Model implementations

| Path | Status | Role |
|---|---|---|
| `R/irt_2pl_mml_core.R` | Definitive | Weighted 2PL MML, fixed HT normalization, score pass, target-specific probabilities, constrained allocation, and centered conditional covariance |
| `R/irt_unified_penalized_mml_core.R` | Definitive | Penalized 2PL/3PL/hybrid MML with fixed HT normalization, fixed/free guessing coordinates, and centered covariance |
| `R/irt_2pl_em_baseline.R` | Supporting baseline | Full and partial EM comparison for 2PL |
| `R/irt_3pl_mml_core.R` | Negative feasibility evidence | Unpenalized 3PL implementation used only for the failed stability experiment |
| `R/rasch_cml_core.R` | Historical diagnostic | Rasch CML compression audit; not the revised manuscript estimator |

## Formal simulation workflows

Each formal workflow follows the order **run -> summarize -> audit**.

| Analysis | Run | Summarize | Audit | Definitive output |
|---|---|---|---|---|
| Repeated 2PL Monte Carlo | `validation/run_2pl_repeated_data_mc.R` | `validation/summarize_2pl_repeated_data_mc.R` | `validation/audit_2pl_repeated_data_mc.R` | `validation/output/2pl_repeated_data_mc/` |
| 2PL sensitivity | `validation/run_2pl_sensitivity_checkpoint.R` | `validation/summarize_2pl_sensitivity_checkpoint.R` | `validation/audit_2pl_sensitivity_checkpoint.R` | `validation/output/2pl_sensitivity/` |
| Joint-target inference | `validation/run_2pl_joint_inference_checkpoint.R` | `validation/summarize_2pl_joint_inference_checkpoint.R` | `validation/audit_2pl_joint_inference_checkpoint.R` | `validation/output/2pl_joint_inference/` |
| Unequal weights | `validation/run_2pl_unequal_weight_inference.R` | `validation/summarize_2pl_unequal_weight_inference.R` | `validation/audit_2pl_unequal_weight_inference.R` | `validation/output/2pl_unequal_weights/` |
| Target-scale comparison | `validation/run_2pl_target_scale_comparison.R` | `validation/summarize_2pl_target_scale_comparison.R` | `validation/audit_2pl_target_scale_comparison.R` | `validation/output/2pl_target_scale_comparison/` |
| Formal 2PL inference | `validation/run_2pl_inference_formal_200.R` | `validation/summarize_2pl_inference_formal_200.R` | `validation/audit_2pl_inference_formal_200.R` | `validation/output/2pl_inference_formal_200_v5_fixed_ht/` |
| Scaling recomputation | `validation/run_2pl_scaling_formal.R` | `validation/summarize_2pl_scaling_formal.R` | `validation/audit_2pl_scaling_formal.R` | `validation/output/2pl_scaling_formal_v5_fixed_ht/` |
| Packaged point-timing audit | -- | -- | `validation/audit_2pl_scaling_point_evidence_v5.R` | `validation/output/2pl_scaling_point_evidence_v5/` |
| Unpenalized 3PL feasibility | `validation/run_3pl_feasibility_200.R` | `validation/summarize_3pl_feasibility_200.R` | `validation/audit_3pl_feasibility_200.R` | `validation/output/3pl_feasibility_200/` (expected failure) |
| Penalized 3PL | `validation/run_penalized_3pl_formal_200.R` | `validation/summarize_penalized_3pl_formal_200.R` | `validation/audit_penalized_3pl_formal_200.R` | `validation/output/penalized_3pl_formal_200_v2/` |

## Additional formal checks

| Analysis | Code | Included evidence | Interpretation |
|---|---|---|---|
| Curvature-proxy sensitivity | `additional_checks/curvature_sensitivity/run_curvature_sensitivity.R`, `summarize_curvature_sensitivity.R` | `output/formal/` | Paired OPG versus numerical-Hessian design on 30 datasets in each of two cells; it is a sensitivity analysis, not a replacement for the 200-dataset primary experiment |
| Repeated modified-EM benchmark | `additional_checks/baseline_benchmark/export_repeated_inputs.R`, `run_feng_cai_repeated.py`, `summarize_repeated_benchmark.R` | synthetic `input/` and audited `output/` | Repeated official-implementation positioning check; raw times are compared only within implementation |

## PISA workflows

| Stage | Scripts | Output |
|---|---|---|
| Source and item audit | `audit_pisa_cognitive.R`, `prepare_pisa2022_aus_math.R` | `real_data_audit/output/` |
| 30-repetition application | `run_pisa2022_application_checkpoint.R`, `summarize_pisa2022_application.R`, `audit_pisa2022_application.R` | `real_data_audit/output/application_all_items/` |
| Target-scale comparison | `run_pisa2022_target_scale_30.R`, `summarize_pisa2022_target_scale_30.R`, `audit_pisa2022_target_scale_30.R` | `real_data_audit/output/application_target_scale_30/` |
| Path-stratified uniform comparison | `run_pisa2022_path_matched_uniform_30.R`, `summarize_pisa2022_path_matched_uniform_30.R`, `audit_pisa2022_path_matched_uniform_30.R` | `real_data_audit/output/application_path_matched_uniform_30/` |
| BRR--Fay variance | `prepare_pisa2022_aus_replicate_weights.R`, `run_pisa2022_brr_80.R`, `summarize_pisa2022_brr_80.R`, `audit_pisa2022_brr_80.R` | `real_data_audit/output/pisa_brr_80/` |
| Exact-design conditional variance | `run_pisa2022_exact_conditional_variance_v5.R` | `real_data_audit/output/pisa_exact_conditional_variance_v5/` |
| Hybrid 3PL sensitivity | `run_pisa2022_hybrid_3pl_full.R`, `audit_pisa2022_hybrid_3pl_full.R` | `real_data_audit/output/pisa_hybrid_3pl/` |

## Files not to use as final evidence

- Any directory named `penalized_3pl_formal_200` without the `_v2` suffix.
- `validation/output/reference_v4_2pl_inference_formal_200/` for final standard
  errors; it is retained only for the paired v4/v5 point-estimate comparison
  and predates fixed 2PL HT normalization and centered `r(r-1)` covariance.
- The `variance_seconds` field under
  `validation/output/reference_v4_2pl_scaling_formal/`; the directory is
  retained only as the frozen source for the separately audited point-timing
  components, and its covariance timing predates the v5 implementation.
- The conditional covariance in `real_data_audit/output/pisa_brr_80/`; the v5
  manuscript uses the exact-design replacement in
  `real_data_audit/output/pisa_exact_conditional_variance_v5/`.
- Reduced smoke-test outputs.
- Partial worker directories before combination and audit.
- The unpenalized 3PL feasibility results as evidence of a stable 3PL method.
- Public modified-EM standard errors; the public score and E-step missing-code
  rules are not aligned.

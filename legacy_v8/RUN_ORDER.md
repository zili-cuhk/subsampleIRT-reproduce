# Reproduction order

Run commands from this folder (`legacy_v8/`). Formal drivers are checkpointed;
start each experiment's output directory from empty and, after a run starts,
do not delete its completed tasks or combine partial workers by hand.

## B. Validate the numerical core

```powershell
Rscript validation/validate_2pl_fixed_ht_covariance.R
Rscript validation/validate_unified_penalized_core.R
```

Expected terminal markers: `FIXED_HT_2PL_COVARIANCE_OK` and
`UNIFIED_PENALIZED_CORE_OK`.

## C. Reproduce 2PL experiments

For each analysis, run its `run_` script to completion, followed by its
`summarize_` and `audit_` scripts. The manuscript's primary experiment uses
200 independent datasets per cell. Do not replace formal settings with smoke
settings.

Recommended order:

1. `run_2pl_repeated_data_mc.R`
2. `run_2pl_target_scale_comparison.R`
3. `run_2pl_sensitivity_checkpoint.R`
4. `run_2pl_joint_inference_checkpoint.R`
5. `run_2pl_unequal_weight_inference.R`
6. `run_2pl_inference_formal_200.R`
7. `run_2pl_scaling_formal.R`

## D. Reproduce penalized 3PL experiments

```powershell
Rscript validation/validate_unified_penalized_core.R
Rscript validation/run_penalized_3pl_penalty_pilot.R
Rscript validation/summarize_penalized_3pl_penalty_pilot.R
Rscript validation/run_penalized_3pl_formal_200.R
Rscript validation/combine_penalized_3pl_formal_workers.R
Rscript validation/summarize_penalized_3pl_formal_200.R
Rscript validation/audit_penalized_3pl_formal_200.R
```

Only the corrected `penalized_3pl_formal_200_v2` output is definitive.

## E. Reproduce PISA analyses

Raw person-level data are not included. Download the official PISA 2022 SPSS
archives and follow `docs/DATA_ACCESS_AND_PROVENANCE.md`. Then run:

```powershell
Rscript real_data_audit/audit_pisa_cognitive.R
Rscript real_data_audit/prepare_pisa2022_aus_math.R
Rscript real_data_audit/run_pisa2022_application_checkpoint.R
Rscript real_data_audit/summarize_pisa2022_application.R
Rscript real_data_audit/audit_pisa2022_application.R
Rscript real_data_audit/run_pisa2022_target_scale_30.R
Rscript real_data_audit/summarize_pisa2022_target_scale_30.R
Rscript real_data_audit/audit_pisa2022_target_scale_30.R
Rscript real_data_audit/run_pisa2022_path_matched_uniform_30.R
Rscript real_data_audit/summarize_pisa2022_path_matched_uniform_30.R
Rscript real_data_audit/audit_pisa2022_path_matched_uniform_30.R
Rscript real_data_audit/prepare_pisa2022_aus_replicate_weights.R
Rscript real_data_audit/run_pisa2022_brr_80.R
Rscript real_data_audit/summarize_pisa2022_brr_80.R
Rscript real_data_audit/audit_pisa2022_brr_80.R
Rscript real_data_audit/run_pisa2022_exact_conditional_variance_v5.R
Rscript real_data_audit/audit_pisa2022_exact_conditional_variance_v5.R
Rscript real_data_audit/run_pisa2022_hybrid_3pl_full.R
Rscript real_data_audit/audit_pisa2022_hybrid_3pl_full.R
```

## F. Curvature-proxy sensitivity

```powershell
$env:CSDA_CURVATURE_MODE = "formal"
Rscript additional_checks/curvature_sensitivity/run_curvature_sensitivity.R
Rscript additional_checks/curvature_sensitivity/summarize_curvature_sensitivity.R
```

The driver is checkpointed and processes one new paired task by default. The
included frozen output contains 120 paired tasks and 240 fits. Do not treat its
30 datasets per cell as a replacement for the 200-dataset primary campaign.

## G. External modified-EM diagnostics

The compact diagnostic in `baseline_external/` and the repeated benchmark in
`additional_checks/baseline_benchmark/` both require the unmodified upstream
Feng--Cai source and the Python packages listed in
`baseline_external/requirements.txt`.

For the repeated benchmark:

```powershell
Rscript additional_checks/baseline_benchmark/export_repeated_inputs.R
python additional_checks/baseline_benchmark/run_feng_cai_repeated.py
Rscript additional_checks/baseline_benchmark/summarize_repeated_benchmark.R
```

The package includes the 60 synthetic exported datasets and audited outputs.
The Python driver is checkpointed and processes one new dataset by default.
This comparison is implementation-specific; raw R and Python times are not an
implementation-neutral runtime ranking.

## H. Regenerate canonical manuscript assets

```powershell
Rscript manuscript/generate_manuscript_assets.R
```

This reads frozen summaries and does not rerun simulations or PISA estimation.


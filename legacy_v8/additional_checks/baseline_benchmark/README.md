# Repeated CSDA comparator benchmark

This directory upgrades the two-dataset Feng--Cai positioning check without changing the completed formal 2PL Monte Carlo campaign or the official external source.

## Design

- Independent units: the first 30 generated datasets from each completed formal cell `J20_complete` and `J40_four_forms`.
- R methods: the completed full-data fit, influence-based IPW fit, and uniform IPW fit. Two final subsample results are averaged within dataset.
- Python methods: the unmodified Feng--Cai standard EM and modified EM with 20% and 50% subsets.
- Accuracy: approximation error relative to the full-data estimate from the same implementation.
- Timing: within-implementation speed ratios are primary. Raw R/Python seconds are machine-specific diagnostics.
- Failures: every attempted dataset remains in the denominator; nonconvergence and nonfinite estimates are invalid rather than silently dropped.

## Ordered execution

1. Run `export_repeated_inputs.R`. It uses the same R generator and seeds as the completed formal campaign.
2. Run `run_feng_cai_repeated.py` with the isolated environment in `../../baseline_external/.venv`. The default processes one new dataset and then stops. Set `CSDA_MAX_NEW_DATASETS` to a larger positive value for a checkpointed batch.
3. Run `summarize_repeated_benchmark.R` only after the Python result file exists.
4. Accept formal completion only when `output/gate_status.csv` has `overall_pass=TRUE`.

Do not use this benchmark to claim an implementation-neutral raw runtime ranking.

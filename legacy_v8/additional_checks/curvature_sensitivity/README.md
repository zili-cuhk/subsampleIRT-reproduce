# OPG versus numerical-Hessian sensitivity

This directory contains a separate, checkpointed sensitivity experiment. It does not overwrite or relabel the completed 200-dataset 2PL Monte Carlo campaign.

## Design

- Cells: `J20_complete` and `J40_four_forms` from the frozen formal generator.
- Formal independent units: 30 generated datasets per cell.
- Repeated computational draws: two per dataset; metrics are averaged within dataset before Monte Carlo summaries.
- Paired comparison: OPG and numerical-Hessian probability designs use the same generated data, pilot sample, pilot fit, and final random seed.
- Target: item difficulty.
- Probability constraints: exact form masses where applicable and lower bound `0.10/N`.
- Accuracy: MSE relative to the existing frozen full numerical 2PL fit.
- Timing: pilot plus full design pass plus final fit; optional variance estimation is excluded.

The experiment assesses sensitivity to the curvature proxy. It is not a new formal test of the full 2PL theory and does not replace the 200-dataset primary campaign.

## Formal status

Completed on 2026-08-08: all 120 paired tasks and 240 final fits were present, all fits converged without numerical-bound contacts, and `output/formal/gate_status.csv` recorded `overall_pass=TRUE`. The formal interpretation and immutable hashes are recorded in `FORMAL_CURVATURE_AUDIT.md`.

## Execution

1. Smoke run:
   - set `CSDA_CURVATURE_MODE=smoke`;
   - run `run_curvature_sensitivity.R` until all four paired tasks complete;
   - run `summarize_curvature_sensitivity.R` and require `overall_pass=TRUE`.
2. Formal sensitivity:
   - set `CSDA_CURVATURE_MODE=formal`;
   - run the checkpointed driver until all 120 paired tasks complete;
   - run the summarizer and require `overall_pass=TRUE`.

The driver processes one new paired task by default. `CSDA_MAX_NEW_TASKS` may be set to a larger positive integer. Failed tasks remain in their checkpoint and in the denominator.

# Target-aware IRT subsampling code release

This release contains the code and frozen result summaries supporting the
2PL, penalized-3PL, and PISA analyses in the manuscript. It is a separate,
shareable copy; the original project tree and formal outputs are not modified.

## Path-stratified PISA comparison and manuscript snapshot

This v8 copy retains the verified v5 implementation and the earlier frozen
evidence, and adds one prespecified PISA comparator. The new comparator samples
uniformly within each response path while fixing every path's total probability
at its base-weight share. Thirty new fits were completed with the original seed
plan; all converged and the numerical audit passed. Relative to this comparator,
difficulty-based sampling reduced mean difficulty MSE by 41.0%, with the paired
95% interval excluding zero. Existing difficulty-constrained,
native-constrained, and ordinary-uniform results were not overwritten.

## Start here

1. Read `CODE_MAP.md` to distinguish the definitive implementation from
   baseline and failed-feasibility code.
2. Read `RUN_ORDER.md` before executing any long simulation or PISA workflow.
Frozen result summaries and the release verifier of the earlier archive are not
included in this repository; the scripts recompute the results from scratch
(see `RUN_ORDER.md`, sections B onwards).

## Directory structure

- `R/`: model-fitting, score, sampling, and covariance implementations.
- `validation/`: 2PL and 3PL simulation, summary, and audit workflows.
- `real_data_audit/`: PISA acquisition, preprocessing, BRR, and hybrid-model
  workflows.
- `baseline_external/`: wrappers and frozen inputs/results for the public
  modified-EM diagnostic comparison.
- `additional_checks/`: the completed curvature-proxy sensitivity study and
  repeated official modified-EM benchmark.
- `manuscript/`: frozen manuscript assets and their generation script.
- `docs/`: method notes and data provenance.
- `environment/`: recorded software information.

## Definitive implementation

The manuscript method uses:

- `R/irt_2pl_mml_core.R` for unpenalized 2PL estimation and inference; and
- `R/irt_unified_penalized_mml_core.R` for penalized 3PL and mixed
  fixed/free-guessing models.

The fixed Horvitz--Thompson denominator and centered covariance construction
are implemented in both definitive cores. The unpenalized
`R/irt_3pl_mml_core.R` is retained only to reproduce the failed feasibility
diagnostic and is not the final 3PL method.

## Evidence boundaries

- The definitive fixed-normalization 2PL inference summaries are in
  `validation/output/2pl_inference_formal_200_v5_fixed_ht/`.
- The packaged scaling evidence is limited to point-estimation timing and is
  audited in `validation/output/2pl_scaling_point_evidence_v5/`. Legacy
  covariance timings are not used in the manuscript.
- Formal penalized-3PL result summaries are included.
- The corrected penalized-3PL evidence is
  `validation/output/penalized_3pl_formal_200_v2/`.
- `validation/output/3pl_feasibility_200/` is deliberately retained as
  negative evidence; its overall gate must remain false.
- Raw PISA person-level data and archives are not redistributed.
- The path-stratified PISA release contains the three driver scripts and six
  aggregate CSV files. Person-level analysis objects and per-repetition RDS
  checkpoints are excluded.
- The PISA variance release contains aggregate 152-item summaries and public
  covariance matrices only; private person-level checkpoints are excluded.
- Full-fit RDS checkpoints and virtual environments are not included.
- Curvature checkpoints and external-benchmark source caches are not included;
  the scripts, synthetic exported inputs, aggregate outputs, and audit records
  are included.
- Packaged CSV summaries and passed gates are reproducibility evidence for the
  reported aggregation, not a substitute for rerunning the estimators.

## Data access

Follow `docs/DATA_ACCESS_AND_PROVENANCE.md` for the official PISA files and
their expected locations. The public modified-EM source must be obtained from
the upstream repository described in `RUN_ORDER.md`.

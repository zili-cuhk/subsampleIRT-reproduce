# Software environment

## R

- R 4.4.2 on Windows 11 x64 was recorded for the formal validation environment.
- The simulation and numerical-core workflows use base R.
- PISA SPSS import requires `haven`; version 2.5.4 was available in the
  verified workspace.
- The exact recorded session output is in
  `environment/R_sessionInfo.txt`.

Minimal PISA dependency installation:

```r
install.packages("haven")
```

## Python

Python is used only for the external modified-EM diagnostic and PISA codebook
inspection helpers. The frozen upstream diagnostic environment is listed in
`baseline_external/requirements.txt` and was documented for Python 3.11 or
newer.

## LaTeX

Manuscript compilation uses `latexmk`, pdfLaTeX, Biber, and
`biblatex-apa`. LaTeX compilation verifies document construction only; it
does not validate statistical results.

## Reproducibility controls

- Formal scripts record seeds and convergence status.
- Checkpointed runs may be resumed but should not be restarted into an
  existing formal output directory with changed settings.
- `AO_MAX_NEW_TASKS` controls how many new checkpoint tasks a run script
  completes in one invocation.
- `CSDA_CURVATURE_MODE` selects smoke or formal curvature sensitivity, and
  `CSDA_MAX_NEW_TASKS` limits new paired curvature tasks per invocation.
- `CSDA_MAX_NEW_DATASETS` limits new external-benchmark datasets per Python
  invocation; `CSDA_FENG_CAI_CHECKPOINT` can override its checkpoint path.
- The release manifest records SHA-256 hashes for all packaged files.

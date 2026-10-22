# Modified-EM comparison (Online Resource 1, "Modified-EM comparison")

`export_repeated_inputs.R` regenerates the 30 datasets of each 2PL condition
(same generator and seeds as the earlier 2PL Monte Carlo study, using
`R/irt_2pl_mml_core.R`). `run_feng_cai_repeated.py` runs the official
modified-EM implementation on them with the authors' published settings and
writes `output_authors_settings/feng_cai_repeated_results.csv` (the saved copy is
`results/modem/feng_cai_repeated_results.csv`; `analysis/modem_summary.py` gives the table rows).

The official code of Feng and Cai (2026, Behavior Research Methods,
https://doi.org/10.3758/s13428-026-02996-0) is not redistributed here. Place an
unmodified copy of its repository (`paper-brm-modified-em`) in
`source/paper-brm-modified-em-main/` and install its `requirements.txt`
(we used NumPy 2.2.3, SciPy 1.15.2 and Numba 0.61.2; NumPy 2.2.2 and SciPy
1.15.1 for the complete-response rerun).

```sh
Rscript export_repeated_inputs.R
CSDA_CELLS=J20_complete CSDA_MAX_NEW_DATASETS=30 python3 run_feng_cai_repeated.py
```

This rerun covers the complete-response condition (iteration limits 100). The
four-form condition (limits 500) and the influence-based and uniform IPW rows of
the comparison table come from the earlier benchmark in
`legacy_v8/additional_checks/baseline_benchmark/`.

# Reproduction materials: target-specific optimal subsampling for penalized marginal-likelihood IRT

Code, settings, seeds and saved results for every table, figure and number in
the article *Target-Specific Optimal Subsampling for Penalized
Marginal-Likelihood Estimation with Numerical Integration* and its Online
Resource 1. The methods are also available as the R package
[subsampleIRT](https://github.com/zili-cuhk/subsampleIRT), which contains the same
computational core (`R/mirt_subsampling_core.R` here) with a user interface.

All analyses were run with R 4.5.1 on four cores per job of an LSF cluster
(`lsf/` holds the job scripts; the queue name and `module load R/4.5.1` are
site-specific). R code uses base R and the recommended package Matrix; the
mirt comparison also needs mirt (1.45.1 was used). Table scripts in `analysis/`
use Python 3 with NumPy, pandas, SciPy and Matplotlib.

## Two ways to use this repository

1. **Regenerate the tables from the saved results** (minutes, no cluster):

   ```sh
   python3 analysis/make_assets.py        # Study A-C tables, Figure 1, facts.json
   python3 analysis/make_mirt_assets.py   # mirt comparison (Online Resource 1)
   python3 analysis/make_timss_assets.py  # TIMSS tables (needs timss/timss2023_item_meta.csv, see below)
   python3 analysis/studyC_checks.py      # Study C numbers quoted in the text
   ```

   Outputs go to `results/assets/` (override with `ASSETS_DIR`). The packaged
   `results/assets/` was produced this way; rerunning reproduces its tables and JSON files exactly.

2. **Rerun the computations.** Run everything from the repository root; drivers
   write to `output/` and skip replicates whose result file exists, so a job array
   can be resubmitted after a time limit. Then set `RESULTS_DIR=.` and run the
   scripts in step 1.

## Map from the article to the code

| Article | Driver (job script) | Saved results | Table script |
|---|---|---|---|
| Self-test of the core (Online Resource 1, Section 1) | `tests/test_core.R` (`lsf/test_core.lsf`; set `LEGACY_R_DIR=legacy_v8/R` for the D = 1 check against the earlier implementation) | — | — |
| Timing pilot used to fix the protocol | `studies/run_timing_pilot.R` | `results/output/timing_pilot/` | — |
| Study A: Tables 1-2, cross-target and predicted-saving tables | `studies/run_studyA.R` (`lsf/studyA.lsf`), then `Rscript studies/summarize_studies.R A` | `results/output/studyA/`, `results/output/summaries/studyA_*.csv` | `make_assets.py` |
| Study B: Table 3 | `studies/run_studyB.R` (`lsf/studyB_reference.lsf` first, then `lsf/studyB.lsf`), `summarize_studies.R B` | `results/output/studyB/`, `summaries/studyB.csv` | `make_assets.py` |
| Study C: Table 4, Figure 1, two-stage table, path and selection results | `studies/run_studyC.R`, `studies/run_studyC_twostage.R` (`lsf/studyC*.lsf`), `summarize_studies.R C` | `results/output/studyC*/`, `summaries/studyC_*.csv` | `make_assets.py`, `studyC_checks.py` |
| mirt comparison (Section 5.4, Online Resource 1) | `studies/run_studyC_mirt.R` (`lsf/studyC_mirt.lsf`, MH-RM: `lsf/studyC_mirt_mhrm.lsf`), then `Rscript studies/summarize_studyC_mirt.R > results/mirt/studyC_mirt_rows.txt` | `results/mirt/studyC_mirt_rows.txt` | `make_mirt_assets.py` |
| TIMSS 2023: Table 5 and grade 8 | `timss/prepare_timss2023.R`, `timss/run_timss.R` (`lsf/timss_*`; `lsf/timss_sumzero.sh` submits the reported sum-to-zero analysis) | `results/output/timss/G4_sumzero/`, `G8_sumzero/` | `make_timss_assets.py`, `timss_diagnostics.py` |
| TIMSS reference-country run (Online Resource 1) | `run_timss.R` with `TIMSS_MEANS=reference` | `results/output/timss/G4/`, `G8/` | `timss_reference_diagnostics.py` |
| TIMSS evaluation-engine timings (Online Resource 1) | `timss/bench_engine.R` (`lsf/timss_bench_G4.lsf`) | — | — |
| TIMSS mirt comparison | `timss/run_timss_mirt.R` (`lsf/timss_mirt_*.lsf`) | in progress | — |
| Modified-EM comparison (Online Resource 1) | `modem_bench/` (see its README) | `results/modem/feng_cai_repeated_results.csv` (complete-response condition) | `modem_summary.py` |
| Earlier unidimensional 2PL experiments, penalized 3PL and PISA 2022 application (Section 5.5, Online Resource 1) | `legacy_v8/` (see its `README.md` and `RUN_ORDER.md`) | — | `legacy_v8/manuscript/generate_manuscript_assets.R` |

Seeds are set in `studies/config.R` (`study_seed()`), in the TIMSS driver and in
the legacy drivers; generating designs, booklets, penalty and optimizer settings
are also in `studies/config.R`.

## Data

Simulated data are regenerated from the seeds. Person-level TIMSS 2023 and
PISA 2022 files are not redistributed:

- **TIMSS 2023**: download the R student achievement files and the item
  information and codebook files from the TIMSS 2023 International Database
  (https://timss2023.org/data/) and place them as described in
  `timss/README.md`. Build the item metadata (scoring keys and codes) with
  `python3 timss/make_item_meta.py <folder with T23_ItemInformation/Codebook files> timss/timss2023_item_meta.csv`.
  Use is subject to the IEA disclosure and copyright statement.
- **PISA 2022**: see `legacy_v8/docs/provenance/DATA_ACCESS_AND_PROVENANCE.md`.

The saved results contain estimates, timings, sampled-design summaries and
per-item statistics only, no person-level responses.

## Layout

```
R/                 computational core used for all new analyses
studies/           Studies A-C, mirt comparison, timing pilot, summaries
timss/             TIMSS 2023 preparation and analysis
modem_bench/       modified-EM comparison (official code obtained separately)
tests/             self-test of the core
lsf/               cluster job scripts
analysis/          Python scripts that build the tables and in-text numbers
results/           saved outputs of the runs reported in the article
legacy_v8/         code of the earlier unidimensional 2PL/3PL and PISA analyses
```

## License

Code: GPL-3. Saved results: CC BY 4.0.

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
mirt comparisons also need mirt (1.48 was used). Table scripts in `analysis/`
use Python 3 with NumPy, pandas, SciPy and Matplotlib.

## Two ways to use this repository

1. **Regenerate the tables from the saved results** (minutes, no cluster):

   ```sh
   python3 analysis/make_assets.py        # Study A-C tables, Figures 1 and S1, facts.json
   python3 analysis/make_mirt_assets.py   # mirt comparison (Online Resource 1)
   python3 analysis/make_timss_assets.py  # TIMSS tables (needs timss/timss2023_item_meta.csv, see below)
   python3 analysis/studyC_checks.py      # Study C numbers quoted in the text
   python3 analysis/make_validation_assets.py  # validation tables (Online Resource 1, Section 6)
   python3 analysis/studyB_simultaneous.py     # Study B simultaneous-attainment table (Online Resource 1)
   python3 analysis/make_round3_assets.py      # variance-estimation cost, joint-target scales, TIMSS variance (Online Resource 1)
   python3 analysis/make_centering_assets.py   # size of the centering term (Online Resource 1, Section 6.5)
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
| Study A: Tables 1 and 2 (95% delta-method intervals for the reductions), Figure 1, Online Resource 1 Tables S3-S6 | `studies/run_studyA.R` (`lsf/studyA.lsf`), then `Rscript studies/summarize_studies.R A` | `results/output/studyA/`, `results/output/summaries/studyA_*.csv` | `make_assets.py` |
| Study B: Table 5 and Online Resource 1 Table S1 (population target approximated by the average of five reference fits) | `studies/run_studyB.R` (`lsf/studyB_reference.lsf` first, then `lsf/studyB.lsf`), `studies/run_studyB_reference_extra.R` (`lsf/studyB_reference_extra.lsf`, reference fits 2-5), `summarize_studies.R B` | `results/output/studyB/` (reference fits `reference_D*.rds`), `summaries/studyB.csv`, `summaries/studyB_reference_*.csv` | `make_assets.py`, `studyB_simultaneous.py` (both through `studyB_reference.py`) |
| Study C: Table 6, Online Resource 1 Tables S7 and S8 and Figure S1 (speedups with and without variance estimation), path and selection results | `studies/run_studyC.R`, `studies/run_studyC_twostage.R` (`lsf/studyC*.lsf`), `summarize_studies.R C`; variance cost from `studies/run_variance_timing.R` (row below) | `results/output/studyC*/`, `results/output/variance_timing2/`, `summaries/studyC_*.csv` | `make_assets.py`, `studyC_checks.py` |
| Study A extension: Tables 3 and 4, Online Resource 1 Tables S10 and S11 (target-agnostic A- and L-optimal designs; coverage and weights under every design) | `studies/run_studyA_ext.R` (`lsf/studyA_ext.lsf`, 120 jobs; reuses the Study A full-data and preliminary estimates and checks the reproduced losses), then `Rscript studies/summarize_new_sims.R` | `results/output/studyA_ext/`, `summaries/studyA_ext_*.csv` | — |
| Design reuse along the Study C path: Online Resource 1 Table S12 | `studies/run_path_reuse.R` (`lsf/path_reuse.lsf`, 30 jobs), then `summarize_new_sims.R` | `results/output/path_reuse/`, `summaries/path_reuse_*.csv` | — |
| mirt comparison (Section 5.4, Online Resource 1 Table S9) | `studies/run_studyC_mirt.R` (`lsf/studyC_mirt.lsf`, MH-RM: `lsf/studyC_mirt_mhrm.lsf`), then `Rscript studies/summarize_studyC_mirt.R > results/mirt/studyC_mirt_rows.txt` | `results/mirt/studyC_mirt_rows.txt` | `make_mirt_assets.py` |
| TIMSS 2023: Table 7 and grade 8 | `timss/prepare_timss2023.R`, `timss/run_timss.R` (`lsf/timss_*`; `lsf/timss_sumzero.sh` submits the reported sum-to-zero analysis) | `results/output/timss/G4_sumzero/`, `G8_sumzero/` | `make_timss_assets.py`, `timss_diagnostics.py` |
| TIMSS reference-country run (Online Resource 1) | `run_timss.R` with `TIMSS_MEANS=reference` | `results/output/timss/G4/`, `G8/` | `timss_reference_diagnostics.py` |
| TIMSS variance estimation (Online Resource 1, Section 7.3, Table S20) | `timss/run_timss_variance_timing.R 4 1 full` (`lsf/timss_variance_timing.lsf`) | `results/output/timss/G4_sumzero/variance_timing2_001.rds` | `make_round3_assets.py` |
| TIMSS evaluation-engine timings (Online Resource 1) | `timss/bench_engine.R` (`lsf/timss_bench_G4.lsf`) | — | — |
| TIMSS mirt comparison (Section 6, Online Resource 1) | `timss/run_timss_mirt.R` (`lsf/timss_mirt_*.lsf`) | `results/mirt/timss_G4/` | `make_mirt_assets.py` |
| Validation (Section 5.5, Online Resource 1 Section 6): two-stage rule with the reused stage-one Hessian (Table S13), quadrature refinement (S15), OPG versus Hessian curvature and fixed versus self-normalized weights (S16), sensitivity analysis with 95% delta-method intervals (S18), agreement with mirt's criterion (S19) | `validation/run_*.R` (`bash lsf/validation_all.sh` submits all five job arrays) | `results/output/validation/` | `make_validation_assets.py` |
| Number of draws for the Hessian and cost of variance estimation (Online Resource 1, Section 6.2, Table S14) | `studies/run_variance_timing.R` (`lsf/variance_timing.lsf`, 15 jobs: first five datasets with N = 10^6 for each D) | `results/output/variance_timing2/`, `summaries/variance_timing_*.csv` | `make_round3_assets.py` |
| Size of the centering term (Section 5.5; Online Resource 1, Section 6.5) | `validation/run_centering.R` (`lsf/val_centering.lsf`, 40 jobs: first five datasets of every Study A setting and cell 4 with both penalty strengths multiplied by 10 and 100; `lsf/val_centering_timss.lsf`: TIMSS grade 4); `validation/summarize_centering.R` prints a summary on the cluster | `results/output/validation/centering/` | `make_centering_assets.py` |
| Scales of the joint target (Online Resource 1, Section 6.6, Table S17) | `studies/run_joint_scales.R` (`lsf/joint_scales.lsf`, 6 jobs) | `results/output/joint_scales/`, `summaries/joint_scales.csv` | `make_round3_assets.py` |
| Modified-EM comparison (Online Resource 1) | `modem_bench/` (see its README) | `results/modem/feng_cai_repeated_results.csv` (complete-response condition) | `modem_summary.py` |
| Earlier unidimensional 2PL experiments, penalized 3PL and PISA 2022 application (Section 5.5, Online Resource 1) | `legacy_v8/` (see its `README.md` and `RUN_ORDER.md`) | — | `legacy_v8/manuscript/generate_manuscript_assets.R` |

The variance-timing runs (Study C and TIMSS), the joint-scale runs and the additional
Study B reference fits were submitted together: smoke test `lsf/test_round3.lsf`, then
`bash lsf/round3_all.sh`; `Rscript studies/summarize_round3.R` writes their summaries.

Seeds are set in `studies/config.R` (`study_seed()`), in the TIMSS driver and in
the legacy drivers; generating designs, booklets, penalty and optimizer settings
are also in `studies/config.R`.

## Data

Simulated data are regenerated from the seeds. Person-level TIMSS 2023 and
PISA 2022 files are not redistributed:

- **TIMSS 2023**: download the R student achievement files and the item
  information and codebook files from the TIMSS 2023 International Database
  (IEA Data Repository, https://www.iea.nl/data-tools/repository/timss; user guide at
  https://timss2023.org/data/) and place them as described in
  `timss/README.md`. Build the item metadata (scoring keys and codes) with
  `python3 timss/make_item_meta.py <folder with T23_ItemInformation/Codebook files> timss/timss2023_item_meta.csv`.
  Use is subject to the IEA disclosure and copyright statement.
- **PISA 2022**: download the cognitive and student-questionnaire files from the
  OECD PISA 2022 Database (https://www.oecd.org/en/data/datasets/pisa-2022-database.html);
  see `legacy_v8/docs/provenance/DATA_ACCESS_AND_PROVENANCE.md` for the files used.

The saved results contain estimates, timings, sampled-design summaries and
per-item statistics only, no person-level responses.

## Layout

```
R/                 computational core used for all new analyses
studies/           Studies A-C, mirt comparison, timing pilot, summaries
validation/        validation of the implemented approximations (Online Resource 1, Section 6)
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

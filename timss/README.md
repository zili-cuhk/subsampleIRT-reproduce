# TIMSS 2023 application

Pooled two-domain (mathematics, science) multi-group calibration of the TIMSS 2023
digital assessment, grades 4 and 8, with target-specific subsampling.

Files
- `make_item_meta.py` builds `timss2023_item_meta.csv` from the official
  `T23_ItemInformation_G4/G8.xlsx` and `T23_Codebook_G4/G8.xlsx` (scaled items, item
  type, maximum points, codes scored 1 and 0, omitted and not-reached codes). The
  CSV is not redistributed (it contains the scoring keys); build it once with
  `python3 timss/make_item_meta.py <folder> timss/timss2023_item_meta.csv`.
- `prepare_timss2023.R <grade> <dir>` reads the student achievement R files
  (`asa*m8.rdata` / `bsa*m8.rdata`), keeps digital-assessment countries
  (benchmarking entities excluded), scores the one-point items, applies the item
  filters and writes `output/timss/timss2023_G<grade>_2domain.rds`,
  `item_audit_G<grade>.csv` and `prepare_log_G<grade>.txt`.
- `run_timss.R <grade> full|cold|rep k|path k` runs the full-data fits (resumable),
  the default-start full fit, one computational repetition (uniform, stratified
  uniform and five target-specific designs, sandwich intervals for the stratified
  uniform and joint designs), or one amortized penalty path.

Order on the cluster (from the package root)
1. `bsub < lsf/timss_prep_G4.lsf` (and G8) — data in `data/timss/G4/`, `data/timss/G8/`
2. `bsub < lsf/timss_full_G4.lsf` and `bsub < lsf/timss_cold_G4.lsf`
3. after `full` has finished: `bsub < lsf/timss_rep_G4.lsf` and `bsub < lsf/timss_path_G4.lsf`

Source: TIMSS 2023 International Database, TIMSS & PIRLS International Study
Center and IEA, available from the IEA Data Repository
(https://www.iea.nl/data-tools/repository/timss; user guide at https://timss2023.org/data/). Use is subject to the IEA
disclosure and copyright statement.

# Formal repeated modified-EM benchmark audit

## Design

- Cells: `J20_complete` (N = 8,000, J = 20) and `J40_four_forms` (N = 15,000, J = 40).
- Independent datasets: the first 30 frozen generator seeds from each completed formal 2PL campaign.
- R evidence: completed full-data, influence-based IPW, and uniform IPW fits; MSE and elapsed-time measures averaged over two final subsamples within dataset.
- External evidence: unmodified Feng--Cai standard EM and modified EM at 20% and 50% subsets.
- Accuracy reference: the full-data numerical estimate from the same implementation.
- Speedup: full-data computation time divided by subsample computation time within an implementation. Influence-based IPW time includes the pilot fit, full-data score and OPG evaluation, probability calculation, and final weighted fit but excludes variance estimation; uniform IPW time is its final-fit time; Python time covers the complete official routine.
- Missing responses: exported as `-9`, matching the public E-step convention.

The official source archive SHA-256 is `5456CB0128E7E3BC6056219A8F6D8525A9AC1196EC884BC2E9BC2F24A6DAC419`. The execution environment used Python 3.12.13, NumPy 2.2.3, SciPy 1.15.2, and Numba 0.61.2; R summaries used R 4.4.2. Compiled Python kernels were warmed before recorded timings.

## Validation gates

- 60/60 independent datasets present.
- 180/180 external fits converged and returned finite estimates.
- 60/60 checkpoints complete.
- Exactly two R final draws present for every cell--dataset--method combination.
- All expected R and Python method rows present.
- Response and truth hashes populated and unique by cell and dataset.
- All reported MSE, elapsed-time, full-time, and speedup values finite and positive where required.
- Every machine-readable timing-scope declaration matches its method.
- Dataset-1 response hashes reproduce the prior frozen comparator inputs.
- `output/gate_status.csv`: `complete=TRUE`, `convergence_pass=TRUE`, `input_hash_pass=TRUE`, and `overall_pass=TRUE`.

## Results

| Cell | Method | Final fraction | Mean full-estimate MSE (MCSE) | Median speedup |
|---|---|---:|---:|---:|
| J20 complete | Influence-based IPW (R) | 31.25% | 0.0048095 (0.0002154) | 1.72 |
| J20 complete | Uniform IPW (R) | 31.25% | 0.0058825 (0.0003473) | 3.17 |
| J20 complete | Modified EM (Python) | 20% | 0.0000856 (0.0000059) | 2.11 |
| J20 complete | Modified EM (Python) | 50% | 0.0000106 (0.0000008) | 1.81 |
| J40 four forms | Influence-based IPW (R) | 33.33% | 0.0042463 (0.0001527) | 1.74 |
| J40 four forms | Uniform IPW (R) | 33.33% | 0.0053802 (0.0002344) | 3.09 |
| J40 four forms | Modified EM (Python) | 20% | 0.0000698 (0.0000044) | 2.12 |
| J40 four forms | Modified EM (Python) | 50% | 0.0000093 (0.0000005) | 1.68 |

## Interpretation

Modified EM had smaller approximation error and at least as large a within-implementation speedup in both conditions. The full-data R and Python estimates had similar MSEs relative to the generating values (0.00191 versus 0.00188 for 20 items; 0.00168 versus 0.00164 for 40 items), but their parameter vectors are not assumed to be numerically identical. Influence-based IPW sampling differs in that its probabilities are derived for a specified parameter function, it uses one complete score evaluation followed by one weighted fit, it allows exact form and positivity constraints, and it has a conditional variance estimator for the final subsampling step.

Raw R and Python seconds are not an implementation-neutral comparison. The public modified-EM standard-error routine was not used because it does not apply the same `-9` missing-code rule as the public E-step.

## File hashes

- `export_repeated_inputs.R`: `A770E35D7F86B0733B2CD2C751830B7AD794643532C5956BB0F17C605DB46754`
- `run_feng_cai_repeated.py`: `F064A6C0898F17AE9236D47415EA3AEF0714608EFF1F57BD01371703906C767D`
- `summarize_repeated_benchmark.R`: `2D25C133D342406D5993E2DDDB46785F69F0107F776D5AC69B7F219A8ACB63E7`
- `output/benchmark_summary.csv`: `EEC076904768987453EEC00447355897E7A8E0FAB378DFDE92F93CBEB54C7691`
- `output/paired_implementation_results.csv`: `D01617FEEB94FF70F498B0F9572F8F6BF7CC518D0BA24C7C916F5EA5D6DC21A3`
- `output/gate_status.csv`: `24E76108BCE508DBD2C8327CA341536B9D19B29688C1395EC679DB7344CD918D`

"""Modified-EM rows of the comparison table in Online Resource 1 (complete-response
condition, authors' iteration limits): mean MSE of the difficulties relative to
the full-data standard-EM fit, its Monte Carlo SE, and the median per-dataset
speedup over standard EM."""
import os
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.environ.get("RESULTS_DIR", os.path.join(ROOT, "results"))
d = pd.read_csv(os.path.join(RES, "modem", "feng_cai_repeated_results.csv"))
assert d.valid.all() and d.converged.all()
std = d[d.method == "feng_cai_standard_em"].set_index(["cell", "dataset_rep"]).wall_seconds
for (cell, frac), g in d[d.method == "feng_cai_modified_em"].groupby(["cell", "subset_fraction"]):
    mse = g.difficulty_mse_own_full
    sp = std.loc[list(zip(g.cell, g.dataset_rep))].values / g.wall_seconds.values
    print(f"{cell} modified EM {frac:.0%}: MSE {mse.mean():.7f} ({mse.std(ddof=1) / np.sqrt(len(mse)):.7f}), "
          f"speedup {np.median(sp):.2f}, median second-stage updates {g.s2_updates.median():g}, n = {len(g)}")

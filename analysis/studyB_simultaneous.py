"""Study B: simultaneous attainment and the largest estimated standard error
(rows of Table s-studyB-simul in Online Resource 1). Attainment is relative to
the average of the reference fits (analysis/studyB_reference.py)."""
import glob, os, sys
import numpy as np, pandas as pd
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.environ.get("RESULTS_DIR", os.path.join(_ROOT, "results"))
ASSETS = os.environ.get("ASSETS_DIR", os.path.join(_ROOT, "results", "assets"))
sys.path.insert(0, os.path.join(_ROOT, "analysis"))
from studyB_reference import item_rows

B = item_rows(RES)
B = B[(B.target == "difficulty") & (B.method == "optimal")].copy()
B["N"] = B.N.astype(int); B["eps"] = B.epsilon
g = B.groupby(["D", "N", "eps", "rep"])
per = pd.DataFrame({"all": g.within_avg.all(), "marg": g.within_avg.mean(),
                    "maxse": g.se_sub.max() / g.epsilon.first()}).reset_index()
pooled = B.groupby(["D", "N", "eps"]).within_avg.mean()      # marginal attainment, as in Table 5
lines = []
for (D, N, eps), x in per.groupby(["D", "N", "eps"]):
    Nl = "$10^5$" if N == 10**5 else "$10^6$"
    lines.append(f"{D} & {Nl} & {eps:.2f} & {x['all'].mean():.3f} & {pooled[(D, N, eps)]:.3f} & "
                 f"{x.maxse.median():.2f} & {x.maxse.quantile(0.9):.2f} & {x.maxse.max():.2f} \\\\")
open(f"{ASSETS}/tab_studyB_simul_rows.tex", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

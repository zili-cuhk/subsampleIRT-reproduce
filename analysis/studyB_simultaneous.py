"""Study B: simultaneous attainment and the largest estimated standard error
(rows of Table s-studyB-simul in Online Resource 1)."""
import glob, os, sys
import numpy as np, pandas as pd
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.environ.get("RESULTS_DIR", os.path.join(_ROOT, "results"))
ASSETS = os.environ.get("ASSETS_DIR", os.path.join(_ROOT, "results", "assets"))
sys.path.insert(0, os.path.join(_ROOT, "analysis"))
from rds import read_rds

rows = []
for f in sorted(glob.glob(f"{RES}/output/studyB/cell_*/rep_*.rds")):
    x = read_rds(f); c = x["cell"].iloc[0]; d = x["rows"]
    d = d[(d.target == "difficulty") & (d.method == "optimal")].copy()
    d["D"] = int(c.D); d["N"] = int(c.N); d["eps"] = d.epsilon; rows.append(d)
B = pd.concat(rows)
g = B.groupby(["D", "N", "eps", "rep"])
per = pd.DataFrame({"all": g.within_tolerance.all(), "marg": g.within_tolerance.mean(),
                    "maxse": g.se_sub.max() / g.epsilon.first()}).reset_index()
pooled = B.groupby(["D", "N", "eps"]).within_tolerance.mean()      # marginal attainment, as in Table 3
lines = []
for (D, N, eps), x in per.groupby(["D", "N", "eps"]):
    Nl = "$10^5$" if N == 10**5 else "$10^6$"
    lines.append(f"{D} & {Nl} & {eps:.2f} & {x['all'].mean():.3f} & {pooled[(D, N, eps)]:.3f} & "
                 f"{x.maxse.median():.2f} & {x.maxse.quantile(0.9):.2f} & {x.maxse.max():.2f} \\\\")
open(f"{ASSETS}/tab_studyB_simul_rows.tex", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

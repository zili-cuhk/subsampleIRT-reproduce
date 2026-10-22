"""Study C numbers quoted in the text that are not in a table:
cost of the score pass and probabilities in full-data evaluations (Section 3.5),
evaluation counts from the default start, and the held-out selection gaps
(Section 5.4)."""
import os, sys, glob
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.environ.get("RESULTS_DIR", os.path.join(ROOT, "results"))
sys.path.insert(0, os.path.join(ROOT, "analysis"))
from rds import read_rds

rows, sel = [], []
for f in sorted(glob.glob(RES + "/output/studyC/cell_*/rep_*.rds")):
    x = read_rds(f); s = x["summary"].iloc[0]; p = x["path"]
    per_eval = s.full_warm_seconds / s.full_warm_evals
    rows.append(dict(D=s.D, N=s.N, cost=(s.score_seconds + s.probability_seconds) / per_eval,
                     warm=s.full_warm_evals, cold=s.full_cold_evals))
    hf = p.heldout_full.values
    best = p.label[p.heldout_full.idxmin()]; bsub = p.label[p.heldout_sub.idxmin()]
    srt = np.sort(hf)
    sel.append(dict(agree=best == bsub, gap=srt[1] - srt[0],
                    regret=p.heldout_full[p.label == bsub].values[0] - srt[0]))
R = pd.DataFrame(rows); S = pd.DataFrame(sel)
med = R.groupby(["D", "N"]).cost.median()
print("score pass + probabilities, in full-data evaluations (cell medians): %.1f-%.1f" % (med.min(), med.max()))
print("evaluations: warm %d-%d, default start %d-%d" % (R.warm.min(), R.warm.max(), R.cold.min(), R.cold.max()))
d = S[~S.agree]
print("selection: agree %d of %d; disagreeing datasets: gap median %.2g, max %.2g; max loss %.2g"
      % (S.agree.sum(), len(S), d.gap.median(), d.gap.max(), S.regret.max()))

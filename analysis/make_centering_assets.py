"""Size of the centering term (Online Resource 1, Section 6.5; Section 5.5 of the
main article) and the numbers quoted from it.

    python3 analysis/make_centering_assets.py

Input (results/output/validation/centering/): res_*.rds from
validation/run_centering.R (lsf/val_centering.lsf, 40 jobs: first five datasets
of every Study A setting, and cell 4 with both penalty strengths multiplied by
10 and 100; lsf/val_centering_timss.lsf: TIMSS grade 4).
Outputs (results/assets/): centering_rows.csv, centering_predicted.csv and
centering_facts.json.

For each target and design the input holds Phi = sum_i w_i^2 ||v_i||^2 / pi_i and
C = ||sum_i w_i v_i||^2 with oracle influence vectors v_i = G A^{-1} u_i at the
full-data estimate; share = C / Phi, coord_share_max = max_k C_k / Phi_k and
se_ratio_max = max_k (1 - C_k / Phi_k)^(-1/2).
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.environ.get("RESULTS_DIR", os.path.join(_ROOT, "results"))
OUT = os.environ.get("ASSETS_DIR", os.path.join(_ROOT, "results", "assets"))
sys.path.insert(0, os.path.join(_ROOT, "analysis"))
from rds import read_rds  # noqa: E402

os.makedirs(OUT, exist_ok=True)


def sc(v):
    return float(np.asarray(v, float).ravel()[0])


rows = []
for f in sorted(glob.glob(os.path.join(RES, "output", "validation", "centering", "res_*.rds"))):
    x = read_rds(f)
    r = x["rows"].copy()
    for k in ("grad_penalty_norm", "score_identity", "min_eig"):
        r[k] = sc(x[k])
    fit = np.asarray(x["fit"], float).ravel() if "fit" in x else [1.0, 0.0, np.nan]
    r["converged"], r["contacts"] = fit[0], fit[1]
    rows.append(r)
R = pd.concat(rows, ignore_index=True)
for c in ("cell", "dataset", "multiplier", "D", "K"):
    R[c] = R[c].astype(float)
R["se_pct"] = 100 * (R["se_ratio_max"] - 1)
assert len(R.groupby(["setting", "cell", "dataset", "multiplier"])) == 41, "expected 40 simulation files and TIMSS"

key = ["setting", "cell", "dataset", "multiplier", "data_design", "target"]
pred = []
for k, d in R.groupby(key):
    base = "stratified_uniform" if d.setting.iloc[0] == "timss" else "uniform"
    b, o = d[d.design == base].iloc[0], d[d.design == "optimal"].iloc[0]
    pc = 100 * (1 - (o.Phi - o.C) / (b.Phi - b.C))
    pu = 100 * (1 - o.Phi / b.Phi)
    pred.append(dict(zip(key, k), predicted_centered=pc, predicted_uncentered=pu, change_pp=pu - pc))
P = pd.DataFrame(pred)

sim1 = R[(R.setting == "sim") & (R.multiplier == 1)]
tim = R[R.setting == "timss"]
mult = {m: R[(R.setting == "sim") & (R.multiplier == m)] for m in (10, 100)}


def pmax(setting, m):
    return float(P[(P.setting == setting) & (P.multiplier == m)].change_pp.abs().max())


facts = {
    "all_converged_no_contacts": bool((R.converged == 1).all() and (R.contacts == 0).all()),
    "score_identity_max": float(R.score_identity.max()),
    "hessian_min_eig": float(R.min_eig.min()),
    "grad_norm_studyA": [float(sim1.grad_penalty_norm.min()), float(sim1.grad_penalty_norm.max())],
    "grad_norm_timss": float(tim.grad_penalty_norm.max()),
    "share_max_studyA": float(sim1.share.max()),
    "share_max_timss": float(tim.share.max()),
    "share_max_at": {"studyA": sim1.loc[sim1.share.idxmax(), ["target", "design"]].tolist(),
                     "timss": tim.loc[tim.share.idxmax(), ["target", "design"]].tolist()},
    "coord_share_max_pct": {"studyA": 100 * float(sim1.coord_share_max.max()),
                            "timss": 100 * float(tim.coord_share_max.max())},
    "se_change_max_pct": {"studyA": float(sim1.se_pct.max()), "timss": float(tim.se_pct.max())},
    "predicted_change_max_pp": {"studyA": pmax("sim", 1), "timss": pmax("timss", 1)},
}
for m, d in mult.items():
    facts[f"multiplier_{m}"] = {
        "grad_norm": [float(d.grad_penalty_norm.min()), float(d.grad_penalty_norm.max())],
        "share_max": float(d.share.max()), "se_change_max_pct": float(d.se_pct.max()),
        "predicted_change_max_pp": pmax("sim", m)}

# numbers quoted in the main article (Section 5.5) and Online Resource 1 (Section 6.5)
q = facts
assert q["all_converged_no_contacts"] and q["score_identity_max"] <= 1.1e-5 and q["hessian_min_eig"] > 0
assert 0.0035 <= q["grad_norm_studyA"][0] and q["grad_norm_studyA"][1] < 0.008 and round(q["grad_norm_timss"], 3) == 0.018
assert 1.75e-4 < q["share_max_studyA"] <= 1.8e-4 and 3.15e-4 < q["share_max_timss"] <= 3.2e-4
assert q["share_max_at"] == {"studyA": ["guessing", "optimal"], "timss": ["guessing", "optimal"]}
assert q["coord_share_max_pct"]["studyA"] <= 0.05 and q["coord_share_max_pct"]["timss"] <= 0.24
assert q["se_change_max_pct"]["studyA"] <= 0.03 and q["se_change_max_pct"]["timss"] <= 0.12
assert max(q["predicted_change_max_pp"].values()) < 0.01
m10, m100 = q["multiplier_10"], q["multiplier_100"]
assert 0.0275 <= m10["grad_norm"][0] and m10["grad_norm"][1] < 0.0305
assert 0.0435 <= m100["grad_norm"][0] and m100["grad_norm"][1] < 0.0475
assert m10["share_max"] <= 1.95e-3 and m100["share_max"] <= 4.5e-3
assert m10["se_change_max_pct"] <= 0.43 and m100["se_change_max_pct"] <= 0.86
assert m10["predicted_change_max_pp"] < 0.04 and m100["predicted_change_max_pp"] < 0.08
assert 100 * max(q["share_max_studyA"], q["share_max_timss"]) <= 0.032 and 100 * m100["share_max"] <= 0.45
assert R.se_pct.max() < 1.0

R.drop(columns=["se_pct"]).to_csv(os.path.join(OUT, "centering_rows.csv"), index=False)
P.to_csv(os.path.join(OUT, "centering_predicted.csv"), index=False)
with open(os.path.join(OUT, "centering_facts.json"), "w") as fh:
    json.dump(facts, fh, indent=2)
print(json.dumps(facts, indent=2))

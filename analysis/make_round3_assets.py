"""Tables for the variance-estimation and joint-scale computations (Online
Resource 1, Tables S14, S17 and S20) and the numbers quoted from them.

    python3 analysis/make_round3_assets.py

Inputs (results/output/):
  variance_timing2/      studies/run_variance_timing.R (Study C, N = 10^6, five datasets per D)
  timss/G4_sumzero/variance_timing2_001.rds   timss/run_timss_variance_timing.R 4 1 full
  joint_scales/          studies/run_joint_scales.R (100 datasets per Study A setting)
Outputs (results/assets/): tab_val_variance.tex, tab_val_joint_scales.tex,
tab_timss_variance.tex and round3_facts.json.
Table 6 and Tables S7, S8 (Study C speedups with variance estimation) are built
by make_assets.py, and the averaged Study B reference by studyB_reference.py.
"""
import glob
import json
import math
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
facts = {}


def sc(v):
    return v[0] if hasattr(v, "__len__") and not isinstance(v, str) else v


def ih(x):
    return int(math.floor(x + 0.5))


def f1(x):
    return f"{math.floor(x * 10 + 0.5) / 10:,.1f}"


def f2(x):
    return f"{math.floor(x * 100 + 0.5) / 100:.2f}"


def sci(z):
    e = int(math.floor(math.log10(abs(z))))
    return f"${'-' if z < 0 else ''}{abs(z) / 10 ** e:.1f}\\times10^{{{e}}}$"


def within20(v):
    v = np.asarray(v, float)
    return 100 * np.mean((v >= 1 / 1.2) & (v <= 1.2))


def ratio_cell(v):
    v = np.asarray(v, float)
    mx = f2(v.max()) if v.max() < 10 else f1(v.max())
    return f"{ih(within20(v))} [{f2(v.min())}, {mx}]"


# ---------------------------------------------------------------- Table S14: Hessian size, Study C
base, sub, ratios = [], [], []
for f in sorted(glob.glob(f"{RES}/output/variance_timing2/cell_*_rep_*.rds")):
    x = read_rds(f)
    D, rep = int(sc(x["D"])), int(sc(x["rep"]))
    base.append(dict(D=D, rep=rep, p=int(sc(x["p"])), r=int(sc(x["r"])), fit=float(sc(x["fixed_fit_seconds"])),
                     var_full=float(sc(x["variance_full_seconds"])), min_eig=float(sc(x["min_eig_full"]))))
    for u in x["sub"]:
        rh = int(sc(u["r_h"]))
        sub.append(dict(D=D, rep=rep, r_h=rh, hessian=float(sc(u["hessian_seconds"])),
                        scores=float(sc(u["scores_seconds"])), min_eig=float(sc(u["min_eig"]))))
        for fam, v in u["se_ratio"].items():
            for val in np.atleast_1d(np.asarray(v, float)):
                ratios.append(dict(D=D, rep=rep, r_h=rh, family=fam, ratio=val, pd=float(sc(u["min_eig"])) > 0))
base, sub, ratios = pd.DataFrame(base), pd.DataFrame(sub), pd.DataFrame(ratios)
sub["var_sub"] = sub.hessian + sub.scores
assert len(base) == 15 and (base.groupby("D").size() == 5).all()
top = []
for D in (1, 2, 3):
    b = base[base.D == D]
    t = sub[sub.D == D].groupby("r_h").var_sub.median()
    fm = f2 if D < 3 else f1
    top.append(f"{D} & {b.p.iloc[0]} & {fm(b.fit.median())} & {fm(t.loc[1000])} & {fm(t.loc[2000])} & "
               f"{fm(t.loc[5000])} & {fm(b.var_full.median())} \\\\")
bottom = []
for D in (1, 2, 3):
    for rh in (1000, 2000, 5000):
        cells = [str(D), f"{rh:,}", str(int((sub[(sub.D == D) & (sub.r_h == rh)].min_eig <= 0).sum()))]
        for fam in ("difficulty", "discrimination", "guessing", "correlation"):
            z = ratios[(ratios.D == D) & (ratios.r_h == rh) & (ratios.family == fam)].ratio
            cells.append(ratio_cell(z) if len(z) else "--")
        bottom.append(" & ".join(cells) + " \\\\")
    if D < 3:
        bottom.append("\\addlinespace")
open(f"{OUT}/tab_val_variance.tex", "w").write(r"""\begin{table}[ht]
\centering
\caption{Variance estimation for the fixed-size procedure ($N=10^6$, $r=10{,}000$; first five Study~C datasets per $D$). Top: median seconds of the fixed-size fit and of the sandwich covariance with a central-difference Hessian on the first $r_h$ draws or on all draws, including the scores on all draws. Bottom: number of Hessians on $r_h$ draws with a non-positive eigenvalue, out of five, and, by parameter family, the percentage of standard errors within 20\% of those from the Hessian on all draws, with the smallest and largest ratio in brackets.}
\label{tab:s-val-variance}
\begin{tabular}{rrrrrrr}
\toprule
 & & & \multicolumn{4}{c}{Covariance, Hessian on $r_h$ draws}\\
\cmidrule(lr){4-7}
$D$ & $p$ & Fit & 1,000 & 2,000 & 5,000 & 10,000 (all)\\
\midrule
""" + "\n".join(top) + r"""
\bottomrule
\end{tabular}

\vspace{2ex}
\begin{tabular}{@{}c@{}}
\resizebox{\textwidth}{!}{%
\begin{tabular}{rrrcccc}
\toprule
$D$ & $r_h$ & Indefinite & Difficulty & Discrimination & Guessing & Correlation\\
\midrule
""" + "\n".join(bottom) + r"""
\bottomrule
\end{tabular}}
\end{tabular}
\end{table}
""")
w20 = ratios.groupby(["D", "r_h", "family"]).ratio.apply(within20).unstack("family")
facts["var_within20_pct"] = {f"D{D}_rh{rh}": {k: float(v) for k, v in row.items() if not np.isnan(v)}
                             for (D, rh), row in w20.iterrows()}
facts["var_within20_pct_range_by_rh"] = {
    int(rh): {fam: [float(g[fam].min()), float(g[fam].max())] for fam in ("difficulty", "discrimination", "guessing")}
    for rh, g in w20.groupby(level="r_h")}
facts["var_full_median_seconds"] = {int(D): float(v) for D, v in base.groupby("D").var_full.median().items()}
facts["fixed_fit_median_seconds"] = {int(D): float(v) for D, v in base.groupby("D").fit.median().items()}
scores_ds = sub.groupby(["D", "rep"]).scores.median()
hess_draw = ((base.set_index(["D", "rep"]).var_full - scores_ds) / base.set_index(["D", "rep"]).r).groupby(level="D").median()
facts["hessian_ms_per_draw"] = {int(D): 1000 * float(v) for D, v in hess_draw.items()}
facts["full_hessian_min_eig_min"] = float(base.min_eig.min())
facts["indefinite_by_rh"] = {int(k): int(v) for k, v in sub[sub.min_eig <= 0].groupby("r_h").size().items()}
pdr = ratios[ratios.pd]
facts["pd_only_rh1000_guessing_within20_pct"] = float(within20(pdr[(pdr.r_h == 1000) & (pdr.family == "guessing")].ratio))
facts["pd_only_rh1000_max_ratio"] = float(pdr[pdr.r_h == 1000].ratio.max())
facts["max_ratio_rh_le_2000"] = float(ratios[ratios.r_h <= 2000].ratio.max())
med = ratios.groupby(["D", "r_h", "family"]).ratio.median()
facts["median_ratio_range"] = [float(med.min()), float(med.max())]
cr = ratios[ratios.family == "correlation"].ratio
facts["correlation_ratio_range"] = [float(cr.min()), float(cr.max())]

# ---------------------------------------------------------------- Table S20: TIMSS
x = read_rds(f"{RES}/output/timss/G4_sumzero/variance_timing2_001.rds")
t_all = float(sc(x["variance_all_seconds"]))
fams = ["difficulty", "discrimination", "guessing", "mean"]
trow, tsec = [], {}
for u in x["sub"]:
    rh = int(sc(u["r_h"]))
    sec = float(sc(u["hessian_seconds"])) + float(sc(u["scores_seconds"]))
    tsec[rh] = sec
    trow.append(" & ".join([f"{rh:,}", str(ih(sec)), sci(float(sc(u["min_eig"])))] +
                           [ratio_cell(u["se_ratio"][fm]) for fm in fams] +
                           [f2(float(np.asarray(u["se_ratio"]["correlation"], float)[0]))]) + " \\\\")
    facts[f"timss_rh{rh}"] = {fm: [float(within20(u["se_ratio"][fm])), float(np.min(u["se_ratio"][fm])),
                                   float(np.max(u["se_ratio"][fm]))] for fm in fams}
    facts[f"timss_rh{rh}"]["correlation_ratio"] = float(np.asarray(u["se_ratio"]["correlation"], float)[0])
trow.append(f"30,000 (all) & {ih(t_all)} & {sci(float(sc(x['min_eig_all'])))} & -- & -- & -- & -- & -- \\\\")
nco = {fm: len(np.asarray(x["sub"][0]["se_ratio"][fm])) for fm in fams}
open(f"{OUT}/tab_timss_variance.tex", "w").write(r"""\begin{table}[ht]
\centering
\caption{TIMSS grade~4, joint design, first repetition ($N=321{,}272$, $p=913$, $r=30{,}000$): variance computation with a forward-difference Hessian on the first $r_h$ draws or on all draws, combined with the scores on all draws. Seconds include the scores. For each parameter family """
                                             + f"({nco['difficulty']}, {nco['discrimination']}, {nco['guessing']} and {nco['mean']} coordinates)" + r""", the percentage of standard errors within 20\% of those from the Hessian on all draws, with the smallest and largest ratio in brackets; for the correlation, the ratio.}
\label{tab:s-timss-variance}
\begin{tabular}{@{}c@{}}
\resizebox{\textwidth}{!}{%
\begin{tabular}{rrrccccc}
\toprule
$r_h$ & Seconds & Smallest eigenvalue & Difficulty & Discrimination & Guessing & Country means & Correlation\\
\midrule
""" + "\n".join(trow) + r"""
\bottomrule
\end{tabular}}
\end{tabular}
\end{table}
""")
facts["timss_steps_seconds"] = {k: float(sc(x[k])) for k in ("pilot_seconds", "score_seconds", "probability_seconds",
                                                             "final_fit_seconds")}
facts["timss_hessian_all_seconds"] = t_all
facts["timss_full_data_hessian_seconds"] = float(sc(x["full_data_hessian_seconds"]))
facts["timss_rh10000_share_of_all"] = tsec[10000] / t_all
# with the main-text times of the subsampling procedure (171 s) and full-data fit (434 s)
facts["timss_speedup_with_se"] = (434 + facts["timss_full_data_hessian_seconds"]) / (171 + t_all)

# ---------------------------------------------------------------- Table S17: joint-target scales
J = []
for f in sorted(glob.glob(f"{RES}/output/joint_scales/cell_*/rep_*.rds")):
    y = read_rds(f)
    d = y["rows"].copy()
    d["D"] = int(sc(y["cell"]["D"])); d["layout"] = str(sc(y["cell"]["design"]))
    J.append(d)
J = pd.concat(J, ignore_index=True)
J["design"] = J.design.astype(str); J["family"] = J.family.astype(str)
agg = J.groupby(["D", "layout", "design", "family"]).predicted_reduction.agg(["size", "mean", "std"]).reset_index()
agg["mean_pct"] = 100 * agg["mean"]; agg["mcse_pct"] = 100 * agg["std"] / np.sqrt(agg["size"])
assert (agg["size"] == 100).all()
order = [("joint_default", "Default $(1,0.5,0.1,0.1)$"),
         ("joint_discrimination_half", "Discrimination scale $\\times1/2$"),
         ("joint_discrimination_double", "Discrimination scale $\\times2$"),
         ("joint_guessing_half", "Guessing scale $\\times1/2$"),
         ("joint_guessing_double", "Guessing scale $\\times2$"),
         ("joint_correlation_half", "Correlation scale $\\times1/2$"),
         ("joint_correlation_double", "Correlation scale $\\times2$"),
         ("joint_unit", "All scales 1")]
cols = ["difficulty", "discrimination", "guessing", "correlation", "joint"]
rng = lambda z: f"{f1(z.min())}--{f1(z.max())}"
jl = []
for des, lab in order:
    jl.append(" & ".join([lab] + [rng(agg[(agg.design == des) & (agg.family == fam)].mean_pct) for fam in cols]) + " \\\\")
jl.append("\\midrule")
jl.append(" & ".join(["Own-target design"] + [rng(agg[(agg.design == "own_" + fam) & (agg.family == fam)].mean_pct)
                                            for fam in cols[:4]] + ["--"]) + " \\\\")
open(f"{OUT}/tab_val_joint_scales.tex", "w").write(r"""\begin{table}[ht]
\centering
\caption{Scales of the joint target: predicted reduction (\%) in the trace criterion of each parameter family relative to uniform sampling under joint-target designs with modified scales; range over the six Study~A settings (four for the correlations), 100 datasets per setting, MCSEs at most """
                                                + f2(agg.mcse_pct.max()) + r""". The default scales are 1, 0.5, 0.1 and 0.1 for difficulty, discrimination, guessing and correlation. ``Joint'' evaluates the joint criterion with the default scales. The last row gives each family's own target-specific design.}
\label{tab:s-joint-scales}
\begin{tabular}{@{}c@{}}
\resizebox{\textwidth}{!}{%
\begin{tabular}{lccccc}
\toprule
Joint-target scales & Difficulty & Discrimination & Guessing & Correlation & Joint\\
\midrule
""" + "\n".join(jl) + r"""
\bottomrule
\end{tabular}}
\end{tabular}
\end{table}
""")
key = ["D", "layout", "family"]
dflt = agg[agg.design == "joint_default"][key + ["mean_pct"]].rename(columns={"mean_pct": "default"})
var = agg[agg.design.str.startswith("joint_") & (agg.design != "joint_default")].merge(dflt, on=key)
var["change"] = var.mean_pct - var.default
facts["joint_change_vs_default_pp"] = {fam: [float(g.change.min()), float(g.change.max())] for fam, g in var.groupby("family")}
jv = agg[agg.design.str.startswith("joint_") & (agg.family != "joint")]
i = jv.mean_pct.idxmin()
facts["joint_min_reduction"] = {k: (float(v) if isinstance(v, (int, float, np.integer, np.floating)) else str(v))
                                for k, v in jv.loc[i, ["D", "layout", "design", "family", "mean_pct"]].items()}
facts["joint_mcse_max_pct"] = float(agg.mcse_pct.max())
agg.to_csv(f"{OUT}/joint_scales_summary.csv", index=False)

json.dump(facts, open(f"{OUT}/round3_facts.json", "w"), indent=1, default=float)
print(json.dumps(facts, indent=1, default=float))

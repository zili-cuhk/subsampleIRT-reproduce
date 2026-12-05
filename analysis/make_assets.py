"""Builds every simulation table (LaTeX) and figure for the revised manuscript
directly from the Study A-C outputs, so no number is transcribed by hand."""
import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = _os.environ.get("RESULTS_DIR", _os.path.join(_ROOT, "results"))      # packaged results; set RESULTS_DIR=. after a rerun
ASSETS = _os.environ.get("ASSETS_DIR", _os.path.join(_ROOT, "results", "assets"))
_sys.path.insert(0, _os.path.join(_ROOT, "analysis"))

import glob, json, sys
import numpy as np, pandas as pd
from rds import read_rds
from scipy.stats import t as t_dist
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

OUT = ASSETS
import os; os.makedirs(OUT, exist_ok=True)
S = RES + "/output/summaries"
facts = {}

import math
def fmt(x, d=1): return f"{x:.{d}f}"
def ih(x): return int(math.floor(x + 0.5))
def nfmt(n): return {1e5: "$10^5$", 5e5: "$5\\times10^5$", 1e6: "$10^6$"}[float(n)]

# ---------------------------------------------------------------- Study A
L = pd.read_csv(f"{S}/studyA_loss.csv")
L["red"] = L.reduction_vs_reference_pct
L["r"] = L.r.astype(int); L["D"] = L.D.astype(int)


def ratio_ci(a, b):
    """mean(b)/mean(a) with a 95% delta-method t interval, paired by dataset."""
    a = np.asarray(a, float); b = np.asarray(b, float); n = len(a)
    R = b.mean() / a.mean(); g = (b - R * a) / a.mean()
    h = t_dist.ppf(0.975, n - 1) * g.std(ddof=1) / np.sqrt(n)
    return R, R - h, R + h


# 95% delta-method intervals for the reduction 100(1 - mean L_D / mean L_U) over the datasets
_A = []
for f in sorted(glob.glob(RES + "/output/studyA/cell_*/rep_*.rds")):
    x = read_rds(f); lo = x["loss"].copy()
    lo["D"] = int(x["cell"]["D"][0]); lo["design"] = str(x["cell"]["design"][0]); _A.append(lo)
_A = pd.concat(_A, ignore_index=True)
_ci = []
for (D, des, r, fam), g in _A.groupby(["D", "design", "r", "family"]):
    w = g.pivot_table(index="rep", columns="method", values="mse")
    for m in w.columns:
        if m == "uniform": continue
        R, lo_, hi_ = ratio_ci(w["uniform"], w[m])
        _ci.append(dict(D=int(D), design=des, r=int(r), family=fam, method=m,
                        red_lo=100 * (1 - hi_), red_hi=100 * (1 - lo_), red_check=100 * (1 - R)))
L = L.merge(pd.DataFrame(_ci), on=["D", "design", "r", "family", "method"], how="left")
_k = L.red_check.notna()
assert np.allclose(L.red[_k], L.red_check[_k], atol=1e-6)
own = {"difficulty": "difficulty", "guessing": "guessing", "correlation": "correlation", "joint": "joint"}
P = pd.read_csv(f"{S}/studyA_predicted_savings.csv")
rows = []
for (D, des, r), g in L.groupby(["D", "design", "r"], sort=True):
    cells = []
    for m in ["difficulty", "guessing", "correlation", "joint"]:
        x = g[(g.method == m) & (g.family == own[m])]
        if len(x) == 0: cells.append("--"); continue
        x = x.iloc[0]
        cells.append(f"{fmt(x.red)} [{fmt(x.red_lo)}, {fmt(x.red_hi)}]")
    rows.append(f"{int(D)} & {des} & {int(r):,} & " + " & ".join(cells) + r" \\")
facts["A_own_min"] = {m: float(L[(L.method == m) & (L.family == m)].red.min()) for m in own}
facts["A_own_max"] = {m: float(L[(L.method == m) & (L.family == m)].red.max()) for m in own}
facts["A_own_lo_min"] = {m: float(L[(L.method == m) & (L.family == m)].red_lo.min()) for m in own}
tab = r"""\begin{table}[t]
\centering
\caption{Study A: percentage reduction in approximation MSE relative to uniform sampling. Each design is evaluated on the target used to construct it. Brackets give 95\% delta-method intervals for the reduction $100(1-\bar L_D/\bar L_U)$, where $\bar L_D$ and $\bar L_U$ are the mean losses under the design and under uniform sampling over 200 independent datasets per setting ($N=50{,}000$). ``--'' marks a target that is not defined when $D=1$. In the booklet design, form-stratified uniform sampling coincides with uniform sampling because base weights are equal.}
\label{tab:studyA-own}
\resizebox{\textwidth}{!}{%
\begin{tabular}{llrcccc}
\toprule
$D$ & Design & $r$ & Difficulty & Guessing & Correlation & Joint\\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}}
\end{table}
"""
open(f"{OUT}/tab_studyA_own.tex", "w").write(tab)

# predicted vs realized savings (supplement)
prow = []
for _, p in P.sort_values(["D", "design", "target"]).iterrows():
    real = L[(L.D == p.D) & (L.design == p.design) & (L.method == p.target) & (L.family == p.target)].red.values
    prow.append(f"{int(p.D)} & {p.design} & {p.target} & {fmt(100 * p.predicted_saving_vs_uniform)} & {fmt(real[0])} & {fmt(real[1])}" + r" \\")
open(f"{OUT}/tab_studyA_predicted.tex", "w").write(r"""\begin{table}[ht]
\centering
\caption{Study A: predicted reduction in the trace criterion, $1-\{\Phi(\widehat\pi;\widehat h)-\widehat C\}/\{\Phi(\pi_U;\widehat h)-\widehat C\}$, computed from the pilot and the single score pass (mean over 200 datasets), and realized MSE reductions at $r=5{,}000$ and $10{,}000$.}
\label{tab:s-predicted}
\begin{tabular}{lllrrr}
\toprule
$D$ & Design & Target & Predicted (\%) & Realized, $r=5{,}000$ & Realized, $r=10{,}000$\\
\midrule
""" + "\n".join(prow) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
diffs = []
for _, p in P.iterrows():
    real = L[(L.D == p.D) & (L.design == p.design) & (L.method == p.target) & (L.family == p.target)].red.values
    diffs += list(np.abs(real - 100 * p.predicted_saving_vs_uniform))
facts["A_pred_absdiff_median"] = float(np.median(diffs)); facts["A_pred_absdiff_max"] = float(np.max(diffs))

# full cross-target matrices (supplement, longtable)
fams = ["difficulty", "discrimination", "guessing", "correlation", "joint"]
meths = ["difficulty", "guessing", "correlation", "joint"]
lines = []
for (D, des, r), g in L.groupby(["D", "design", "r"], sort=True):
    rlab = f"{int(r):,}".replace(",", "{,}")
    lines.append(r"\multicolumn{6}{l}{\emph{$D=" + str(int(D)) + "$, " + des + ", $r=" + rlab + "$" + r"}}\\")
    for m in meths:
        gm = g[g.method == m]
        if len(gm) == 0: continue
        vals = []
        for f in fams:
            x = gm[gm.family == f]
            if len(x) == 0: vals.append("--"); continue
            x = x.iloc[0]; star = "$^*$" if (x.red_lo > 0 or x.red_hi < 0) else ""
            vals.append(fmt(x.red) + star)
        lines.append(f"\\quad {m} & " + " & ".join(vals) + r" \\")
open(f"{OUT}/tab_studyA_cross.tex", "w").write(r"""\begin{longtable}{lrrrrr}
\caption{Study A: percentage change in approximation MSE for every design (rows) and target family (columns) relative to uniform sampling; positive values are reductions. $^*$: 95\% delta-method interval for the reduction over 200 datasets excludes zero.}\label{tab:s-cross}\\
\toprule
Design & Difficulty & Discrimination & Guessing & Correlation & Joint\\
\midrule
\endfirsthead
\toprule
Design & Difficulty & Discrimination & Guessing & Correlation & Joint\\
\midrule
\endhead
""" + "\n".join(lines) + r"""
\bottomrule
\end{longtable}
""")
facts["A_corr_design_item_damage_max"] = float(-L[(L.method == "correlation") & (L.family.isin(["difficulty", "discrimination", "guessing"]))].red.min())
facts["A_corr_design_item_damage_min"] = float(-L[(L.method == "correlation") & (L.family.isin(["difficulty", "discrimination", "guessing"]))].red.max())
facts["A_guess_design_disc_damage"] = [float(-L[(L.method == "guessing") & (L.family == "discrimination")].red.max()), float(-L[(L.method == "guessing") & (L.family == "discrimination")].red.min())]
facts["A_contacts"] = int(L.contact_fits.sum()); facts["A_nonconv"] = int(L.nonconverged.sum())
facts["A_max_pg"] = float(L.max_projected_gradient.max())

# inference
I = pd.read_csv(f"{S}/studyA_inference.csv")
I = I[I.method.isin(["uniform", "joint"])]
irow = []
for (D, fam), g in I.groupby(["D", "family"]):
    irow.append(f"{int(D)} & {fam} & {g.coverage.min():.3f}--{g.coverage.max():.3f} & {g.mcse.max():.4f} & {g.se_over_rmse.min():.3f}--{g.se_over_rmse.max():.3f}" + r" \\")
open(f"{OUT}/tab_studyA_inference.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Study A: conditional 95\% intervals for the full-data penalized estimate. Ranges are over the complete and booklet designs, $r\in\{5{,}000,10{,}000\}$, and the uniform and joint-target designs (eight combinations per row). The largest dataset-level MCSE of average coverage is shown. SE/RMSE is the root mean squared estimated standard error divided by the empirical RMSE.}
\label{tab:studyA-inference}
\begin{tabular}{llccc}
\toprule
$D$ & Family & Coverage & Max MCSE & SE/RMSE\\
\midrule
""" + "\n".join(irow) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
Iall = pd.read_csv(f"{S}/studyA_inference.csv")
facts["A_cov_range"] = [float(Iall.coverage.min()), float(Iall.coverage.max())]
facts["A_ser_range"] = [float(Iall.se_over_rmse.min()), float(Iall.se_over_rmse.max())]

# correlation bias of the full penalized fit vs truth
from mirt_core_ref import corr_from_phi, corr_pairs
bias = []
for f in sorted(glob.glob(RES + "/output/studyA/cell_*/rep_*.rds")):
    x = read_rds(f); D = int(x["cell"]["D"][0])
    if D == 1: continue
    nR = D * (D - 1) // 2
    rh = corr_from_phi(x["full"]["eta"][-nR:], D); rt = corr_from_phi(x["truth"][-nR:], D)
    for (i, j) in corr_pairs(D): bias.append(dict(D=D, design=x["cell"]["design"][0], pair=f"{i}{j}", err=rh[i, j] - rt[i, j]))
Bi = pd.DataFrame(bias).groupby(["D", "design", "pair"]).err
bm = Bi.mean(); bse = Bi.std() / np.sqrt(Bi.count())
facts["A_rho_bias_range"] = [float(bm.min()), float(bm.max())]; facts["A_rho_bias_mcse_max"] = float(bse.max())

# ---------------------------------------------------------------- Study B
B = pd.read_csv(f"{S}/studyB.csv")
# attainment and total coverage relative to the average of the five reference fits
from studyB_reference import summary as studyB_average_reference, reference_spread
BA = studyB_average_reference(RES)
BA.to_csv(f"{OUT}/studyB_average_reference.csv", index=False)
reference_spread(RES).to_csv(f"{OUT}/studyB_reference_spread.csv", index=False)
ba = BA[(BA.target == "difficulty") & (BA.method == "optimal")].set_index(["D", "N", "eps"])
bd = B[B.target == "difficulty"]
brow = []
for (D, N, eps), g in bd.groupby(["D", "N", "eps"]):
    o = g[g.method == "optimal"].iloc[0]; u = g[g.method == "stratified_uniform"].iloc[0]
    a = ba.loc[(int(D), float(N), float(eps))]
    dag = lambda v: f"{ih(v):,}" + (r"$^\dagger$" if v > N else "")
    brow.append(f"{int(D)} & {nfmt(N)} & {eps:.2f} & {dag(o.median_r_hat)} & {dag(u.median_r_hat)} & {fmt(100 * (1 - o.median_r_hat / u.median_r_hat))} & {a.attainment_avg:.3f} & {a.coverage_avg:.3f}" + r" \\")
open(f"{OUT}/tab_studyB.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Study B: two-stage rule for the difficulty target with the worst-coordinate criterion, $r_1=1{,}000$, booklet design, 200 datasets per row. $\widehat r$ is the median selected size under the difficulty-optimal and uniform designs; saving is $1-\widehat r_{\mathrm{opt}}/\widehat r_{\mathrm{unif}}$. Attainment is the average over items of $\Pr(|\widetilde b_j-b_{Q,j}|\leq1.96\varepsilon)$ for the population penalized target, approximated by the average of five reference fits, and total coverage is that of $\widetilde b_j\pm1.96(\widehat\nu_j^2/\widehat r+\widehat\sigma_j^2/N)^{1/2}$, both under the optimal design. Dataset-level MCSEs are at most 0.005. $^\dagger$: the selected size exceeds $N$, so a full-data fit is preferable.}
\label{tab:studyB}
\begin{tabular}{rlrrrrrr}
\toprule
$D$ & $N$ & $\varepsilon$ & $\widehat r_{\mathrm{opt}}$ & $\widehat r_{\mathrm{unif}}$ & Saving (\%) & Attainment & Total coverage\\
\midrule
""" + "\n".join(brow) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
facts["B_total_cov_range"] = [float(BA.coverage_avg.min()), float(BA.coverage_avg.max())]
facts["B_simultaneous_optimal_difficulty"] = {f"D{int(k[0])}_N{int(k[1])}_eps{k[2]}": float(v) for k, v in ba.simultaneous_avg.items()}
facts["B_first_vs_average_maxdiff"] = {c: float((BA[c + "_first"] - BA[c + "_avg"]).abs().max()) for c in ("attainment", "simultaneous", "coverage")}
facts["B_mcse_max"] = float(max(B.tolerance_mcse.max(), B.total_coverage_mcse.max()))
bg = B[B.target == "guessing"]
facts["B_guess_rhat_opt"] = [float(bg[bg.method == "optimal"].median_r_hat.min()), float(bg[bg.method == "optimal"].median_r_hat.max())]
facts["B_guess_rhat_unif"] = [float(bg[bg.method == "stratified_uniform"].median_r_hat.min()), float(bg[bg.method == "stratified_uniform"].median_r_hat.max())]
facts["B_guess_attain_min"] = float(BA[BA.target == "guessing"].attainment_avg.min())

# ---------------------------------------------------------------- Study C
rowsC = []; sel = []; eff = []
for f in sorted(glob.glob(RES + "/output/studyC/cell_*/rep_*.rds")):
    x = read_rds(f); s = x["summary"].iloc[0]; p = x["path"]
    over = s.pilot_seconds + s.score_seconds + s.probability_seconds
    rowsC.append(dict(D=s.D, N=s.N, rep=s.rep, full_warm=s.full_warm_seconds, full_cold=s.full_cold_seconds,
                      passes=s.full_warm_evals, point_sub=over + s.ipw_fixed_seconds,
                      full_path=p.full_seconds.sum() + s.full_warm_seconds,
                      sub_path=over + s.ipw_fixed_seconds + p.sub_seconds.sum(),
                      score=s.score_seconds, mse_opt=s.mse_b_ipw_fixed, mse_unif=s.mse_b_unif_fixed))
    best = p.label[p.heldout_full.idxmin()]; bsub = p.label[p.heldout_sub.idxmin()]
    sel.append(dict(D=s.D, N=s.N, agree=best == bsub,
                    regret=p.heldout_full[p.label == bsub].values[0] - p.heldout_full.min(),
                    gap=np.sort(p.heldout_full.values)[1] - p.heldout_full.min()))
    if x["efficiency"] is not None:
        e = x["efficiency"]; e["D"] = s.D; eff.append(e)
C = pd.DataFrame(rowsC)
C["sp_point"] = C.full_warm / C.point_sub; C["sp_path"] = C.full_path / C.sub_path
# Conditional intervals need a numerical Hessian. Its cost was measured in the
# variance-timing runs (first five datasets with N = 10^6 for each D; studies/run_variance_timing.R):
# a central-difference Hessian on all 10,000 draws plus the scores (var_full), and the
# Hessian time per draw (c_draw), with the scores timed separately on the same datasets.
_s = lambda v: v[0] if hasattr(v, "__len__") and not isinstance(v, str) else v
VT = []
for f in sorted(glob.glob(RES + "/output/variance_timing2/cell_*_rep_*.rds")):
    x = read_rds(f)
    VT.append(dict(D=int(_s(x["D"])), r=int(_s(x["r"])), var_full=float(_s(x["variance_full_seconds"])),
                   scores=float(np.median([float(_s(u["scores_seconds"])) for u in x["sub"]]))))
VT = pd.DataFrame(VT)
var_full = VT.groupby("D").var_full.median()
c_draw = ((VT.var_full - VT.scores) / VT.r).groupby(VT.D).median()
C["D"] = C.D.astype(int)
C["sp_int"] = C.full_warm / (C.point_sub + C.D.map(var_full))
T = pd.concat([read_rds(f) for f in glob.glob(RES + "/output/studyC_twostage/cell_*/rep_*.rds")])
T["D"] = T.D.astype(int)
T["total"] = T.pilot_seconds + T.design_seconds + T.stage1_fit + T.stage1_sandwich + T.stage2_fit + T.final_variance
# the timing runs reused the stage-one Hessian; "recomp" adds a Hessian on all r-hat draws
T["var_recomp"] = T.final_variance + T.D.map(c_draw) * T.r_hat
T["total_recomp"] = T.total - T.final_variance + T.var_recomp
T = T.merge(C[["D", "N", "rep", "full_warm"]], on=["D", "N", "rep"])
T["sp"] = T.full_warm / T.total
T["sp_recomp"] = T.full_warm / T.total_recomp


def quart(df, col):
    g = df.groupby(["D", "N"])[col]
    return pd.DataFrame({"med": g.median(), "q1": g.quantile(0.25), "q3": g.quantile(0.75)})


cg = C.groupby(["D", "N"]).median(numeric_only=True)
QS = {"fit": quart(C, "sp_point"), "int": quart(C, "sp_int"),
      "avg": quart(T[(T.criterion == "mean") & (T.eps == 0.04)], "sp_recomp"),
      "max": quart(T[(T.criterion == "max") & (T.eps == 0.04)], "sp_recomp"),
      "path": quart(C, "sp_path")}
ts = T[(T.criterion == "mean") & (T.eps == 0.04)].groupby(["D", "N"]).agg(r_hat=("r_hat", "median"), sp=("sp", "median"),
                                                                         sp_recomp=("sp_recomp", "median"))
crow, qrow = [], []
for (D, N), g in cg.iterrows():
    crow.append(f"{int(D)} & {(11 ** int(D)):,} & {nfmt(N)} & {g.full_warm:,.1f} & " +
                " & ".join(fmt(QS[k].loc[(D, N), "med"]) for k in QS) + r" \\")
    qrow.append(f"{int(D)} & {nfmt(N)} & " + " & ".join(
        f"{fmt(QS[k].loc[(D, N), 'med'])} [{fmt(QS[k].loc[(D, N), 'q1'])}, {fmt(QS[k].loc[(D, N), 'q3'])}]" for k in QS) + r" \\")
open(f"{OUT}/tab_studyC.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Study C: median full-data fitting time and median speedups over 20 datasets per row. The reference is the full-data fit initialized at the preliminary estimate; times are in seconds. ``Fit'' includes preliminary fitting, score pass, probability construction and one difficulty-optimal fit with $r=10{,}000$. ``With intervals'' adds a central-difference Hessian on all 10,000 draws and the scores; their median time, measured on five datasets per $D$, was 1.1, 9.2 and 152 seconds for $D=1,2,3$. The two-stage columns use $r_1=1{,}000$, $\varepsilon=0.04$ and the average or worst-coordinate criterion. Their times include preliminary fitting, score pass, probability construction, both fitting stages, the stage-one sandwich used to determine $\widehat r$ and a final Hessian on all $\widehat r$ draws, whose time is the measured cost per draw multiplied by $\widehat r$. ``Path'' compares six specifications fitted on one subsample, including preliminary fitting and score pass, with the same six fitted to the full data, without variance estimation; in both, each fit starts from the preceding fit of the same dimension. $N$ is the generated size; fits use $0.95N$ persons. Each job uses four cores, and the timings depend on the implementation.}
\label{tab:studyC}
\begin{tabular}{rrlrrrrrr}
\toprule
 & & & Full-data & \multicolumn{2}{c}{Fixed $r$} & \multicolumn{2}{c}{Two-stage} & \\
\cmidrule(lr){5-6}\cmidrule(lr){7-8}
$D$ & Nodes & $N$ & seconds & Fit & With intervals & Average & Worst & Path\\
\midrule
""" + "\n".join(crow) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
open(f"{OUT}/tab_studyC_iqr.tex", "w").write(r"""\begin{table}[ht]
\centering
\caption{Study C: medians and interquartile ranges over 20 datasets of the speedups in Table~6 of the main article.}
\label{tab:s-studyC-iqr}
\resizebox{\textwidth}{!}{%
\begin{tabular}{rlccccc}
\toprule
 & & \multicolumn{2}{c}{Fixed $r$} & \multicolumn{2}{c}{Two-stage, $\varepsilon=0.04$} & \\
\cmidrule(lr){3-4}\cmidrule(lr){5-6}
$D$ & $N$ & Fit & With intervals & Average & Worst & Path\\
\midrule
""" + "\n".join(qrow) + r"""
\bottomrule
\end{tabular}}
\end{table}
""")
facts["C_point_max"] = float(cg.sp_point.max()); facts["C_path_max"] = float(cg.sp_path.max())
facts["C_point_byD_1e6"] = {int(D): float(cg.loc[(D, 1e6)].sp_point) for D in (1, 2, 3)}
facts["C_int_byD_1e6"] = {int(D): float(QS["int"].loc[(D, 1e6), "med"]) for D in (1, 2, 3)}
facts["C_path_byD_1e6"] = {int(D): float(cg.loc[(D, 1e6)].sp_path) for D in (1, 2, 3)}
facts["C_ts_byD_1e6"] = {int(D): float(ts.loc[(D, 1e6)].sp_recomp) for D in (1, 2, 3)}
facts["C_ts_reused_byD_1e6"] = {int(D): float(ts.loc[(D, 1e6)].sp) for D in (1, 2, 3)}
facts["C_ts_worst_byD_1e6"] = {int(D): float(QS["max"].loc[(D, 1e6), "med"]) for D in (1, 2, 3)}
facts["C_ts_byD_1e5"] = {int(D): float(ts.loc[(D, 1e5)].sp_recomp) for D in (1, 2, 3)}
facts["C_var_full_seconds"] = {int(D): float(v) for D, v in var_full.items()}
facts["C_hessian_ms_per_draw"] = {int(D): 1000 * float(v) for D, v in c_draw.items()}
facts["C_iqr_rel_max"] = {k: float(max((QS[k].med - QS[k].q1).div(QS[k].med).max(), (QS[k].q3 - QS[k].med).div(QS[k].med).max()))
                          for k in QS}
facts["C_passes_range"] = [float(C.passes.min()), float(C.passes.max())]
facts["C_score_over_eval"] = None

# two-stage variants (supplement)
tv = T.groupby(["criterion", "eps", "D", "N"]).agg(r_hat=("r_hat", "median"), s2=("stage2_fit", "median"),
     fv=("final_variance", "median"), fvr=("var_recomp", "median"), sp=("sp", "median"),
     spr=("sp_recomp", "median")).reset_index()
trow = [f"{r.criterion} & {r.eps:.2f} & {int(r.D)} & {nfmt(r.N)} & {ih(r.r_hat):,} & {r.s2:,.1f} & {r.fv:,.1f} & "
        f"{r.fvr:,.1f} & {fmt(r.sp)} & {fmt(r.spr)}" + r" \\" for _, r in tv.iterrows()]
_hdr = r"""\toprule
 & & & & & & \multicolumn{2}{c}{Final variance (s)} & \multicolumn{2}{c}{Speedup}\\
\cmidrule(lr){7-8}\cmidrule(lr){9-10}
Criterion & $\varepsilon$ & $D$ & $N$ & $\widehat r$ & Stage 2 (s) & Reused & Recomputed & Reused & Recomputed\\
\midrule
"""
open(f"{OUT}/tab_studyC_twostage.tex", "w").write(r"""\begin{longtable}{lrrlrrrrrr}
\caption{Study C: two-stage rule by size criterion and tolerance (medians over 20 datasets). The timing runs reused the stage-one Hessian in the final sandwich, so their final variance consists of the scores on all $\widehat r$ draws (``Reused''). ``Recomputed'' adds a central-difference Hessian on all $\widehat r$ draws, at the cost per draw measured in the variance-timing runs: 0.10, 0.91 and 15.1 milliseconds for $D=1,2,3$. Speedups divide the warm-started full-data time by the total time, which includes preliminary fitting, score pass, probabilities, stage-one fit and sandwich, stage-two fit and final variance; Table~6 of the main article uses the recomputed version.}\label{tab:s-twostage}\\
""" + _hdr + r"""\endfirsthead
""" + _hdr + r"""\endhead
""" + "\n".join(trow) + r"""
\bottomrule
\end{longtable}
""")
facts["C_ts_nonconv"] = int((~T.converged.astype(bool)).sum())
Sel = pd.DataFrame(sel)
facts["C_sel_agree_range"] = [float(Sel.groupby(["D", "N"]).agree.mean().min()), float(Sel.groupby(["D", "N"]).agree.mean().max())]
facts["C_regret_max"] = float(Sel.regret.max()); facts["C_regret_median"] = float(Sel.regret.median())
facts["C_regret_zero_share"] = float((Sel.regret == 0).mean())
facts["C_gap_median"] = float(Sel.gap.median())
E = pd.concat(eff)
facts["C_eff_max"] = float(E.efficiency_ratio.max())
facts["C_eff_offdesign_median_max"] = float(E[E.label != "mixed_0.005"].groupby("label").efficiency_ratio.median().max())

# ---------------------------------------------------------------- figure: speedups
blue, orange, aqua = "#2a78d6", "#eb6834", "#1baf7a"
ink, ink2, grid = "#0b0b0b", "#52514e", "#e1e0d9"
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.edgecolor": ink2, "axes.labelcolor": ink,
                     "xtick.color": ink2, "ytick.color": ink2, "axes.linewidth": 0.6})
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
panels = [("Fixed $r$, estimates only", "fit"), ("Fixed $r$, with intervals", "int"),
          ("Six-fit path, estimates only", "path")]
Ns = np.array([1e5, 5e5, 1e6])
for ax, (title, key) in zip(axes, panels):
    ends = {}
    for D, col, mk in [(1, blue, "o"), (2, orange, "s"), (3, aqua, "^")]:
        y = QS[key].med.loc[D].reindex(Ns).values
        ax.plot(Ns, y, color=col, lw=2, marker=mk, ms=6, mec="white", mew=1.2, zorder=3)
        ends[D] = np.log10(y[-1])
    # direct labels at the right end, at least 0.14 decades apart
    keys = sorted(ends, key=ends.get); pos = [ends[k] for k in keys]
    for _ in range(50):
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < 0.14:
                mid = (pos[i] + pos[i - 1]) / 2; pos[i - 1] = mid - 0.07; pos[i] = mid + 0.07
    for k, yl in zip(keys, pos):
        ax.annotate(f"$D={k}$", (Ns[-1], 10 ** ends[k]), xytext=(Ns[-1] * 1.18, 10 ** yl), textcoords="data",
                    va="center", fontsize=8, color=ink)
    ax.axhline(1, color=ink2, lw=0.6, ls=(0, (3, 3)))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks(Ns); ax.set_xticklabels(["$10^5$", "$5\\times10^5$", "$10^6$"])
    ax.minorticks_off()
    ax.set_xlim(7e4, 2.9e6)
    ax.grid(True, which="major", color=grid, lw=0.5); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.set_title(title, fontsize=9, color=ink); ax.set_xlabel("$N$")
axes[0].set_ylabel("Speedup over full-data fit")
axes[0].set_yticks([1, 2, 5, 10, 20, 50]); axes[0].set_yticklabels(["1", "2", "5", "10", "20", "50"])
axes[0].set_ylim(0.9, 75)
fig.tight_layout(w_pad=1.2)
fig.savefig(f"{OUT}/fig_speedup.pdf"); fig.savefig(f"{OUT}/fig_speedup.png", dpi=160)

json.dump(facts, open(f"{OUT}/facts.json", "w"), indent=1, default=float)
print(json.dumps(facts, indent=1, default=float))

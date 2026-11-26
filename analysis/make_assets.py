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
ref = L[L.method.isin(["uniform"])][["D", "design", "r", "family", "mean_mse"]].rename(columns={"mean_mse": "ref"})
L = L.merge(ref, on=["D", "design", "r", "family"])
L["red"] = L.reduction_vs_reference_pct
L["red_lo"] = 100 * L.diff_lo / L.ref
L["red_hi"] = 100 * L.diff_hi / L.ref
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
\caption{Study A: percentage reduction in the target's own approximation MSE relative to uniform sampling, with the paired 95\% interval for the MSE difference over 200 independent datasets per cell expressed as a percentage of the uniform mean ($N=50{,}000$). Each design is evaluated on the target it was derived for; ``--'' marks a target that does not exist when $D=1$. In the booklet design, form-stratified uniform sampling coincides with uniform sampling because base weights are equal.}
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
            x = x.iloc[0]; star = "$^*$" if (x.diff_lo > 0 or x.diff_hi < 0) else ""
            vals.append(fmt(x.red) + star)
        lines.append(f"\\quad {m} & " + " & ".join(vals) + r" \\")
open(f"{OUT}/tab_studyA_cross.tex", "w").write(r"""\begin{longtable}{lrrrrr}
\caption{Study A: percentage change in approximation MSE for every design (rows) and target family (columns) relative to uniform sampling; positive values are reductions. $^*$: paired 95\% interval over 200 datasets excludes zero.}\label{tab:s-cross}\\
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
bd = B[B.target == "difficulty"]
brow = []
for (D, N, eps), g in bd.groupby(["D", "N", "eps"]):
    o = g[g.method == "optimal"].iloc[0]; u = g[g.method == "stratified_uniform"].iloc[0]
    brow.append(f"{int(D)} & {nfmt(N)} & {eps:.2f} & {ih(o.median_r_hat):,} & {ih(u.median_r_hat):,} & {fmt(100 * (1 - o.median_r_hat / u.median_r_hat))} & {o.tolerance_attained:.3f} & {o.total_coverage:.3f}" + r" \\")
open(f"{OUT}/tab_studyB.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Study B: two-stage rule for the difficulty target with the worst-coordinate criterion, $r_1=1{,}000$, booklet design, 200 datasets per row. $\widehat r$ is the median selected size under the difficulty-optimal and uniform designs; saving is $1-\widehat r_{\mathrm{opt}}/\widehat r_{\mathrm{unif}}$. Attainment is the average over items of $\Pr(|\widetilde b_j-b_{Q,j}|\leq1.96\varepsilon)$ for the population penalized target, and total coverage is that of $\widetilde b_j\pm1.96(\widehat\nu_j^2/\widehat r+\widehat\sigma_j^2/N)^{1/2}$, both under the optimal design. Dataset-level MCSEs are at most 0.005.}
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
facts["B_total_cov_range"] = [float(B.total_coverage.min()), float(B.total_coverage.max())]
facts["B_mcse_max"] = float(max(B.tolerance_mcse.max(), B.total_coverage_mcse.max()))
bg = B[B.target == "guessing"]
facts["B_guess_rhat_opt"] = [float(bg[bg.method == "optimal"].median_r_hat.min()), float(bg[bg.method == "optimal"].median_r_hat.max())]
facts["B_guess_rhat_unif"] = [float(bg[bg.method == "stratified_uniform"].median_r_hat.min()), float(bg[bg.method == "stratified_uniform"].median_r_hat.max())]
facts["B_guess_attain_min"] = float(bg.tolerance_attained.min())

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
T = pd.concat([read_rds(f) for f in glob.glob(RES + "/output/studyC_twostage/cell_*/rep_*.rds")])
T["total"] = T.pilot_seconds + T.design_seconds + T.stage1_fit + T.stage1_sandwich + T.stage2_fit + T.final_variance
T = T.merge(C[["D", "N", "rep", "full_warm"]], on=["D", "N", "rep"])
T["sp"] = T.full_warm / T.total
ts = T[(T.criterion == "mean") & (T.eps == 0.04)].groupby(["D", "N"]).agg(r_hat=("r_hat", "median"), sp=("sp", "median"))
cg = C.groupby(["D", "N"]).median(numeric_only=True)
crow = []
for (D, N), g in cg.iterrows():
    crow.append(f"{int(D)} & {(11 ** int(D)):,} & {nfmt(N)} & {g.full_warm:,.1f} & {ih(g.passes)} & {fmt(g.sp_point)} & {ih(ts.loc[(D, N), 'r_hat']):,} & {fmt(ts.loc[(D, N), 'sp'])} & {fmt(g.sp_path)}" + r" \\")
open(f"{OUT}/tab_studyC.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Study C: medians over 20 datasets per row of the elapsed seconds and optimizer evaluations of the warm-started full-data fit, and of speedups relative to it. ``Fixed $r$'': pilot, score pass, probabilities and one difficulty-optimal fit with $r=10{,}000$, without variance estimation. ``Two-stage'': the two-stage rule with the average criterion, $\varepsilon=0.04$ and $r_1=1{,}000$; its time includes the pilot, score pass, probabilities, stage-one fit and sandwich, stage-two fit and final variance. ``Path'': the six specifications (the design point and five penalty or model variants) fitted on one subsample, including the pilot and score pass, versus the same six fitted to the full data; fits are started from the preceding fit of the same dimension on both sides. $N$ is the generated size; fits use $0.95N$ persons. Times are single 4-core jobs and are implementation-specific.}
\label{tab:studyC}
\begin{tabular}{rrlrrrrrr}
\toprule
 & & & \multicolumn{2}{c}{Full-data fit} & \multicolumn{4}{c}{Speedup}\\
\cmidrule(lr){4-5}\cmidrule(lr){6-9}
$D$ & Nodes & $N$ & Seconds & Evaluations & Fixed $r$ & $\widehat r$ & Two-stage & Path\\
\midrule
""" + "\n".join(crow) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
facts["C_point_max"] = float(cg.sp_point.max()); facts["C_path_max"] = float(cg.sp_path.max())
facts["C_point_byD_1e6"] = {int(D): float(cg.loc[(D, 1e6)].sp_point) for D in (1, 2, 3)}
facts["C_path_byD_1e6"] = {int(D): float(cg.loc[(D, 1e6)].sp_path) for D in (1, 2, 3)}
facts["C_ts_byD_1e6"] = {int(D): float(ts.loc[(D, 1e6)].sp) for D in (1, 2, 3)}
facts["C_ts_byD_1e5"] = {int(D): float(ts.loc[(D, 1e5)].sp) for D in (1, 2, 3)}
facts["C_passes_range"] = [float(C.passes.min()), float(C.passes.max())]
facts["C_score_over_eval"] = None

# two-stage variants (supplement)
tv = T.groupby(["criterion", "eps", "D", "N"]).agg(r_hat=("r_hat", "median"), s1=("stage1_fit", "median"),
     sw=("stage1_sandwich", "median"), s2=("stage2_fit", "median"), fv=("final_variance", "median"),
     tot=("total", "median"), sp=("sp", "median")).reset_index()
trow = [f"{r.criterion} & {r.eps:.2f} & {int(r.D)} & {nfmt(r.N)} & {ih(r.r_hat):,} & {fmt(r.s2)} & {fmt(r.fv)} & {fmt(r.tot)} & {fmt(r.sp)}" + r" \\" for _, r in tv.iterrows()]
open(f"{OUT}/tab_studyC_twostage.tex", "w").write(r"""\begin{longtable}{lrrlrrrrr}
\caption{Study C: two-stage rule by size criterion and tolerance (medians over 20 datasets). Stage-two fit and final-variance seconds are shown separately; the final variance reuses the stage-one Hessian. Total includes the pilot, score pass, probabilities, stage-one fit and sandwich, stage-two fit and final variance. Speedup is relative to the warm-started full-data fit.}\label{tab:s-twostage}\\
\toprule
Criterion & $\varepsilon$ & $D$ & $N$ & $\widehat r$ & Stage 2 (s) & Variance (s) & Total (s) & Speedup\\
\midrule
\endfirsthead
\toprule
Criterion & $\varepsilon$ & $D$ & $N$ & $\widehat r$ & Stage 2 (s) & Variance (s) & Total (s) & Speedup\\
\midrule
\endhead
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
panels = [("Fixed $r$", lambda D: cg.loc[D].sp_point), ("Two-stage, $\\varepsilon=0.04$", lambda D: ts.loc[D].sp),
          ("Six-fit path", lambda D: cg.loc[D].sp_path)]
Ns = np.array([1e5, 5e5, 1e6])
for ax, (title, getter) in zip(axes, panels):
    for D, col, mk in [(1, blue, "o"), (2, orange, "s"), (3, aqua, "^")]:
        y = getter(D).reindex(Ns).values
        ax.plot(Ns, y, color=col, lw=2, marker=mk, ms=6, mec="white", mew=1.2, zorder=3)
        dy = {1: -5, 2: 0, 3: 5}[D] if title.startswith("Six") else 0
        ax.annotate(f"$D={D}$", (Ns[-1], y[-1]), xytext=(4, dy), textcoords="offset points", va="center",
                    fontsize=8, color=ink)
    ax.axhline(1, color=ink2, lw=0.6, ls=(0, (3, 3)))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xticks(Ns); ax.set_xticklabels(["$10^5$", "$5\\times10^5$", "$10^6$"])
    ax.set_xlim(7e4, 2.2e6)
    ax.grid(True, which="major", color=grid, lw=0.5); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.set_title(title, fontsize=9, color=ink); ax.set_xlabel("$N$")
axes[0].set_ylabel("Speedup over full-data fit")
axes[0].set_yticks([1, 2, 5, 10, 20, 50]); axes[0].set_yticklabels(["1", "2", "5", "10", "20", "50"])
fig.tight_layout(w_pad=1.2)
fig.savefig(f"{OUT}/fig_speedup.pdf"); fig.savefig(f"{OUT}/fig_speedup.png", dpi=160)

json.dump(facts, open(f"{OUT}/facts.json", "w"), indent=1, default=float)
print(json.dumps(facts, indent=1, default=float))

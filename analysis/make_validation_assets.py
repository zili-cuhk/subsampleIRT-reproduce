"""Tables and facts for the validation of the implemented approximations
(two-stage inference, quadrature refinement, curvature and normalization,
stress test, agreement with mirt).

    RESULTS_DIR=<dir containing output/validation> ASSETS_DIR=<out> python3 make_validation_assets.py
"""
import glob, json, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rds import read_rds

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.environ.get("RESULTS_DIR", os.path.join(_ROOT, "results"))
A = os.environ.get("ASSETS_DIR", os.path.join(_ROOT, "results", "assets"))
V = f"{R}/output/validation"
Z = 1.959963984540054
facts = {}
f1 = lambda x: f"{x:.1f}"; f2 = lambda x: f"{x:.2f}"; f3 = lambda x: f"{x:.3f}"
def fint(x): return f"{int(round(x)):,}"
def sci(x):
    m, e = f"{x:.1e}".split("e"); return f"{m}\\times10^{{{int(e)}}}"
def num(x, d=4):
    return f"{x:.{d}f}"

# ---------------------------------------------------------------- two-stage
rows = []
for f in sorted(glob.glob(f"{V}/twostage/*.rds")):
    x = read_rds(f); d = x["draws"].copy()
    d["D"] = int(x["cell"]["D"][0]); d["N"] = int(x["cell"]["N"][0])
    d["r1"] = int(x["r1"][0]); d["ds"] = int(x["dataset"][0]); rows.append(d)
ts = pd.concat(rows)
assert (ts.N == 10**6).all()
facts["ts_failed"] = str(int(ts.failed.sum()))
facts["ts_ndraws"] = str(int(ts.groupby(["D", "r1", "criterion", "ds"]).size().iloc[0]))
lines = []
g = ts.groupby(["D", "r1", "criterion"])
for (D, r1, crit), x in g:
    cov_ds = x.groupby("ds").coverage.mean()
    lines.append(" & ".join([
        str(D), fint(r1), "worst" if crit == "max" else "average",
        f"{fint(x.r_hat.median())} [{fint(x.r_hat.min())}, {fint(x.r_hat.max())}]",
        f"{f3(x.coverage.mean())} [{f3(cov_ds.min())}, {f3(cov_ds.max())}]",
        f2(x.all_covered.mean()), f3(x.within_tol.mean()), f2(x.all_within_tol.mean()),
        f"{f2(x.max_se_over_eps.median())} ({f2(x.max_se_over_eps.max())})",
        f"{f2(x.mean_se_over_eps.median())} ({f2(x.mean_se_over_eps.max())})"]) + r" \\")
tab = r"""\begin{table}[ht]
\centering
\caption{Two-stage rule as implemented in Study~C (final sandwich with the stage-one Hessian as bread), $N=10^6$ cells of Study~C, $\varepsilon=0.04$ for difficulty, five datasets per row and %s nested draw streams per dataset; both criteria use the same stream. ``Coverage'' is the pointwise coverage of conditional 95\%% intervals for the full-data estimate, averaged over items and draws (range of dataset averages in brackets); ``All'' is the proportion of draws in which every item was covered. ``Within'' is the proportion of item estimates within $1.96\varepsilon$ of the full-data estimate, and ``All within'' the proportion of draws in which every item was. The last two columns give the median (maximum) over draws of the largest and of the average estimated standard error, divided by $\varepsilon$.}
\label{tab:s-val-twostage}
\resizebox{\textwidth}{!}{%%
\begin{tabular}{rrllcccccc}
\toprule
$D$ & $r_1$ & Criterion & $\widehat r$ median [range] & Coverage & All & Within & All within & $\max_k\widehat\nu_k/\varepsilon$ & $\bar\nu/\varepsilon$\\
\midrule
%s
\bottomrule
\end{tabular}}
\end{table}
""" % (facts["ts_ndraws"], "\n".join(lines))
open(f"{A}/tab_val_twostage.tex", "w").write(tab)
cov = ts.groupby(["D", "r1", "criterion"]).coverage.mean()
facts["ts_cov_lo"] = f3(cov.min()); facts["ts_cov_hi"] = f3(cov.max())
covds = ts.groupby(["D", "r1", "criterion", "ds"]).coverage.mean()
facts["ts_covds_lo"] = f3(covds.min()); facts["ts_covds_hi"] = f3(covds.max())
allc = ts.groupby(["D", "r1", "criterion"]).all_covered.mean()
facts["ts_all_lo"] = f2(allc.min()); facts["ts_all_hi"] = f2(allc.max())
m = ts[ts.criterion == "mean"].groupby(["D", "r1"])
facts["ts_mean_se_med_lo"] = f2(m.mean_se_over_eps.median().min()); facts["ts_mean_se_med_hi"] = f2(m.mean_se_over_eps.median().max())
facts["ts_mean_se_max"] = f2(ts[ts.criterion == "mean"].mean_se_over_eps.max())
facts["ts_mean_within_lo"] = f3(m.within_tol.mean().min()); facts["ts_mean_within_hi"] = f3(m.within_tol.mean().max())
w = ts[ts.criterion == "max"].groupby(["D", "r1"])
facts["ts_max_se_med_lo"] = f2(w.max_se_over_eps.median().min()); facts["ts_max_se_med_hi"] = f2(w.max_se_over_eps.median().max())
facts["ts_max_se_max"] = f2(ts[ts.criterion == "max"].max_se_over_eps.max())
facts["ts_max_allwithin_lo"] = f2(w.all_within_tol.mean().min()); facts["ts_max_allwithin_hi"] = f2(w.all_within_tol.mean().max())
facts["ts_max_within_lo"] = f3(w.within_tol.mean().min()); facts["ts_max_within_hi"] = f3(w.within_tol.mean().max())
facts["ts_max_se_gt15"] = f"{100 * (ts[ts.criterion == 'max'].max_se_over_eps > 1.5).mean():.1f}"
d2 = ts[(ts.D == 2) & (ts.criterion == "max")].groupby("r1").max_se_over_eps
facts["ts_r1_500_max"] = f2(d2.max()[500]); facts["ts_r1_2000_max"] = f2(d2.max()[2000])
facts["ts_r1_500_q90"] = f2(d2.quantile(0.9)[500]); facts["ts_r1_2000_q90"] = f2(d2.quantile(0.9)[2000])
rm = ts[ts.criterion == "mean"].groupby(["D", "r1"]).r_hat.median()
facts["ts_rhat_mean_lo"] = fint(rm.min()); facts["ts_rhat_mean_hi"] = fint(rm.max())
rw = ts[ts.criterion == "max"].groupby(["D", "r1"]).r_hat.median()
facts["ts_rhat_max_lo"] = fint(rw.min()); facts["ts_rhat_max_hi"] = fint(rw.max())
facts["ts_rhat_max_max"] = fint(ts[ts.criterion == "max"].r_hat.max())
facts["ts_mineig"] = sci(ts.min_eig_bread.min())
it = []
for f in sorted(glob.glob(f"{V}/twostage/*.rds")):
    x = read_rds(f); d = x["items"].copy()
    d["D"] = int(x["cell"]["D"][0]); d["r1"] = int(x["r1"][0]); it.append(d)
it = pd.concat(it); it["free"] = ((it["item"] - 1) % 12 + 1) <= 8      # first 8 items per dimension
big = it[it.se > 2 * 0.04]
w2 = it[it.criterion == "max"].groupby("r1").apply(lambda x: (x.se > 0.08).mean())
facts["ts_big_pct_r1_500"] = f"{100 * w2[500]:.2f}"; facts["ts_big_pct_r1_1000"] = f"{100 * w2[1000]:.2f}"; facts["ts_big_pct_r1_2000"] = f"{100 * w2[2000]:.2f}"
facts["ts_big_free_pct"] = f"{100 * big.free.mean():.0f}"
facts["ts_big_cov"] = f3((np.abs(big.error) <= Z * big.se).mean())
sr = it.groupby(["D", "r1", "criterion", "item"]).apply(lambda x: x.se.median() / np.sqrt(np.mean(x.error ** 2)))
facts["ts_se_rmse_lo"] = f2(sr.min()); facts["ts_se_rmse_hi"] = f2(sr.max()); facts["ts_se_rmse_med"] = f2(sr.median())
assert (ts.stage1_converged == 1).all() and (ts.final_converged == 1).all()
assert ts.stage1_contacts.max() == 0 and ts.final_contacts.max() == 0
facts["ts_pg_max"] = sci(ts.final_pg.max())

# ---------------------------------------------------------------- quadrature
q = []
for f in sorted(glob.glob(f"{V}/quadrature/sim_*.rds")):
    x = read_rds(f); d = x["diff"].copy(); d["D"] = int(x["D"][0]); d["fine"] = int(x["nodes"][1])
    d["conv"] = bool(np.all(x["converged"] == 1)); d["cont"] = float(np.max(x["contacts"])); q.append(d)
q = pd.concat(q); assert q.conv.all() and q.cont.max() == 0
t = read_rds(f"{V}/quadrature/timss_G4.rds")
assert np.all(t["converged"] == 1) and np.max(t["contacts"]) == 0
fam = ["difficulty", "discrimination", "guessing", "correlation"]
lab = {"difficulty": "$b$", "discrimination": "$a$", "guessing": "$c$", "correlation": "$\\rho$", "mean": "$\\mu$"}
lines = []
for D, x in q.groupby("D"):
    cells = []
    for fm in fam + ["mean"]:
        y = x[x.family == fm]
        cells.append("--" if y.empty else f"{1e3 * y.max_abs.max():.2f} ({1e3 * y.rms.max():.2f})")
    lines.append(f"Study~A, $D={D}$ & 11 vs {int(x.fine.iloc[0])} & 5 & " + " & ".join(cells) + r" \\")
td = t["diff"].set_index("family")
cells = [f"{1e3 * td.loc[fm, 'max_abs']:.2f} ({1e3 * td.loc[fm, 'rms']:.2f})" for fm in fam + ["mean"]]
lines.append(f"TIMSS grade 4, 5 countries & 11 vs 21 & 1 & " + " & ".join(cells) + r" \\")
tab = r"""\begin{table}[ht]
\centering
\caption{Quadrature refinement at fixed optimizer settings: largest absolute difference (largest root mean square difference over coordinates in parentheses), in units of $10^{-3}$, between the full-data estimates with 11 Gauss--Hermite nodes per dimension and with a finer rule started at the 11-node estimate, on the target scale. Study~A rows use the booklet cells ($N=50{,}000$); the TIMSS row uses the five smallest grade~4 countries (%s students, %s items) with sum-to-zero country means. For comparison, the tolerance in Studies~B and~C is $\varepsilon=0.02$ or $0.04$ ($20$ or $40$ in these units) on the difficulty scale.}
\label{tab:s-val-quad}
\resizebox{\textwidth}{!}{%%
\begin{tabular}{llrccccc}
\toprule
Data & Nodes & Datasets & $b$ & $a$ & $c$ & $\rho$ & $\mu$\\
\midrule
%s
\bottomrule
\end{tabular}}
\end{table}
""" % (fint(t["N"][0]), str(int(t["J"][0])), "\n".join(lines))
open(f"{A}/tab_val_quad.tex", "w").write(tab)
qi = q[q.family.isin(["difficulty", "discrimination"])]
facts["quad_sim_item_max"] = num(qi.max_abs.max()); facts["quad_sim_b_max"] = num(q[q.family == "difficulty"].max_abs.max())
facts["quad_sim_a_max"] = num(q[q.family == "discrimination"].max_abs.max())
facts["quad_sim_c_max"] = sci(q[q.family == "guessing"].max_abs.max())
facts["quad_sim_rho_max"] = sci(q[q.family == "correlation"].max_abs.max())
facts["quad_sim_pct_eps"] = f"{100 * qi.max_abs.max() / 0.04:.0f}"
for fm, k in [("difficulty", "b"), ("discrimination", "a"), ("correlation", "rho"), ("mean", "mu"), ("guessing", "c")]:
    facts[f"quad_timss_{k}_max"] = f3(td.loc[fm, "max_abs"]); facts[f"quad_timss_{k}_rms"] = f3(td.loc[fm, "rms"])
facts["quad_timss_N"] = fint(t["N"][0]); facts["quad_timss_J"] = str(int(t["J"][0]))
facts["quad_timss_sec"] = f"{t['seconds'][0]:.0f} and {t['seconds'][1]:.0f}"

# ---------------------------------------------------------------- curvature and normalization
C = []; Dr = []; M = []
for f in sorted(glob.glob(f"{V}/curvature/*.rds")):
    x = read_rds(f); s = x["setting"][0] if isinstance(x["setting"], list) else x["setting"]; ds = int(x["dataset"][0])
    c = x["criteria"].copy(); c["setting"] = s; c["ds"] = ds; C.append(c)
    d = x["draws"].copy(); d["setting"] = s; d["ds"] = ds; Dr.append(d)
    M.append(dict(setting=s, ds=ds, t_opg=x["seconds"][0], t_hes=x["seconds"][1], eH0=x["min_eig"][0],
                  eH=x["min_eig"][1], eOPG=x["min_eig"][2], gpen=x["grad_penalty_norm"][0],
                  fc=x["full_converged"][0], pc=x["pilot_converged"][0]))
C = pd.concat(C); Dr = pd.concat(Dr); M = pd.DataFrame(M)
assert (M.fc == 1).all() and (M.pc == 1).all()
assert (Dr.conv_fixed.dropna() == 1).all() and (Dr.conv_sn.dropna() == 1).all() and Dr.contacts.max() == 0
mm = Dr.groupby(["setting", "target", "design", "ds"])[["mse_fixed", "mse_sn"]].mean().reset_index()
pf = mm.pivot_table(index=["setting", "target", "ds"], columns="design", values="mse_fixed")
ps = mm.pivot_table(index=["setting", "target", "ds"], columns="design", values="mse_sn")
names = {"eq": "Equal weights", "wt": "Log-normal weights", "pen": "Penalty $\\lambda_c=0.020$"}
def rng(s): return f"{f2(s.mean())} [{f2(s.min())}, {f2(s.max())}]"
def rng3(s): return f"{f3(s.mean())} [{f3(s.min())}, {f3(s.max())}]"
lines = []
for st in ["eq", "wt", "pen"]:
    for tg in ["difficulty", "joint"]:
        c = C[(C.setting == st) & (C.target == tg)].pivot_table(index="ds", columns="design", values="fixed_ratio")
        p = pf.loc[(st, tg)]; s2 = ps.loc[(st, tg)]
        lines.append(" & ".join([names[st], tg.capitalize(),
                                 rng3(c.opg), rng3(c.hessian), f2(c.stratified.mean()),
                                 rng(p.opg / p.stratified), rng(p.hessian / p.opg),
                                 rng3(s2.opg / p.opg), rng(s2.sn_design / p.opg)]) + r" \\")
tab = r"""\begin{table}[ht]
\centering
\caption{Working curvature and normalization ($D=2$, $N=50{,}000$, booklet design, $r_0=2{,}000$, $r=5{,}000$; five datasets per setting, %s common-seed draws per dataset; mean [range] over datasets). Criterion ratios divide the fixed-normalization criterion $\operatorname{tr}\Sigma_s(\pi)$, evaluated with oracle influence vectors (full-data Hessian at the full-data estimate), by its value at the oracle probabilities; OPG and Hessian designs are computed from the pilot. MSE ratios are ratios of realized target MSEs relative to the full-data estimate: OPG design over stratified uniform, Hessian over OPG design, self-normalized over fixed normalization on the same OPG draws, and the self-normalized estimator with its own trace-optimal design (penalty-centered scores) over the fixed-normalization estimator with the OPG design.}
\label{tab:s-val-curv}
\resizebox{\textwidth}{!}{%%
\begin{tabular}{llccccccc}
\toprule
& & \multicolumn{3}{c}{Criterion / oracle} & \multicolumn{4}{c}{Realized MSE ratio}\\
\cmidrule(lr){3-5}\cmidrule(lr){6-9}
Setting & Target & OPG & Hessian & Stratified & OPG/stratified & Hessian/OPG & SN/fixed & SN design/fixed\\
\midrule
%s
\bottomrule
\end{tabular}}
\end{table}
""" % (str(int(Dr.groupby(["setting", "target", "design", "ds"]).size().iloc[0])), "\n".join(lines))
open(f"{A}/tab_val_curv.tex", "w").write(tab)
cr = C[C.design.isin(["opg", "hessian"])].groupby("design").fixed_ratio
facts["curv_opg_lo"] = f3(cr.min()["opg"]); facts["curv_opg_hi"] = f3(cr.max()["opg"])
facts["curv_hes_lo"] = f3(cr.min()["hessian"]); facts["curv_hes_hi"] = f3(cr.max()["hessian"])
ho = (pf.hessian / pf.opg).groupby(level=[0, 1]).mean()
facts["curv_hes_opg_mse_lo"] = f2(ho.min()); facts["curv_hes_opg_mse_hi"] = f2(ho.max())
facts["curv_t_opg_lo"] = f1(M.t_opg.min()); facts["curv_t_opg_hi"] = f1(M.t_opg.max())
facts["curv_t_hes_lo"] = f"{M.t_hes.min():.0f}"; facts["curv_t_hes_hi"] = f"{M.t_hes.max():.0f}"
facts["curv_neg_H0"] = str(int((M.eH0 <= 0).sum())); facts["curv_ndatasets"] = str(len(M))
facts["curv_eH0_min"] = sci(M.eH0.min()); facts["curv_eH_min"] = sci(M.eH.min()); facts["curv_eOPG_min"] = sci(M.eOPG.min())
facts["curv_gpen_lo"] = f"{M.gpen.min():.4f}"; facts["curv_gpen_hi"] = f"{M.gpen.max():.4f}"
sn = (ps.opg / pf.opg); facts["curv_sn_same_lo"] = f3(sn.min()); facts["curv_sn_same_hi"] = f3(sn.max())
snd = (ps.sn_design / pf.opg).groupby(level=[0, 1]).mean()
facts["curv_sn_design_lo"] = f2(snd.min()); facts["curv_sn_design_hi"] = f2(snd.max())
snd_ds = ps.sn_design / pf.opg
facts["curv_sn_design_ds_lo"] = f2(snd_ds.min()); facts["curv_sn_design_ds_hi"] = f2(snd_ds.max())
os_ = (pf.opg / pf.stratified).groupby(level=[0, 1]).mean()
facts["curv_opg_strat_eq_lo"] = f2(os_.loc[["eq", "pen"]].min()); facts["curv_opg_strat_eq_hi"] = f2(os_.loc[["eq", "pen"]].max())
facts["curv_opg_strat_wt_lo"] = f2(os_.loc["wt"].min()); facts["curv_opg_strat_wt_hi"] = f2(os_.loc["wt"].max())
ratio_sn = C[C.design == "opg"]; facts["curv_crit_sn_fixed_maxdiff"] = sci((ratio_sn.sn_ratio - ratio_sn.fixed_ratio).abs().max())

# ---------------------------------------------------------------- stress test
L = []; I = []; F = []; P = []
for v in ["a", "b", "sens"]:
    for f in sorted(glob.glob(f"{V}/stress/{v}/*.rds")):
        x = read_rds(f); rep = int(x["rep"][0]); assert "failed" not in x, f
        for nm, lst in [("loss", L), ("fits", F), ("planning", P)]:
            d = x[nm].copy(); d["variant"] = v; d["rep"] = rep; lst.append(d)
        if x["inference"] is not None:
            d = x["inference"].copy(); d["variant"] = v; d["rep"] = rep; I.append(d)
L = pd.concat(L); I = pd.concat(I); F = pd.concat(F); P = pd.concat(P)
F["kind"] = F.stage.str.split().str[0]
facts["st_nfits"] = fint(len(F)); facts["st_nonconv"] = str(int((F.converged != 1).sum()))
cont = F[F.contacts > 0]
facts["st_contacts"] = str(len(cont)); facts["st_contact_kinds"] = ", ".join(sorted(cont.kind.unique()))
facts["st_npilot"] = fint((F.kind == "pilot").sum()); facts["st_nfull"] = fint((F.kind == "full").sum()); facts["st_nfinal"] = fint((F.kind == "final").sum())
facts["st_pg_max"] = sci(F.pg.max())
p = L.pivot_table(index=["variant", "setting", "r0", "lb", "r", "rep", "family"], columns="method", values="mse").reset_index()
from scipy.stats import t as t_dist


def ratio_ci(a, b):
    """mean(b)/mean(a) with a 95% delta-method t interval, paired by dataset."""
    a = np.asarray(a, float); b = np.asarray(b, float); n = len(a)
    R = b.mean() / a.mean(); g = (b - R * a) / a.mean()
    h = t_dist.ppf(0.975, n - 1) * g.std(ddof=1) / np.sqrt(n)
    return R, R - h, R + h


own = []
for (v, s, r0, lb, r), g in p.groupby(["variant", "setting", "r0", "lb", "r"]):
    row = dict(variant=v, r0=r0, lb=lb, r=r)
    for tg in ["difficulty", "guessing", "correlation", "joint"]:
        gg = g[g.family == tg]; a = gg[tg].values; b = gg.stratified_uniform.values; n = len(a)
        row[tg] = ratio_ci(b, a)
    row["n"] = n; own.append(row)
own = pd.DataFrame(own)
desc = {("a", 2000, 0.10): "(a) $r_0=2{,}000$, $\\underline\\pi=0.10/N$", ("b", 2000, 0.10): "(b) $r_0=2{,}000$, $\\underline\\pi=0.10/N$",
        ("sens", 1000, 0.10): "(a) $r_0=1{,}000$", ("sens", 5000, 0.10): "(a) $r_0=5{,}000$",
        ("sens", 2000, 0.01): "(a) $\\underline\\pi=0.01/N$", ("sens", 2000, 0.50): "(a) $\\underline\\pi=0.50/N$"}
lines = []
for _, row in own.iterrows():
    key = (row.variant, int(row.r0), round(float(row.lb), 2))
    cells = [f"{f2(row[t][0])} [{f2(row[t][1])}, {f2(row[t][2])}]" for t in ["difficulty", "guessing", "correlation", "joint"]]
    lines.append(f"{desc[key]} & {fint(row.r)} & {int(row.n)} & " + " & ".join(cells) + r" \\")
I["cov"] = np.abs(I.error) <= Z * I.se
covt = I.groupby(["variant", "r", "method", "family"])["cov"].mean().unstack("family")
covl = []
for (v, r, mth), x in covt.iterrows():
    covl.append(f"({v}) & {fint(r)} & {'joint' if mth == 'joint' else 'stratified uniform'} & " +
                " & ".join(f3(x[fm]) for fm in ["difficulty", "discrimination", "guessing", "correlation"]) + r" \\")
tab = r"""\begin{table}[ht]
\centering
\caption{Sensitivity analysis ($D=2$, $N=50{,}000$, three booklets, log-normal base weights). Variant (a): item parameters drawn independently for each dataset, 12 items per dimension, normal abilities with correlation 0.5; variant (b): 6 items per dimension, correlation 0.3 and skewed abilities; the sensitivity rows reuse the first 50 datasets of (a) and change one factor at a time. Upper panel: ratio of mean losses for the target used to construct each design, relative to stratified uniform sampling, with a 95\%% delta-method interval over datasets in brackets. Lower panel: pointwise coverage of conditional 95\%% intervals for the full-data estimate, averaged over coordinates and datasets.}
\label{tab:s-val-stress}
\resizebox{\textwidth}{!}{%%
\begin{tabular}{lrrcccc}
\toprule
Setting & $r$ & Datasets & Difficulty & Guessing & Correlation & Joint\\
\midrule
%s
\midrule
Variant & $r$ & Design & Difficulty & Discrimination & Guessing & Correlation\\
\midrule
%s
\bottomrule
\end{tabular}}
\end{table}
""" % ("\n".join(lines), "\n".join(covl))
open(f"{A}/tab_val_stress.tex", "w").write(tab)
main = own[own.variant != "sens"]
for tg in ["difficulty", "guessing", "correlation", "joint"]:
    vals = np.array([x[0] for x in main[tg]]); his = np.array([x[2] for x in main[tg]])
    facts[f"st_{tg}_lo"] = f2(vals.min()); facts[f"st_{tg}_hi"] = f2(vals.max()); facts[f"st_{tg}_cihi"] = f2(his.max())
allown = np.array([x[0] for t in ["difficulty", "guessing", "correlation", "joint"] for x in own[t]])
allhi = np.array([x[2] for t in ["difficulty", "guessing", "correlation", "joint"] for x in own[t]])
facts["st_own_lo"] = f2(allown.min()); facts["st_own_hi"] = f2(allown.max()); facts["st_own_cihi"] = f2(allhi.max())
sens = own[own.variant == "sens"]
facts["st_sens_joint_lo"] = f2(min(x[0] for x in sens.joint)); facts["st_sens_joint_hi"] = f2(max(x[0] for x in sens.joint))
facts["st_sens_diff_lo"] = f2(min(x[0] for x in sens.difficulty)); facts["st_sens_diff_hi"] = f2(max(x[0] for x in sens.difficulty))
cr = p[(p.variant != "sens")].groupby(["variant", "r", "family"])[["correlation", "stratified_uniform", "guessing"]].mean()
item = cr.loc[(slice(None), slice(None), ["difficulty", "discrimination", "guessing"]), :]
inc = item.correlation / item.stratified_uniform
facts["st_corr_item_lo"] = f"{100 * (inc.min() - 1):.0f}"; facts["st_corr_item_hi"] = f"{100 * (inc.max() - 1):.0f}"
inc2 = inc.loc[(slice(None), slice(None), ["difficulty", "discrimination"])]
facts["st_corr_ba_lo"] = f"{100 * (inc2.min() - 1):.0f}"; facts["st_corr_ba_hi"] = f"{100 * (inc2.max() - 1):.0f}"
cc = cr.correlation.loc[(slice(None), slice(None), "correlation")] / cr.stratified_uniform.loc[(slice(None), slice(None), "correlation")]
facts["st_corr_real_lo"] = f2(cc.min()); facts["st_corr_real_hi"] = f2(cc.max())
facts["st_cov_lo"] = f3(covt.min().min()); facts["st_cov_hi"] = f3(covt.max().max())
covi = covt[["difficulty", "discrimination", "guessing"]]
facts["st_cov_item_lo"] = f3(covi.min().min()); facts["st_cov_item_hi"] = f3(covi.max().max())
facts["st_unif"] = f"{p[p.family == 'joint'].uniform.mean() / p[p.family == 'joint'].stratified_uniform.mean():.2f}"
P["pr"] = P.opt / P.strat
pm = P[P.variant != "sens"].groupby(["variant", "target"]).pr.mean()
facts["st_pred"] = {f"{v}_{t}": f2(val) for (v, t), val in pm.items()}
facts["st_pred_corr_lo"] = f2(pm.loc[(slice(None), "correlation")].min()); facts["st_pred_corr_hi"] = f2(pm.loc[(slice(None), "correlation")].max())
facts["st_mineig"] = sci(I.min_eig_bread.min())

# ---------------------------------------------------------------- agreement with mirt
ma_dir = f"{V}/mirt_agreement"
if os.path.isdir(ma_dir) and glob.glob(f"{ma_dir}/cell_*.rds"):
    lines = []; fx = []; dv = []; acc = {}
    for f in sorted(glob.glob(f"{ma_dir}/cell_*.rds")):
        x = read_rds(f); D = int(x["D"][0]); n = int(x["n"][0])
        a = x["fixed"].copy(); a["D"] = D; fx.append(a)
        d = x["derivative"].copy(); d["D"] = D; dv.append(d)
        acc[D] = x["accuracy"].set_index("family")
        facts[f"ma_D{D}_item_max"] = f3(acc[D].loc[["difficulty", "discrimination", "guessing"], "max_abs"].max())
        facts[f"ma_D{D}_mirt_iter"] = str(int(x["mirt_iterations"][0]))
        facts[f"ma_D{D}_mirt_conv"] = "yes" if x["mirt_converged"][0] == 1 else "no"
        facts[f"ma_D{D}_mirt_sec"] = f1(x["mirt_seconds"][0]); facts[f"ma_D{D}_ours_sec"] = f1(x["ours_seconds"][0])
        facts[f"ma_D{D}_gap"] = sci(x["objective_ours_at_mirt"][0] - x["objective_ours"][0])
        facts[f"ma_D{D}_gap_sum"] = f2(n * (x["objective_ours_at_mirt"][0] - x["objective_ours"][0]))
        facts[f"ma_D{D}_nodes"] = f"{int(x['quadpts'][0])} / {int(x['quadpts'][1])}"
        facts["ma_version"] = x["mirt_version"][0]; facts["ma_n"] = fint(n)
        fams = ["difficulty", "discrimination", "guessing", "correlation"]
        cells = [num(acc[D].loc[fm, "max_abs"]) if fm in acc[D].index else "--" for fm in fams]
        ex = f"$^{D}$" if D > 1 else ""
        lines.append(f"{D} & {int(x['quadpts'][0])}{ex} / {int(x['quadpts'][1])}{ex} & "
                     f"{facts[f'ma_D{D}_mirt_iter']} & {facts[f'ma_D{D}_mirt_sec']} & " + " & ".join(cells) +
                     f" & ${facts[f'ma_D{D}_gap']}$ \\\\")
    fx = pd.concat(fx); dv = pd.concat(dv)
    fx["ll_gap"] = (fx.ours_loglik_diff - fx.mirt_loglik_diff).abs()
    fx["pen_gap"] = (fx.ours_diff - fx.mirt_diff).abs()
    facts["ma_ll_gap"] = sci(fx.ll_gap.max()); facts["ma_pen_gap"] = sci(fx.pen_gap.max())
    facts["ma_diff_lo"] = f1(fx.ours_diff.abs().min()); facts["ma_diff_hi"] = f1(fx.ours_diff.abs().max())
    facts["ma_rel_gap"] = sci((fx.pen_gap / fx.ours_diff.abs()).max())
    dv["rel"] = (dv.ours - dv.mirt).abs() / dv.ours.abs()
    facts["ma_deriv_rel"] = sci(dv.rel.max()); facts["ma_deriv_abs"] = sci((dv.ours - dv.mirt).abs().max())
    facts["ma_deriv_lo"] = f1(dv.ours.abs().min()); facts["ma_deriv_hi"] = f1(dv.ours.abs().max())
    tab = r"""\begin{table}[ht]
\centering
\caption{Agreement with mirt %s at common numerical accuracy (first Study~C dataset with $N=10^5$; %s training persons). mirt EM used rectangular quadrature and \texttt{TOL}$\,=10^{-8}$; our fit used a Gauss--Hermite rule; nodes are given as ours / mirt. Differences are the largest absolute differences between the two estimates on the target scale; ``Gap'' is our criterion at mirt\textquoteright s estimate minus its value at our estimate, per person.}
\label{tab:s-val-mirt}
\begin{tabular}{rlrrccccc}
\toprule
$D$ & Nodes & Iterations & mirt (s) & $|\Delta b|$ & $|\Delta a|$ & $|\Delta c|$ & $|\Delta\rho|$ & Gap\\
\midrule
%s
\bottomrule
\end{tabular}
\end{table}
""" % (facts["ma_version"], facts["ma_n"], "\n".join(lines))
    open(f"{A}/tab_val_mirt.tex", "w").write(tab)

json.dump(facts, open(f"{A}/validation_facts.json", "w"), indent=1)
print(json.dumps(facts, indent=1))

import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = _os.environ.get("RESULTS_DIR", _os.path.join(_ROOT, "results"))      # packaged results; set RESULTS_DIR=. after a rerun
ASSETS = _os.environ.get("ASSETS_DIR", _os.path.join(_ROOT, "results", "assets"))
_sys.path.insert(0, _os.path.join(_ROOT, "analysis"))

import sys, glob, json, numpy as np, pandas as pd
import rds
from scipy import stats
base = RES + '/output/timss'; A = ASSETS
fams = ['difficulty', 'discrimination', 'guessing', 'correlation', 'mean', 'joint']
rows = [('uniform', 'Uniform'), ('difficulty', 'Difficulty'), ('guessing', 'Guessing'),
        ('correlation', 'Correlation'), ('mean', 'Country means'), ('joint', 'Joint')]
def ih(x, d=0):  # round half up
    q = 10 ** d; return np.floor(x * q + 0.5) / q
facts = {}; allred = {}
for g in ['G4', 'G8']:
    d = f'{base}/{g}_sumzero'
    S = rds.read_rds(f'{d}/full_summary.rds'); warm = rds.read_rds(f'{d}/full_warm.rds')
    reps = [rds.read_rds(p) for p in sorted(glob.glob(f'{d}/rep_*.rds'))]
    L = pd.concat([r['loss'] for r in reps]); I = pd.concat([r['inference'] for r in reps])
    W = L.pivot_table(index=['rep', 'method'], columns='family', values='mse').reset_index()
    ref = W[W.method == 'stratified_uniform'].set_index('rep')[fams]
    red, lo, hi, geo = {}, {}, {}, {}
    for m, _ in rows:
        X = W[W.method == m].set_index('rep')[fams]
        R = X.mean() / ref.mean()                       # ratio of mean losses (arithmetic MSE)
        lin = (X - ref * R) / ref.mean()                # linearization of the ratio over paired reps
        se = lin.std(ddof=1) / np.sqrt(len(X)); t = stats.t.ppf(.975, len(X) - 1)
        red[m] = 100 * (1 - R); lo[m] = 100 * (1 - (R + t * se)); hi[m] = 100 * (1 - (R - t * se))
        geo[m] = 100 * (1 - np.exp(np.log(X / ref).mean()))
    allred[g] = (red, lo, hi, geo)
    pl = {k: np.array([r['planning'][k] for r in reps]) for k in reps[0]['planning']}
    pred = {k: float(np.median(100 * (1 - a[:, 0] / a[:, 1]))) for k, a in pl.items()}
    refmse = W[W.method == 'stratified_uniform'][fams].mean()
    # table
    sym = {'difficulty': '$b$', 'discrimination': '$a$', 'guessing': '$c$', 'correlation': r'$\rho$', 'mean': r'$\mu$', 'joint': 'Joint'}
    def sci(v):
        m, e = f'{v:.2e}'.split('e'); return f'${m}\\times10^{{{int(e)}}}$'
    lines = [r'\begin{table}[t]', r'\centering',
             (r'\caption{TIMSS 2023 grade~%s: percentage reduction in mean squared approximation error relative to country-stratified uniform sampling, $100(1-\bar L_D/\bar L_U)$ with $\bar L$ the mean over 30 paired repetitions of the per-repetition MSE of a parameter family ($r=30{,}000$; negative values are increases). The target of each design is in bold; ``Own\textquoteright\textquoteright\ gives the paired 95\%% interval for the own-target reduction, and ``Predicted\textquoteright\textquoteright\ the reduction predicted for it from the pilot before any final draw. The first row gives the mean squared error of country-stratified uniform sampling. The joint target contains the item parameters and the correlation, not the country means; the $\rho$ column concerns a single coordinate. Online Resource 1 gives intervals for all entries.}' % g[1:]),
             r'\label{tab:timss%s}' % ('' if g == 'G4' else '-g8'), r'\resizebox{\textwidth}{!}{%', r'\begin{tabular}{lrrrrrrcr}', r'\toprule',
             'Design & ' + ' & '.join(sym[f] for f in fams) + r' & Own [95\% CI] & Predicted \\', r'\midrule',
             'Stratified MSE & ' + ' & '.join(sci(refmse[f]) for f in fams) + r' & & \\', r'\midrule']
    for m, lab in rows:
        cells = []
        for f in fams:
            v = f'{ih(red[m][f], 0):.0f}'.replace('-', '$-$')
            cells.append(r'\textbf{%s}' % v if f == m else v)
        p = f'{ih(pred[m], 0):.0f}' if m in pred else ''
        ci = f'[{ih(lo[m][m]):.0f}, {ih(hi[m][m]):.0f}]'.replace('-', '$-$') if m in pred else ''
        lines.append(f'{lab} & ' + ' & '.join(cells) + f' & {ci} & {p} \\\\')
    lines += [r'\bottomrule', r'\end{tabular}%', r'}', r'\end{table}']
    open(f'{A}/tab_timss{"" if g == "G4" else "_g8"}.tex', 'w').write('\n'.join(lines) + '\n')
    # facts
    I['c'] = np.abs(I.error / I.se) <= 1.959964
    cov = I.groupby(['method', 'family']).c.mean()
    mcse = I.groupby(['method', 'family', 'rep']).c.mean().groupby(['method', 'family']).agg(lambda x: x.std(ddof=1) / np.sqrt(len(x)))
    T = L.drop_duplicates(['rep', 'method']).groupby('method').seconds.median()
    pil = np.median([float(r['pilot_seconds'][0]) for r in reps]); sc = np.median([float(r['score_seconds'][0]) for r in reps])
    prb = np.median([float(r['probability_seconds'][0]) for r in reps])
    PD = [rds.read_rds(p) for p in sorted(glob.glob(f'{d}/path_*.rds'))]
    P = pd.concat([x['path'] for x in PD]); des = np.array([float(x['design_seconds'][0]) for x in PD])
    tsub = P.groupby('rep').seconds.sum().values + des; tfull = P.groupby('rep').full_seconds.sum().values
    phi = warm['eta'][2 * int(S['J'][0]) + int(S['nF'][0])]
    own = [red[m][m] for m in ['difficulty', 'guessing', 'correlation', 'mean', 'joint']]
    prd = [pred[m] for m in ['difficulty', 'guessing', 'correlation', 'mean', 'joint']]
    N = int(S['N'][0]); cold = float(S['cold']['elapsed'][0]); design_total = pil + sc + prb
    single = design_total + T['joint']
    meta = pd.read_csv(_os.path.join(_ROOT, 'timss', 'timss2023_item_meta.csv')); meta = meta[meta.grade == g]
    log = open(f'{base}/prepare_log_{g}.txt').read()
    import re
    medresp = int(re.search(r'responses per person: median (\d+)', log).group(1))
    dat_items = meta[meta.max_points == 1]
    f = dict(N=f'{N:,}', G=str(int(S['G'][0])), J=str(int(S['J'][0])), p=str(int(S['p'][0])),
             Jm=str((dat_items.subject == 'M').sum()), Js=str((dat_items.subject == 'S').sum()),
             nMC=str(int(S['nF'][0])), n2pt=str((meta.max_points == 2).sum()), medresp=str(medresp),
             full_sec=f'{ih(float(S["warm"]["elapsed"][0])):.0f}', full_ev=str(int(S['warm']['evaluations'][0])),
             cold_sec=f'{ih(cold):.0f}', rho=f'{np.tanh(phi):.2f}',
             own_range=f'{ih(min(own)):.0f}--{ih(max(own)):.0f}\\%', pred_range=f'{ih(min(prd)):.0f}--{ih(max(prd)):.0f}\\%',
             cov_ag=f'{cov["joint","discrimination"]:.3f} and {cov["joint","guessing"]:.3f}',
             cov_bm=f'{cov["joint","difficulty"]:.3f} and {cov["joint","mean"]:.3f}',
             cov_mcse=f'{max(mcse["joint","difficulty"], mcse["joint","mean"]):.3f}',
             sub_sec=f'{ih(T["joint"]):.0f}', design_sec=f'{ih(design_total):.0f}',
             single_sec=f'{ih(single):.0f}', single_speedup=f'{cold / single:.1f}',
             path_sub=f'{ih(np.median(tsub)):.0f}', path_full=f'{ih(np.median(tfull)):.0f}',
             path_speedup=f'{np.median(tfull / tsub):.1f}', Nr=f'{ih(N / 30000):.0f}',
             unif_red=f'{ih(-red["uniform"]["difficulty"]):.0f}', unif_joint=f'{ih(-red["uniform"]["joint"]):.0f}',
             corr_cross=f'{ih(-max(red["correlation"][x] for x in ["difficulty","discrimination","guessing","joint"])):.0f}--{ih(-min(red["correlation"][x] for x in ["difficulty","discrimination","guessing","joint"])):.0f}\\%',
             joint_all=f'{ih(min(red["joint"][x] for x in ["difficulty","discrimination","guessing","mean","joint"])):.0f}--{ih(max(red["joint"][x] for x in ["difficulty","discrimination","guessing","mean","joint"])):.0f}\\%',
             cov_corr=f'{int(round(cov["joint","correlation"]*30))}',
             strat_cov_range=f'{min(cov["stratified_uniform"][x] for x in ["difficulty","discrimination","guessing","mean"]):.3f}--{max(cov["stratified_uniform"][x] for x in ["difficulty","discrimination","guessing","mean"]):.3f}',
             mean_pred=f'{ih(pred["mean"]):.0f}', mean_real=f'{ih(red["mean"]["mean"]):.0f}')
    facts[g] = f
    f['own_all_pos'] = all(lo[m][m] > 0 for m in ['difficulty', 'guessing', 'correlation', 'mean', 'joint'])
    f['corr_own_ci'] = f'{ih(lo["correlation"]["correlation"]):.0f}--{ih(hi["correlation"]["correlation"]):.0f}\\%'
    f['joint_corr'] = f'{ih(red["joint"]["correlation"]):.0f}'
    f['joint_corr_ci'] = f'{ih(lo["joint"]["correlation"]):.0f}, {ih(hi["joint"]["correlation"]):.0f}'
    pc = I.groupby(['method', 'family', 'coord']).c.mean()
    f['coord_cov_q10'] = '%.2f--%.2f' % (min(pc['joint'][x].quantile(.1) for x in ['difficulty', 'discrimination', 'guessing', 'mean']),
                                       max(pc['joint'][x].quantile(.1) for x in ['difficulty', 'discrimination', 'guessing', 'mean']))
    f['strat_mean_cov'] = f'{cov["stratified_uniform","mean"]:.3f}'
    f['geo_own_range'] = f'{ih(min(geo[m][m] for m in ["difficulty","guessing","correlation","mean","joint"])):.0f}--{ih(max(geo[m][m] for m in ["difficulty","guessing","correlation","mean","joint"])):.0f}\\%'
    print(g, 'own CIs', {m: (round(lo[m][m], 1), round(hi[m][m], 1)) for m in ['difficulty', 'guessing', 'correlation', 'mean', 'joint']})
    print(g, json.dumps(f, indent=0))
json.dump(facts, open(f'{A}/timss_facts.json', 'w'), indent=1)

# supplement: intervals for every entry (both grades)
L = [r'\begin{table}[ht]', r'\centering',
     r'\caption{TIMSS 2023: percentage reduction in mean squared approximation error relative to country-stratified uniform sampling, with paired 95\% intervals over 30 repetitions (ratio of mean losses; delta method over repetitions). The own target is in bold; ``geometric\textquoteright\textquoteright\ gives the geometric mean of the paired own-target loss ratios, the summary used in an earlier version.}',
     r'\label{tab:s-timss-ci}', r'\resizebox{\textwidth}{!}{%', r'\begin{tabular}{llcccccc}', r'\toprule',
     r'Grade & Design & $b$ & $a$ & $c$ & $\rho$ & $\mu$ & Joint \\', r'\midrule']
for g in ['G4', 'G8']:
    red, lo, hi, geo = allred[g]
    for m, lab in rows:
        cells = [f'{ih(red[m][x]):.0f} [{ih(lo[m][x]):.0f}, {ih(hi[m][x]):.0f}]'.replace('-', '$-$') for x in fams]
        cells = [r'\textbf{%s}' % c if x == m else c for c, x in zip(cells, fams)]
        own = f' (geometric {ih(geo[m][m]):.0f})'.replace('-', '$-$') if m != 'uniform' else ''
        L.append(f'{g[1]} & {lab}{own} & ' + ' & '.join(cells) + r' \\')
    if g == 'G4': L.append(r'\midrule')
L += [r'\bottomrule', r'\end{tabular}%', r'}', r'\end{table}']
open(f'{A}/tab_timss_ci.tex', 'w').write('\n'.join(L) + '\n')

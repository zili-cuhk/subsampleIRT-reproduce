import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = _os.environ.get("RESULTS_DIR", _os.path.join(_ROOT, "results"))      # packaged results; set RESULTS_DIR=. after a rerun
ASSETS = _os.environ.get("ASSETS_DIR", _os.path.join(_ROOT, "results", "assets"))
_sys.path.insert(0, _os.path.join(_ROOT, "analysis"))

import sys, glob, json, numpy as np, pandas as pd
import rds
from scipy import stats
base = RES + '/output/timss'
out = {}
for g in ['G4', 'G8']:
    S = rds.read_rds(f'{base}/{g}_sumzero/full_summary.rds')
    f = lambda d: dict(sec=float(d['elapsed'][0]), ev=int(d['evaluations'][0]), pg=float(d['projected_gradient_inf'][0]),
                       ct=int(d['boundary_contacts'][0]), obj=float(d['objective'][0]))
    full = {k: f(S[k]) for k in ['pilot', 'warm', 'cold']}
    full['path'] = {k: f(v) for k, v in S['path'].items()}
    full['warm_cold_maxdiff'] = float(np.max(np.abs(S['warm']['eta'] - S['cold']['eta'])))
    reps = [rds.read_rds(p) for p in sorted(glob.glob(f'{base}/{g}_sumzero/rep_*.rds'))]
    L = pd.concat([r['loss'] for r in reps]); I = pd.concat([r['inference'] for r in reps])
    print(f'\n===== {g}: N={int(S["N"][0])} J={int(S["J"][0])} p={int(S["p"][0])} reps={len(reps)}')
    print('full fits:', json.dumps({k: v for k, v in full.items() if k != 'path'}, indent=None))
    print('full path:', full['path'])
    W = L.pivot_table(index=['rep', 'method'], columns='family', values='mse').reset_index()
    fams = ['difficulty', 'discrimination', 'guessing', 'correlation', 'mean', 'joint']
    meth = ['uniform', 'stratified_uniform', 'difficulty', 'guessing', 'correlation', 'mean', 'joint']
    M = W.groupby('method')[fams].mean().loc[meth]
    print('\nmean MSE (rows: design, cols: loss family)'); print(M.to_string(float_format=lambda x: f'{x:.3e}'))
    ref = W[W.method == 'stratified_uniform'].set_index('rep')[fams]
    red = {}
    for m in meth:
        if m == 'stratified_uniform': continue
        X = W[W.method == m].set_index('rep')[fams]
        lr = np.log(X / ref)                   # paired log ratios
        mu = lr.mean(); se = lr.std(ddof=1) / np.sqrt(len(lr)); t = stats.t.ppf(.975, len(lr) - 1)
        red[m] = pd.DataFrame({'pct': 100 * (1 - np.exp(mu)), 'lo': 100 * (1 - np.exp(mu + t * se)), 'hi': 100 * (1 - np.exp(mu - t * se))})
    print('\n% reduction vs stratified uniform (geometric mean of paired ratios, 95% CI)')
    for m, d in red.items():
        print(f'{m:>18}: ' + '  '.join(f'{fa[:5]} {r.pct:6.1f} [{r.lo:6.1f},{r.hi:6.1f}]' for fa, r in d.iterrows()))
    # inference
    I['z'] = I.error / I.se
    cov = I.groupby(['method', 'family']).apply(lambda d: pd.Series({'coverage': np.mean(np.abs(d.z) <= 1.959964),
          'se_rmse': np.sqrt(np.mean(d.se ** 2)) / np.sqrt(np.mean(d.error ** 2)), 'n': len(d)}))
    print('\ninference'); print(cov.to_string(float_format=lambda x: f'{x:.3f}'))
    # per-coordinate SE/RMSE across reps
    # timing
    T = L.drop_duplicates(['rep', 'method']).groupby('method')[['seconds', 'evaluations', 'contacts', 'projected_gradient']].agg(['median', 'max'])
    print('\nsubsample fit timing'); print(T.to_string())
    pil = np.array([float(r['pilot_seconds'][0]) for r in reps]); sc = np.array([float(r['score_seconds'][0]) for r in reps])
    pr = np.array([float(r['probability_seconds'][0]) for r in reps])
    print(f'pilot sec median {np.median(pil):.1f}; score pass {np.median(sc):.1f}; probabilities (5 targets) {np.median(pr):.1f}')
    # planning
    pl = {k: np.array([r['planning'][k] for r in reps]) for k in reps[0]['planning']}
    print('\npredicted reduction vs stratified (1 - opt/strat), median over reps; realized own-target:')
    for k, a in pl.items():
        pred = 100 * (1 - a[:, 0] / a[:, 1])
        fam = k
        print(f'  {k:>12}: predicted {np.median(pred):6.1f}  realized {red[k].loc[fam, "pct"]:6.1f}; uniform/strat planning ratio {np.median(a[:,2]/a[:,1]):.3f}')
    # path
    P = pd.concat([rds.read_rds(p)['path'] for p in sorted(glob.glob(f'{base}/{g}_sumzero/path_*.rds'))])
    PD = [rds.read_rds(p) for p in sorted(glob.glob(f'{base}/{g}_sumzero/path_*.rds'))]
    des = np.array([float(x['design_seconds'][0]) for x in PD])
    tot_sub = P.groupby('rep').seconds.sum().values + des
    tot_full = P.groupby('rep').full_seconds.sum().values
    print(f'\npath: subsample fits {np.median(P.groupby("rep").seconds.sum()):.0f}s + design {np.median(des):.0f}s = {np.median(tot_sub):.0f}s; full path {np.median(tot_full):.0f}s; speedup {np.median(tot_full/tot_sub):.2f}')
    print(P.groupby('strength')[['seconds', 'evaluations', 'full_seconds', 'full_evaluations', 'mse_joint', 'mse_guessing']].median().to_string())
    out[g] = dict(full=full, M=M.to_dict(), red={m: d.to_dict() for m, d in red.items()}, cov=cov.reset_index().to_dict('records'))
json.dump(out, open(ASSETS + '/timss_facts_sumzero.json', 'w'), indent=1, default=float)

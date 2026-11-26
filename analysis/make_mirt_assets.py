"""Study C mirt comparator: table for the supplement and facts for the text."""
import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = _os.environ.get("RESULTS_DIR", _os.path.join(_ROOT, "results"))      # packaged results; set RESULTS_DIR=. after a rerun
ASSETS = _os.environ.get("ASSETS_DIR", _os.path.join(_ROOT, "results", "assets"))
_sys.path.insert(0, _os.path.join(_ROOT, "analysis"))

import re, sys, glob, json, numpy as np, pandas as pd
import rds
A = ASSETS
pat = re.compile(r"cell_(\d) (\w+) N=(\d+) D=(\d)\s+mirt ([\d.]+)s it=(\d+) conv=(\w+) qp=(\S+) \| obj mirt ([\d.]+) ours ([\d.]+) \| maxdiff b ([\d.]+) a ([\d.]+) c ([\d.]+) r (\S+) \| refit (\d+)")
rows = [pat.search(l).groups() for l in open(RES + '/mirt/studyC_mirt_rows.txt') if l.strip()]
m = pd.DataFrame(rows, columns=['cell','method','N','D','sec','it','conv','qp','obj_m','obj_o','db','da','dc','dr','refit'])
for c in ['cell','N','D','it','refit']: m[c] = m[c].astype(int)
for c in ['sec','obj_m','obj_o','db','da','dc']: m[c] = m[c].astype(float)
m['dr'] = pd.to_numeric(m['dr'], errors='coerce'); m['gap'] = m.obj_m - m.obj_o
m['rep'] = m.groupby(['cell', 'method']).cumcount() + 1   # rows are in dataset order (datasets 1 and 2)
# our Study C timings on the same two datasets
ours = {}
for c in range(1, 10):
    for r in (1, 2):
        sm = rds.read_rds(f'{RES}/output/studyC/cell_{c}/rep_{r:03d}.rds')['summary'].iloc[0]
        ours[(c, r)] = dict(single=sm.pilot_seconds + sm.score_seconds + sm.probability_seconds + sm.ipw_fixed_seconds,
                            full=sm.full_warm_seconds)
m['ours'] = [ours[(c, r)]['single'] for c, r in zip(m.cell, m.rep)]
m['ratio'] = m.sec / m.ours
ours = pd.DataFrame([dict(cell=c, rep=r, **v) for (c, r), v in ours.items()]).groupby('cell').median()
nodes = {1: '61', 2: '961', 3: '3,375'}
cells = [(c, (c - 1) // 3 + 1, [1e5, 5e5, 1e6][(c - 1) % 3]) for c in range(1, 10)]
Nlab = {1e5: '$10^5$', 5e5: '$5\\times10^5$', 1e6: '$10^6$'}
L = [r'\begin{table}[ht]', r'\centering',
     r'\caption{Study C: full-data fits with mirt at its default settings (EM with rectangular quadrature; MH-RM additionally for $D=3$), medians over the first two datasets per cell (mirt 1.48). Differences are maxima over the two datasets of the absolute differences between mirt\textquoteright s estimate and our estimate (Gauss--Hermite rule), after mapping to the same parameterization; ``Gap\textquoteright\textquoteright\ is the difference in our criterion between the two estimates, per person. ``Ours\textquoteright\textquoteright\ is the median time over the same two datasets of a complete target-specific estimate with $r=10{,}000$ (pilot, score pass, probabilities and final fit, without variance estimation). All jobs used four cores; the MH-RM fits for $D=3$ used up to 98 GB of memory at $N=5\times10^5$.}',
     r'\label{tab:s-studyC-mirt}', r'\resizebox{\textwidth}{!}{%', r'\begin{tabular}{rllrrrrrrrrr}', r'\toprule',
     r'$D$ & $N$ & Method & Nodes & Seconds & Iterations & $|\Delta b|$ & $|\Delta a|$ & $|\Delta c|$ & $|\Delta\rho|$ & Gap & Ours (s)\\', r'\midrule']
facts = {}
def sci(v):
    mant, e = f'{v:.1e}'.split('e'); return f'${mant}\\times10^{{{int(e)}}}$'
for c, D, N in cells:
    for meth in (['EM', 'MHRM'] if D == 3 else ['EM']):
        d = m[(m.cell == c) & (m.method == meth)]
        lab = 'MH-RM' if meth == 'MHRM' else 'EM'
        if len(d) == 0:
            L.append(f'{D} & {Nlab[N]} & {lab} & -- & \\multicolumn{{6}}{{l}}{{stopped at the 170 GB memory limit after 8.4 hours (both datasets)}} & & {ours.loc[c, "single"]:.1f} \\\\'); continue
        f = lambda v, k=3: f'{v:.{k}f}'
        dr = '--' if d.dr.isna().all() else f(d.dr.max(), 4)
        L.append(f'{D} & {Nlab[N]} & {lab} & {nodes[D] if meth=="EM" else "--"} & {d.sec.median():,.1f} & {d.it.median():.0f} & '
                 f'{f(d.db.max())} & {f(d.da.max())} & {f(d.dc.max())} & {dr} & {sci(d.gap.median())}'
                 + f' & {ours.loc[c, "single"]:.1f} \\\\')
L += [r'\bottomrule', r'\end{tabular}%', r'}', r'\end{table}']
open(f'{A}/tab_studyC_mirt.tex', 'w').write('\n'.join(L) + '\n')
em = m[m.method == 'EM']
em['D'] = em.D.astype(int)
rng = lambda D: list(em[em.D == D].ratio)
out = dict(bmax=f'{m.db.max():.3f}', amax=f'{m.da.max():.3f}', cmax=f'{m.dc.max():.3f}', rmax=f'{m.dr.max():.3f}',
           gapmax=sci(m.gap.max())[1:-1],
           r1=f'{min(rng(1)):.1f}--{max(rng(1)):.1f}', r2=f'{min(rng(2)):.1f}--{max(rng(2)):.1f}', r3=f'{min(rng(3)):.1f}--{max(rng(3)):.1f}', spmax=f'{max(rng(3)):.0f}',
           em_d1_1e6=f'{em[em.cell==3].sec.median():.0f}', our_full_d1_1e6=f'{ours.loc[3,"full"]:.0f}',
           em_d3_1e6=f'{em[em.cell==9].sec.median():,.0f}', our_full_d3_1e6=f'{ours.loc[9,"full"]:,.0f}',
           mhrm_1e5=f'{m[(m.cell==7)&(m.method=="MHRM")].sec.median():,.0f}',
           mhrm_5e5_h=f'{m[(m.cell==8)&(m.method=="MHRM")].sec.median()/3600:.1f}')
# TIMSS grade 4 with mirt (multipleGroup, defaults)
t = rds.read_rds(RES + '/mirt/timss_G4/full_once.rds')
em_, eo_ = np.asarray(t['eta_mirt']), np.asarray(t['eta_ours']); J, nF, G = 335, 140, 52
bb = lambda e: -e[:J] / np.exp(e[J:2 * J]); db = bb(em_) - bb(eo_)
mu = lambda e: e[2 * J + nF + 1:].reshape(G - 1, 2); dmu = mu(em_) - mu(eo_)
d2 = rds.read_rds(RES + '/mirt/timss_G4/diag2.rds')
out.update(t_hours=f"{float(t['mirt_seconds'][0]) / 3600:.1f}", t_iter=f"{int(t['mirt_iterations'][0])}",
           t_gap=f"{float(t['objective_at_mirt'][0] - t['objective_ours'][0]):.3f}",
           t_shift=f"{-np.median(db):.2f}", t_bres=f"{np.abs(db - db.mean()).max():.3f}", t_bsd=f"{db.std():.3f}",
           t_mures=f"{np.abs(dmu - dmu.mean(0)).max():.3f}", t_cmax=f"{float(t['maxdiff'][2]):.3f}", t_amax=f"{float(t['maxdiff'][1]):.3f}",
           t_refit=f"{float(t['refit_seconds'][0]):.0f}", t_version=str(t['mirt_version'][0]),
           d_gap=f"{float(d2['from_ours']['crit'][0] - d2['from_mirt']['crit'][0]):.0f}")
json.dump(out, open(f'{A}/mirt_facts.json', 'w'), indent=1); print(json.dumps(out, indent=1)); print('\n'.join(L))

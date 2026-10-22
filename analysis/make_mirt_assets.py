import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = _os.environ.get("RESULTS_DIR", _os.path.join(_ROOT, "results"))      # packaged results; set RESULTS_DIR=. after a rerun
ASSETS = _os.environ.get("ASSETS_DIR", _os.path.join(_ROOT, "results", "assets"))
_sys.path.insert(0, _os.path.join(_ROOT, "analysis"))

"""Study C mirt comparator: table for the supplement and facts for the text."""
import re, sys, glob, json, numpy as np, pandas as pd
import rds
A = ASSETS
pat = re.compile(r"cell_(\d) (\w+) N=(\d+) D=(\d)\s+mirt ([\d.]+)s it=(\d+) conv=(\w+) qp=(\S+) \| obj mirt ([\d.]+) ours ([\d.]+) \| maxdiff b ([\d.]+) a ([\d.]+) c ([\d.]+) r (\S+) \| refit (\d+)")
rows = [pat.search(l).groups() for l in open(RES + '/mirt/studyC_mirt_rows.txt') if l.strip()]
m = pd.DataFrame(rows, columns=['cell','method','N','D','sec','it','conv','qp','obj_m','obj_o','db','da','dc','dr','refit'])
for c in ['cell','N','D','it','refit']: m[c] = m[c].astype(int)
for c in ['sec','obj_m','obj_o','db','da','dc']: m[c] = m[c].astype(float)
m['dr'] = pd.to_numeric(m['dr'], errors='coerce'); m['gap'] = m.obj_m - m.obj_o
# our Study C timings (20 datasets per cell)
ours = []
for c in range(1, 10):
    for f in sorted(glob.glob(f'{RES}/output/studyC/cell_{c}/rep_*.rds')):
        s = rds.read_rds(f)['summary'].iloc[0]
        ours.append(dict(cell=c, single=s.pilot_seconds + s.score_seconds + s.probability_seconds + s.ipw_fixed_seconds,
                         full=s.full_warm_seconds))
ours = pd.DataFrame(ours).groupby('cell').median()
nodes = {1: 61, 2: 961, 3: 3375}
cells = [(c, (c - 1) // 3 + 1, [1e5, 5e5, 1e6][(c - 1) % 3]) for c in range(1, 10)]
Nlab = {1e5: '$10^5$', 5e5: '$5\\times10^5$', 1e6: '$10^6$'}
L = [r'\begin{table}[ht]', r'\centering',
     r'\caption{Study C: full-data fits with mirt at its default settings (EM with rectangular quadrature; MH-RM additionally for $D=3$), medians over the first two datasets per cell. Differences are maxima over the two datasets of the absolute differences between mirt\textquoteright s estimate and the estimate of the paper (Gauss--Hermite rule), after mapping to the same parameterization; ``Gap\textquoteright\textquoteright\ is the difference in the paper\textquoteright s criterion between the two estimates, per person. ``Ours\textquoteright\textquoteright\ is the median time over 20 datasets of a complete target-specific estimate with $r=10{,}000$ (pilot, score pass, probabilities and final fit). All jobs used four cores; the MH-RM fits for $D=3$ used up to 98 GB of memory at $N=5\\times10^5$.}',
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
    facts[f'ratio_{c}'] = float(m[(m.cell == c) & (m.method == 'EM')].sec.median() / ours.loc[c, 'single'])
L += [r'\bottomrule', r'\end{tabular}%', r'}', r'\end{table}']
open(f'{A}/tab_studyC_mirt.tex', 'w').write('\n'.join(L) + '\n')
em = m[m.method == 'EM']
rng = lambda D: [facts[f'ratio_{c}'] for c, DD, _ in cells if DD == D]
out = dict(bmax=f'{m.db.max():.3f}', amax=f'{m.da.max():.3f}', cmax=f'{m.dc.max():.3f}', rmax=f'{m.dr.max():.3f}',
           gapmax=sci(m.gap.max())[1:-1],
           r1=f'{min(rng(1)):.1f}--{max(rng(1)):.1f}', r2=f'{min(rng(2)):.0f}--{max(rng(2)):.0f}', r3=f'{min(rng(3)):.0f}--{max(rng(3)):.0f}',
           em_d1_1e6=f'{em[em.cell==3].sec.median():.0f}', our_full_d1_1e6=f'{ours.loc[3,"full"]:.0f}',
           em_d3_1e6=f'{em[em.cell==9].sec.median():,.0f}', our_full_d3_1e6=f'{ours.loc[9,"full"]:,.0f}',
           mhrm_1e5=f'{m[(m.cell==7)&(m.method=="MHRM")].sec.median():,.0f}',
           mhrm_5e5_h=f'{m[(m.cell==8)&(m.method=="MHRM")].sec.median()/3600:.1f}')
json.dump(out, open(f'{A}/mirt_facts.json', 'w'), indent=1); print(json.dumps(out, indent=1)); print('\n'.join(L))

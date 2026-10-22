import os as _os, sys as _sys
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = _os.environ.get("RESULTS_DIR", _os.path.join(_ROOT, "results"))      # packaged results; set RESULTS_DIR=. after a rerun
ASSETS = _os.environ.get("ASSETS_DIR", _os.path.join(_ROOT, "results", "assets"))
_sys.path.insert(0, _os.path.join(_ROOT, "analysis"))

import glob, numpy as np, pandas as pd, sys
from rds import read_rds
from mirt_core_ref import corr_from_phi, corr_pairs
pd.set_option('display.width',250)
# Study C: amortized totals, two-stage time, selection regret, efficiency
rows=[];sel=[];eff=[]
for f in sorted(glob.glob(RES + '/output/studyC/cell_*/rep_*.rds')):
    x=read_rds(f); s=x['summary'].iloc[0]; p=x['path']
    over=s.pilot_seconds+s.score_seconds+s.probability_seconds
    rows.append(dict(D=s.D,N=s.N,full_path=p.full_seconds.sum()+s.full_warm_seconds,
                     sub_path=over+s.ipw_fixed_seconds+p.sub_seconds.sum(),
                     point_full=s.full_warm_seconds, point_sub=over+s.ipw_fixed_seconds,
                     overhead=over, score=s.score_seconds, two_stage=s.two_stage_seconds, r_hat=s.r_hat,
                     evals_full=s.full_warm_evals))
    b_full=p.label[p.heldout_full.idxmin()]; b_sub=p.label[p.heldout_sub.idxmin()]
    regret=p.heldout_full[p.label==b_sub].values[0]-p.heldout_full.min()
    gap=np.sort(p.heldout_full.values)[1]-p.heldout_full.min()
    sel.append(dict(D=s.D,N=s.N,agree=b_full==b_sub,regret=regret,gap=gap,best=b_full))
    if x['efficiency'] is not None: 
        e=x['efficiency']; e['D']=s.D; eff.append(e)
R=pd.DataFrame(rows); R['amortized_speedup']=R.full_path/R.sub_path; R['point_speedup']=R.point_full/R.point_sub
print(R.groupby(['D','N'])[['point_full','point_sub','point_speedup','full_path','sub_path','amortized_speedup','score','two_stage','r_hat','evals_full']].median().round(2))
S=pd.DataFrame(sel); print(S.groupby(['D','N']).agg(agree=('agree','mean'),median_regret=('regret','median'),max_regret=('regret','max'),median_gap=('gap','median')))
print(S.best.value_counts())
E=pd.concat(eff); print(E.groupby(['D','label']).efficiency_ratio.agg(['median','max']).round(4))
# Study A: correlation bias of full penalized fit vs truth
bias=[]
for f in sorted(glob.glob(RES + '/output/studyA/cell_*/rep_*.rds')):
    x=read_rds(f); D=int(x['cell']['D'][0])
    if D==1: continue
    eta=x['full']['eta']; tr=x['truth']; nR=D*(D-1)//2
    r_hat=corr_from_phi(eta[-nR:],D); r_true=corr_from_phi(tr[-nR:],D)
    for (i,j) in corr_pairs(D): bias.append(dict(D=D,design=x['cell']['design'][0],pair=f'{i}{j}',err=r_hat[i,j]-r_true[i,j]))
Bd=pd.DataFrame(bias); g=Bd.groupby(['D','design','pair']).err
print(pd.DataFrame(dict(bias=g.mean(),mcse=g.std()/np.sqrt(g.count()),rmse=g.apply(lambda v: np.sqrt(np.mean(v**2))))).round(4))

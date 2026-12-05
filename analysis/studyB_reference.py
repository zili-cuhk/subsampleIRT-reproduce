"""Study B population target: average of the independent reference fits.

`run_studyB.R reference <D>` saved the first reference fit (reference_D<D>.rds) and
`run_studyB_reference_extra.R <D> <k>` the others (reference_D<D>_k<k>.rds), each
with N = 5e6. The Study B item rows store errors relative to the first fit
(`error_pop`); this module re-expresses them relative to the average of all
reference fits and recomputes attainment and total coverage. It reproduces
`studies/summarize_round3.R` exactly.
"""
import glob

import numpy as np
import pandas as pd

from rds import read_rds

Z = 1.959963984540054
# cells of run_studyB.R: expand.grid(eps = c(0.04, 0.02), N = c(1e5, 1e6), D = 1:2)
CELLS = [(eps, N, D) for D in (1, 2) for N in (1e5, 1e6) for eps in (0.04, 0.02)]


def targets(eta, D):
    """Difficulty -d/exp(zeta) and free guessing plogis(gamma); 12 items per
    dimension, the first 8 of each with free guessing (studies/config.R)."""
    J, nF = 12 * D, 8 * D
    eta = np.asarray(eta, float)
    return {"difficulty": -eta[:J] / np.exp(eta[J:2 * J]),
            "guessing": 1.0 / (1.0 + np.exp(-eta[2 * J:2 * J + nF]))}


def reference_fits(res, D):
    files = [f"{res}/output/studyB/reference_D{D}.rds"] + \
        sorted(glob.glob(f"{res}/output/studyB/reference_D{D}_k*.rds"))
    return [targets(read_rds(f)["eta"], D) for f in files]


def item_rows(res):
    """All Study B item rows with `within_avg` and `covered_avg` relative to the
    average reference, plus the cell factors D, N and eps_b."""
    out = []
    for D in (1, 2):
        T = reference_fits(res, D)
        first = T[0]
        avg = {k: np.mean([t[k] for t in T], axis=0) for k in first}
        for cell, (eps, N, DD) in enumerate(CELLS, start=1):
            if DD != D:
                continue
            for f in sorted(glob.glob(f"{res}/output/studyB/cell_{cell}/rep_*.rds")):
                d = read_rds(f)["rows"].copy()
                d["target"] = d.target.astype(str)
                d["method"] = d.method.astype(str)
                j = d["item"].astype(int).values - 1
                t_first = np.array([first[t][i] for t, i in zip(d.target, j)])
                t_avg = np.array([avg[t][i] for t, i in zip(d.target, j)])
                err = d.error_pop.values + t_first - t_avg
                d["within_avg"] = np.abs(err) <= Z * d.epsilon.values
                d["covered_avg"] = np.abs(err) <= Z * d.se_total.values
                d["D"], d["N"], d["eps_b"] = D, N, eps
                out.append(d)
    return pd.concat(out, ignore_index=True)


def reference_spread(res):
    """Between-fit standard deviation of each target coordinate and the largest
    difference between the first fit and the average."""
    rows = []
    for D in (1, 2):
        T = reference_fits(res, D)
        for tg in ("difficulty", "guessing"):
            M = np.column_stack([t[tg] for t in T])
            sd = M.std(axis=1, ddof=1)
            rows.append(dict(D=D, target=tg, references=M.shape[1], sd_median=float(np.median(sd)),
                             sd_max=float(sd.max()),
                             first_minus_avg_max=float(np.abs(M[:, 0] - M.mean(axis=1)).max())))
    return pd.DataFrame(rows)


def summary(res):
    """Attainment, simultaneous attainment and total coverage by cell, target and
    design, relative to the first reference fit (old) and to the average (avg)."""
    B = item_rows(res)
    out = []
    for (D, N, eps, tg, m), g in B.groupby(["D", "N", "eps_b", "target", "method"]):
        out.append(dict(D=D, N=N, eps=eps, target=tg, method=m, datasets=g.rep.nunique(),
                        attainment_first=g.within_tolerance.mean(), attainment_avg=g.within_avg.mean(),
                        simultaneous_first=g.groupby("rep").within_tolerance.all().mean(),
                        simultaneous_avg=g.groupby("rep").within_avg.all().mean(),
                        coverage_first=g.covered_total.mean(), coverage_avg=g.covered_avg.mean()))
    return pd.DataFrame(out)

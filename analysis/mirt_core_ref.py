"""Line-by-line numpy port of R/mirt_subsampling_core.R, used to check the
formulas (gradients, scores, CPC correlation map, sandwich) where R is not
available. Function names mirror the R file."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, log_expit


def gh_normal_1d(n):
    J = np.zeros((n, n))
    off = np.sqrt(np.arange(1, n))
    J[np.arange(n - 1), np.arange(1, n)] = off
    J[np.arange(1, n), np.arange(n - 1)] = off
    val, vec = np.linalg.eigh(J)
    o = np.argsort(val)
    return val[o], vec[0, o] ** 2


def gh_normal_product(n, D):
    node, w = gh_normal_1d(n)
    grid = np.array(np.meshgrid(*[np.arange(n)] * D, indexing="ij")).reshape(D, -1).T
    Z = node[grid]
    W = np.prod(w[grid], axis=1)
    W = W / W.sum()
    return dict(Z=Z, weight=W, log_weight=np.log(W))


def corr_pairs(D):
    return [(i, j) for i in range(1, D) for j in range(i)]


def cpc_cholesky(phi, D):
    L = np.zeros((D, D), dtype=np.result_type(phi, float) if len(phi) else float)
    L[0, 0] = 1
    pairs = corr_pairs(D)
    z = np.tanh(phi)
    for i in range(1, D):
        acc = 0
        for j in range(i):
            m = pairs.index((i, j))
            L[i, j] = z[m] * np.sqrt(1 - acc)
            acc = acc + L[i, j] ** 2
        L[i, i] = np.sqrt(1 - acc)
    return L


def corr_from_phi(phi, D):
    L = cpc_cholesky(phi, D)
    return L @ L.T


def complex_step(fun, phi, h=1e-20):
    out = []
    for m in range(len(phi)):
        s = phi.astype(complex)
        s[m] += 1j * h
        out.append(np.imag(fun(s)) / h)
    return out


class Spec:
    def __init__(self, dims, free, fixed=None, D=None):
        self.J = len(dims)
        self.D = D or max(dims) + 1
        self.dim = np.asarray(dims)
        self.free = np.asarray(free, bool)
        self.free_index = np.where(self.free)[0]
        self.nF = len(self.free_index)
        self.nR = self.D * (self.D - 1) // 2
        self.fixed = np.zeros(self.J) if fixed is None else np.asarray(fixed)
        J = self.J
        self.idx_d = np.arange(J)
        self.idx_zeta = J + np.arange(J)
        self.idx_gamma = 2 * J + np.arange(self.nF)
        self.idx_phi = 2 * J + self.nF + np.arange(self.nR)
        self.p = 2 * J + self.nF + self.nR


PEN = dict(gs=0.005, ga=2.5, gb=8.5, la=0.001, sa=0.5)


def parse(eta, sp):
    d = eta[sp.idx_d]; zeta = eta[sp.idx_zeta]; alpha = np.exp(zeta)
    c = sp.fixed.copy()
    c[sp.free_index] = expit(eta[sp.idx_gamma])
    phi = eta[sp.idx_phi]
    return dict(d=d, zeta=zeta, alpha=alpha, c=c, phi=phi, b=-d / alpha)


def penalty(eta, sp, pen=PEN):
    zeta = eta[sp.idx_zeta]
    obj = pen["la"] / (2 * pen["sa"] ** 2) * np.sum(zeta ** 2)
    g = np.zeros(sp.p); h = np.zeros(sp.p)
    g[sp.idx_zeta] = pen["la"] * zeta / pen["sa"] ** 2
    h[sp.idx_zeta] = pen["la"] / pen["sa"] ** 2
    if sp.nF:
        gam = eta[sp.idx_gamma]; c = expit(gam)
        a, b, lc = pen["ga"], pen["gb"], pen["gs"]
        obj -= lc * np.sum((a - 1) * log_expit(gam) + (b - 1) * log_expit(-gam))
        g[sp.idx_gamma] = -lc * ((a - 1) * (1 - c) - (b - 1) * c)
        h[sp.idx_gamma] = lc * (a + b - 2) * c * (1 - c)
    return obj, g, h


def node_q(eta, sp, quad):
    par = parse(eta, sp)
    L = cpc_cholesky(par["phi"], sp.D)
    Theta = quad["Z"] @ L.T
    Tk = Theta[:, sp.dim].T
    x = par["d"][:, None] + par["alpha"][:, None] * Tk
    s = expit(x)
    c = par["c"][:, None]
    P = c + (1 - c) * s
    logP = np.log(P)
    z = par["c"] == 0
    logP[z] = log_expit(x[z])
    log1mP = np.log1p(-c) + log_expit(-x)
    Ds = (1 - c) * s * (1 - s)
    dTheta = None
    if sp.D > 1:
        dL = complex_step(lambda ph: cpc_cholesky(ph, sp.D), par["phi"])
        dTheta = [(quad["Z"] @ dl.T)[:, sp.dim].T for dl in dL]
    return dict(par=par, Tk=Tk, s=s, P=P, logP=logP, log1mP=log1mP, Ds=Ds, dTheta=dTheta)


def posterior(Yo, M, nq, logw):
    logf = Yo @ nq["logP"] + (M - Yo) @ nq["log1mP"] + logw
    mx = logf.max(axis=1, keepdims=True)
    ex = np.exp(logf - mx)
    tot = ex.sum(axis=1, keepdims=True)
    return (mx + np.log(tot)).ravel(), ex / tot


def evaluate(eta, Yo, M, omega, norm, sp, quad, pen=PEN):
    nq = node_q(eta, sp, quad)
    ll, tau = posterior(Yo, M, nq, quad["log_weight"])
    wt = tau * omega[:, None]
    R1 = Yo.T @ wt; N1 = M.T @ wt
    Gq = R1 / nq["P"] - (N1 - R1) / (1 - nq["P"])
    GD = Gq * nq["Ds"]
    par = nq["par"]
    g = np.zeros(sp.p)
    g[sp.idx_d] = GD.sum(1)
    g[sp.idx_zeta] = (GD * nq["Tk"]).sum(1) * par["alpha"]
    if sp.nF:
        f = sp.free_index; c = par["c"][f]
        g[sp.idx_gamma] = (Gq[f] * (1 - nq["s"][f])).sum(1) * c * (1 - c)
    for m in range(sp.nR):
        g[sp.idx_phi[m]] = np.sum(GD * par["alpha"][:, None] * nq["dTheta"][m])
    po, pg, _ = penalty(eta, sp, pen)
    return -np.sum(omega * ll) / norm + po, -g / norm + pg


def scores(eta, Yo, M, sp, quad):
    nq = node_q(eta, sp, quad)
    par = nq["par"]
    _, tau = posterior(Yo, M, nq, quad["log_weight"])
    Mo = M - Yo
    U = np.zeros((Yo.shape[0], sp.p))
    iP = 1 / nq["P"]; i1 = 1 / (1 - nq["P"])
    U[:, sp.idx_d] = Yo * (tau @ (nq["Ds"] * iP).T) - Mo * (tau @ (nq["Ds"] * i1).T)
    Tz = nq["Ds"] * nq["Tk"] * par["alpha"][:, None]
    U[:, sp.idx_zeta] = Yo * (tau @ (Tz * iP).T) - Mo * (tau @ (Tz * i1).T)
    if sp.nF:
        f = sp.free_index; c = par["c"][f]
        Tg = (1 - nq["s"][f]) * (c * (1 - c))[:, None]
        U[:, sp.idx_gamma] = Yo[:, f] * (tau @ (Tg * iP[f]).T) - Mo[:, f] * (tau @ (Tg * i1[f]).T)
    for m in range(sp.nR):
        Tp = nq["Ds"] * par["alpha"][:, None] * nq["dTheta"][m]
        U[:, sp.idx_phi[m]] = (Yo * (tau @ (Tp * iP).T) - Mo * (tau @ (Tp * i1).T)).sum(1)
    return U


def simulate(N, dims, b, a, c, R, booklets=None, rng=None):
    D = R.shape[0]
    th = rng.standard_normal((N, D)) @ np.linalg.cholesky(R).T
    x = a * th[:, dims] - a * b
    P = c + (1 - c) * expit(x)
    Y = (rng.random(P.shape) < P).astype(float)
    if booklets is not None:
        form = rng.integers(len(booklets), size=N)
        for k, bk in enumerate(booklets):
            miss = np.setdiff1d(np.arange(len(dims)), bk)
            Y[np.ix_(form == k, miss)] = np.nan
    M = (~np.isnan(Y)).astype(float)
    return np.nan_to_num(Y), M


def true_eta(b, a, c, R, sp):
    D = R.shape[0]
    phi = []
    if D > 1:
        L = np.linalg.cholesky(R)
        for (i, j) in corr_pairs(D):
            acc = np.sum(L[i, :j] ** 2)
            phi.append(np.arctanh(L[i, j] / np.sqrt(1 - acc)))
    return np.concatenate([-a * b, np.log(a), np.log(c[sp.free_index] / (1 - c[sp.free_index])), phi])


def fit(Yo, M, omega, norm, sp, quad, start, bounds):
    f = lambda e: evaluate(e, Yo, M, omega, norm, sp, quad)
    res = minimize(f, start, jac=True, method="L-BFGS-B", bounds=bounds,
                   options=dict(maxiter=2000, ftol=1e-13, gtol=1e-9))
    return res


def target_jac(eta, sp, target):
    par = parse(eta, sp); J = sp.J
    if target == "difficulty":
        G = np.zeros((J, sp.p))
        G[np.arange(J), sp.idx_d] = -1 / par["alpha"]
        G[np.arange(J), sp.idx_zeta] = -par["b"]
        return G
    if target == "correlation":
        G = np.zeros((sp.nR, sp.p))
        dR = complex_step(lambda ph: corr_from_phi(ph, sp.D), par["phi"])
        pr = corr_pairs(sp.D)
        for m in range(sp.nR):
            G[:, sp.idx_phi[m]] = [dR[m][i, j] for (i, j) in pr]
        return G
    raise ValueError(target)

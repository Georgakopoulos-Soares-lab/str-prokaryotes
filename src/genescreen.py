"""Phylogenetic mixed model for gene families and gene sets against repeat measures, over all annotated species at once.

Model, on phylogenetically independent contrasts:  y = covariates + b * gene + g + e,  g ~ N(0, h K),  e ~ N(0, 1-h),
where K is the similarity of species in the content of all tested gene families. K takes up what is shared by genes that are gained
and lost together, as in genome-wide association studies of bacteria. Errors are also made robust to clades (sums of scores over
taxonomic orders); the larger of the two standard errors is used."""
import numpy as np
from scipy import stats, sparse

def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)

class Screen:
    def __init__(s, P, sd, ev, EV, C, cl):
        """P: n x m standardized contrasts of families, already free of covariates; ev, EV: eigenvalues and vectors of P'P/m; C: contrasts of covariates"""
        s.P, s.sd, s.ev, s.EV, s.cl = P, sd, ev, EV, cl; s.n, s.m = P.shape; s.q0 = np.linalg.qr(C)[0]; s.c = C.shape[1]; s.ng = cl.max() + 1
        s.S = sparse.csr_matrix((np.ones(s.n, np.float32), (cl, np.arange(s.n))), shape=(s.ng, s.n)); s.pos = ev > 1e-6 * ev.max(); s.df = s.n - s.c
    def rest(s, Y): Y = np.asarray(Y, float); Y = Y[:, None] if Y.ndim == 1 else Y; return Y - s.q0 @ (s.q0.T @ Y)
    def proj(s, Y): return np.asarray(s.EV.T @ (s.P.T @ Y.astype(np.float32)), float) / np.sqrt(s.m)     # sqrt(ev) * U'y
    def loglik(s, h, uy2, yy):
        d = h * s.ev[s.pos] + 1 - h; q = (uy2 / d).sum() + (yy - uy2.sum()) / (1 - h); s2 = q / s.df
        return -.5 * (s.df * np.log(s2) + np.log(d).sum() + (s.df - s.pos.sum()) * np.log(1 - h)), s2
    def fit(s, y, H=np.r_[0, .01, .02, .03, .05, .07, .1, .13, .16, .2, .25, .3, .4, .5, .6]):
        y = s.rest(y)[:, 0]; u = s.proj(y[:, None])[:, 0]; uy2 = u[s.pos] ** 2 / s.ev[s.pos]; yy = y @ y; L = [s.loglik(h, uy2, yy) for h in H]; i = int(np.argmax([l[0] for l in L])); return H[i], L[i][1], y, u
    def solve(s, y, u, h):
        """V^-1 y with V = h K + (1-h) I"""
        d = h * s.ev + 1 - h; w = np.where(s.pos, (1 / d - 1 / (1 - h)) / np.maximum(s.ev, 1e-12), 0); return y / (1 - h) + np.asarray(s.P @ (s.EV @ (w * u)).astype(np.float32), float) / np.sqrt(s.m)
    def diag(s, h):
        """x_j' V^-1 x_j for every standardized family"""
        d = h * s.ev + 1 - h; return s.m * np.asarray((s.EV ** 2) @ (s.ev / d).astype(np.float32), float)
    def families(s, y, h=None):
        h0, s2, y, u = s.fit(y) if h is None else (h, *s.fit(y, [h])[1:]); r = s.solve(y, u, h0); xx = s.diag(h0); b = np.asarray(s.P.T @ r.astype(np.float32), float) / xx; own = 1 - h0 / s.m * xx; se = np.sqrt(s2 * own / xx)   # the gene itself is taken out of K (rank-one downdate); b does not change
        A = np.empty((s.ng, s.m), np.float32); k = (b * xx / s.n).astype(np.float32)   # scores per clade, with the effect of the gene itself taken out
        for i in range(0, s.m, 2000): X = s.P[:, i:i + 2000]; A[:, i:i + 2000] = s.S @ (X * r[:, None].astype(np.float32) - X * X * k[i:i + 2000])
        cr = np.sqrt((A.astype(float) ** 2).sum(0) * s.ng / (s.ng - 1)) / xx; e = np.maximum(se, cr); t = b / e
        return dict(h=h0, s2=s2, b=b / s.sd, se=e / s.sd, z=t, p=2 * stats.t.sf(abs(t), s.ng - 1), zm=b / se, A=A, r=r, xx=xx)
    def columns(s, G, r, h, s2, pics=None):
        """the same test for other predictors, given their contrasts G; uses the full inverse"""
        G = s.rest(G); U = s.proj(G); d = h * s.ev + 1 - h; w = np.where(s.pos, (1 / d - 1 / (1 - h)) / np.maximum(s.ev, 1e-12), 0); xx = (G ** 2).sum(0) / (1 - h) + (w[:, None] * U ** 2).sum(0)
        b = G.T @ r / xx; se = np.sqrt(s2 / xx); A = s.S @ (G * r[:, None] - G * G * (b * xx / (G ** 2).sum(0))); cr = np.sqrt((A ** 2).sum(0) * s.ng / (s.ng - 1)) / xx; e = np.maximum(se, cr); return b, e, 2 * stats.t.sf(abs(b / e), s.ng - 1)

def pathways(scr, res, member, npres, minw=5, maxw=400, nrand=3000, seed=1):
    """Burden test: number of families of a set that a species has, with the whole set taken out of K. Calibrated on random sets of
    families matched for number and prevalence, so a set must differ from the average family, not only from zero."""
    h, s2 = res['h'], res['s2']; phi = h / scr.m; d = h * scr.ev + 1 - h; W = scr.EV * np.sqrt(scr.m * scr.ev / d)[None].astype(np.float32); c = np.asarray(scr.P.T @ res['r'].astype(np.float32), float)
    def one(j):
        A = np.asarray(W[j] @ W[j].T, float); w = scr.sd[j]; k = len(j); L = np.linalg.solve(np.eye(k) - phi * A, np.column_stack([A @ w, c[j]])); gAg = w @ L[:, 0]; gy = w @ L[:, 1]
        b = gy / gAg; return b, np.sqrt(s2 / gAg)
    rng = np.random.default_rng(seed); order = np.argsort(npres); rank = np.empty(len(order), int); rank[order] = np.arange(len(order)); out = []; null = []
    M = member.tocsr(); S = [M.indices[M.indptr[i]:M.indptr[i + 1]] for i in range(M.shape[0])]; ok = [i for i, s_ in enumerate(S) if minw <= len(s_) <= maxw]
    for i in ok: b, e = one(np.sort(S[i])); out.append((i, len(S[i]), b, e, b / e))
    for _ in range(nrand):
        s_ = S[ok[rng.integers(len(ok))]]; q = np.unique(order[np.clip(rank[s_] + rng.integers(-150, 151, len(s_)), 0, len(order) - 1)]); b, e = one(q); null.append((len(q), b / e))
    out = np.array(out); null = np.array(null); lk = np.log(null[:, 0]); co = np.polyfit(lk, np.abs(null[:, 1]) * np.sqrt(np.pi / 2), 2); mu = np.polyfit(lk, null[:, 1], 1)
    f = np.maximum(np.polyval(co, np.log(out[:, 1])), 1); m0 = np.polyval(mu, np.log(out[:, 1])); zc = (out[:, 4] - m0) / f; n0 = (null[:, 1] - np.polyval(mu, lk)) / np.maximum(np.polyval(co, lk), 1)
    p = np.array([(np.abs(n0) >= abs(x)).mean() for x in zc]); pn = 2 * stats.norm.sf(np.abs(zc)); return dict(index=out[:, 0].astype(int), k=out[:, 1].astype(int), b=out[:, 2], se=out[:, 3], z=out[:, 4], scale=f, zc=zc, p=pn, p_emp=p, null=null, null_tail=(np.abs(n0) > 1.96).mean())

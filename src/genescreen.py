"""Phylogenetic mixed model for gene families and gene sets against repeat measures, over all annotated species at once.

Model, on phylogenetically independent contrasts:  y = covariates + b * gene + g + e,  g ~ N(0, h K),  e ~ N(0, 1-h),
where K is the similarity of species in the content of all tested gene families. K takes up what is shared by genes that are gained
and lost together, as in genome-wide association studies of bacteria. Errors are also made robust to clades (sums over taxonomic orders of the
exact scores x * V^-1 (y - b x)); the larger of the two standard errors is used."""
import os, multiprocessing, subprocess
import ctypes as C
import numpy as np
from scipy import stats, sparse
from threadpoolctl import threadpool_limits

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
        A = np.empty((s.ng, s.m), np.float32); r4 = r.astype(np.float32); g = np.where(s.pos, 1 / (h0 * s.ev + 1 - h0) - 1 / (1 - h0), 0).astype(np.float32)   # scores per clade: x * (V^-1 y - b V^-1 x)
        if not hasattr(s, 'Z'): s.Z = s.P @ s.EV
        for i in range(0, s.m, 2000): X = s.P[:, i:i + 2000]; VX = X / np.float32(1 - h0) + s.Z @ (g[:, None] * s.EV[i:i + 2000].T); A[:, i:i + 2000] = s.S @ (X * (r4[:, None] - VX * b[i:i + 2000].astype(np.float32)))
        cr = np.sqrt((A.astype(float) ** 2).sum(0) * s.ng / (s.ng - 1)) * own / xx; e = np.maximum(se, cr); t = b / e   # xx / own is x' V^-1 x without the gene in K
        return dict(h=h0, s2=s2, b=b / s.sd, se=e / s.sd, z=t, p=2 * stats.t.sf(abs(t), s.ng - 1), zm=b / se, zr=b / cr, A=A, r=r, xx=xx)

def lib():
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'randomsets')
    if not os.path.exists(f + '.so'): subprocess.run(['gcc', '-O3', '-march=native', '-ffast-math', '-fopenmp-simd', '-shared', '-fPIC', '-o', f + '.so', f + '.c', '-lm'], check=True)
    return C.CDLL(f + '.so')
def ptr(a): return a.ctypes.data_as(C.c_void_p)

JOB = None
def job(i): return JOB(i)
def pathways(scr, res, member, npres, minw=5, maxw=400, nrand=1000, nmore=20000, seed=1, procs=None, strict=False):
    """Burden test: number of families of a set that a species has, with the whole set taken out of K. Every set is compared with its own random
    sets: as many families, each drawn from the 301 families closest in prevalence to one member. A family drawn twice is replaced by one
    at most 150 ranks from it, which can lie outside the 301; with strict=True it is drawn again from the 301 themselves. p is the share of random sets at least as far
    from their mean, with one added to both counts; sets with p < 0.1 are compared with nmore random sets."""
    h, s2 = res['h'], res['s2']; phi = h / scr.m; d = h * scr.ev + 1 - h; W = scr.EV * np.sqrt(scr.m * scr.ev / d)[None].astype(np.float32); B = W @ W.T; del W; c = np.asarray(scr.P.T @ res['r'].astype(np.float32), float); sd = scr.sd.astype(float)
    def many(J):   # J: sets x families
        k = J.shape[1]; A = B[J[:, :, None], J[:, None, :]].astype(float); w = sd[J]; y = c[J]; L = np.linalg.solve(np.eye(k) - phi * A, np.stack([np.einsum('ijk,ik->ij', A, w), y], -1)); g = np.einsum('ij,ij->i', w, L[..., 0]); b = np.einsum('ij,ij->i', w, L[..., 1]) / g; return b, np.sqrt(s2 / g)
    order = np.argsort(npres, kind='stable'); m = len(order); rank = np.empty(m, int); rank[order] = np.arange(m); M = member.tocsr()
    def draw(j, n, rng):
        J = np.empty((0, len(j)), int)
        while len(J) < n:
            q = np.clip(rank[j][None] + rng.integers(-150, 151, (n, len(j))), 0, m - 1)
            if strict:
                R = np.broadcast_to(rank[j], q.shape)
                for _ in range(200):
                    o = np.argsort(q, 1, kind='stable'); t = np.take_along_axis(q, o, 1); bad = np.zeros(q.shape, bool); np.put_along_axis(bad, o, np.r_['1', np.zeros((n, 1), bool), t[:, 1:] == t[:, :-1]], 1)
                    if not bad.any(): break
                    q[bad] = np.clip(R[bad] + rng.integers(-150, 151, bad.sum()), 0, m - 1)
            q = np.sort(q, 1)
            for _ in range(60):   # families drawn twice are drawn again
                bad = np.r_['1', np.zeros((n, 1), bool), q[:, 1:] == q[:, :-1]]
                if not bad.any(): break
                q[bad] = np.clip(q[bad] + rng.integers(-150, 151, bad.sum()), 0, m - 1); q.sort(1)
            J = np.vstack([J, q[~(q[:, 1:] == q[:, :-1]).any(1)]])
        return order[J[:n]]
    BO = np.ascontiguousarray(B[order][:, order], np.float32); co = c[order].astype(np.float32); so = sd[order].astype(np.float32)   # neighbours in prevalence are neighbours in memory
    def null(j, n, rng):
        J = rank[draw(j, n, rng)].astype(np.int32); J.sort(1); z = np.empty(n); f = lib().random_z; f.restype = C.c_long; bad = f(ptr(BO), C.c_long(m), ptr(J), C.c_long(n), len(j), ptr(co), ptr(so), C.c_float(phi), C.c_double(s2), ptr(z))
        if bad or not np.isfinite(z).all(): raise RuntimeError(f"{bad} random-set systems did not converge")
        return z
    def one(i):   # random numbers do not depend on the number of processes
        rng = np.random.default_rng([seed, i])
        j = np.sort(M.indices[M.indptr[i]:M.indptr[i + 1]])
        if not minw <= len(j) <= maxw: return
        b, e = many(j[None]); z = b[0] / e[0]; f = lambda v: (1 + (np.abs(v - v.mean()) >= abs(z - v.mean())).sum()) / (1 + len(v)); v = null(j, nrand, rng); p = f(v)
        if p < .1: v = null(j, nmore, rng); p = f(v)
        return i, len(j), b[0], e[0], z, v.mean(), v.std(), len(v), p
    lib(); global JOB; JOB = one; todo = np.argsort(-np.diff(M.indptr))   # largest sets first; each process uses one thread, because the systems are small
    with threadpool_limits(1), multiprocessing.get_context('fork').Pool(procs or min(4, os.cpu_count())) as pool: out = sorted(x for x in pool.imap_unordered(job, todo.tolist()) if x)
    JOB = None
    out = np.array(out); return dict(index=out[:, 0].astype(int), k=out[:, 1].astype(int), b=out[:, 2], se=out[:, 3], z=out[:, 4], mean=out[:, 5], sd=out[:, 6], n=out[:, 7].astype(int), p=out[:, 8])

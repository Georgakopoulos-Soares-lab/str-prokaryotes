# STR loci beside TIGR02436 and by distance from it: python 1_place_loci.py <tables> <work folder>
from shared import *
rng = np.random.default_rng(1)
H = pd.DataFrame(z['HT'], columns='gi ri st ln k cp c where fam gs ge gstr ufam ustr udist dfam dstr ddist base'.split())
H = H[(H.k >= 5) & (H.cp >= 4)].copy(); H['key'] = H.gi.values.astype(np.int64) * 32 + H.ri; H['mid'] = H.st + H.ln // 2
near = lambda f: ((H.ufam == f) & (H.udist.abs() <= 300)) | ((H.dfam == f) & (H.ddist.abs() <= 300))
H['tig'] = near(T); H['gxx'] = near(X); H['place'] = np.array(['between genes', 'inside a gene', 'across a gene end'], object)[H['where'].values]
H.to_pickle(W + '/loci.pkl'); tot = np.bincount(H.gi, minlength=ng); dens = tot / np.maximum(size, 1)
for nm, h, m in ((TIG, hT, H.tig), (GXX, hX, H.gxx), ('either', hT | hX, H.tig | H.gxx)): print(nm, 'genomes', h.sum(), 'STR loci', tot[h].sum(), 'within 300 bp', m.sum(), 'share %.4f' % (m.sum() / tot[h].sum()))
# loci in rings around the genes, and around control genes of similar length in the same genomes
G = pd.DataFrame(GT[:, :6], columns='gi ri s e plus fam'.split()); G['key'] = G.gi.values.astype(np.int64) * 32 + G.ri; L = (G.e - G.s).values
pos = np.sort(H.key.values * (1 << 25) + H.mid.values); R = [0, 300, 1000, 3000, 10000, 30000, 100000, 300000]; start = np.searchsorted(G.gi.values, np.arange(ng + 1))
def rings(g):
    k = g.key.values; ln = rl[k]; b = k * (1 << 25); C = []; A = []
    def count(lo, hi):
        lo = np.clip(lo, 0, ln).astype(np.int64); hi = np.clip(hi, 0, ln).astype(np.int64)
        return np.searchsorted(pos, b + hi) - np.searchsorted(pos, b + lo), hi - lo
    for a, c in zip(R[:-1], R[1:]):
        (n1, l1), (n2, l2) = count(g.s.values - c, g.s.values - a), count(g.e.values + a, g.e.values + c); C.append(n1 + n2); A.append(l1 + l2)
    return C, A
def ratio(c, a, gi):                     # interval from resampling genomes
    o = np.bincount(gi, c, ng); x = np.bincount(gi, a * dens[gi], ng); u = np.flatnonzero(x > 0)
    B = [(lambda r: o[r].sum() / x[r].sum())(rng.choice(u, len(u))) for _ in range(300)]
    return o.sum(), x.sum(), o.sum() / x.sum(), *np.percentile(B, [2.5, 97.5])
out = []
for nm, f in ((TIG, T), (GXX, X)):
    g = G[G.fam == f]; c = []
    for gi, i in zip(g.gi.values, g.index.values):
        a, b = start[gi], start[gi + 1]; d = np.abs(np.log(np.maximum(L[a:b], 1) / L[i])); q = np.flatnonzero((d < .2) & ~np.isin(G.fam.values[a:b], [T, X, DUF1, DUF2])); c.append(a + rng.choice(q) if len(q) else -1)
    c = np.array(c); cg = G.iloc[c[c >= 0]]; r1, r2 = rings(g), rings(cg)
    for i in range(len(R) - 1): out.append((nm, R[i], R[i + 1], *ratio(r1[0][i], r1[1][i], g.gi.values), *ratio(r2[0][i], r2[1][i], cg.gi.values)))
pd.DataFrame(out, columns='family from_bp to_bp loci expected ratio low high control_loci control_expected control_ratio control_low control_high'.split()).to_csv(W + '/distance.csv', index=False)

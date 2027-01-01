# repeated units, spread, flanks and the comparison within genera: python 4_compare.py <tables> <work folder>
from shared import *
rng = np.random.default_rng(5); H = pd.read_pickle(W + '/loci.pkl'); o = sorted(pickle.load(open(W + '/units.pkl', 'rb')), key=lambda x: x[0]); S = []
def note(measure, tig, other=None, unit='%', basis=''): S.append((measure, tig, other, unit, basis)); print(*S[-1], sep=' | ')
pc = lambda v: round(100 * float(np.mean(v)), 2)
R = pd.DataFrame([r for x in o for r in x[1]], columns='gi i cu u up dn fu fd'.split()).set_index('i'); R = R.join(H[['ri', 'st', 'ln', 'mid', 'k', 'cp', 'where', 'tig', 'place']]); BC = np.zeros((ng, 4))
for x in o: BC[x[0]] = x[5]
R['h'] = hT[R.gi.values]; R['m'] = R.groupby(['gi', 'cu']).cu.transform('size')
# chance: units of the same length drawn from the base composition of each genome
nu = []
for k, c in zip(R.k.values, BC[R.gi.values].cumsum(1)):
    while 1:
        u = ''.join('ACGT'[min(3, int(j))] for j in np.searchsorted(c, rng.random(k)))
        if len(set(u)) > 1 and not any(k % d == 0 and u == u[:d] * (k // d) for d in range(1, k)): break
    nu.append(canon(u))
R['nu'] = nu; R['nm'] = R.groupby(['gi', 'nu']).nu.transform('size'); O = R[~R.tig]; h, c = O[O.h], O[~O.h]; A = R[R.h]
tot = np.bincount(H.gi, minlength=ng)
note('Genomes', hT.sum(), c.gi.nunique() and len({x[0] for x in o if not hT[x[0]]}), 'genomes', 'Second column: genomes of the same genera without TIGR02436')
note('STR loci', len(A), len(c), 'loci'); note('STR loci within 300 bp of TIGR02436', int(A.tig.sum()), None, 'loci'); note('STR loci within 300 bp of TIGR02436', pc(A.tig))
note('STR loci within 300 bp of GxxExxY', int(H.gxx.sum()), None, 'loci', f'Of {tot[hX].sum():,} STR loci in {hX.sum():,} genomes with GxxExxY')
for l in ('between genes', 'inside a gene', 'across a gene end'): note('STR loci ' + l, pc(A.place == l), pc(c.place == l))
for k in range(5, 10): note(f'STR loci with a unit of {k} bp', pc(A.k == k), pc(c.k == k))
rows = [(t, pc(h.m >= t), pc(c.m >= t), pc(h.nm >= t)) for t in (2, 5, 10)]; pd.DataFrame(rows, columns='loci_with_the_same_unit with_TIGR02436 same_genera_without expected_with_TIGR02436'.split()).to_csv(W + '/sharing.csv', index=False)
for t, a, b, e in rows: note(f'Loci whose unit is at {t} or more loci of the genome', a, b, '%', f'Loci beside TIGR02436 left out. Expected from base composition {e}%')
x = h[phylum[h.gi.values] != 'Cyanobacteriota']; note('The same at 5 or more loci, without Cyanobacteriota', pc(x.m >= 5), None, '%', f'Expected from base composition {pc(x.nm >= 5)}%')
n1 = h.groupby('gi').m.transform('size'); n2 = c.groupby('gi').m.transform('size'); note('Loci whose unit is at 2 or more loci, genomes with 10-20 loci', pc(h.m[n1.between(10, 20)] >= 2), pc(c.m[n2.between(10, 20)] >= 2), '%', 'Genomes with more loci share units more easily')
n = np.sort(tot[hT])[::-1]; note('STR loci held by the tenth of genomes with most', pc(n[:len(n) // 10].sum() / n.sum())); note('STR loci in Cyanobacteriota', pc(phylum[A.gi.values] == 'Cyanobacteriota'))
# position: share of loci and of sequence within 30 kb, and spread over the largest replicon
def within(K, d=30000):
    near = np.zeros(len(K), bool); ex = 0; dens = np.bincount(h.gi, minlength=ng) / np.maximum(size, 1); ix = (K.gi.values.astype(np.int64) * 32 + K.ri.values); by = pd.Series(np.arange(len(K))).groupby(ix).indices; g = GT[GT[:, 5] == T]; key = g[:, 0].astype(np.int64) * 32 + g[:, 1]
    for k in np.unique(key):
        iv = []
        for a, b in sorted(g[key == k][:, 2:4].tolist()):
            a, b = max(0, a - d), min(rl[k], b + d)
            if iv and a <= iv[-1][1]: iv[-1][1] = max(iv[-1][1], b)
            else: iv.append([a, b])
        ex += sum(b - a for a, b in iv) * dens[k // 32]
        if k in by: m = K.mid.values[by[k]]; near[by[k]] = np.any([(m >= a) & (m < b) for a, b in iv], 0)
    return near, ex
w, _ = within(A); note('STR loci more than 30 kb from TIGR02436', pc(~w)); w, ex = within(h); note('Other STR loci within 30 kb of TIGR02436', pc(w), None, '%', f'Expected from the share of sequence {100 * ex / len(h):.1f}%')
big = rl.reshape(ng, 32).argmax(1); y = h[h.ri.values == big[h.gi.values]]; b = (y.mid.values / rl[y.gi.values * 32 + y.ri.values] * 20).astype(int).clip(0, 19); C = np.zeros((ng, 20)); np.add.at(C, (y.gi.values, b), 1); q = C.sum(1) >= 40
note('Twentieths of the chromosome with an STR locus, genomes with 40 or more loci', float(np.median((C[q] > 0).sum(1))), None, 'of 20', f'Median of {q.sum()} genomes; {np.median(20 * (1 - .95 ** C[q].sum(1))):.1f} expected at random'); note('Loci on the largest replicon', pc(h.ri.values == big[h.gi.values]), None, '%', f'The largest replicon holds {100 * rl.reshape(ng, 32).max(1)[hT].sum() / size[hT].sum():.0f}% of the sequence')
k = h.gi.values.astype(np.int64) * 32 + h.ri.values; f = lambda p: (lambda s: np.mean((np.diff(s) < 1000) & (np.diff(s >> 25) == 0)))(np.sort(k * (1 << 25) + p)); note('Loci whose next locus is within 1 kb', round(100 * f(h.mid.values), 1), None, '%', f'{100 * f((rng.random(len(h)) * rl[k]).astype(np.int64)):.1f}% for random positions')
# flanks and opposite arms
rn = pd.DataFrame([r for x in o for r in x[3]], columns=['gi', 'a', 'b']); rn['v'] = rn[['a', 'b']].max(axis=1) >= 2; rn = rn.groupby('gi').v.mean(); res = []
for s in (h, c): s = s[s['where'] == 0]; g = s.groupby('gi').size(); g = g[g.index.isin(rn.index)]; res.append((pc(s[['fu', 'fd']].max(axis=1) >= 2), 100 * (g * rn[g.index]).sum() / g.sum()))
note('Loci between genes with a flanking 20-mer found at least three times in the genome', res[0][0], res[1][0], '%', f'Random places between genes: {res[0][1]:.0f}% and {res[1][1]:.0f}%')
arm = lambda s: pc((s.up >= 0) | (s.dn >= 0)); ch = [v[0] for x in o if hT[x[0]] for v in x[2] if v[0] >= 0]; note('Loci beside TIGR02436 with the complementary unit within 1.5 kb', arm(R[R.tig])); note('Other loci with the complementary unit within 1.5 kb', arm(h), arm(c), '%', f'{pc(ch)}% with the unit of another locus of the genome')
U = h.groupby(['gi', 'cu']).size().to_dict(); note('Units beside TIGR02436 also found elsewhere in the genome', pc([(g, u) in U for g, u in zip(R[R.tig].gi, R[R.tig].cu)])); V = set(zip(R[R.tig].gi, R[R.tig].cu)); note('Other loci with the unit of a locus beside TIGR02436', pc([v in V for v in zip(h.gi, h.cu)]))
# loci per base against genomes of the same genus without TIGR02436; interval from resampling genera
gi = pd.factorize(genus)[0]; G = gi.max() + 1; E = []
def excess(name, y, mask=np.ones(ng, bool), base=None):
    ok = mask & (genus != '') & (size > 0); hb = np.bincount(gi, hT * size * ok, G); cb = np.bincount(gi, ~hT * size * ok, G); g = np.flatnonzero((hb > 0) & (cb > 0)); a = np.bincount(gi, y * hT * ok, G)[g]; e = np.bincount(gi, y * ~hT * ok, G)[g] / cb[g] * hb[g]
    r = [(lambda q: a[q].sum() / max(e[q].sum(), 1e-9))(rng.integers(len(g), size=len(g))) for _ in range(1000)]; d = a.sum() - e.sum()
    E.append((name, len(g), a.sum(), e.sum(), a.sum() / e.sum() if e.sum() else np.nan, *(np.percentile(r, [2.5, 97.5]) if e.sum() else (np.nan, np.nan)), 100 * d / base if base else np.nan)); return d, g, a - e, (a > e).mean()
cnt = lambda m, K=H: np.bincount(K.gi[m], minlength=ng).astype(float); base, g, d, up = excess('All STR loci', cnt(H.k > 0)); E[0] = (*E[0][:-1], 100.); m = np.isin(gi, g)
note('Genomes in the comparison within genera', int((hT & m).sum()), int((~hT & m).sum()), 'genomes', f'{len(g)} genera; more STR loci per base with TIGR02436 in {100 * up:.0f}% of them')
excess('Within 300 bp of TIGR02436', cnt(H.tig), base=base)
for k in range(5, 10): excess(f'{k} bp unit', cnt((H.k == k) & ~H.tig), base=base)
for l, t in (('between genes', 'Between genes'), ('inside a gene', 'Inside genes'), ('across a gene end', 'Across a gene end')): excess(t, cnt((H.place == l) & ~H.tig), base=base)
for t, v in (('Unit at one locus', (1, 1)), ('Unit at 2-4 loci', (2, 4)), ('Unit at 5 or more loci', (5, 10**9))): excess(t, cnt(R.m.between(*v) & ~R.tig, R), base=base)
top = g[np.argsort(-d)[:5]]; oth = cnt(~H.tig); excess('Without Cyanobacteriota', oth, phylum != 'Cyanobacteriota'); excess('Without the five genera with the largest excess', oth, ~np.isin(gi, top))
pd.DataFrame(E, columns='STR_loci genera with_TIGR02436 expected_from_same_genera ratio low high share_of_excess_percent'.split()).to_csv(W + '/excess.csv', index=False); print(pd.DataFrame(E).round(2).to_string())
pd.DataFrame(S, columns='measure with_TIGR02436 same_genera_without unit note'.split()).to_csv(W + '/summary.csv', index=False)
# three genomes to draw: in each phylum, the genome nearest the median share of loci with a unit at 5 or more loci
maps = []
for p, lo, hi in (('Cyanobacteriota', 100, 300), ('Pseudomonadota', 60, 150), ('Bacteroidota', 40, 120)):
    s = h[phylum[h.gi.values] == p]; n = s.groupby('gi').size(); v = s.groupby('gi').m.agg(lambda y: (y >= 5).mean())[n[n.between(lo, hi)].index]; i = (v - v.median()).abs().idxmin(); s = s[(s.gi == i) & (s.ri == big[i])]; us = s.cu.value_counts().index[:3]; nm = ' '.join(Q.organism_name.iloc[i].split()[:2])
    g = GT[(GT[:, 0] == i) & (GT[:, 1] == big[i]) & (GT[:, 5] == T)]
    for l, q in [(TIG, (g[:, 2] + g[:, 3]) // 2)] + [(f'({u})n', s.mid[s.cu == u]) for u in us] + [('Other STR loci', s.mid[~s.cu.isin(us)])]: maps += [(Q.index[i], nm, rl[i * 32 + big[i]], l, int(b)) for b in sorted(q)]
pd.DataFrame(maps, columns='assembly organism chromosome_bp row position_bp'.split()).to_csv(W + '/maps.csv', index=False); R.to_pickle(W + '/loci_with_units.pkl')

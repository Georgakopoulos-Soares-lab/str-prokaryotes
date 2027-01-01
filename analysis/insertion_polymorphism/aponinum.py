# Cyanobacterium aponinum: copies with the shared ends, their direct repeats, and the state of every site in twelve strains from assemblies, Illumina and Nanopore reads
import os, sys, gzip, glob, pickle, collections
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import merge
W = sys.argv[1]; OUT = sys.argv[2]; sp = 'Cyanobacterium aponinum'; rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
d = pickle.load(open(W + '/catalogue/Cyanobacterium_aponinum.pk', 'rb')); L = merge.loci(d); T = pd.read_csv(W + '/asm_list.tsv', sep='\t').set_index('acc')
name = {'GCF_000317675.1': 'PCC 10605', 'GCF_002736005.1': 'IPPAS B-1201', 'GCF_009710015.1': '0216', 'GCF_014697365.1': 'FACHB-4101', 'GCF_033798705.1': 'AL20115', 'GCF_035320825.1': 'UTEX 3221', 'GCF_038630775.1': 'UTEX 3222', 'GCF_045345185.1': 'AL20118'}
extra = {'SAMN46085496': 'ZR-1', 'SAMN46085497': 'ZR-2', 'SAMN46085498': 'ZR-3', 'SAMN47476411': 'ZR-7'}
TL, TR = 'CTGACGTTACGCACTTATTG', 'CTTTTTGCGTAACATCAG'


def gen(a): return {x.split('\n', 1)[0]: x.split('\n', 1)[1].strip() for x in gzip.open(f'{W}/asm/{a}.fa.gz', 'rt').read().split('>')[1:]}


def hits(q, p, mm):
    x = np.frombuffer(q.encode(), np.uint8); n = len(q) - len(p) + 1; s = np.zeros(max(n, 0), np.int16)
    for i, c in enumerate(p.encode()): s += x[i:n + i] != c
    return np.flatnonzero(s <= mm)


rows = []
for a in d['accs']:
    for ctg, q0 in gen(a).items():
        for st, q in (('+', q0), ('-', rc(q0))):
            if len(q) < 100: continue
            r = hits(q, TR, 3) + len(TR)
            for i in hits(q, TL, 3):
                j = r[(r > i + 40) & (r < i + 1300)]
                if not len(j): continue
                j = int(j[0]); i = int(i); g = [c['lt'] for c in d['copies'][a] if c['ctg'] == ctg and i <= (c['a'] if st == '+' else len(q) - c['b']) < j]
                t = max((n for n in range(5, 13) if q[i - n:i] == q[j:j + n]), default=0)
                rows.append((name[a], a, ctg, st, i if st == '+' else len(q) - j, j - i, g[0] if g else '', q[i - t:i], q[i - 25:i], q[j:j + 25], q[i:j]))
X = pd.DataFrame(rows, columns='strain assembly contig strand start length gene direct_repeat left_flank right_flank sequence'.split()); X.to_csv(OUT + '/aponinum_copies_with_shared_ends.csv', index=False)
g = X[X.gene != '']; print('copies with ends', len(X), 'with gene', len(g), 'direct repeat 7-8 bp', g.direct_repeat.str.len().between(7, 8).sum(), 'none', (g.direct_repeat == '').sum(), '| without gene', (X.gene == '').sum(), X[X.gene == ''].length.describe().to_dict(), (X[X.gene == ''].direct_repeat != '').sum())
print(g.direct_repeat.value_counts().to_dict()); print('length mod', g.length.value_counts().head(8).to_dict())
Q = pickle.load(open(W + '/results.pk', 'rb')); LT = Q['LT']; DT = pickle.load(open(W + '/final_sr.pk', 'rb'))[2]; R = pd.read_pickle(W + '/runs.pkl').drop_duplicates('acc').set_index('acc').biosample
bn = {**{T.biosample[a]: n for a, n in name.items()}, **extra}; ends = {(r.assembly, r.gene): r for r in g.itertuples()}; S = collections.defaultdict(dict)
for k, l in enumerate(L):
    for a, n in name.items(): S[(k, n)]['assembly'] = l['state'][a]
for r in DT[(DT.sp == sp) & (DT.source == 'reads')].itertuples(): S[(r.locus, bn[R[r.strain]])]['illumina'] = r.call
for r in LT[LT.sp == sp].itertuples(): S[(r.locus, bn[r.biosample])]['nanopore'] = r.call
out = []; ag = collections.Counter()
for k, l in enumerate(L):
    m = []
    for i in l['sites']:
        s = d['sites'][i]; m += [ends[(s['rep'], s['copy']['lt'])]] if (s['rep'], s['copy']['lt']) in ends else []; m += [ends[(a, x['lt'])] for a, x in s['geno'].items() if x.get('lt') and (a, x['lt']) in ends]
    if not m: continue
    c = d['sites'][l['sites'][0]]['copy']; t = collections.Counter(x.direct_repeat for x in m).most_common(1)[0][0]
    for n in bn.values():
        v = S.get((k, n), {}); z = {x: y for x, y in v.items() if y in ('occupied', 'empty')}
        if len(z) > 1: ag[len(set(z.values())) == 1] += 1
        call = z.get('nanopore') or z.get('assembly') or z.get('illumina') or ''
        out.append(dict(locus=k, left_gene=c['nu'].replace('%2C', ','), right_gene=c['nd'].replace('%2C', ','), direct_repeat=t, strain=n, call=call, **{x: v.get(x, '') for x in ('assembly', 'illumina', 'nanopore')}))
Y = pd.DataFrame(out); var = Y.groupby('locus').call.apply(lambda v: ('occupied' in set(v)) and ('empty' in set(v))); Y['variable'] = Y.locus.map(var); Y.to_csv(OUT + '/panel_d_aponinum_sites.csv', index=False)
v = Y[Y.variable]; print('loci with ends', Y.locus.nunique(), 'variable', v.locus.nunique(), 'with repeat', v[v.direct_repeat != ''].locus.nunique(), 'agreement of two or more sources', dict(ag))
print(v[v.call == 'occupied'].groupby('locus').strain.nunique().value_counts().sort_index().to_dict())

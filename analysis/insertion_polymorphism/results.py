# All results from the saved read counts: long reads, arms, Cyanobacterium aponinum, controls. Writes results.pk
import os, sys, re, io, gzip, glob, pickle, collections, subprocess
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import merge, calls
W = sys.argv[1]; rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
T = pd.read_csv(W + '/asm_list.tsv', sep='\t'); R = pd.read_pickle(W + '/runs.pkl'); rb = R.drop_duplicates('acc').set_index('acc'); r_bs = rb.biosample; bs2asm = dict(zip(T.biosample, T.acc))
RN, PL, DT, FO = pickle.load(open(W + '/final_sr.pk', 'rb'))
CAT = {}
for f in glob.glob(W + '/catalogue/*.pk'):
    d = pickle.load(open(f, 'rb')); d['loci'] = merge.loci(d); d['cl'] = merge.clusters(d['accs'], d['mash'], .001); CAT[d['sp']] = d


def arrays(s, mn=3):
    """tandem arrays of 5-9 bp units with at least mn perfect copies: (start, end, unit)"""
    o = []
    for k in range(5, 10):
        for m in re.finditer(r'(?=(([ACGT]{%d})\2{%d,}))' % (k, mn - 1), s):
            u = m.group(2)
            if any(k % q == 0 and u == u[:q] * (k // q) for q in range(1, k)): continue
            o.append((m.start(), m.start() + len(m.group(1)), u))
    o.sort(key=lambda x: (-(x[1] - x[0]), x[0])); r = []
    for a in o:
        if all(a[1] <= b[0] or a[0] >= b[1] for b in r): r.append(a)
    return r


def canon(u):
    r = [u[i:] + u[:i] for i in range(len(u))]; v = rc(u); return min(r + [v[i:] + v[:i] for i in range(len(v))])


# ---- long reads
rows = []; nerr = 0; LM = {}; PLAT = {}
for f in sorted(glob.glob(W + '/lrout2/*.pk')):
    x = pickle.load(open(f, 'rb'))
    if x.get('err'): nerr += 1; continue
    a = x['acc']; d = CAT[x['sp']]; asm = bs2asm.get(r_bs[a]); PLAT[a] = x['plat']; msh = f'{W}/lrout2/{a}.msh'
    m = calls.mashd([msh], W + '/catalogue/' + x['sp'].replace(' ', '_').replace('/', '_') + '.msh') if os.path.exists(msh) else {}
    LM[a] = min([v[0] for v in m.values()] or [1])
    for k, l in enumerate(d['loci']):
        if l['rt']: continue
        v = [x['sites'][i] for i in l['sites']]; b = int(np.argmax([y['full'] for y in v])); y = v[b]; s = d['sites'][l['sites'][b]]; c = s['copy']
        r = dict(run=a, sp=x['sp'], locus=k, platform=x['plat'], biosample=r_bs[a], mash=LM[a], full=y['full'], empty=max(z['empty'] for z in v), assembly_state=l['state'].get(asm) if asm in d['accs'] else None, own_window=s['rep'] == asm)
        if y['arms']:
            g = np.array(y['arms']); r.update(left=np.median(g[:, 0]), right=np.median(g[:, 1]), gene=np.median(g[:, 2]), identity=np.median(y['ident']))
            gu = c['gu'] if c['gu'] is not None else 300; gd = c['gd'] if c['gd'] is not None else 300; al = max(0, c['gs'] - min(max(gu, 0), 400)); ar = min(len(c['win']), c['ge'] + min(max(gd, 0), 400))
            r.update(exp_left=c['gs'] - (max(0, al - 150) + 10), exp_right=min(len(c['win']), ar + 150) - 10 - c['ge'])
        n = L_ = R_ = B_ = 0
        for q, (u0, u1, u2) in zip(y['seqs'], y['arms']):
            z = arrays(q); p = any(e[1] <= u0 + 15 for e in z); w = any(e[0] >= u0 + u2 - 15 for e in z); n += 1; L_ += p; R_ += w; B_ += p and w
        r.update(molecules_read=n, array_left=L_, array_right=R_, array_both=B_); rows.append(r)
LT = pd.DataFrame(rows)
LT['call'] = np.where((LT.full >= 3) & (LT.full >= 9 * LT['empty']), 'occupied', np.where((LT['empty'] >= 3) & (LT['empty'] >= 9 * LT.full), 'empty', np.where((LT.full >= 3) & (LT['empty'] >= 3), 'both', 'none')))
# ---- arms in assemblies
rows = []
for sp, d in CAT.items():
    for k, l in enumerate(d['loci']):
        if l['rt']: continue
        for i in l['sites']:
            for a, g in d['sites'][i]['geno'].items():
                if g['state'] != 'occupied' or 'idx' not in g: continue
                c = d['copies'][a][g['idx']]; w = c['win']; gu = c['gu'] if c['gu'] is not None else 300; gd = c['gd'] if c['gd'] is not None else 300
                lo, hi = max(0, c['gs'] - min(max(gu, 0), 400) - 10), min(len(w), c['ge'] + min(max(gd, 0), 400) + 10)
                for side, (x, y) in dict(left=(lo, c['gs'] + 5), right=(c['ge'] - 5, hi)).items():
                    A = arrays(w[x:y]); z = A[0] if A else None
                    rows.append((sp, k, a, d['cl'][a], c['lt'], side, canon(z[2]) if z else None, (z[1] - z[0]) // len(z[2]) if z else 0))
AR = pd.DataFrame(rows, columns='sp locus acc lineage locus_tag side unit copies'.split()).drop_duplicates(['sp', 'locus', 'acc', 'side'])
v = []
for (s, k, side), g in AR[AR.copies >= 3].groupby(['sp', 'locus', 'side']):
    u = g.unit.mode()[0]; q = g[g.unit == u]
    if q.lineage.nunique() >= 2: v.append((s, k, side, u, q.lineage.nunique(), q.copies.min(), q.copies.max(), q.copies.nunique(), ' '.join(map(str, sorted(q.copies)))))
AV = pd.DataFrame(v, columns='sp locus side unit lineages fewest most different_counts all_counts'.split())
# ---- controls in the same species
v = []
for f in glob.glob(W + '/controls/*.pk'):
    d = pickle.load(open(f, 'rb')); cl = merge.clusters(d['accs'], d['mash'], .001)
    for s in d['sites']:
        cc = collections.defaultdict(set)
        for a, g in s['geno'].items(): cc[g['state']].add(cl[a])
        v.append((d['sp'], s['copy']['lt'], len(cc['occupied']), len(cc['empty'])))
CO = pd.DataFrame(v, columns='sp locus_tag occupied empty'.split())
v = []
for sp, d in CAT.items():
    for k, l in enumerate(d['loci']):
        cc = collections.defaultdict(set); s = d['sites'][l['sites'][0]]['copy']
        for a, st in l['state'].items(): cc[st].add(d['cl'][a])
        v.append((sp, k, l['rt'], s['same'], len(cc['occupied']), len(cc['empty'])))
LA = pd.DataFrame(v, columns='sp locus rt same_strand occupied empty'.split())
pickle.dump(dict(LT=LT, AR=AR, AV=AV, CO=CO, LA=LA, nerr=nerr, LM=LM, PLAT=PLAT), open(W + '/results.pk', 'wb')); print('saved', len(LT), nerr)

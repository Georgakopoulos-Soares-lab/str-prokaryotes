# Catalogue of insertion sites of one species: places every TIGR02436 window in every assembly of the species
# and calls the site occupied, empty (neighbors joined, >=200 bp shorter) or other.
import time, sys, os, gzip, pickle, subprocess, collections, shutil
import pandas as pd
from multiprocessing import Pool
W = sys.argv[1]; OUT = W + '/controls'; os.makedirs(OUT, exist_ok=True); TMP = W + '/tmp'; os.makedirs(TMP, exist_ok=True)
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
CUT = 0.0005


CT = pickle.load(open(W + '/controls.pk', 'rb'))


def run(c): return subprocess.run(c, shell=True, capture_output=True, text=True, check=True).stdout


def anchors(c):
    """last base of the left neighbor and first base of the right one, in window coordinates (at most 400 bp from the gene)"""
    gu = c['gu'] if c['gu'] is not None else 300; gd = c['gd'] if c['gd'] is not None else 300
    return max(0, c['gs'] - min(max(gu, 0), 400)), min(len(c['win']), c['ge'] + min(max(gd, 0), 400))


def place(c, hs):
    """hs: HSPs of this window on one contig and strand, subject coordinates already on the + direction"""
    al, ar = anchors(c); gl = c['ge'] - c['gs']; best = None
    # an occupied site may be one HSP or several: collect left and right flank anchors
    Ls = [h for h in hs if min(h['qe'], al) - h['qs'] >= 150]; Rs = [h for h in hs if h['qe'] - max(h['qs'], ar) >= 150]
    for l in Ls:
        for r in Rs:
            if l is r:
                cand = ('occupied', l['sc'], 0, None, None, l['pi'], l['ss'] + (c['gs'] - l['qs']))
            else:
                if r['ss'] < l['ss'] or r['qs'] < l['qs']: continue
                dq = r['qs'] - l['qe']; ds = r['ss'] - l['se']; ins = dq - ds
                if ds > 5000 or ds < -60: continue
                sc = l['sc'] + r['sc']; cov = 0
                for h in hs:
                    if h['ss'] >= l['ss'] and h['se'] <= r['se']: cov = max(cov, min(h['qe'], c['ge']) - max(h['qs'], c['gs']))
                if cov >= 0.7 * gl and abs(ins) < 400: st = 'occupied'
                elif ins >= 200 and ds <= 150 and cov < 0.3 * gl: st = 'empty'
                else: st = 'other'
                cand = (st, sc, -min(ds, 0), l['qe'], r['qs'], (l['pi'] + r['pi']) / 2, l['ss'] + (c['gs'] - l['qs']), ds, ins)
            if best is None or cand[1] > best[1]: best = cand
    return best


def species(job):
    sp, accs = job; f = f"{OUT}/{sp.replace(' ', '_').replace('/', '_')}.pk"
    if os.path.exists(f): return sp, -1
    d = f"{TMP}/c{os.getpid()}"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    while not all(os.path.exists(f'{W}/asm/{a}.pk') for a in accs) and 'DONE' not in open(W + '/fetch.log').read(): time.sleep(3)
    accs = [a for a in accs if os.path.exists(f'{W}/asm/{a}.pk')]
    cp = {a: CT.get(a, []) for a in accs}; clen = {}
    with open(d + '/db.fa', 'w') as o:
        for a in accs:
            t = gzip.open(f'{W}/asm/{a}.fa.gz', 'rt').read(); open(f'{d}/{a}.fa', 'w').write(t)
            for x in t.split('>')[1:]:
                h, s = x.split('\n', 1); clen[a + '|' + h] = len(s.strip()); o.write(f'>{a}|{h}\n{s}')
    run(f"mash sketch -s 5000 -p 1 -o {d}/m {' '.join(f'{d}/{a}.fa' for a in accs)}"); M = {}
    for l in run(f'mash dist {d}/m.msh {d}/m.msh').split('\n'):
        if l:
            q = l.split('\t'); M[(q[0].split('/')[-1][:-3], q[1].split('/')[-1][:-3])] = float(q[2])
    run(f'makeblastdb -in {d}/db.fa -dbtype nucl -out {d}/db')
    order = sorted(accs, key=lambda a: (-len(cp[a]), accs.index(a))); done = set(); sites = []
    for a in order:
        todo = [c for c in cp[a] if (a, c['ctg'], c['a']) not in done and c['gs'] >= 300 and len(c['win']) - c['ge'] >= 300]
        if not todo: continue
        open(d + '/q.fa', 'w').write(''.join(f">{i}\n{c['win']}\n" for i, c in enumerate(todo)))
        t = run(f"blastn -task blastn -word_size 15 -evalue 1e-15 -perc_identity 75 -query {d}/q.fa -db {d}/db -dust no -max_target_seqs 5000 -outfmt '6 qseqid sseqid pident qstart qend sstart send bitscore'")
        H = collections.defaultdict(list)
        for l in t.split('\n'):
            if not l: continue
            q, s, pi, qs, qe, ss, se, sc = l.split('\t'); qs, qe, ss, se = int(qs) - 1, int(qe), int(ss), int(se); st = '+' if ss < se else '-'
            if st == '-': n = clen[s]; ss, se = n - ss + 1, n - se + 1
            H[(int(q), s, st)].append(dict(qs=qs, qe=qe, ss=ss - 1, se=se, pi=float(pi), sc=float(sc)))
        for i, c in enumerate(todo):
            if (a, c['ctg'], c['a']) in done: continue
            per = {}
            for (q, s, st), hs in H.items():
                if q != i: continue
                b = place(c, hs)
                if b:
                    g = s.split('|')[0]
                    if g not in per or b[1] > per[g][0][1]: per[g] = (b, s.split('|')[1], st)
            G = {}
            for g in accs:
                if g not in per: G[g] = dict(state='absent'); continue
                b, s, st = per[g]; r = dict(state=b[0], pid=b[5], ctg=s, strand=st); r['pos'] = b[6] if st == '+' else clen[g + '|' + s] - b[6] - (c['ge'] - c['gs'])
                if b[0] == 'occupied':
                    pos = r['pos']
                    k = min(((abs(x['a'] - pos), j) for j, x in enumerate(cp[g]) if x['ctg'] == s), default=None)
                    if k and k[0] < 450: x = cp[g][k[1]]; done.add((g, x['ctg'], x['a'])); r['lt'] = x['lt']; r['idx'] = k[1]
                if b[0] == 'empty':
                    r.update(ov=b[2], qe1=b[3], qb2=b[4], ds=b[7], ins=b[8])
                G[g] = r
            done.add((a, c['ctg'], c['a'])); sites.append(dict(sp=sp, rep=a, copy=c, geno=G))
    pickle.dump(dict(sp=sp, accs=accs, mash=M, sites=sites, copies=cp), open(f + '.t', 'wb')); os.replace(f + '.t', f); shutil.copy(d + '/m.msh', f[:-3] + '.msh'); shutil.rmtree(d)
    return sp, len(sites)


if __name__ == '__main__':
    T = pd.read_csv(W + '/asm_list.tsv', sep='\t'); T['sp2'] = T.sp
    SP = set(l.strip() for l in open(W + '/species.txt')); J = [(s, list(g.acc)) for s, g in T[T.sp.isin(SP)].groupby('sp')]
    with Pool(int(sys.argv[2])) as p:
        for i, r in enumerate(p.imap_unordered(species, [j for j in J if any(a in CT for a in j[1]) and len(j[1]) > 1])):
            if i % 50 == 0 or r[1] == 0: print(i, r, flush=True)
    print('DONE', len(J), flush=True)

# Reads each public run of a species (from the SRA copy on Amazon S3), maps it to the 1 kb windows around all insertion
# sites of that species and counts, per site: reads across both edges of the insertion, reads across the empty site
# (neighbors joined), and element ends that continue into sequence other than the known neighbor.
import sys, os, pickle, subprocess, collections, time
import numpy as np, pandas as pd, pysam
from multiprocessing import Pool
W, LISTF, OUTD, NP = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); MODE = sys.argv[5] if len(sys.argv) > 5 else 'sr'
os.makedirs(OUTD, exist_ok=True); TMP = os.environ.get('RTMP', W + '/tmp'); A = 20
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def anchors(c):
    gu = c['gu'] if c['gu'] is not None else 300; gd = c['gd'] if c['gd'] is not None else 300
    return max(0, c['gs'] - min(max(gu, 0), 400)), min(len(c['win']), c['ge'] + min(max(gd, 0), 400))


def edges(s):
    """edges of the element from the first assembly with a clean empty site, else None"""
    e = [(g['qe1'] - g['ov'], g['qb2'], g['ov'], g['ds']) for g in s['geno'].values() if g['state'] == 'empty']
    return collections.Counter(e).most_common(1)[0][0] if e else None


def sh(c, t=1500): return subprocess.run(c, shell=True, capture_output=True, text=True, timeout=t)


def find_join(w, q, lo, hi, step=1):
    """offset and window position of the first exact 20-mer of q inside w[lo:hi]"""
    for o in range(0, min(len(q) - A, 150) + 1, step):
        i = w.find(q[o:o + A], lo, hi)
        if i >= 0:
            x, y = q[o:o + 60], w[i:i + 60]; m = min(len(x), len(y))
            if sum(a == b for a, b in zip(x, y)) >= 0.85 * m: return o, i
    return None


def scan(bam, S):
    n = len(S); wl = [len(s['copy']['win']) for s in S]; span = [np.zeros(l + 1, int) for l in wl]
    emp = [collections.Counter() for _ in S]; fl = [collections.defaultdict(list) for _ in S]; nr = nm = 0; ES = {}
    for r in bam:
        if r.is_secondary or r.is_supplementary: continue
        nr += 1
        if r.is_unmapped: continue
        nm += 1
        if '.e' in r.reference_name:
            if r.get_tag('NM') > 0.12 * (r.reference_end - r.reference_start): continue
            z = ES.setdefault(r.reference_name, np.zeros(2300, int)); p = st = r.reference_start
            for o, l in r.cigartuples:
                if o in (0, 7, 8): p += l
                elif o in (2, 3):
                    if l > 30: z[st + A:max(p - A, st + A)] += 1; st = p + l
                    p += l
                elif o == 1 and l > 30: z[st + A:max(p - A, st + A)] += 1; st = p
            z[st + A:max(p - A, st + A)] += 1; continue
        i = int(r.reference_name); s = S[i]; w = s['copy']['win']; al, ar = s['al'], s['ar']; gs, ge = s['copy']['gs'], s['copy']['ge']
        a, b = r.reference_start, r.reference_end
        if r.has_tag('NM') and r.get_tag('NM') > 0.12 * (b - a) + 400 * any(o == 2 and l > 150 for o, l in r.cigartuples): continue
        # contiguous blocks, split at deletions or insertions above 100 bp
        p = a; st = a; big = []
        for o, l in r.cigartuples:
            if o in (0, 7, 8): p += l
            elif o in (2, 3):
                if l > 150: span[i][min(st + A, p):max(p - A, st)] += 1; big.append((p, p + l)); st = p + l
                p += l
        if p - st > 2 * A: span[i][st + A:p - A] += 1
        for x, y in big:
            if x < gs + 60 and y > ge - 60: emp[i][(y - x, 0)] += 1
        q = r.query_sequence; ct = r.cigartuples
        if q is None: continue
        if ct[-1][0] == 4 and ct[-1][1] >= A:
            c = q[-ct[-1][1]:]
            if al - 200 <= b <= gs + 60:
                j = find_join(w, c, ge - 60, min(len(w), ar + 250))
                if j: emp[i][(j[1] - b - j[0], j[0])] += 1
            elif ge - 60 <= b <= ar + 60 and len(c) >= 30: fl[i][('R', b // 5)].append((b, c[:80]))
        if ct[0][0] == 4 and ct[0][1] >= A:
            c = q[:ct[0][1]]
            if ge - 60 <= a <= ar + 200:
                j = find_join(rc(w), rc(c), len(w) - gs - 60, len(w) - max(0, al - 250))
                if j: emp[i][(a - (len(w) - j[1]) - j[0], j[0])] += 1
            elif al - 60 <= a <= gs + 60 and len(c) >= 30: fl[i][('L', a // 5)].append((a, c[-80:]))
    out = []
    for i, s in enumerate(S):
        c = s['copy']; al, ar = s['al'], s['ar']; e = s['edge']; sp = span[i]
        L = (e[0], e[0] + e[2] + 1) if e else (min(al, c['gs'] - 1), c['gs']); R = (max(e[1] - e[2], 0), e[1] + 1) if e else (c['ge'], max(ar, c['ge'] + 1))
        x = dict(occL=int(sp[L[0]:L[1]].min()), occR=int(sp[R[0]:R[1]].min()), gene=int(np.median(sp[c['gs']:c['ge']])), flL=int(np.median(sp[max(0, al - 200):max(1, al - 20)])), flR=int(np.median(sp[ar + 20:ar + 200])) if ar + 60 < len(c['win']) else 0,
                 emp=sum(v for k, v in emp[i].items() if k[0] >= 200), empk=[k for k in emp[i].most_common(12)])
        x['alt'] = [(e['ds'], int(ES[f'{i}.e{k}'][max(0, e['j0'] - 2):e['j1'] + 3].min()), int(np.median(ES[f'{i}.e{k}'][max(0, e['j0'] - 200):max(1, e['j0'] - 30)])), int(np.median(ES[f'{i}.e{k}'][e['j1'] + 30:e['j1'] + 200]))) if f'{i}.e{k}' in ES else (e['ds'], 0, 0, 0) for k, e in enumerate(s['ealt'])]
        f = [(k[0], len(v), sorted(v, key=lambda t: -len(t[1]))[:3]) for k, v in fl[i].items() if len(v) >= 3]
        x['foreign'] = sorted(f, key=lambda t: -t[1])[:4]; out.append(x)
    return nr, nm, out


def load(sp):
    d = pickle.load(open(f"{W}/catalogue/{sp.replace(' ', '_').replace('/', '_')}.pk", 'rb')); S = d['sites']
    for s in S: s['al'], s['ar'] = anchors(s['copy']); s['edge'] = edges(s)
    f = f"{W}/catalogue/{sp.replace(' ', '_').replace('/', '_')}.empty"; E = pickle.load(open(f, 'rb')) if os.path.exists(f) else {}
    for i, s in enumerate(S): s['ealt'] = E.get(i, [])
    return S, d


def panel(S): return ''.join(f">{i}\n{s['copy']['win']}\n" + ''.join(f">{i}.e{k}\n{e['win']}\n" for k, e in enumerate(s['ealt'])) for i, s in enumerate(S))


def one(j):
    sp, acc, spots, plat = j; f = f'{OUTD}/{acc}.pk'
    if os.path.exists(f): return 'old'
    d = f'{TMP}/r_{acc}'; os.makedirs(d, exist_ok=True); t0 = time.time()
    try:
        S, _ = load(sp); pf = f"{TMP}/panel_{sp.replace(' ', '_')}_{os.getpid()}.fa"
        if not os.path.exists(pf): open(pf, 'w').write(panel(S))
        r = sh(f'curl -sf --retry 4 --max-time 900 -o {d}/x.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}')
        if r.returncode: pickle.dump(dict(acc=acc, sp=sp, err='download'), open(f, 'wb')); return 'nodl'
        t1 = time.time(); r = sh(f'cd {d} && timeout 1200 fastq-dump --fasta 0 -X {spots} --split-spot --skip-technical -Z ./x.sra > x.fq')
        os.remove(f'{d}/x.sra')
        if os.path.getsize(f'{d}/x.fq') < 1e6: pickle.dump(dict(acc=acc, sp=sp, err='dump ' + r.stderr[-200:]), open(f, 'wb')); return 'nodump'
        ps = {'sr': 'sr', 'ILLUMINA': 'sr', 'PACBIO_SMRT': 'map-pb', 'OXFORD_NANOPORE': 'map-ont', 'HIFI': 'map-hifi'}[plat]
        r = sh(f'minimap2 -t 1 -a -x {ps} --secondary=no --sam-hit-only {pf} {d}/x.fq 2>/dev/null > {d}/x.bam')
        nr, nm, o = scan(pysam.AlignmentFile(f'{d}/x.bam', check_sq=False), S)
        nb = os.path.getsize(f'{d}/x.fq'); msh = None
        sh(f'mash sketch -r -m 3 -s 5000 -o {OUTD}/{acc} {d}/x.fq')
        pickle.dump(dict(acc=acc, sp=sp, fqbytes=nb, mapped=nm, sites=o), open(f, 'wb')); return f'ok {t1-t0:.0f}s dl {time.time()-t1:.0f}s run'
    except Exception as e:
        pickle.dump(dict(acc=acc, sp=sp, err=repr(e)[:300]), open(f, 'wb')); return 'ERR ' + repr(e)[:200]
    finally: subprocess.run(['rm', '-rf', d])


if __name__ == '__main__':
    J = [l.rstrip('\n').split('\t') for l in open(LISTF)]; t0 = time.time()
    with Pool(NP) as p:
        for i, r in enumerate(p.imap_unordered(one, J)):
            if i % 20 == 0 or r.startswith(('ERR', 'no')): print(i, len(J), round(time.time() - t0), r, flush=True)
    print('DONE', flush=True)

# Long reads (PacBio, Nanopore) of a species against the windows around its insertion sites: reads that hold both flanks
# and the whole element on one molecule, reads that join the two flanks without it, and length of each arm in every read.
import sys, os, pickle, subprocess, time, collections
import numpy as np, pysam
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from reads import load, sh, TMP, W, OUTD, LISTF, NP
from multiprocessing import Pool


def qpos(r, p):
    """read position aligned to window position p"""
    q = 0; x = r.reference_start
    for o, l in r.cigartuples:
        if o in (0, 7, 8):
            if x <= p < x + l: return q + p - x
            q += l; x += l
        elif o in (2, 3):
            if x <= p < x + l: return q
            x += l
        elif o in (1, 4): q += l
    return None


def scan(bam, S):
    R = [dict(full=0, empty=0, emp=collections.Counter(), arms=[], ident=[], seqs=[], flL=0, flR=0) for _ in S]; split = collections.defaultdict(list)
    for r in bam:
        if r.is_unmapped or r.is_secondary: continue
        i = int(r.reference_name); s = S[i]; al, ar = s['al'], s['ar']; c = s['copy']; gs, ge = c['gs'], c['ge']; L = len(c['win']); a, b = r.reference_start, r.reference_end; x = R[i]
        split[(r.query_name, i, r.is_reverse)].append((a, b, r.query_alignment_start if not r.cigartuples[0][0] == 5 else r.query_alignment_start + r.cigartuples[0][1]))
        lo, hi = max(0, al - 150), min(L, ar + 150)
        if a <= lo and b >= al: x['flL'] += 1
        if b >= hi - 1 and a <= ar: x['flR'] += 1
        if not (a <= lo + 5 and b >= hi - 5): continue
        p = a; dl = 0; cov = 0; big = None
        for o, l in r.cigartuples:
            if o in (0, 7, 8): cov += max(0, min(p + l, ge) - max(p, gs)); p += l
            elif o in (2, 3):
                if l >= 200 and p < gs + 60 and p + l > ge - 60: big = (p, l)
                p += l
        if big: x['empty'] += 1; x['emp'][(big[1] // 10 * 10)] += 1
        elif cov >= 0.75 * (ge - gs):
            x['full'] += 1; x['ident'].append(1 - r.get_tag('NM') / max(1, b - a))
            if len(x['arms']) < 80:
                u = [qpos(r, y) for y in (lo + 10, gs, ge, hi - 10)]
                if None not in u: x['arms'].append((u[1] - u[0], u[3] - u[2], u[2] - u[1]))
                if None not in u and len(x['seqs']) < 12 and r.query_sequence: x['seqs'].append(r.query_sequence[u[0]:u[3]])
    # reads split in two alignments that skip the element
    for (q, i, st), v in split.items():
        if len(v) < 2: continue
        v.sort(); s = S[i]; gs, ge = s['copy']['gs'], s['copy']['ge']
        for u, w in zip(v, v[1:]):
            if u[0] < s['al'] - 100 and u[1] < gs + 60 and w[0] > ge - 60 and w[1] > s['ar'] + 100 and abs((w[2] - u[2]) - (u[1] - u[0])) < 150: R[i]['empty'] += 1; R[i]['emp'][(w[0] - u[1]) // 10 * 10] += 1; break
    return R


def one(j):
    sp, acc, spots, plat = j; f = f'{OUTD}/{acc}.pk'
    if os.path.exists(f): return 'old'
    d = f'{TMP}/l_{acc}'; os.makedirs(d, exist_ok=True); t0 = time.time()
    try:
        S, _ = load(sp); pf = f"{d}/p.fa"; open(pf, 'w').write(''.join(f">{i}\n{s['copy']['win']}\n" for i, s in enumerate(S)))
        r = sh(f'curl -sf --retry 4 --max-time 1200 -o {d}/x.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}')
        if r.returncode: pickle.dump(dict(acc=acc, sp=sp, err='download'), open(f, 'wb')); return 'nodl'
        r = sh(f'cd {d} && timeout 1200 fastq-dump --fasta 0 -X {spots} --split-spot --skip-technical -M 1000 -Z ./x.sra > x.fq'); os.remove(f'{d}/x.sra')
        if os.path.getsize(f'{d}/x.fq') < 1e6: pickle.dump(dict(acc=acc, sp=sp, err='dump ' + r.stderr[-200:]), open(f, 'wb')); return 'nodump'
        ps = {'PACBIO_SMRT': 'map-pb', 'OXFORD_NANOPORE': 'map-ont', 'HIFI': 'map-hifi'}[plat]
        sh(f'minimap2 -t 1 -a -x {ps} --secondary=no -r 1000 --sam-hit-only {pf} {d}/x.fq 2>/dev/null > {d}/x.bam')
        o = scan(pysam.AlignmentFile(f'{d}/x.bam', check_sq=False), S); nb = os.path.getsize(f'{d}/x.fq')
        sh(f"head -c 120000000 {d}/x.fq > {d}/y.fq; mash sketch -r -m 3 -s 5000 -o {OUTD}/{acc} {d}/y.fq")
        pickle.dump(dict(acc=acc, sp=sp, plat=plat, fqbytes=nb, sites=o), open(f, 'wb')); return f'ok {time.time()-t0:.0f}s'
    except Exception as e: pickle.dump(dict(acc=acc, sp=sp, err=repr(e)[:300]), open(f, 'wb')); return 'ERR ' + repr(e)[:200]
    finally: subprocess.run(['rm', '-rf', d])


if __name__ == '__main__':
    J = [l.rstrip('\n').split('\t') for l in open(LISTF)]; t0 = time.time()
    with Pool(NP) as p:
        for i, r in enumerate(p.imap_unordered(one, J)):
            if i % 20 == 0 or r.startswith(('ERR', 'no')): print(i, len(J), round(time.time() - t0), r, flush=True)
    print('DONE', flush=True)
